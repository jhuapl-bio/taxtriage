//
// Cross-check all upstream steps for final confidence report
//
// ##############################################################################################
// # Copyright 2022 The Johns Hopkins University Applied Physics Laboratory LLC
// # All rights reserved.
// # Permission is hereby granted, free of charge, to any person obtaining a copy of this
// # software and associated documentation files (the "Software"), to deal in the Software
// # without restriction, including without limitation the rights to use, copy, modify,
// # merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
// # permit persons to whom the Software is furnished to do so.
// #
// # THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
// # INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
// # PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
// # LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
// # TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE
// # OR OTHER DEALINGS IN THE SOFTWARE.
// #

include { ALIGNMENT_PER_SAMPLE as ALIGNMENT_PER_SAMPLE_CONTROLS } from '../../modules/local/alignment_per_sample'
include { ALIGNMENT_PER_SAMPLE as ALIGNMENT_PER_SAMPLE_INSILICO } from '../../modules/local/alignment_per_sample'
include { ALIGNMENT_PER_SAMPLE } from '../../modules/local/alignment_per_sample'
include { ORGANISM_MERGE_REPORT } from '../../modules/local/report_merge'
include { ORGANISM_MERGE_REPORT as SINGLE_REPORT } from '../../modules/local/report_merge'
include { ORGANISM_MERGE_REPORT as SINGLE_REPORT_INSILICO } from '../../modules/local/report_merge'
include { CREATE_COMPARISON_REPORT } from '../../modules/local/create_comparison_report'
include { TASS_PROFILE } from '../../modules/local/tass_profile'
include { COMBINE_SAMPLES_JSON } from '../../modules/local/combine_samples_json'
include { ALIGNMENT_TRENDS } from '../../modules/local/alignment_trends'
include { NOVELTY_COLLECT } from '../../modules/local/novelty_collect'
include { MICROBERT_PREDICT } from '../../modules/local/microbert_predict'
include { MICROBERT_PARSE } from '../../modules/local/microbert_parse'
include { FCS_DOWNLOAD } from '../../modules/local/fcs_download'
include { BUILD_MASK } from '../../modules/local/build_mask'
include { BUILD_SAMPLE_MASK } from '../../modules/local/build_sample_mask'
include { MASK_REPORT } from '../../modules/local/mask_report'
include { INDEX_HOPPING } from '../../modules/local/index_hopping'

workflow REPORT {
    take:
        alignments
        pathogens_list
        distributions
        assemblyfile
        ch_taxdump_dir
        all_samples
        ch_meta_csv
        ch_microbert_reps      // [meta, rep_seq.fasta] shared MicrobeRT cluster reps (from MMSEQS_EASYCLUSTER)
        ch_microbert_clusters  // [meta, *.tsv]          shared MicrobeRT cluster membership
        ch_novelty_summary     // [meta, *.novelty.summary.tsv]    (empty unless --novelty)
        ch_novelty_candidates  // [meta, *.novelty.candidates.tsv] (empty unless --novelty)
        ch_annotate_reports    // [meta, *.annotate_report.tsv]    (de-novo VF/AMR; NO_FILE unless --annotate)
        ch_insilico_manifests  // [*_subsample_manifest.tsv]       (empty unless --sim_subsample)
        ch_versions_in         // versions.yml files from upstream processes (report Admin dialog)
        ch_products            // [meta, <sample>.products.bed] (empty unless --mask_products)
        ch_insilico_truth      // [<sample>.sim_truth.tsv] simulated communities (empty unless --generate_iss/nanosim)
    main:
        ch_pathogens_report = Channel.empty()
        ch_pathognes_list = Channel.empty()
        // make the ch_report_microbert an empty path channel
        ch_report_microbert = Channel.empty()
        ch_empty_file3 = Channel.fromPath("$projectDir/assets/NO_FILE3", checkIfExists: true)

        // Thresholds JSON (weights + cutoffs per sample type x platform):
        //   --thresholds_json given      -> that file, always
        //   --disable_auto_weights       -> none (built-in default weights)
        //   --adaptive_tass, no JSON     -> assets/sampletype_best_thresholds_adaptive.json (the optimized
        //                                   fit with per-molecule and 'adaptive' blocks); falls back to the
        //                                   default file if it is missing
        //   otherwise                    -> assets/sampletype_best_thresholds.json (default)
        def _adaptive_on = params.adaptive_tass && params.adaptive_tass.toString() != 'false'
        def _default_thresholds = "$projectDir/assets/sampletype_best_thresholds.json"
        def _adaptive_thresholds = "$projectDir/assets/sampletype_best_thresholds_adaptive.json"
        if (params.thresholds_json){
            ch_sampletype_thresholds = Channel.fromPath(params.thresholds_json, checkIfExists: true)
        } else if (params.disable_auto_weights) {
            ch_sampletype_thresholds = Channel.value(file("$projectDir/assets/NO_FILE_thresholds"))
        } else {
            def _thr_path = (_adaptive_on && file(_adaptive_thresholds).exists()) ? _adaptive_thresholds : _default_thresholds
            if (_adaptive_on) {
                log.info "--adaptive_tass with no --thresholds_json: using ${file(_thr_path).name}"
            }
            ch_sampletype_thresholds = Channel.fromPath(_thr_path, checkIfExists: false)
                .ifEmpty { Channel.value(file("$projectDir/assets/NO_FILE_thresholds")) }
        }
        // --adaptive_tass (opt-in): say up front which parts cannot work in this run
        if (_adaptive_on) {
            def _at_terms = (params.adaptive_tass_terms ?: 'all').toString()
            if ((_at_terms == 'all' || _at_terms.contains('ani')) &&
                    !(params.enable_matrix && params.enable_matrix.toString() != 'false')) {
                log.warn "--adaptive_tass without --enable_matrix: no ANI matrix, so the 'ani' term " +
                         "(high-ANI organisms of other species) is inactive. Add --enable_matrix to use it."
            }
        }
        // Placeholder files for when no control JSONs are available
        ch_no_neg_ctrl = Channel.value(file("$projectDir/assets/NO_FILE_neg_ctrl"))
        ch_no_pos_ctrl = Channel.value(file("$projectDir/assets/NO_FILE_pos_ctrl"))
        ch_no_insilico_ctrl = Channel.value(file("$projectDir/assets/NO_FILE_insilico_ctrl"))

        // get the list of meta.id from alignments
        // and assign it to the variable accepted_list
        accepted_list = alignments.map { it[0].id }.collect()
        accepted_list = accepted_list.flatten().toSortedList()
        // get just the BAM files from alignments
        ch_bams = alignments.map { [it[0], it[1]] }
        if (params.microbert){
            // ch_microbert_model = Channel.fromPath(params.microbert)
            // get the parent path of the model params.microbert
            ch_microbert_model = Channel.fromPath(params.microbert, checkIfExists: true)
            // get the parent path of ch_microbert_model
            // get the basename of the model
            ch_basename_microbert = ch_microbert_model.map { path -> path.getName() }
            // ch_microbert_model = ch_microbert_model.map { path -> path.parent }
            // CLUSTER_ALIGNMENT -> MMSEQS_EASYCLUSTER now run once at the workflow level and are
            // passed in (ch_microbert_reps / ch_microbert_clusters) so the same cluster also feeds
            // the NOVELTY Pyrodigal->taxonomy branch.
            MICROBERT_PREDICT(
                ch_microbert_reps.combine(ch_microbert_model)
            )
            ch_parse_files = ch_microbert_reps.join(MICROBERT_PREDICT.out.predictions).join(ch_microbert_clusters)
            MICROBERT_PARSE(
                ch_parse_files.combine(ch_basename_microbert)
            )
            // Feed match_paths the per-accession profile so MicrobeRT probabilities
            // attach to detected organisms via their reference accession(s).
            ch_report_microbert = MICROBERT_PARSE.out.accession_report
        } else {
            ch_report_microbert = alignments.map { [ it[0], file("$projectDir/assets/NO_FILEmicrobert") ] }
        }
        // remainder:true + fallback so samples that never produced MicrobeRT output
        // (pre-aligned BAM inputs, controls with no clusters) are not silently
        // dropped from the report by this join.
        alignments = alignments
            .join(ch_report_microbert, remainder: true)
            .filter { it[1] }
            .map { items ->
                def mbert = items[-1] ?: file("$projectDir/assets/NO_FILEmicrobert")
                return items[0..-2] + [mbert]
            }

        // ── Region masking: NCBI FCS and/or BED / annotation targets ─────────
        // One mask is built for the whole run (BUILD_MASK) from the references
        // the samples aligned to, then handed to every ALIGNMENT_PER_SAMPLE call.
        // Off unless --fcs, --mask_bed, --mask_feature_table/--mask_gff,
        // --fcs_gx_report/--fcs_adaptor_report is given. See docs/masking.md.
        def _csv_files = { v -> v ? v.toString().tokenize(',')*.trim().findAll { it }.collect { file(it, checkIfExists: true) } : [] }
        def _mask_on = params.fcs || params.mask_bed || params.mask_fasta || params.mask_feature_table || params.mask_gff ||
                       params.fcs_gx_report || params.fcs_adaptor_report || params.fcs_details
        ch_mask_files = Channel.value(file("$projectDir/assets/NO_FILE_mask"))
        if (_mask_on) {
            def _nf = { name -> [file("$projectDir/assets/${name}")] }
            def _fcs_on = params.fcs || params.fcs_details
            ch_fcs_details = Channel.value(_nf.call('NO_FILE_fcs_details'))
            ch_fcs_summary = Channel.value(_csv_files.call(params.fcs_summary) ?: _nf.call('NO_FILE_fcs_summary'))
            if (_fcs_on && params.fcs_details) {
                ch_fcs_details = Channel.value(_csv_files.call(params.fcs_details))
            } else if (_fcs_on) {
                // no local copy: fetch NCBI's precomputed FCS-GX reports (cached in --fcs_db)
                FCS_DOWNLOAD()
                ch_fcs_details = FCS_DOWNLOAD.out.details.collect()
                if (!params.fcs_summary) {
                    ch_fcs_summary = FCS_DOWNLOAD.out.summary.collect()
                }
            }
            ch_mask_bams = alignments.map { it[1] }.flatten()
                .filter { f -> f.name ==~ /.*\.(bam|cram)$/ }
                .collect().ifEmpty { _nf.call('NO_FILE_mask_bams') }
            ch_mask_maps = alignments.map { it[3] }.flatten()
                .filter { f -> !f.name.startsWith('NO_FILE') }
                .unique { f -> f.toString() }
                .collect().ifEmpty { _nf.call('NO_FILE_mask_maps') }
            BUILD_MASK(
                ch_mask_bams,
                ch_mask_maps,
                ch_fcs_details,
                ch_fcs_summary,
                Channel.value(_csv_files.call(params.fcs_gx_report) ?: _nf.call('NO_FILE_fcs_gx')),
                Channel.value(_csv_files.call(params.fcs_adaptor_report) ?: _nf.call('NO_FILE_fcs_adaptor')),
                Channel.value((_csv_files.call(params.mask_bed) + _csv_files.call(params.mask_fasta)) ?: _nf.call('NO_FILE_mask_bed')),
                Channel.value((_csv_files.call(params.mask_feature_table) + _csv_files.call(params.mask_gff)) ?: _nf.call('NO_FILE_mask_features')),
            )
            ch_mask_files = BUILD_MASK.out.beds.flatten()
                .mix(BUILD_MASK.out.assemblies)
                .collect()
                .ifEmpty { file("$projectDir/assets/NO_FILE_mask") }
            ch_mask_report_files = BUILD_MASK.out.beds.flatten()
                .mix(BUILD_MASK.out.assemblies, BUILD_MASK.out.summary.flatten(), BUILD_MASK.out.json.flatten())
                .collect()
                .ifEmpty { file("$projectDir/assets/NO_FILE_mask") }
        }

        // ── Per-sample masks (samplesheet mask_fasta / mask_bed columns) ─────
        // A row with its own mask gets it built here (BUILD_SAMPLE_MASK, merged
        // with the run-wide mask above); every other row keeps the run-wide mask.
        // ch_mask_by_id = [sample id, [mask files]] for EVERY sample, joined onto
        // each ALIGNMENT_PER_SAMPLE input below so each call gets its own mask.
        def _ref_scan = WorkflowTaxtriage.scanSampleReferenceColumns(params.input)
        // --mask_products: every sample is scored over its product regions only
        // (default CDS). They come from --mask_products_features (local BED /
        // NCBI feature table / GFF3, applied to every sample) or, by default, from
        // the sample's own FEATURES_DOWNLOAD in REFERENCE_PREP. In-silico datasets
        // use their parent sample's. Built per sample by BUILD_SAMPLE_MASK.
        def _products = (params.mask_products && params.mask_products.toString() != 'false') ? true : false
        def _sample_masks_on = _ref_scan.mask_any || _products
        ch_products_by_id = Channel.empty()
        if (_products) {
            def _local_feats = _csv_files.call(params.mask_products_features)
            if (_local_feats) {
                ch_products_by_id = alignments.map { it -> [it[0].id, _local_feats] }
            } else {
                ch_products_by_id = alignments
                    .map { it -> [(it[0].insilico && it[0].parent_id) ? it[0].parent_id : it[0].id, it[0].id] }
                    .combine(ch_products.map { m, f -> [m.id, f instanceof List ? f : [f]] }, by: 0)
                    .map { key, id, f -> [id, f] }
            }
        }
        if (_mask_on && _ref_scan.fasta_any) {
            log.warn "Run-wide region mask (--mask_*/--fcs) + samplesheet `fasta` column: the run-wide mask is applied " +
                     "to EVERY row by contig name and coordinate. Rows aligned to a modified reference (trimmed or " +
                     "re-ordered contigs) need a mask built for that reference -> use the per-row mask_fasta/mask_bed instead."
        }
        if (!_mask_on) {
            ch_mask_report_files = Channel.value(file("$projectDir/assets/NO_FILE_mask"))
        }
        alignments.branch {
            own: (it[0].mask_fasta || it[0].mask_bed || _products) ? true : false
            run: true
        }.set { aln_by_mask }
        BUILD_SAMPLE_MASK(
            aln_by_mask.own
                .map { it -> [it[0].id, it] }
                .join(ch_products_by_id, remainder: true)
                .map { row -> [row[1], row.size() > 2 ? row[2] : null] }
                .filter { it[0] != null }
                .map { aln, prods ->
                    def m = aln[0]
                    def srcs = ((m.mask_fasta ?: '').tokenize(';') + (m.mask_bed ?: '').tokenize(';')).collect { p -> file(p) }
                    [m, aln[1], srcs, prods ?: [file("$projectDir/assets/NO_FILE_products")]]
                },
            ch_mask_files
        )
        ch_mask_by_id = aln_by_mask.run
            .map { it -> [it[0].id] }
            .combine(ch_mask_files.map { f -> [f instanceof List ? f : [f]] })
            .mix(BUILD_SAMPLE_MASK.out.files.map { m, f -> [m.id, f instanceof List ? f : [f]] })

        // Perform the difference operation
        missing_samples = all_samples - accepted_list
        missing_samples = missing_samples.flatten().toSortedList()
        if (!pathogens_list){
            println ("No pathogens list provided, skipping pathogen detection")
        } else{
            // ── Split alignments into control, insilico, and non-control samples ──
            alignments.branch {
                control: it[0].control == true
                insilico: it[0].insilico == true
                noncontrol: true
            }.set { split_alns }

            // ── Step 1: Run control samples FIRST ──────────────────────────────
            ctrl_in = with_mask(split_alns.control
                    .combine(pathogens_list)
                    .combine(ch_sampletype_thresholds), ch_mask_by_id)
            ALIGNMENT_PER_SAMPLE_CONTROLS(
                ctrl_in.map { it[0] },
                assemblyfile,
                params.minmapq,
                ch_taxdump_dir,
                ch_no_neg_ctrl,
                ch_no_pos_ctrl,
                ch_no_insilico_ctrl,
                ch_meta_csv,
                ctrl_in.map { it[1] },
            )

            // ── Step 1b: Run insilico samples (no controls for them) ────────────
            insilico_in = with_mask(split_alns.insilico
                    .combine(pathogens_list)
                    .combine(ch_sampletype_thresholds), ch_mask_by_id)
            ALIGNMENT_PER_SAMPLE_INSILICO(
                insilico_in.map { it[0] },
                assemblyfile,
                params.minmapq,
                ch_taxdump_dir,
                ch_no_neg_ctrl,
                ch_no_pos_ctrl,
                ch_no_insilico_ctrl,
                ch_meta_csv,
                insilico_in.map { it[1] },
            )

            // ── Step 2: Collect control JSON outputs into a value channel ──────
            control_json_map = ALIGNMENT_PER_SAMPLE_CONTROLS.out.txt
                .map { meta, json -> [meta.id, meta.control_type, json] }
                .toList()
                .map { entries ->
                    def neg_jsons = entries.findAll { it[1] == 'negative' }.collect { it[2] }
                    def pos_jsons = entries.findAll { it[1] == 'positive' }.collect { it[2] }
                    [neg_jsons, pos_jsons]
                }
                .ifEmpty { [[[], []]] }

            // ── Step 2b: Collect insilico JSONs keyed by parent sample ID ───────
            // Each insilico sample's meta has parent_id linking to the original
            // sample.  We key by parent_id so each non-control sample can find
            // its corresponding insilico JSON(s).
            // A parent may have multiple insilico children (ISS + NanoSim), so
            // we collect a LIST of JSONs per parent_id rather than a single one.
            // When no simulation/background/spikein mode is active, emit an immediate
            // empty map so non-control samples do not wait on a global .toList() barrier.
            def sim_active = params.generate_iss || params.generate_nanosim || params.background_reads || params.background_from_sheet || params.spikein_sheet
            insilico_json_map = sim_active
                ? ALIGNMENT_PER_SAMPLE_INSILICO.out.txt
                    .map { meta, json -> [meta.parent_id, json] }
                    .toList()
                    .map { entries ->
                        def grouped = [:].withDefault { [] }
                        entries.each { grouped[it[0]] << it[1] }
                        grouped
                    }
                    .ifEmpty { Channel.value([:]) }
                : Channel.value([:])

            // ── Step 3: Run non-control samples with control + insilico JSONs ───
            noncontrol_prepped = split_alns.noncontrol
                .combine(pathogens_list)
                .combine(ch_sampletype_thresholds)

            // Samples without a linked negative/positive control never look up
            // control_json_map; let them bypass the control .toList() barrier
            // so fast samples enter ALIGNMENT_PER_SAMPLE as soon as they finish.
            noncontrol_prepped
                .branch {
                    needs_ctrl: (it[0].negative || it[0].positive) ? true : false
                    no_ctrl: true
                }
                .set { noncontrol_by_ctrl }

            noncontrol_with_ctrls = noncontrol_by_ctrl.needs_ctrl
                .combine(control_json_map)
                .mix(
                    noncontrol_by_ctrl.no_ctrl.map { items -> items + [[], []] }
                )
                .combine(insilico_json_map)

            // The combined channel has shape:
            //   [meta, bam, bai, mapping, bedgraph, cov, k2, diamond, fastas,
            //    microbert, pathogens, thresholds, [neg_jsons], [pos_jsons], {parent_id:json_map}]
            noncontrol_tuple = noncontrol_with_ctrls.map { items ->
                def insilico_map = items[-1]
                def all_pos = items[-2]
                def all_neg = items[-3]
                def meta = items[0]

                // For this sample's specific negative control JSON
                def neg_json = null
                if (meta.negative && all_neg) {
                    neg_json = all_neg.find { it.name.startsWith(meta.negative.replaceAll(/\s+/, '_')) ||
                                               it.name.startsWith(meta.negative) ||
                                               it.name.contains(meta.negative.replaceAll(/\s+/, '_')) }
                }

                // For this sample's specific positive control JSON
                def pos_json = null
                if (meta.positive && all_pos) {
                    pos_json = all_pos.find { it.name.startsWith(meta.positive.replaceAll(/\s+/, '_')) ||
                                               it.name.startsWith(meta.positive) ||
                                               it.name.contains(meta.positive.replaceAll(/\s+/, '_')) }
                }

                // For this sample's insilico control JSONs (keyed by parent_id == this sample's ID)
                // May be a list of JSONs (e.g. one from ISS, one from NanoSim)
                def insilico_jsons = []
                if (insilico_map instanceof Map) {
                    def jsons = insilico_map.get(meta.id)
                    if (jsons instanceof List) {
                        insilico_jsons = jsons
                    } else if (jsons != null) {
                        insilico_jsons = [jsons]
                    }
                }

                // Return: alignment tuple + neg_json, pos_json, insilico_jsons (list)
                def aln_tuple = items[0..12]
                return aln_tuple + [neg_json, pos_json, insilico_jsons]
            }

            // + this sample's mask files as element 16
            noncontrol_tuple = with_mask(noncontrol_tuple, ch_mask_by_id).map { t, m -> t + [m] }

            // Split the resolved channel synchronously via multiMap so 1-to-1 tuple
            // order is strictly preserved across all five process inputs after .mix().
            noncontrol_inputs = noncontrol_tuple.multiMap { row ->
                def jsons = row[15]
                aln     : row[0..12]
                neg     : row[13] ?: file("$projectDir/assets/NO_FILE_neg_ctrl")
                pos     : row[14] ?: file("$projectDir/assets/NO_FILE_pos_ctrl")
                insilico: (jsons instanceof List && jsons.size() > 0) ? jsons : file("$projectDir/assets/NO_FILE_insilico_ctrl")
                mask    : row[16]
            }
            ALIGNMENT_PER_SAMPLE(
                noncontrol_inputs.aln,
                assemblyfile,
                params.minmapq,
                ch_taxdump_dir,
                noncontrol_inputs.neg,
                noncontrol_inputs.pos,
                noncontrol_inputs.insilico,
                ch_meta_csv,
                noncontrol_inputs.mask,
            )

            // ── Masking report (+ unmasked baseline) ───────────────────────────
            // --mask_compare (default on): match_paths re-scores every masked sample
            // WITHOUT the mask inside ALIGNMENT_PER_SAMPLE, folds the before/after
            // TASS into the main JSON, and also emits the unmasked JSON, which the
            // masking report uses as its baseline. Published to
            // <outdir>/masking/unmasked/; never part of the main reports.
            if ((_mask_on || _sample_masks_on) && params.mask_report != false) {
                ch_mask_baseline = Channel.value(file("$projectDir/assets/NO_FILE_mask_baseline"))
                if (params.mask_compare && params.mask_compare.toString() != 'false') {
                    ch_mask_baseline = ALIGNMENT_PER_SAMPLE.out.unmasked
                        .map { meta, json -> json }
                        .collect()
                        .ifEmpty { file("$projectDir/assets/NO_FILE_mask_baseline") }
                }
                MASK_REPORT(
                    ALIGNMENT_PER_SAMPLE.out.txt.map { meta, json -> json }.collect(),
                    ch_mask_baseline,
                    ch_mask_report_files,
                )
            }

            // ── Step 3b: Illumina index hopping (flag only) ────────────────────
            // --index_hopping and/or the samplesheet `index_hopping` column give the
            // demultiplexing index-hopping table(s). Every real and control sample's
            // JSON is annotated in one pass (a detection is flagged when reads hopping
            // in from another sample of the same lane could explain it); the
            // annotated JSONs (same file names) replace the originals in every report
            // below. TASS and calls are unchanged. Off: the channels are untouched.
            // See docs/index-hopping.md.
            ch_ctrl_txt = ALIGNMENT_PER_SAMPLE_CONTROLS.out.txt
            ch_real_txt = ALIGNMENT_PER_SAMPLE.out.txt
            def _hop_runwide = index_hopping_param_files(params.index_hopping)
            if (_hop_runwide || _ref_scan.hop_any) {
                ch_hop_in = ch_ctrl_txt.mix(ch_real_txt)
                ch_hop_args = ch_hop_in
                    .map { meta, json -> meta }
                    .toSortedList { a, b -> a.id.toString() <=> b.id.toString() }
                    .map { metas -> index_hopping_inputs(metas, _hop_runwide) }
                INDEX_HOPPING(
                    ch_hop_in.map { meta, json -> json }.collect(sort: true),
                    ch_hop_args.map { it[1] },
                    ch_hop_args.map { it[0] },
                )
                ch_hop_annotated = INDEX_HOPPING.out.jsons.flatten().map { f -> [f.name, f] }
                ch_ctrl_txt = hop_rejoin(ch_ctrl_txt, ch_hop_annotated)
                ch_real_txt = hop_rejoin(ch_real_txt, ch_hop_annotated)
            }

            // ── Step 4: Merge outputs from control, insilico, and non-control runs ─
            all_alignment_outputs = ch_ctrl_txt
                .mix(ALIGNMENT_PER_SAMPLE_INSILICO.out.txt)
                .mix(ch_real_txt)

            // collect all outputs into a single channel
            // ── Simulated datasets are comparison inputs, not deliverables ───────
            // Everything tagged meta.insilico (ISS, NanoSim and spike-into-background
            // datasets alike) is held to JSON + .odr.txt only: no per-sample PDF or
            // XLSX, and no rows in the merged all.odr.* reports, which describe the
            // real run. Their JSONs still feed the In-Silico suite tab and
            // all.odr.json, which is how they get compared against the real samples.
            all_alignment_outputs.branch {
                simulated: it[0].insilico == true
                real: true
            }.set { split_report_outputs }

            // The merged report covers the real run only.
            split_report_outputs.real.map{ m, txt -> txt }.collect().map{
                [[id: "all"], it]
            }.set{ full_list_pathogen_files }

            // ── Combine all per-sample JSONs into a single all.samples.json ──────
            // Published to report/ so users can download one file and drag+drop
            // it onto any TaxTriage heatmap.html instead of individual JSONs.
            // NOTE: the COMBINE_SAMPLES_JSON call itself lives further down, after
            // the novelty and annotate channels are declared — the combined file
            // embeds those feeds so one drag also populates the Novelty and
            // VF/AMR tabs.
            ch_all_jsons_for_combine = all_alignment_outputs
                .map { meta, json -> json }
                .collect()

            // merge
            // Real + control samples: full deliverable set (txt + pdf + xlsx).
            SINGLE_REPORT(
                split_report_outputs.real.combine(distributions),
                false,
                false,
            )

            // Simulated datasets: txt_only = true, so create_report.py is invoked
            // without -o / --output_annot_xlsx and no PDF or workbook is rendered.
            SINGLE_REPORT_INSILICO(
                split_report_outputs.simulated.combine(distributions),
                false,
                true,
            )

            ORGANISM_MERGE_REPORT(
                full_list_pathogen_files.combine(distributions),
                missing_samples,
                false,
            )

            ch_template = Channel.fromPath("$projectDir/assets/heatmap.html", checkIfExists: true)
            // heatmap.html is a thin shell; stage its external parts (assets/src:
            // css/ + js/) alongside it so make_report.py can inline them.
            ch_template_src = Channel.fromPath("$projectDir/assets/src", checkIfExists: true)

            // ── Collect all per-sample JSON files for the comparison report ───────
            // Real samples AND the negative / positive controls: the report marks
            // the controls (metadata control_type) and its "Show controls" switch
            // hides them from every view (--report_controls hide opens it that
            // way), so they no longer have to be left out to keep the heatmap
            // clean. Index-hopping flags on the controls show up there too.
            ch_real_jsons = ch_real_txt
                .map { meta, json -> json }
                .collect()
            ch_comparison_jsons = ch_real_txt
                .mix(ch_ctrl_txt)
                .map { meta, json -> json }
                .collect()

            // ── Cross-sample alignment trends (on unless --alignment_trends false) ─
            // Zero / low / high depth window frequencies + recurrent regions over
            // the real (non-control, non-simulated) samples, from the depth_profile
            // each per-sample JSON carries. Published to <outdir>/alignment_trends/.
            // Its JSON is also embedded in the HTML report (Trends > Alignment Trends).
            ch_alignment_trends_json = Channel.value(file("$projectDir/assets/NO_FILE_alignment_trends"))
            if (params.alignment_trends && params.depth_profile_windows) {
                // Trends describe the real samples only (controls would skew them).
                ALIGNMENT_TRENDS( ch_real_jsons )
                ch_alignment_trends_json = ALIGNMENT_TRENDS.out.json
            }

            // ── Protein annotation XLSX files (only from --annotate_proteins /
            //    --annotate_meta; not from use_diamond or get_features) ──────────
            ch_prot_annotations = ORGANISM_MERGE_REPORT.out.annot_xlsx
                .collect()
                .ifEmpty { file("$projectDir/assets/NO_FILE_prot") }

            // ── Novelty artifacts: collect per-sample NOVELTY_SCORE TSVs into the
            //    combined JSON feed (Novelty panel) + per-sample/combined JSON+XLSX
            //    download links. Runs only under --novelty; otherwise the
            //    report gets a NO_FILE placeholder and the panel stays hidden.
            //    A SINGLE channel carries all novelty files (incl. all.novelty.json) so the
            //    combined json is staged once -> no input-file-name collision in the report.
            //    Its own placeholder (not the generic assets/NO_FILE) so it can never
            //    collide with another path input of CREATE_COMPARISON_REPORT; every other
            //    optional input there already follows this convention.
            ch_novelty_files = Channel.value(file("$projectDir/assets/NO_FILE_novelty"))
            // Just the combined all.novelty.json, for embedding in all.odr.json.
            // Distinct placeholder name so it cannot collide with the annotate
            // reports staged alongside it in COMBINE_SAMPLES_JSON.
            ch_novelty_combined = Channel.value(file("$projectDir/assets/NO_FILE_novelty_summaries"))
            if (params.novelty) {
                // NOTE: summaries and candidates are TWO separate `path` inputs on
                // NOVELTY_COLLECT, so they stage into the SAME work directory. They must
                // therefore use DISTINCT placeholder filenames -- if both fell back to the
                // generic assets/NO_FILE (which happens whenever novelty is enabled but
                // yields nothing, e.g. no sample produced de novo contigs), Nextflow aborts
                // with "input file name collision ... NO_FILE".
                ch_nov_summaries = ch_novelty_summary
                    .map { meta, f -> f }.collect()
                    .ifEmpty { file("$projectDir/assets/NO_FILE_novelty_summaries") }
                ch_nov_cands = ch_novelty_candidates
                    .map { meta, f -> f }.collect()
                    .ifEmpty { file("$projectDir/assets/NO_FILE_novelty_candidates") }

                NOVELTY_COLLECT( ch_nov_summaries, ch_nov_cands )

                // All per-sample + combined json/xlsx files for the panel feed + download links.
                // flatten() first: each glob output emits a LIST of files, so flatten to
                // individual items before collecting into one flat list for staging.
                ch_novelty_files = NOVELTY_COLLECT.out.json_files
                    .mix(NOVELTY_COLLECT.out.xlsx_files)
                    .flatten()
                    .collect()
                ch_novelty_combined = NOVELTY_COLLECT.out.combined_json
            }

            // bvbrc specialty-gene reference TSV (source_id -> taxids) for VF/AMR pathogen
            // matching by canonical taxid. Mirrors the resolution in proteins.nf.
            def vfamr_taxid_path = params.annotate_meta
                ?: "$projectDir/assets/bvbrc_specialty_genes_with_sequences_taxids_and_sites.tsv"
            ch_vfamr_taxids = Channel.fromPath(vfamr_taxid_path, checkIfExists: true)

            // ── Standalone annotate_report.tsv files (de-novo / unaligned VF-AMR) ─
            // Carry annotation for samples that never aligned a reference, whose hits
            // are otherwise dropped from the merged XLSX. Drop NO_FILE placeholders;
            // fall back to a single NO_FILE so the report runs without --annotate.
            ch_annotate_report_files = ch_annotate_reports
                .map { meta, f -> f }
                .flatten()
                .filter { f -> f && !f.name.startsWith('NO_FILE') }
                .collect()
                .ifEmpty { file("$projectDir/assets/NO_FILE_annotate_report") }

            // ── Combined drag-and-drop JSON ──────────────────────────────────────
            // Deferred to here (channels declared above) so all.odr.json can embed
            // the novelty payload and the standalone VF/AMR annotations alongside
            // the per-sample detections.
            COMBINE_SAMPLES_JSON(
                ch_all_jsons_for_combine,
                ch_novelty_combined,
                ch_annotate_report_files
            )

            // ── Offline report libraries ─────────────────────────────────────────
            // --offline_report_files <dir> stages a directory of local CDN library
            // copies to embed inline. Otherwise a NO_FILE placeholder is staged and
            // the report either downloads the libs at build time (--offline_report)
            // or leaves them as CDN links (default).
            // --offline_report alone stages the library bundle shipped in
            // assets/offline_report_libs, so the build embeds those (no network
            // needed inside the container) and only downloads anything missing.
            def _bundled_libs = file("$projectDir/assets/offline_report_libs")
            ch_offline_report_files = params.offline_report_files
                ? Channel.fromPath(params.offline_report_files, checkIfExists: true)
                : (params.offline_report && _bundled_libs.exists()
                    ? Channel.value(_bundled_libs)
                    : Channel.value(file("$projectDir/assets/NO_FILE_embedding")))

            // Optional sample-QC rule list (params.report_flag_rules). Staged like
            // every other optional input so it resolves inside a container; its own
            // placeholder name so it can never collide with another path input.
            ch_flag_rules = params.report_flag_rules
                ? Channel.value(file(params.report_flag_rules, checkIfExists: true))
                : Channel.value(file("$projectDir/assets/NO_FILE_flag_rules"))

            // ── In-silico subsampling suite feed ─────────────────────────────────
            // The subsample datasets are excluded from ch_comparison_jsons above (to
            // keep the multi-run heatmap clean), so feed their JSONs on a dedicated
            // channel used ONLY to build the In-Silico suite tab.
            ch_insilico_suite_jsons = ALIGNMENT_PER_SAMPLE_INSILICO.out.txt
                .map { meta, json -> json }
                .collect()
                .ifEmpty { [file("$projectDir/assets/NO_FILE_insilico_json")] }

            // Collect subsample manifests (authoritative counts) and serialise the
            // subsampling run parameters to a JSON the report reads for its
            // provenance panel. Both fall back to NO_FILE when --sim_subsample is off.
            ch_insilico_manifest_files = ch_insilico_manifests
                .collect()
                .ifEmpty { [file("$projectDir/assets/NO_FILE_insilico_manifest")] }

            // ── EXPERIMENTAL: TASS feature profiles of the in-silico datasets (--tass_profile) ──
            // Labelled profiles (simulated community / spike-in sheet), a suggested 'unknown|<platform>'
            // weight set and the TASS Weight Lab page. Outputs only; nothing feeds back into the run.
            if (params.tass_profile && params.tass_profile.toString() != 'false') {
                def _d3 = file("$projectDir/assets/offline_report_libs/d3.min.js")
                TASS_PROFILE(
                    ALIGNMENT_PER_SAMPLE_INSILICO.out.txt
                        .flatMap { _meta, jsons -> [jsons].flatten() }
                        .collect()
                        .ifEmpty { [file("$projectDir/assets/NO_FILE_insilico_json")] },
                    ch_insilico_manifest_files,
                    ch_insilico_truth.collect().ifEmpty { [file("$projectDir/assets/NO_FILE_insilico_truth")] },
                    file("$projectDir/assets/tass_weight_lab.html", checkIfExists: true),
                    _d3.exists() ? _d3 : file("$projectDir/assets/NO_FILE_d3")
                )
            }

            ch_insilico_params_file = params.sim_subsample
                ? Channel.value(
                    groovy.json.JsonOutput.toJson([
                        mode:            params.sim_subsample_mode,
                        series_counts:   params.sim_series_counts,
                        replicates:      params.sim_series_replicates,
                        seed:            params.sim_subsample_seed,
                        keep_fastq:      params.sim_keep_subsampled_fastq,
                        sim_nreads:      params.sim_nreads,
                        iss_model:       params.iss_model,
                        iss_mode:        params.iss_mode,
                        sim_ont_divisor: params.sim_ont_divisor,
                        abundance_source: params.sim_abundance ? 'custom (--sim_abundance)'
                                          : (params.sim_random_abundance ? 'random (Dirichlet)' : 'kraken2 report'),
                    ])
                  ).collectFile(name: 'insilico_params.json')
                : Channel.value(file("$projectDir/assets/NO_FILE_insilico_params"))

            // HMP healthy-abundance table for the report's outlier markers. Under
            // --unknown_sample the workflow hands in a generic NO_FILE; swap it for a
            // dedicated placeholder so it can't collide with another staged input.
            ch_hmp_distributions = distributions
                .map { f -> f.name.startsWith('NO_FILE') ? file("$projectDir/assets/NO_FILE_hmp") : f }
                .first()

            // ── Admin dialog feeds ───────────────────────────────────────────────
            // Run info: Nextflow run metadata + every param grouped by schema
            // section, serialised once at wiring time (so it reflects the
            // effective params after the workflow's own overrides). Software
            // versions: the upstream versions.yml files concatenated. Both are
            // skipped under --report_admin false, which keeps them out of the HTML.
            ch_report_run_info = params.report_admin
                ? Channel.value(WorkflowTaxtriage.reportRunInfoJson(workflow, params))
                    .collectFile(name: 'report_run_info.json')
                : Channel.value(file("$projectDir/assets/NO_FILE_run_info"))
            ch_report_versions = params.report_admin
                ? ch_versions_in.unique()
                    .collectFile(name: 'report_software_versions.yml', newLine: true)
                    .ifEmpty { file("$projectDir/assets/NO_FILE_versions") }
                : Channel.value(file("$projectDir/assets/NO_FILE_versions"))
            // --report_config (JSON or YAML) -> JSON. YAML is converted with the
            // SnakeYAML bundled in Nextflow; if that is unavailable the raw file is
            // staged and make_report.py parses it instead.
            def _rc_json = params.report_config ? WorkflowTaxtriage.reportConfigJson(params.report_config) : null
            ch_report_config = !params.report_config
                ? Channel.value(file("$projectDir/assets/NO_FILE_report_config"))
                : (_rc_json != null
                    ? Channel.value(_rc_json).collectFile(name: 'report_config.json')
                    : Channel.value(file(params.report_config, checkIfExists: true)))

            CREATE_COMPARISON_REPORT(
                ch_comparison_jsons,
                ch_template,
                ch_template_src,
                ch_prot_annotations,
                ch_novelty_files,
                pathogens_list.first(),
                ch_vfamr_taxids.first(),
                ch_annotate_report_files,
                ch_offline_report_files,
                ch_flag_rules,
                ch_insilico_suite_jsons,
                ch_insilico_manifest_files,
                ch_insilico_params_file,
                ch_hmp_distributions,
                ch_report_run_info,
                ch_report_versions,
                ch_report_config,
                ch_alignment_trends_json
            )

            ch_pathogens_report = ORGANISM_MERGE_REPORT.out.report
        }
    emit:
        merged_report_txt = ch_pathogens_report
}

// [tuple] -> [tuple, this sample's mask files]: joins one ALIGNMENT_PER_SAMPLE input
// channel with ch_mask_by_id ([sample id, [mask files]]) on meta.id. A top-level
// function, not a closure: Nextflow's strict syntax cannot call closure variables.
def with_mask(ch, ch_mask_by_id) {
    return ch.map { t -> [t[0].id, t] }
        .join(ch_mask_by_id)
        .map { id, t, m -> [t, m] }
}

// ── Illumina index hopping helpers (top-level: strict syntax cannot call closures) ──
// --index_hopping value -> list of absolute paths ([] when unset). Stops the run
// when a file does not exist.
def index_hopping_param_files(value) {
    if (!value || value.toString() == 'false' || value.toString() == 'true') {
        return []
    }
    return value.toString().split(',').collect { it.trim() }.findAll { it }.collect { p ->
        def f = file(p)
        if (!f.exists()) {
            error "--index_hopping: file not found: ${p}"
        }
        f.toString()
    }
}

// Sample metas -> [sample-map JSON, [distinct hop files]]. A row's own
// `index_hopping` column wins over the run-wide files; the map points at files by
// their position in the list, which INDEX_HOPPING stages as hop01/, hop02/, ...
def index_hopping_inputs(List metas, List runwide) {
    def files = []
    def samples = [:]
    metas.each { m ->
        def own = m.index_hopping
            ? m.index_hopping.toString().split(';').collect { it.trim() }.findAll { it }
            : runwide
        def idx = own.collect { p ->
            def i = files.indexOf(p)
            if (i < 0) {
                files << p
                i = files.size() - 1
            }
            i
        }
        samples[m.id.toString()] = [files: idx, index_sample_id: m.index_sample_id ?: null]
    }
    return [groovy.json.JsonOutput.toJson([samples: samples]), files.collect { file(it) }]
}

// [meta, json] channel + [file name, annotated json] channel -> [meta, annotated json]
def hop_rejoin(ch_txt, ch_annotated) {
    return ch_txt
        .map { meta, json -> [(json instanceof List ? json[0] : json).name, meta] }
        .join(ch_annotated)
        .map { _name, meta, f -> [meta, f] }
}
