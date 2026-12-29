/* groovylint-disable DuplicateMapLiteral */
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

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATE INPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// NF v26 does not support Groovy `import` declarations; fully-qualified names are used inline below.

// (All former top-level statements moved inside workflow TAXTRIAGE below — NF v25+ requirement)

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//
include { INPUT_CHECK } from '../subworkflows/local/input_check'
include { ALIGNMENT } from '../subworkflows/local/alignment'
include { BAM_PREP } from '../subworkflows/local/bam_prep'
include { BAM_INPUT } from '../subworkflows/local/bam_input'
include { REPORT } from '../subworkflows/local/report'
include { HOST_REMOVAL } from '../subworkflows/local/host_removal'
include { REFERENCE_PREP } from '../subworkflows/local/reference_prep'
include { ASSEMBLY } from '../subworkflows/local/assembly'
include { CLASSIFIER } from '../subworkflows/local/classifier'
include { INSILICO } from '../subworkflows/local/insilico'
include { INSILICO_REPORT } from '../subworkflows/local/insilico_report'
include { BACKGROUND } from '../subworkflows/local/background'
include { SPIKEIN } from '../subworkflows/local/spikein'
include { PROTEINS } from '../subworkflows/local/proteins'
include { NOVELTY } from '../subworkflows/local/novelty'
// Shared MicrobeRT clustering, lifted up to the workflow level so its output can feed BOTH
// the MicrobeRT classifier (in REPORT) and the Pyrodigal->mmseqs taxonomy novelty branch.
include { CLUSTER_ALIGNMENT } from '../modules/local/cluster_alignment'
include { MMSEQS_EASYCLUSTER } from '../modules/local/mmseqs2_easycluster'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//

include { DOWNLOAD_DB } from '../modules/local/download_db'
include { MMSEQS_DOWNLOADDB } from '../modules/local/mmseqs_downloaddb'
include { KAIJU_DOWNLOADDB } from '../modules/local/kaiju_downloaddb'
include { KRAKEN2_DOWNLOADDB } from '../modules/local/kraken2_downloaddb'
include { DOWNLOAD_TAXTAB } from '../modules/local/download_taxtab'
include { DOWNLOAD_PATHOGENS } from '../modules/local/download_pathogens'
include { DOWNLOAD_TAXDUMP } from '../modules/local/download_taxdump'
include { FASTQC                      } from '../modules/nf-core/fastqc/main'
include { PYCOQC                      } from '../modules/nf-core/pycoqc/main'
include { COUNT_READS  } from '../modules/local/count_reads'
include { PIGZ_COMPRESS } from '../modules/nf-core/pigz/compress/main'
include { PIGZ_COMPRESS as PIGZ_COMPRESS_PRE } from '../modules/nf-core/pigz/compress/main'
include { DECOMPRESS_FASTA as DECOMPRESS_CRAM_REFERENCE } from '../modules/local/decompress_fasta'
include { FASTP } from '../modules/nf-core/fastp/main'
include { FASTPLONG } from '../modules/nf-core/fastplong/main'
include { TRIMGALORE } from '../modules/nf-core/trimgalore/main'
include { ARTIC_GUPPYPLEX } from '../modules/nf-core/artic/guppyplex/main'
include { MOVE_FILES } from '../modules/local/moveFiles.nf'
include { MOVE_NANOPLOT } from '../modules/local/move_nanoplot.nf'
include { PORECHOP } from '../modules/nf-core/porechop/main'
include { SEQTK_SAMPLE } from '../modules/nf-core/seqtk/sample/main'
include { MULTIQC                     } from '../modules/nf-core/multiqc/main'
include { NANOPLOT                     } from '../modules/nf-core/nanoplot/main'
include { CUSTOM_DUMPSOFTWAREVERSIONS } from '../modules/nf-core/custom/dumpsoftwareversions/main'
include { METRIC_ALIGNMENT } from '../modules/local/confidence'
include { CONVERT_METRICS } from '../modules/local/convert_confidence'
include { PULL_TAXID } from '../modules/local/pull_taxid'
include { REFERENCE } from '../modules/local/download_reference'
include { GET_ASSEMBLIES } from '../modules/local/get_assembly_refs'
include { PULL_FASTA } from '../modules/local/pullFASTA'
include { MERGE_ALIGNMENT_MERGES } from '../modules/local/merge_confidence'
include { NCBIGENOMEDOWNLOAD }  from '../modules/nf-core/ncbigenomedownload/main'
include { NCBIGENOMEDOWNLOAD_FEATURES } from '../modules/local/get_feature_tables'
include { METRIC_MERGE } from '../modules/local/merge_confidence_contigs'
include { MAP_GCF } from '../modules/local/map_gcfs'
include { REFERENCE_REHEADER } from '../modules/local/reheader'
include { BBMAP_BBNORM } from '../modules/nf-core/bbmap/bbnorm/main'
                                                                               /*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// ── MultiQC: real samples only ──────────────────────────────────────────────
// Simulated datasets (meta.insilico: ISS, NanoSim, spike-into-background) are
// comparison inputs, not part of the run being reported on, so they are kept out
// of the MultiQC aggregation — otherwise a 24-dataset series drowns out the real
// samples in every QC plot.
// Their detections are still reported as JSON (+ .odr.txt) and drive the report's
// In-Silico suite tab.
def realOnly(ch) {
    ch.filter { it instanceof List && it[0] instanceof Map ? !it[0].insilico : true }
}

// Drop [meta, reads] entries whose FASTQs hold no records, warning once per sample.
// An all-host sample (or one bbnorm/seqtk reduced to nothing) arrives here as an
// empty FASTQ, and every read QC tool downstream -- trimgalore, porechop, fastp --
// exits non-zero on an empty input. With the default `finish` error strategy that
// one dead-end sample used to take the whole run down with it, so it is skipped
// instead. See WorkflowTaxtriage.hasReads for why this is a size check.
def dropEmptyReads(ch, String stage) {
    ch.filter { meta, reads ->
        def keep = WorkflowTaxtriage.hasReads(reads)
        if (!keep) {
            println "WARNING: sample '${meta.id}' has no reads left after ${stage} " +
                    "(empty FASTQ) -- skipping this sample. The rest of the run continues."
        }
        return keep
    }
}

// Keep a sample alive when an optional read-QC step fails for just that sample.
// TRIMGALORE / FASTP run with errorStrategy 'ignore' (see conf/modules.config), so
// a sample whose task still fails after its retries emits nothing and silently
// disappears from the rest of the run. Instead, left-join the step's output back
// onto its own input and fall back to the INPUT FASTQs -- the previous iteration of
// the reads, e.g. the de-hosted reads for fastp -- for any sample missing from the
// output. Kraken2 and everything downstream then still see that sample, just
// untrimmed. Samples that succeeded are passed through untouched.
// ch_ran is a non-optional output of the same process (fastp's json, trimgalore's
// report) and marks the samples whose task actually completed. A sample missing from
// ch_out but present in ch_ran ran fine and simply had nothing left to emit -- that
// one is still dropped, as before, rather than silently resurrected.
def fallbackOnFailure(ch_in, ch_out, ch_ran, String stage) {
    ch_in
        // ch_in may carry extra trailing elements (fastp's adapter_fasta slot, for
        // example); index rather than destructure so any arity works here.
        .map { row -> [row[0].id, row[0], row[1]] }
        .join(ch_out.map { meta, reads -> [meta.id, reads] }, by: 0, remainder: true)
        .filter { row -> row[1] != null }   // guard: output-only rows carry a null meta
        .join(ch_ran.map { meta, f -> [meta.id, true] }, by: 0, remainder: true)
        .filter { row -> row[1] != null }
        // Drop the "ran fine but legitimately emitted nothing" case HERE, with filter.
        // A map closure must never return null: Nextflow cannot bind a null into a
        // channel, so returning one from map aborts the run.
        .filter { row ->
            def missing = row.size() <= 3 || row[3] == null || (row[3] instanceof List && row[3].isEmpty())
            def ran_ok  = row.size() > 4 && row[4]
            if (missing && ran_ok) {
                println "WARNING: ${stage} completed for sample '${row[1].id}' but left no " +
                        "reads, skipping this sample. The rest of the run continues."
                return false
            }
            return true
        }
        .map { row ->
            def meta      = row[1]
            def reads_in  = row[2]
            def reads_out = row.size() > 3 ? row[3] : null
            def missing   = reads_out == null || (reads_out instanceof List && reads_out.isEmpty())
            if (missing) {
                println "WARNING: ${stage} produced no output for sample '${meta.id}', " +
                        "falling back to the reads that went into ${stage} so the sample is " +
                        "not dropped. Downstream results for this sample use reads that were " +
                        "not ${stage}-processed."
                meta.put("${stage}_failed".toString(), true)
                return [meta, reads_in]
            }
            return [meta, reads_out]
        }
}

// Fold read counts into [meta, ...] tuples keyed by sample id without mutating
// meta mid-join. Skips FASTA samples (which keep read_count = 0) and entries
// with no matching countfile (e.g. simulated datasets with their own counts).
def attachReadCounts(ch_items, ch_counts) {
    ch_items
        .map { items -> [ items[0].id, items ] }
        .join(
            ch_counts.map { meta, countfile -> [meta.id, countfile] },
            by: 0, remainder: true
        )
        .filter { it[1] != null }
        .map { row ->
            def items     = row[1]
            def countfile = row.size() > 2 ? row[2] : null
            if (!countfile || items[0].is_fasta == true) { return items }
            def mm = items[0].collectEntries { k, v -> [k, v] }
            mm.read_count = countfile.text.trim().toLong()
            return [mm] + items[1..-1]
        }
}


workflow TAXTRIAGE {
    TroubleshootingLinks.registerOnError(workflow, params, log)  // setup-time failures -> doc links
    // ── Initialisation ───────────────────────────────────────────────────────────
    // The param coercion / validation / resolution that used to sit inline here now
    // lives in lib/WorkflowTaxtriage.groovy. Nextflow stores each workflow body's
    // source verbatim as a class-file string constant, which the JVM caps at 65,535
    // bytes; this body had outgrown that cap. Behaviour is unchanged.
    WorkflowTaxtriage.coerceBooleanParams(params)

    def summary_params = NfcoreSchema.paramsSummaryMap(workflow, params)
    WorkflowTaxtriage.initialise(params, log)
    WorkflowTaxtriage.validateInputs(params, workflow, log)

    // Pre-aligned (BAM) input: peek at the samplesheet up front so a BAM-only run can
    // relax the checks that exist purely for the read-based path.
    def bam_scan           = params.bam ? [any: true, all: true] : WorkflowTaxtriage.scanBamSamplesheet(params.input)
    def has_bam_samples    = bam_scan.any
    def bam_only_run       = bam_scan.all
    def bam_consensus_mode = WorkflowTaxtriage.resolveBamConsensusMode(params, has_bam_samples)
    WorkflowTaxtriage.applyBamOnlyOverrides(params, bam_only_run, has_bam_samples)
    // Per-row `fasta` / `mask_*` samplesheet columns (docs/samplesheet.md)
    def ref_scan = params.bam ? [fasta_any: false, fasta_all: false, mask_any: false] : WorkflowTaxtriage.scanSampleReferenceColumns(params.input)
    WorkflowTaxtriage.checkSampleFastaAligner(params, ref_scan.fasta_any)

    if (params.minq) {
        ch_minq_shortreads = params.minq
        ch_minq_longreads  = params.minq
    } else {
        ch_minq_shortreads = 20
        ch_minq_longreads  = 7
        println 'Min Quality set to default'
    }

    ch_save_fastq_classified = params.save_classified_fastq ? true : false
    ch_kraken_reference      = false
    ch_empty_file            = file("$projectDir/assets/NO_FILE")

    WorkflowTaxtriage.requireDatabases(params, has_bam_samples, ref_scan.fasta_all)

    ch_pathogens          = Channel.fromPath(WorkflowTaxtriage.resolvePathogensSheet(params, projectDir), checkIfExists: true)
    ch_assembly_txt       = WorkflowTaxtriage.resolveAssemblyFiles(params)
    ch_assembly_file_type = params.assembly_file_type ?: 'ncbi'

    workflow_summary          = WorkflowTaxtriage.paramsSummaryMultiqc(workflow, summary_params)
    ch_workflow_summary       = Channel.value(workflow_summary)
    ch_multiqc_config         = Channel.fromPath("$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_css            = Channel.fromPath("$projectDir/assets/mqc.css", checkIfExists: true)
    ch_multiqc_custom_config  = params.multiqc_config ? Channel.fromPath(params.multiqc_config, checkIfExists: true) : Channel.empty()
    ch_multiqc_logo           = params.multiqc_logo   ? Channel.fromPath(params.multiqc_logo,   checkIfExists: true) : Channel.empty()
    ch_multiqc_files          = Channel.empty()
    ch_multiqc_files          = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_merged_table_config    = Channel.fromPath("$projectDir/assets/table_explanation_mqc.yml", checkIfExists: true)
    // ── End initialisation ───────────────────────────────────────────────────────

    // Info required for completion email and summary
    def multiqc_report = []

    supported_dbs = [
        'flukraken2': [
            'url': 'https://media.githubusercontent.com/media/jhuapl-bio/mytax/master/databases/flukraken2.tar.gz',
            'checksum': '9d388703b1fa7c2e269bb63acf1043dbec7bb62da0a57c4fb1c41d8ab7f9c953',
            'size': '180M'
        ],
        'minikraken2': [
            'url': 'ftp://ftp.ccb.jhu.edu/pub/data/kraken2_dbs/old/minikraken2_v2_8GB_201904.tgz',
            'checksum': 'a184ae5c1e382abfff34574e135ceaaace4ac27605b205f4fb83dca11cfa42ac',
            'size': '7.5G'
        ],
        'standard8': [
            'url': 'https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20260226.tar.gz',
            'checksum': '34cff72c6bd67a0892709c7b472c8351',
            'size': '7.5G'
        ],
        'standard': [
            'url': 'https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20260226.tar.gz',
            'checksum': 'bbff202fcbc7280e8ea22077e57e3b25',
            'size': '78G'
        ],
        'viral': [
            'url': 'https://genome-idx.s3.amazonaws.com/kraken/k2_viral_20260226.tar.gz',
            'checksum': 'cd3c624c6fd774ea71dc164350b83783',
            'size': '553M'
        ],
        'pluspf': [
            'url': 'https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_20260226.tar.gz',
            'checksum': '37294169dc75fd21da324bb99e1e0d85',
            'size': '77G'
        ],
        'pluspfp16': [
            'url': 'https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_16_GB_20260226.tar.gz',
            'checksum': 'cf80ea5ad50b3b6276132fda43bfe714',
            'size': '16G'
        ],
        'pluspf8': [
            'url': 'https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_08_GB_20260226.tar.gz',
            'checksum': '4a0e671232c516b4d017a5165288ede0',
            'size': '7.5G'
        ],
        'eupath': [
            'url': 'https://genome-idx.s3.amazonaws.com/kraken/k2_eupathdb48_20230407.tar.gz',
            'checksum': 'adf5deba8a62f995609592aa86e2f7aac7e49162e995e132a765b96edb456f99',
            'size': '11G'
        ],
        'test': [
            'url': 'https://github.com/jhuapl-bio/datasets/raw/main/databases/kraken2/test_metagenome.tar.gz',
            'checksum': 'c7d50ca4f46885ce7d342a06e748f9390cf3f4157a54c995d34ecdabbc83e1b8',
            'size': '112M'
        ],

    ]
    // ch_reference_fasta = params.reference_fasta ? Channel.fromPath(params.reference_fasta, checkIfExists: true) : Channel.empty()

    // Space- or comma-separated files and/or directories. Names are checked up
    // front by WorkflowTaxtriage.validateReferenceInputs (FASTA extensions, .gz ok).
    ch_reference_fasta = params.reference_fasta ? Channel.from(WorkflowTaxtriage.splitPaths(params.reference_fasta)) : Channel.empty()
    ch_reference_fasta
    .flatMap { fasta ->
        // Replace tilde with home directory
        def normalizedPath = fasta.replaceFirst('^~', System.getProperty('user.home'))
        // Convert to Path object
        def path = file(normalizedPath)

        if (path.isDirectory()) {
            // Use Files.walk to traverse the directory recursively
            def fastaFiles = []
            if (params.recursive_reference){
                java.nio.file.Files.walk(path)
                    .filter { p ->
                        java.nio.file.Files.isRegularFile(p) &&
                        WorkflowTaxtriage.isFastaName(p.fileName.toString())
                    }
                    .forEach { p -> fastaFiles << file(p.toString()) } // Use Nextflow's 'file' for consistency
            } else {
                def filesArray = path.listFiles()
                if (!filesArray) {
                    println "Warning: The directory '${normalizedPath}' is empty or inaccessible."
                    return []
                }
                fastaFiles = filesArray.toList().findAll { file ->
                    file.isFile() && WorkflowTaxtriage.isFastaName(file.name)
                }
            }
            if (fastaFiles.isEmpty()) {
                println "Warning: No FASTA files (${WorkflowTaxtriage.FASTA_EXT_HELP}) found in directory '${normalizedPath}'."
                return []
            }
            // Return the list of files
            return fastaFiles
        } else if (path.isFile()) {
            // Return the file itself as a single-item list
            return [path]
        } else {
            // Warn about invalid paths
            println "Warning: The path '${normalizedPath}' is not a valid file or directory and will be skipped."
            return []
        }
    }
    .set { ch_reference_fasta_raw }

    // ── gzip-compressed references ─────────────────────────────────────────
    // Always passed through COMPRESSED -- nothing is decompressed up front.
    // minimap2 (alignment + host removal) and Deacon read .gz natively;
    // fuzzy_match_assembly.py / resolve_fasta_taxids.py and match_paths.py /
    // conflict_regions.py (bin/fasta_utils.py) stream gzip directly. Tools that
    // cannot read gzip unpack it inside their own task only: bowtie2-build,
    // hisat2-build, bcftools mpileup (temporary plain copy) and bcftools
    // consensus / bedtools maskfasta (decompressed on the fly through a pipe).
    ch_reference_fasta = ch_reference_fasta_raw

    if (params.get_pathogens){
        DOWNLOAD_PATHOGENS()
        ch_reference_fasta = DOWNLOAD_PATHOGENS.out.fasta
    }



    ch_taxdump_dir = Channel.empty()
    ch_taxdump_nodes = Channel.empty()
    ch_taxdump_names = Channel.empty()
    ch_taxdump_nodes = ch_empty_file
    ch_taxdump_dir = ch_empty_file.parent

    if (!params.taxdump && (params.download_taxdump || (!params.taxdump && params.metaphlan) ) ){
        println "No taxdump provided, downloading the latest taxdump from NCBI"
        DOWNLOAD_TAXDUMP()
        ch_taxdump_nodes = DOWNLOAD_TAXDUMP.out.nodes
        ch_taxdump_dir = DOWNLOAD_TAXDUMP.out.nodes.parent
    }
    else if (params.taxdump){
        // set ch_taxdump_nodes BUT add nodes.dmp to end as a file
        ch_taxdump_nodes = file("$params.taxdump/nodes.dmp", checkIfExists: true)
        ch_taxdump_dir = file(params.taxdump, checkIfExists: true)
    }


    // if the download_db params is called AND the --db is not existient as a path
    // then download the db
    ch_db = Channel.empty()
    if (params.download_db && !params.skip_kraken2) {
        if (supported_dbs.containsKey(params.db)) {
            println "Kraken db ${params.db} will be downloaded if it cannot be found. This requires ${supported_dbs[params.db]['size']} of space."
            DOWNLOAD_DB(
                params.db,
                supported_dbs[params.db]['url'],
                supported_dbs[params.db]['checksum']
            )
            /* groovylint-disable-next-line UnnecessaryGetter */
            ch_db = DOWNLOAD_DB.out.k2d.map { file -> file.getParent() }
        } else if (params.db)  {
            ch_db = file(params.db, checkIfExists: true)
        } else {
            println "Database ${params.db} not found in download list. Currently supported databases are ${supported_dbs.keySet()}. If this database has already been downloaded, indicate it with --db <exact path>. You may also retrieve them, locally, from https://benlangmead.github.io/aws-indexes/k2. Make sure to download and decompress/untar the .tar.gz file which contains a folder you can specify with --db <localpath>. "
        }
    } else {
        if (params.db  && !params.skip_kraken2) {
            file(params.db, checkIfExists: true)
            ch_db = params.db
        }
    }

    if (params.classifiers){
        // split params.classifier on command and optional space assign to list channel
        ch_classifier = params.classifiers.split(",\\s*")
    } else {
        ch_classifier = ['kraken2']
    }
    if (!ch_assembly_txt) {
        // Something still needs downloading. GET_ASSEMBLIES skips whichever
        // summary was given locally (--assembly / --assembly_summary_refseq,
        // --assembly_summary_genbank), and we mix local + downloaded files here.
        // GET_ASSEMBLIES takes no input, so its outputs are VALUE channels.
        // RefSeq first, GenBank second: downstream consumers treat element [0]
        // as the primary summary and scan the rest as supplements.
        GET_ASSEMBLIES()
        def local_refseq  = WorkflowTaxtriage.localRefseqSummary(params)
        def ch_refseq_sum = local_refseq
            ? Channel.value(file(local_refseq, checkIfExists: true))
            : GET_ASSEMBLIES.out.assembly
        if (params.assembly_summary_genbank || params.enable_genbank) {
            def ch_genbank_sum = params.assembly_summary_genbank
                ? Channel.value(file(params.assembly_summary_genbank, checkIfExists: true))
                : GET_ASSEMBLIES.out.genbank
            ch_refseq_sum
                .combine(ch_genbank_sum)
                .map { refseq, genbank -> [refseq, genbank] }
                .collect()
                .set { ch_assembly_txt }
        } else {
            ch_refseq_sum.map { record -> record }.set { ch_assembly_txt }
        }
    }

    // One normalised VALUE channel carrying ALL assembly_summary tables as a
    // List of Paths (RefSeq first, then GenBank when enabled/provided), for
    // processes that look an accession up in them (spike-in reference fetch).
    // GCA_ accessions only live in the GenBank summary, so passing just [0]
    // (RefSeq) made GenBank unusable for spike-in simulation.
    // ch_assembly_txt is a Path, a List of Paths, or a channel depending on how
    // it was set above, so normalise all three here.
    // No .first() on the channel branch: GET_ASSEMBLIES takes no input, so its
    // outputs are already VALUE channels.
    ch_assembly_summary_file = (ch_assembly_txt instanceof List)
        ? Channel.value(ch_assembly_txt)
        : ((ch_assembly_txt instanceof java.nio.file.Path)
            ? Channel.value([ch_assembly_txt])
            : ch_assembly_txt.map { asm -> (asm instanceof List) ? asm : [asm] })

    ch_versions = Channel.empty()
    ch_mergedtsv = Channel.empty()
    // make an empty path channel
    ch_accession_mapping  = Channel.empty()
    ch_organisms = Channel.empty()
    ch_pass_files = Channel.empty()

    ////////////////////////////////////////////////////////////////////////////////////////////////
    // NOVELTY DB — resolved/downloaded up front (FIRST PASS), like the main Kraken2 DOWNLOAD_DB.
    // Doing this here (rather than just before NOVELTY, deep in the run) means a missing local
    // path or a failed download fails the pipeline EARLY instead of killing it mid-run.
    // The resolved directory rides in `ch_novelty_db` and is consumed later by the NOVELTY call.
    ////////////////////////////////////////////////////////////////////////////////////////////////
    def novelty_method = null
    ch_novelty_db = Channel.empty()
    if (params.novelty) {
        // Validate the backend selector up front so a typo fails fast with a clear message.
        novelty_method = params.novelty.toString().toLowerCase()
        if (!(novelty_method in ['mmseqs2', 'kaiju', 'bracken'])) {
            exit 1, "Invalid --novelty '${params.novelty}'. Choose one of: mmseqs2, kaiju, bracken."
        }

        // Resolve the novelty DB. Every backend is local-first, else auto-download by a
        // generic name (cached via storeDir): mmseqs2 via `mmseqs databases`, kaiju via the
        // kaiju-idx bucket, bracken via the genome-idx (Kraken2+Bracken) bucket.
        //
        // CRITICAL distinction (so a local path never gets mistaken for a download alias):
        //   * a value that LOOKS LIKE A PATH (contains '/', or starts with '.', '~' )
        //     MUST resolve to something on disk -- if it doesn't, that's a hard error, NOT a
        //     fall-through to download.
        //   * a BARE TOKEN ('viruses', 'k2_standard', 'Kalamari', or unset) is an alias and is
        //     handed to the backend's downloader.
        def novelty_db_in   = params.novelty_db?.toString()?.trim()
        def novelty_is_path = novelty_db_in && (novelty_db_in.contains('/') ||
                                                novelty_db_in.startsWith('.') ||
                                                novelty_db_in.startsWith('~'))

        // Local resolver: accepts a directory, a file inside the db dir, or a db PREFIX
        // (e.g. '<dir>/kaiju_db_viruses_2024-08-15' -> '<dir>/...fmi'); returns the containing
        // DIRECTORY, which is the contract KAIJU / KRAKEN2 / BRACKEN expect.
        def resolveLocalDir = { String p ->
            if (!p) return null
            def f = file(p)
            if (f.exists()) return f.isDirectory() ? f : f.parent
            // tolerate a db prefix without its extension (kaiju '.fmi', kraken '.k2d')
            def hit = ['.fmi', '.k2d', '.tar.gz', '.tgz'].collect { ext -> file(p + ext) }.find { g -> g.exists() }
            if (hit) return hit.parent
            // last resort: the user pointed INTO an existing db folder with a prefix whose
            // real files are named differently -> hand back the containing directory.
            def par = f.parent
            if (par && par.exists() && par.isDirectory()) return par
            return null
        }

        if (novelty_method == 'mmseqs2') {
            // mmseqs consumes the seqTaxDB by PREFIX (a file path), not a directory.
            if (novelty_db_in && file(novelty_db_in).exists()) {
                println "Novelty (mmseqs2): using local seqTaxDB at ${novelty_db_in}"
                ch_novelty_db = Channel.value(file(novelty_db_in, checkIfExists: true))
            } else if (novelty_is_path) {
                exit 1, "Novelty (mmseqs2): --novelty_db looks like a path but was not found on " +
                        "disk: '${novelty_db_in}'. Point it at an existing seqTaxDB, or pass a " +
                        "bare db name (e.g. Kalamari, UniProtKB) to auto-download."
            } else {
                def novelty_dbname = novelty_db_in ?: 'UniProtKB'
                println "Novelty (mmseqs2): seqTaxDB '${novelty_dbname}' not local; will " +
                        "download via 'mmseqs databases' " +
                        "(${WorkflowTaxtriage.dbCacheDescription(params, workflow, 'mmseqs')})."
                MMSEQS_DOWNLOADDB(novelty_dbname)
                ch_versions = ch_versions.mix(MMSEQS_DOWNLOADDB.out.versions)
                ch_novelty_db = MMSEQS_DOWNLOADDB.out.db
            }
        } else if (novelty_method == 'kaiju') {
            // Only resolve locally for path-like or actually-existing inputs; a bare token
            // ('test', 'viruses', ...) is an alias for the downloader, NOT a local dir.
            def local_dir = (novelty_is_path || (novelty_db_in && file(novelty_db_in).exists()))
                            ? resolveLocalDir.call(novelty_db_in) : null
            if (local_dir) {
                println "Novelty (kaiju): using local DB directory at ${local_dir}"
                ch_novelty_db = Channel.value(file(local_dir, checkIfExists: true))
            } else if (novelty_is_path) {
                exit 1, "Novelty (kaiju): --novelty_db looks like a path but no kaiju db was " +
                        "found at '${novelty_db_in}'. Expected a directory (or db prefix) holding " +
                        "*.fmi, nodes.dmp and names.dmp. To auto-download instead, pass a bare " +
                        "alias (viruses, nr, refseq, ...)."
            } else {
                // 'Kalamari' is the mmseqs-only default sentinel -> fall back to a small kaiju db.
                def kaiju_name = (!novelty_db_in || novelty_db_in == 'Kalamari') ? 'viruses' : novelty_db_in
                def kaiju_where = kaiju_name.equalsIgnoreCase('test') ?
                        'staged in the work directory' :
                        WorkflowTaxtriage.dbCacheDescription(params, workflow, 'kaiju')
                println "Novelty (kaiju): index '${kaiju_name}' not local; will download a " +
                        "prebuilt kaiju index (${kaiju_where})."
                KAIJU_DOWNLOADDB(kaiju_name)
                ch_versions = ch_versions.mix(KAIJU_DOWNLOADDB.out.versions)
                ch_novelty_db = KAIJU_DOWNLOADDB.out.db
            }
        } else {
            // bracken: the db is a kraken2 db DIRECTORY (with bracken kmer_distrib files).
            // Only resolve locally for path-like or actually-existing inputs; a bare token
            // ('test', 'viral', ...) is an alias for the downloader, NOT a local dir.
            def local_dir = (novelty_is_path || (novelty_db_in && file(novelty_db_in).exists()))
                            ? resolveLocalDir.call(novelty_db_in) : null
            if (local_dir) {
                println "Novelty (bracken): using local DB directory at ${local_dir}"
                ch_novelty_db = Channel.value(file(local_dir, checkIfExists: true))
            } else if (novelty_is_path) {
                exit 1, "Novelty (bracken): --novelty_db looks like a path but no kraken2 db was " +
                        "found at '${novelty_db_in}'. Expected a directory holding hash.k2d / " +
                        "opts.k2d / taxo.k2d and database*mers.kmer_distrib. To auto-download " +
                        "instead, pass a bare alias (k2_standard, viral, pluspf, ...)."
            } else {
                // No explicit --novelty_db override: reuse the main --db kraken2 database
                // (ch_db, resolved above -- whether it was a local path or an alias DOWNLOAD_DB
                // fetched) instead of pulling a second db just for bracken. Genome-idx tarballs
                // bundle both the kraken2 db and the bracken kmer_distrib files, so the same db
                // covers both. Falls back to downloading 'viral' only when no --db is set at all.
                def use_main_db = (!novelty_db_in || novelty_db_in == 'Kalamari') &&
                                   params.db && !params.skip_kraken2
                if (use_main_db) {
                    println "Novelty (bracken): reusing the main --db kraken2 database " +
                            "(${params.db}) for bracken. Pass --novelty_db to use a different " +
                            "db instead."
                    ch_novelty_db = ch_db
                } else {
                    def k2_name = (!novelty_db_in || novelty_db_in == 'Kalamari') ? 'viral' : novelty_db_in
                    println "Novelty (bracken): db '${k2_name}' not local; will download a " +
                            "prebuilt Kraken2+Bracken db " +
                            "(${WorkflowTaxtriage.dbCacheDescription(params, workflow, 'kraken2')})."
                    KRAKEN2_DOWNLOADDB(k2_name)
                    ch_versions = ch_versions.mix(KRAKEN2_DOWNLOADDB.out.versions)
                    ch_novelty_db = KRAKEN2_DOWNLOADDB.out.db
                }
            }
        }
    }
    // // // //
    // // // //
    // // // //

    // //
    // // SUBWORKFLOW: Read in samplesheet, validate and stage input files
    // //
    INPUT_CHECK()

    // Example nextflow.config file or within the script
    println "Nextflow version: ${workflow.nextflow.version}"
    // if commitId is null then set it to "local"
    if (!workflow.commitId) {
        workflow.commitId = 'local'
    }
    println "Commit ID: ${workflow.commitId}"
    println "Pipeline version: ${PipelineVersion.resolve(workflow)} (from ${PipelineVersion.info(workflow).source})"
    if (!workflow.repository) {
        workflow.repository = 'local'
    }
    println "Repository URL: ${workflow.repository}"

    // get the date and time of the run
    def date = new Date()
    println "Date: ${date}"
    ch_meta = Channel.empty()
    ch_reads = INPUT_CHECK.out.reads
    ch_meta = INPUT_CHECK.out.ch_meta

    // ── Natural background dilution-series source ────────────────────────────
    // A user-provided real FASTQ (single or paired) is added as a normal sample so
    // it is host-filtered, classified and reference-prepped ONCE. It is later
    // subsampled into a dilution series (see BACKGROUND) whose datasets share those
    // references. Tagged with background_source=true so we can pick it out below.
    if (params.background_reads) {
        def bg_r2      = params.background_reads2 ?: null
        def bg_single  = bg_r2 ? false : true
        def bg_plat    = (params.background_platform ?: (bg_r2 ? 'ILLUMINA' : 'OXFORD')).toString().toUpperCase()
        def bg_meta = [
            id                 : (params.background_name ?: 'background'),
            platform           : bg_plat,
            fastq_1            : params.background_reads,
            fastq_2            : bg_r2,
            needscompressing   : null,
            single_end         : bg_single,
            aligner            : 'minimap2',
            trim               : false,
            type               : null,
            directory          : null,
            sequencing_summary : null,
            is_fasta           : false,
            minimap2_preset    : null,
            control            : false,
            negative           : null,
            positive           : null,
            control_type       : null,
            run_id             : null,
            latitude           : null,
            longitude          : null,
            depth              : null,
            salinity           : null,
            collection_time    : null,
            location           : null,
            background_source  : true,
        ]
        def bg_files = bg_single
            ? [ file(params.background_reads, checkIfExists: true) ]
            : [ file(params.background_reads, checkIfExists: true), file(bg_r2, checkIfExists: true) ]
        ch_reads = ch_reads.mix( Channel.of([ bg_meta, bg_files ]) )
        log.info "BACKGROUND: added '${bg_meta.id}' (${bg_plat}, ${bg_single ? 'single-end' : 'paired-end'}) as a dilution-series source"
    }

    // A samplesheet row whose `background` column is TRUE is an alternative way to
    // nominate the background: the sample is already in the run (often the negative
    // control), so it is simply re-tagged rather than added again. The column is
    // INERT unless a simulation/spike-in param is set, so a sheet carrying it still
    // runs normally on its own.
    def sim_active = params.spikein_sheet || params.background_reads || params.generate_iss || params.generate_nanosim
    if (sim_active) {
        ch_reads = ch_reads.map { meta, reads ->
            if (meta.background && !meta.background_source) {
                def m = meta.collectEntries { k, v -> [k, v] }
                m.background_source = true
                log.info "BACKGROUND: samplesheet marks '${m.id}' as a background source"
                return [m, reads]
            }
            [meta, reads]
        }
    }
    // ── Run-level metadata: --meta CSV ───────────────────────────────────────
    // Supports two formats:
    //   a) CSV with 'sample' column → each row maps to one sample by name
    //   b) CSV with only 'run_id' column → applied to all samples whose
    //      meta.run_id (from the samplesheet) matches the run_id value
    // Fields merged into meta: run_id, latitude, longitude, depth, salinity,
    //   collection_time, location.  Samplesheet columns (if present) are
    //   used as defaults; --meta CSV values override them.
    // ── Meta CSV channel (passed directly to ALIGNMENT_PER_SAMPLE via REPORT) ─
    // The CSV file is passed as a Nextflow file input to the process, where
    // match_paths.py reads it directly — no Groovy channel-combination needed.
    if (params.meta) {
        // Use .first() to convert the single-file queue channel into a value channel
        // so it is broadcast to ALL ALIGNMENT_PER_SAMPLE invocations, not just one.
        ch_meta_csv = Channel.fromPath(params.meta, checkIfExists: true).first()
    } else {
        // Use the meta channel emitted by INPUT_CHECK (from samplesheet extra columns)
        // if it produced a file; otherwise fall back to the empty sentinel.
        ch_meta_csv = ch_meta
            .ifEmpty(file("$projectDir/assets/NO_FILE_meta_csv"))
    }

    // Apply --positive / --negative CLI param overrides to force a sample as a control
    if (params.negative || params.positive) {
        ch_reads = ch_reads.map { meta, reads ->
            if (params.negative && meta.id == params.negative) {
                meta.control = true
                meta.control_type = 'negative'
            }
            if (params.positive && meta.id == params.positive) {
                meta.control = true
                meta.control_type = 'positive'
            }
            [meta, reads]
        }
    }

    // ── Pre-aligned (BAM) inputs: branch off before ANY read processing ─────────
    // These samples carry an alignment file in the "reads" slot.  They skip
    // compression, trimming, QC, host removal, subsampling and classification,
    // and rejoin the pipeline at the reference-prep / report stage.
    ch_reads.branch {
        bam: it[0].is_bam == true
        reads: !(it[0].is_bam == true)
    }.set { reads_by_source }
    ch_bam_inputs = reads_by_source.bam.map { meta, files ->
        [ meta, (files instanceof List ? files[0] : files) ]
    }
    ch_reads = reads_by_source.reads

    // ── FASTA inputs: branch off before any QC / trimming / host-removal ────────
    // Samples whose fastq_1 column contains a FASTA file (.fa/.fasta/.fna or .gz
    // variants) set meta.is_fasta = true in input_check.nf.  They skip every
    // read-quality step and are rejoined into the pipeline just before the
    // classifier so that Kraken2 and alignment still run on them normally.
    ch_reads.branch {
        fasta: it[0].is_fasta == true
        fastq: !(it[0].is_fasta == true)
    }.set { reads_by_type }
    ch_fasta_reads = reads_by_type.fasta
    ch_reads       = reads_by_type.fastq

    // ch_pass_files tracks every sample (FASTQ + FASTA + BAM) through to REPORT
    ch_pass_files = ch_reads.mix(ch_fasta_reads).mix(ch_bam_inputs).map{ meta, reads -> [ meta ] }

    ARTIC_GUPPYPLEX(
        ch_reads.filter { it[0].directory   }
    )
    ch_reads = ch_reads.filter({ !it[0].directory   }).mix(ARTIC_GUPPYPLEX.out.fastq)


    // Mixed-gzip pairs must be normalized before FILTER_KRAKEN2 (which checks every(.gz)).
    if (params.filter_kraken2) {
        ch_reads.branch { meta, reads ->
            needsCompress: WorkflowTaxtriage.hasMixedGzipPair(reads)
            noCompress: true
        }.set { split_pre_compress }
        PIGZ_COMPRESS_PRE(split_pre_compress.needsCompress)
        ch_reads = split_pre_compress.noCompress.mix(PIGZ_COMPRESS_PRE.out.archive)
    }

    // // // //
    // // // // MODULE: Host removal -> read reduction -> QC trimming
    // // //
    // Ordering note: de-hosting and read reduction (bbnorm / seqtk) now run
    // BEFORE adapter/quality trimming (trimgalore, porechop, fastp).  Removing
    // host reads first means the trimmers only ever see the reads we actually
    // care about, and normalising/subsampling before trimming means the
    // expensive per-read QC work is done on a much smaller set of reads.
    ch_porechop_out = Channel.empty()
    ch_fastp_reads = Channel.empty()
    ch_fastp_html = Channel.empty()
    ch_mapaa_taxid = Channel.empty()
    ch_diamond_output = Channel.empty()

    //////////////////// RUN ALIGNEMNT to filter out host reads ////////////////////
    // Force singleton removal when de novo assembly or diamond is enabled,
    // as singletons can cause issues with assemblers
    if ((params.use_denovo || params.use_diamond) && params.include_singletons_removal) {
        println "WARNING: --include_singletons_removal has been overwritten to false because --use_denovo or --use_diamond was specified. Singletons will be removed from paired-end host-removed reads."
        params.include_singletons_removal = false
    }

    // Re-join FASTA inputs into the main read channel now so they benefit from
    // host removal.  minimap2 handles FASTA queries natively; if host removal
    // runs, REMOVE_HOSTREADS converts them to FASTQ via samtools-fastq (dummy
    // quality scores).  If host removal is not configured, FASTA files pass
    // through unchanged.  Either way, meta.is_fasta stays true and gates the
    // trimming / QC visualisation steps below.
    ch_fasta_reads = ch_fasta_reads.map { meta, reads ->
        meta.read_count = 0   // COUNT_READS is skipped for these samples
        [meta, reads]
    }
    ch_reads = ch_reads.mix(ch_fasta_reads)

    HOST_REMOVAL(
        ch_reads,
        params.genome
    )
    ch_reads = HOST_REMOVAL.out.unclassified_reads

    // ── Skip samples that de-hosting emptied out ─────────────────────────────
    // All-host (or fully filtered) samples come out of HOST_REMOVAL as an empty
    // fastq. trimgalore / porechop / fastp all exit non-zero on an empty input,
    // which used to end the whole run over one dead-end sample. Drop them here,
    // loudly, so every other sample still finishes. See
    // WorkflowTaxtriage.hasReads for why this is a size check.
    ch_reads = dropEmptyReads(ch_reads, 'host removal/filtering')

    // Compress any remaining uncompressed FASTQs (no host removal, or all-host fallback).
    ch_reads.branch { meta, reads ->
        needsCompress: WorkflowTaxtriage.needsCompression(meta, reads)
        noCompress: true
    }.set { split_compressing }
    PIGZ_COMPRESS(split_compressing.needsCompress)
    ch_reads = split_compressing.noCompress.mix(PIGZ_COMPRESS.out.archive)

    ch_multiqc_files = ch_multiqc_files.mix(HOST_REMOVAL.out.stats_filtered)
    ch_multiqc_files = ch_multiqc_files.mix(HOST_REMOVAL.out.host_removal_stats)

    // ── Optional read reduction with BBMap bbnorm (--downsample) ─────────────
    // bbnorm is k-mer coverage normalisation, which is only meaningful for
    // accurate short reads.  Long noisy reads (ONT/PacBio) would fill the k-mer
    // table with error k-mers, and FASTA inputs have no quality information at
    // all, so both are routed AROUND the module and mixed back untouched.
    // Previously every sample was fed in and ch_reads was reassigned to the
    // module output, which meant any bypassed/failed sample silently vanished
    // from the rest of the pipeline.
    if (params.downsample) {
        ch_bbnorm_in = ch_reads.branch { meta, reads ->
            norm  : ((meta.platform ?: '') =~ /(?i)ILLUMINA/) && !(meta.is_fasta == true)
            bypass: true
        }

        BBMAP_BBNORM( ch_bbnorm_in.norm )

        ch_reads    = ch_bbnorm_in.bypass.mix( BBMAP_BBNORM.out.fastq )
        ch_versions = ch_versions.mix( BBMAP_BBNORM.out.versions )
    }

    //////////////////// RUN OPTIONAL SEQTK to subsample arbitrarily ////////////////////
    if (params.subsample && params.subsample > 0) {
        ch_subsample  = params.subsample
        SEQTK_SAMPLE(
            ch_reads,
            ch_subsample
        )
        ch_reads = SEQTK_SAMPLE.out.reads
    }

    // Pull FASTA inputs back out of the main channel before trimming: they have
    // no adapters or quality scores to act on, so trimgalore/porechop/fastp
    // would be meaningless (or would error) on them.  They are mixed back in
    // after fastp, below.
    ch_reads.branch {
        fasta: it[0].is_fasta == true
        fastq: !(it[0].is_fasta == true)
    }.set { reads_by_type_qc }
    ch_fasta_reads = reads_by_type_qc.fasta
    ch_reads       = reads_by_type_qc.fastq

    // Second empty-read gate: bbnorm (--downsample) and seqtk (--subsample) can
    // themselves reduce a thin sample to nothing, and trimgalore / porechop / fastp
    // all exit non-zero on an empty input. Drop those samples here so one dead-end
    // sample cannot end the run.
    ch_reads = dropEmptyReads(ch_reads, 'downsampling/subsampling')

    // // // //
    // // // // MODULE: Run Porechop / Trimgalore
    // // //
    nontrimmed_reads = ch_reads.filter { !it[0].trim }
    ch_trimgalore_in = ch_reads.filter { it[0].platform == 'ILLUMINA' && it[0].trim }
    TRIMGALORE(
        ch_trimgalore_in
    )
    // Samples whose trimgalore task failed (after its retries) fall back to the
    // reads that were handed to trimgalore rather than dropping out of the run.
    ch_trimgalore_reads = fallbackOnFailure(ch_trimgalore_in, TRIMGALORE.out.reads, TRIMGALORE.out.log, 'trimgalore')

    // Hand MultiQC the trimming reports (parsed by its cutadapt module), not the
    // trimmed FASTQs -- MultiQC has no parser for reads, so they added nothing.
    ch_multiqc_files = ch_multiqc_files.mix(realOnly(TRIMGALORE.out.log).collect { it[1] }.ifEmpty([]) )

    ch_porechop_in = ch_reads.filter { (it[0].platform == 'OXFORD' || it[0].platform == "PACBIO") && it[0].trim }
    PORECHOP(
        ch_porechop_in
    )
    // Samples whose porechop task failed (after retries -> errorStrategy 'ignore')
    // fall back to their untrimmed input reads rather than silently dropping out.
    // Do not mix PORECHOP.out.reads into ch_multiqc_files: MultiQC has no parser
    // for raw FASTQs, so doing so only staged multi-GB ONT FASTQs in MULTIQC.
    ch_porechop_reads = fallbackOnFailure(ch_porechop_in, PORECHOP.out.reads, Channel.empty(), 'porechop')
    trimmed_reads = ch_trimgalore_reads.mix(ch_porechop_reads)
    ch_reads = nontrimmed_reads.mix(trimmed_reads)

    // Run asynchronously off the critical path; folded into meta before SPIKEIN / REPORT.
    COUNT_READS(ch_reads)
    ch_read_counts = COUNT_READS.out.count

    //////////////////// RUN PYCOQC on any seq summary file ////////////////////

    PYCOQC(
        ch_reads.filter { it[0].platform == 'OXFORD' && it[0].sequencing_summary != null }.map {
            meta, reads -> meta.sequencing_summary
        }
    )
    //////////////////// OPTIONAL FASTP to get qc plots and output reads ////////////////////
    // fastp / fastplong is opt-in (--enable_fastp). When it is off, reads go straight
    // on to classification and nothing fastp-shaped reaches MultiQC, so the fastp
    // section simply drops out of the report; read QC there comes from FastQC /
    // NanoPlot (--enable_plots) and the Trim Galore (cutadapt) logs (samples with trim=TRUE).
    if (params.enable_fastp) {
        // add an empty list to ch_fastp_in, all entries
        ch_fastp_in = ch_reads.map { meta, reads -> [meta, reads, []] }
        //branch short and long reads, use fastplong for long reads and regular fastp for short end
        ch_fastp_short = ch_fastp_in.filter { it[0].platform =~ /(?i)ILLUMINA/ }
        ch_fastp_long = ch_fastp_in.filter { it[0].platform == 'OXFORD' || it[0].platform == "PACBIO" }.map{
            meta, reads, _adapter_fasta -> [meta, reads]
        }

        FASTP(
            ch_fastp_short,
            false,
            false,
            false
        )
        FASTPLONG(
            ch_fastp_long,
            [],
            false,
            false
        )
        // Same fallback as trimgalore: a sample fastp could not process keeps the
        // reads it was given (de-hosted / trimmed) instead of vanishing before kraken2.
        ch_reads_short = fallbackOnFailure(ch_fastp_short, FASTP.out.reads, FASTP.out.json, 'fastp')
        ch_fastp_long = fallbackOnFailure(ch_fastp_long, FASTPLONG.out.reads, FASTPLONG.out.json, 'fastplong')
        // combine ch_reads short and long together to ch_fastp_reads
        ch_reads = ch_reads_short.mix(ch_fastp_long)
        ch_multiqc_files = ch_multiqc_files.mix(realOnly(FASTP.out.json).collect { json -> json[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(realOnly(FASTPLONG.out.json).collect { json -> json[1] }.ifEmpty([]))
    }

    // Re-join the (already de-hosted) FASTA inputs now that all read-quality
    // steps are done.  meta.is_fasta stays true and gates the QC plots below.
    ch_reads = ch_reads.mix(ch_fasta_reads)
    // test to make sure that fastq files are not empty files

    //////////////////// OPT-IN FASTQC / NANOPLOT qc plots for multiqc  ////////////////////
    // Off by default (they are slow, NanoPlot especially, and the report does not
    // need them); --enable_plots turns them on. The old --skip_plots still wins
    // if both are given.
    // Skip QC plots for FASTA inputs: if host removal ran, those reads were
    // converted to FASTQ with dummy quality scores by samtools-fastq, so the
    // plots would be meaningless.  If host removal did not run, the files are
    // still FASTA and FastQC / NanoPlot would error.
    if (params.enable_plots && !params.skip_plots) {
        FASTQC(
            ch_reads.filter { it[0].platform =~ /(?i)ILLUMINA/ && !it[0].is_fasta }
        )
        ch_versions = ch_versions.mix(FASTQC.out.versions.first())
        NANOPLOT(
            ch_reads.filter { (it[0].platform =~ /(?i)OXFORD/ || it[0].platform =~ /(?i)PACBIO/) && !it[0].is_fasta }
        )
        ch_multiqc_files = ch_multiqc_files.mix(realOnly(FASTQC.out.zip).collect { it[1] }.ifEmpty([]) )
        ch_multiqc_files = ch_multiqc_files.mix(realOnly(NANOPLOT.out.txt).collect { it[1] }.ifEmpty([]) )
    }
    // ch_reads now contains both processed FASTQ samples and FASTA samples
    // (the latter having passed through host-removal but skipped all QC plots)
    ch_filtered_reads = ch_reads
    ch_profile = Channel.empty()
    ch_preppedfiles = Channel.empty()
    ch_organisms_to_download = ch_filtered_reads.map { meta, reads -> return [meta, []] }

    def empty_organism_file = false
    if (params.unknown_sample){
        distributions = Channel.fromPath(ch_empty_file)
    } else if (!params.distributions){
        distributions = Channel.fromPath("$projectDir/assets/taxid_abundance_stats.hmp.tsv.gz", checkIfExists: true)
    } else{
        distributions = Channel.fromPath(params.distributions)
    }

    //////////////////////////////RUN CLASSIFIER(S) for top hits calculations//////////////////////////////////////////////////////////////////
    CLASSIFIER(
        ch_filtered_reads,
        ch_db,
        ch_save_fastq_classified,
        distributions,
        ch_pathogens,
        ch_organisms_to_download,
        ch_taxdump_dir
    )
    ch_kraken2_report = CLASSIFIER.out.ch_kraken2_report
    // Pre-aligned samples never ran a classifier; hand match_paths.py the NO_FILE
    // sentinel so every downstream join still sees one entry per sample.
    ch_kraken2_report = ch_kraken2_report.mix(
        ch_bam_inputs.map { meta, bam -> [meta, file("$projectDir/assets/NO_FILE")] }
    )
    ch_reads = CLASSIFIER.out.ch_reads
    ch_krona = CLASSIFIER.out.ch_krona_plot
    // ch_multiqc_files = ch_multiqc_files.mix(ch_krona.collect { it[1] }.ifEmpty([]))
    ch_krakenreport = CLASSIFIER.out.ch_tops
    ch_pass_files = ch_pass_files.join(ch_kraken2_report)
    // add ch_kraken2_report to ch_multiqc, only unique names
    ch_multiqc_files = ch_multiqc_files.mix(
    realOnly(ch_kraken2_report)
            .map { it[1] } // Correctly map to the second element of each tuple
            .ifEmpty(Channel.empty()) // Handle empty channels appropriately
            .distinct() // Remove duplicates if necessary
    )
    ch_organisms_to_download = CLASSIFIER.out.ch_organisms_to_download
    ch_multiqc_files = ch_multiqc_files.mix(realOnly(ch_krakenreport).collect { it[1] }.ifEmpty([]))

    ////////////////////////////// PRE-ALIGNED (BAM) SAMPLES: PREP /////////////////////////////////
    // Normalise the supplied alignment (convert / sort / index) and, when no
    // reference FASTA was given, recover reference sequence from the alignment so
    // the sketching + ANI steps have bases to work with.  Runs BEFORE
    // REFERENCE_PREP because that consensus is mapped to taxids there.
    // samtools decodes CRAM against a plain or bgzip reference only; an ordinary
    // gzip --cram_reference is decompressed first.
    if (params.cram_reference && WorkflowTaxtriage.isGzName(params.cram_reference)) {
        DECOMPRESS_CRAM_REFERENCE(
            Channel.of([ [id: 'cram_reference'], file(params.cram_reference, checkIfExists: true) ])
        )
        ch_cram_reference = DECOMPRESS_CRAM_REFERENCE.out.fasta.map { meta, f -> f }.first()
    } else {
        ch_cram_reference = params.cram_reference
            ? Channel.value(file(params.cram_reference, checkIfExists: true))
            : Channel.value(ch_empty_file)
    }

    BAM_PREP(
        ch_bam_inputs,
        ch_cram_reference,
        bam_consensus_mode
    )
    ch_versions = ch_versions.mix(BAM_PREP.out.versions)

    ///////////////////////////RUN REFERENCE pull or processing/////////////////////////////////////////////////////////////////////
    // Pre-aligned samples enter with an EMPTY organism list: they still need their
    // reference mapped (accession -> taxid) for match_paths.py's -m and ANI
    // comparison, but nothing is ever downloaded on their behalf (REFERENCE_PREP
    // filters meta.is_bam out of DOWNLOAD_ASSEMBLY).  The per-sample FASTA channel
    // carries the BAM consensus when --reference_fasta was not supplied.
    // Per-sample reference: a row's own `fasta` column rides the same per-sample
    // path as the BAM consensus (replacing --reference_fasta for that row).
    ch_samplesheet_fastas = ch_organisms_to_download.mix(ch_bam_inputs)
        .filter { it[0].sample_fasta }.map { [it[0], file(it[0].sample_fasta)] }
    REFERENCE_PREP(
        ch_organisms_to_download.mix(ch_bam_inputs.map { meta, bam -> [meta, []] }),
        ch_reference_fasta,
        ch_assembly_txt,
        ch_pathogens,
        BAM_PREP.out.consensus.mix(ch_samplesheet_fastas)
    )
    ////////////////////////////////////////////////////////////////////////////////////////////////

    // todo - add alignment for contigs
    ch_mapped_assemblies = Channel.empty()
    ch_preppedfiles = REFERENCE_PREP.out.ch_preppedfiles
    ch_products = REFERENCE_PREP.out.products   // [meta, products.bed] with --mask_products
    ch_mapped_assemblies = ch_preppedfiles.map{ meta, fastas, map, gcfids -> [meta, map] }
    ch_accessions = Channel.empty()
    ch_bedfiles = Channel.empty()
    ch_bedfiles_or_default = Channel.empty()
    ch_alignment_stats = Channel.empty()
    ch_assembly_analysis = Channel.empty()
    ch_fastas = Channel.empty()

    ////////////////////////////// PRE-ALIGNED (BAM) SAMPLES: COVERAGE /////////////////////////////
    // Derive the same coverage products ALIGNMENT emits, so REPORT consumes both
    // paths identically.  No aligner, no assembly download, no QC.
    BAM_INPUT(
        BAM_PREP.out.bams,
        ch_mapped_assemblies
    )
    ch_versions = ch_versions.mix(BAM_INPUT.out.versions)

    ////////////////////////////// OPTIONAL: IN-SILICO READ SIMULATION //////////////////////////////
    // ISS / NanoSim reads from the Kraken2 profiles, injected as new samples (meta.insilico) into
    // ALIGNMENT -> REPORT, where their JSONs act as insilico controls (docs/in-silico.md).
    ch_insilico_reads = Channel.empty()
    ch_insilico_manifests = Channel.empty()
    ch_insilico_truth = Channel.empty()     // simulated communities, for --tass_profile (EXPERIMENTAL)
    if (params.generate_iss || params.generate_nanosim) {
        // Extract merged_taxid map from REFERENCE_PREP prepped files (non-controls only)
        ch_sim_merged_taxid = ch_preppedfiles
            .filter { !it[0].control }
            .map { meta, fastas, mergedmap, mergedids ->
                [meta, mergedmap]
            }

        // Extract reference FASTAs from REFERENCE_PREP (non-controls only)
        ch_sim_fastas = REFERENCE_PREP.out.fastas
            .filter { !it[0].control }

        // Top hits from CLASSIFIER (non-controls only)
        ch_sim_tops = CLASSIFIER.out.ch_tops
            .filter { !it[0].control }

        INSILICO(
            ch_sim_tops,
            ch_sim_merged_taxid,
            ch_sim_fastas
        )
        ch_versions = ch_versions.mix(INSILICO.out.versions)
        ch_insilico_reads = ch_insilico_reads.mix(INSILICO.out.insilico_reads)
        ch_insilico_manifests = ch_insilico_manifests.mix(INSILICO.out.subsample_manifests)
        ch_insilico_truth = ch_insilico_truth.mix(INSILICO.out.sim_truth)
    }

    // ── Natural background dilution series ───────────────────────────────────
    // The background sample's reads, subsampled; tagged insilico-style (parent_id =
    // background) so they reuse the injection path below.
    if (params.background_reads && !params.spikein_sheet) {
        ch_bg_master = ch_reads.filter { it[0].background_source }
        BACKGROUND(ch_bg_master)
        ch_versions = ch_versions.mix(BACKGROUND.out.versions)
        ch_insilico_reads = ch_insilico_reads.mix(BACKGROUND.out.background_reads)
        ch_insilico_manifests = ch_insilico_manifests.mix(BACKGROUND.out.manifests)
    }

    // ── Spike-in series (fixed background, varying organism load) ────────────
    // Takes precedence over the depth series above (same dataset names would collide).
    if (params.spikein_sheet) {
        ch_spike_bg = attachReadCounts(ch_reads.filter { it[0].background_source }, ch_read_counts)
        // The pipeline's assembly_summary is the cheapest way to resolve a GCF/GCA
        // accession to a download URL; FETCH_SPIKEIN_REFS falls back to the NCBI
        // datasets CLI and Entrez when it is absent or lacks the row.
        SPIKEIN(ch_spike_bg, ch_assembly_summary_file)
        ch_versions = ch_versions.mix(SPIKEIN.out.versions)
        ch_insilico_reads = ch_insilico_reads.mix(SPIKEIN.out.spikein_reads)
        ch_insilico_manifests = ch_insilico_manifests.mix(SPIKEIN.out.manifests)
    }

    // ── Inject subsample datasets (synthetic in-silico AND/OR natural background)
    //    as new samples into the pipeline channels ────────────────────────────
    if (params.generate_iss || params.generate_nanosim || params.background_reads || params.spikein_sheet) {
        // Mix the derived datasets into ch_reads so they flow through ALIGNMENT.
        ch_reads = ch_reads.mix(ch_insilico_reads)

        // Clone each derived dataset's reference-prep data from its parent sample
        // (parent_id). Works for both synthetic (parent = real sample) and
        // background (parent = the background source) datasets.
        ch_insilico_prepfiles = ch_insilico_reads
            .map { meta, reads -> [meta.parent_id, meta] }
            .combine(
                ch_preppedfiles.map { meta, fastas, map, gcfids -> [meta.id, fastas, map, gcfids] },
                by: 0
            )
            .map { parent_id, insilico_meta, fastas, map, gcfids ->
                [insilico_meta, fastas, map, gcfids]
            }
        ch_preppedfiles = ch_preppedfiles.mix(ch_insilico_prepfiles)

        // Update ch_mapped_assemblies to include the derived-dataset entries
        ch_mapped_assemblies = ch_mapped_assemblies.mix(
            ch_insilico_prepfiles.map { meta, fastas, map, gcfids -> [meta, map] }
        )

        // Placeholder ch_kraken2_report entries (derived datasets skip classification)
        ch_kraken2_report = ch_kraken2_report.mix(
            ch_insilico_reads.map { meta, reads ->
                [meta, file("$projectDir/assets/NO_FILE")]
            }
        )

        // Add derived-dataset entries to ch_fastas (REFERENCE_PREP.out.fastas)
        ch_insilico_fastas = ch_insilico_reads
            .map { meta, reads -> [meta.parent_id, meta] }
            .combine(
                REFERENCE_PREP.out.fastas.map { meta, fastas -> [meta.id, fastas] },
                by: 0
            )
            .map { parent_id, insilico_meta, fastas ->
                [insilico_meta, fastas]
            }
    }
    // Summary page + samplesheet of the in-silico datasets (--insilico_summary; on in --mode insilico)
    if (params.insilico_summary) { INSILICO_REPORT(ch_insilico_reads, ch_insilico_manifests, ch_insilico_truth, ch_preppedfiles) }
    ////////////////////////////////////////////////////////////////////////////////////////////////
    if (!params.skip_realignment) {
        ch_prepfiles = ch_reads.join(ch_preppedfiles.map{ meta, fastas, map, gcfids -> [meta, fastas, map] })
        ////////////////////////////////////////////////////////////////////////////////////////////////
        ALIGNMENT(
            ch_prepfiles
        )
        ch_postalignmentfiles = ch_reads.map{ meta, reads -> [meta, null, null, null, null, null, null, []] }
        // Pre-aligned samples contribute the same coverage products but never enter
        // ALIGNMENT / ASSEMBLY — only the report-facing channels are mixed.
        ch_covfiles = ALIGNMENT.out.stats.mix(BAM_INPUT.out.stats)
        ch_alignment_stats = ch_covfiles
        ch_bedgraphs = ALIGNMENT.out.bedgraphs.mix(BAM_INPUT.out.bedgraphs)
        ch_report_bams = ALIGNMENT.out.bams.mix(BAM_PREP.out.bams)
        ch_versions = ch_versions.mix(ALIGNMENT.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(realOnly(ch_alignment_stats).collect { it[1] }.ifEmpty([]))

        ch_alignment_outmerg = ALIGNMENT.out.bams

        ch_alignment_outmerg
            .join(ch_mapped_assemblies, by: 0, remainder: true)
            .filter{
                it[1]
            }
            .map { meta, bam, bai, mapping ->
                // If mapping is not present, replace it with null or an empty placeholder
                return [meta, bam, bai, mapping ?: ch_empty_file]
            }.set{ ch_combined }

        ch_bedfiles = REFERENCE_PREP.out.ch_bedfiles
        ch_fastas = REFERENCE_PREP.out.fastas

        // Add insilico/background dataset fastas if subsampling was run
        if (params.generate_iss || params.generate_nanosim || params.background_reads || params.spikein_sheet) {
            ch_fastas = ch_fastas.mix(ch_insilico_fastas)
        }

        ch_postalignmentfiles = ch_combined.map {
            meta, bam, bai, mapping ->  return [ meta, bam, bai, mapping ]
        }.filter{
            it[1]
        }
        // Insilico samples will be naturally filtered out here because they
        // don't have entries in ch_bedfiles, ch_reference_cds, etc.
        // This is correct — insilico samples skip ASSEMBLY.
        ch_postalignmentfiles = ch_combined.map {
            meta, bam, bai, mapping ->  return [ meta, bam, bai, mapping ]
        }.filter{
            it[1]
        }
        .join(ch_bedfiles)
        .join(REFERENCE_PREP.out.ch_reference_cds)
        .join(REFERENCE_PREP.out.features)
        .join(REFERENCE_PREP.out.ch_cds_to_taxids)
        .join(
            ch_filtered_reads.map{ meta, reads -> [meta, reads] }
        )
        ////////////////////////////////////////////////////////////////////////////////////////////////
        ASSEMBLY(
            ch_postalignmentfiles,
            ch_assembly_txt
        )
        ch_diamond_output = ASSEMBLY.out.ch_diamond_output
        ch_versions = ch_versions.mix(ASSEMBLY.out.versions)

        ch_assembly_analysis = ASSEMBLY.out.ch_diamond_analysis
        ch_denovo = ASSEMBLY.out.ch_denovo_assembly

        // Seed a per-sample placeholder for EVERY sample reaching the report
        // (covers insilico, control and pre-aligned samples that skip ASSEMBLY/PROTEINS)
        ch_annotate_report_tsv = ch_report_bams.map { meta, bam, bai ->
            [meta, file("$projectDir/assets/NO_FILE_annotate_report")]
        }

        // Pre-aligned samples never run ASSEMBLY, so give them the same NO_FILE2
        // diamond-analysis placeholder the insilico branch uses.
        ch_assembly_analysis = ch_assembly_analysis.mix(
            ch_bam_inputs.map { meta, bam -> [meta, file("$projectDir/assets/NO_FILE2")] }
        )

        if (params.annotate) {
            // if params.annotate_proteins is null then set to 'assets/bvbrc_specialty_genes_with_sequences_taxids_and_sites.faa'
            PROTEINS(
                ch_denovo,
            )


            // Overlay the real per-sample xlsx where available; keep placeholder elsewhere
            ch_annotate_report_tsv = ch_annotate_report_tsv
                .join(PROTEINS.out.annotate_report, remainder: true)
                .map { meta, placeholder, real_file ->
                    [meta, real_file ?: placeholder]
            }

        }

        ////////////////////////////////////////////////////////////////////////////////////////////////
        // SHARED MicrobeRT CLUSTERING
        // One CLUSTER_ALIGNMENT -> MMSEQS_EASYCLUSTER pass, computed here (before both NOVELTY and
        // REPORT) so its representatives feed BOTH consumers:
        //   * REPORT  -> MICROBERT_PREDICT / MICROBERT_PARSE   (the MicrobeRT classifier)
        //   * NOVELTY -> selected backend (mmseqs2/kaiju/bracken) on the contigs/reps
        // Only runs under --microbert; otherwise the channels stay empty and NOVELTY falls back
        // to its de-novo-contig path while REPORT emits the MicrobeRT placeholder.
        ////////////////////////////////////////////////////////////////////////////////////////////////
        ch_microbert_reps     = Channel.empty()
        ch_microbert_clusters = Channel.empty()
        if (params.microbert) {
            CLUSTER_ALIGNMENT(
                ALIGNMENT.out.bams.map { meta, bam, csi -> [meta, bam] }
            )
            MMSEQS_EASYCLUSTER(
                CLUSTER_ALIGNMENT.out.fasta
            )
            ch_microbert_reps     = MMSEQS_EASYCLUSTER.out.representatives
            ch_microbert_clusters = MMSEQS_EASYCLUSTER.out.tsv
            ch_versions = ch_versions.mix(MMSEQS_EASYCLUSTER.out.versions)
        }

        ////////////////////////////////////////////////////////////////////////////////////////////////
        // NOVELTY: reference-free / open-set detection on the closed-set residual
        // (reads that aligned to NO reference + de novo contigs) via translated-search LCA.
        ////////////////////////////////////////////////////////////////////////////////////////////////
        // Per-sample novelty outputs, surfaced to REPORT so they can be collected into the
        // interactive HTML report (panel + downloadable JSON/XLSX). Empty unless --novelty is set.
        ch_novelty_summary    = Channel.empty()
        ch_novelty_candidates = Channel.empty()
        if (params.novelty) {
            // The novelty DB was resolved/downloaded up front as a FIRST PASS (see above), so
            // ch_novelty_db is already staged here -- nothing to download mid-run.
            NOVELTY(
                ALIGNMENT.out.bams,     // [meta, bam, csi] reference-merged per sample
                ch_kraken2_report,      // [meta, kreport]  from CLASSIFIER
                ch_denovo,              // [meta, contigs]  ASSEMBLY.out.ch_denovo_assembly
                ch_novelty_db,
                ch_microbert_reps       // [meta, rep_seq.fasta] shared MicrobeRT cluster reps (empty unless --microbert)
            )
            ch_versions = ch_versions.mix(NOVELTY.out.versions)
            ch_novelty_summary    = NOVELTY.out.summary       // [meta, *.novelty.summary.tsv]
            ch_novelty_candidates = NOVELTY.out.candidates    // [meta, *.novelty.candidates.tsv]
        }

        // Add placeholder assembly analysis entries for insilico/background datasets
        // so they are not filtered out by the inner join in input_alignment_files
        if (params.generate_iss || params.generate_nanosim || params.background_reads || params.spikein_sheet) {
            ch_assembly_analysis = ch_assembly_analysis.mix(
                ch_insilico_reads.map { meta, reads ->
                    [meta, file("$projectDir/assets/NO_FILE2")]
                }
            )
        }

        ch_assembly_analysis_opt = ch_assembly_analysis.ifEmpty {
            Channel.value(null)
        }
        ////////////////////////////////////////////////////////////////////////////////////////////////
        ////////////////////////////////////////////////////////////////////////////////////////////////


        if (!params.skip_report){
            // if ch_kraken2_report is empty join on empty
            // Define a channel that emits a placeholder value if ch_kraken2_report is empty
            // ch_report_bams = aligner output + pre-aligned (BAM) input
            input_alignment_files = ch_report_bams
                .join(ch_mapped_assemblies)
                .join(ch_bedgraphs)
                .join(ch_covfiles)
                .join(ch_kraken2_report)
                .join(ch_assembly_analysis)
                .join(ch_fastas)
                .join(ch_annotate_report_tsv)

            // Fold deferred FASTQ + pre-aligned BAM read counts into meta right before REPORT.
            input_alignment_files = attachReadCounts(input_alignment_files, ch_read_counts.mix(BAM_PREP.out.counts))

            ////////////////////////////////////////////////////////////////////////////////////////////////
            ////////////////////////////////////////////////////////////////////////////////////////////////
            all_samples = ch_pass_files.map{ it[0].id }.collect().flatten().toSortedList()


            REPORT(
                input_alignment_files,
                ch_pathogens,
                distributions,
                ch_assembly_txt,
                ch_taxdump_dir,
                all_samples,
                ch_meta_csv,
                ch_microbert_reps,      // [meta, rep_seq.fasta] shared MicrobeRT cluster reps
                ch_microbert_clusters,  // [meta, *.tsv]          shared MicrobeRT cluster membership
                ch_novelty_summary,     // [meta, *.novelty.summary.tsv]
                ch_novelty_candidates,  // [meta, *.novelty.candidates.tsv]
                ch_annotate_report_tsv, // [meta, *.annotate_report.tsv] de-novo VF/AMR for unaligned samples
                ch_insilico_manifests,  // *_subsample_manifest.tsv (empty unless --sim_subsample)
                ch_versions,            // software versions so far -> report Admin dialog
                ch_products,            // [meta, products.bed] per sample (empty unless --mask_products)
                ch_insilico_truth       // <sample>.sim_truth.tsv (EXPERIMENTAL --tass_profile labels)
            )
            ch_multiqc_files = ch_multiqc_files.mix(REPORT.out.merged_report_txt.collect { it }.ifEmpty([]))
        }
        ////////////////////////////////////////////////////////////////////////////////////////////////
    }
    ch_collated_versions = ch_versions.unique().collectFile(name: 'all_mqc_versions.yml')
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)

    // software_versions.yml for MultiQC / the results folder. Display-only: the HTML
    // report's Admin dialog reads ch_versions directly. --skip_versions_dump turns it off.
    if (!params.skip_versions_dump) {
        CUSTOM_DUMPSOFTWAREVERSIONS(
            ch_collated_versions,
            PipelineVersion.resolve(workflow)   // tag / git describe / commit, not just manifest.version
        )
    }
    // // //
    // // // MODULE: MultiQC Pt 2
    // // //
    // Unused or Incomplete

    if (!params.skip_multiqc){
        MULTIQC(
            ch_multiqc_files.collect(),
            ch_multiqc_config.toList(),
            ch_multiqc_custom_config.collect().ifEmpty([]),
            ch_multiqc_logo.toList(),
            [],
            []
        )
        multiqc_report = MULTIQC.out.report.toList()
        ch_versions    = ch_versions.mix(MULTIQC.out.versions)
    }

    // ── Completion handler (moved inside workflow for NF v25+ compatibility) ──
    // Capture references explicitly to avoid delegate-resolution surprises in onComplete.
    def wf_meta             = workflow
    def run_params          = params
    def run_summary_params  = summary_params
    def run_multiqc_report  = multiqc_report

    workflow.onComplete {
        if (run_params?.email || run_params?.email_on_fail) {
            NfcoreTemplate.email(wf_meta, run_params, run_summary_params, projectDir, log, run_multiqc_report)
        }
        NfcoreTemplate.summary(wf_meta, run_params, log)
        TroubleshootingLinks.report(wf_meta, run_params, log)  // failed tasks -> doc links
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
