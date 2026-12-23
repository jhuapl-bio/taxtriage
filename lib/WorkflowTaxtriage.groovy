//
// This file holds several functions specific to the workflow/taxtriage.nf in the nf-core/taxtriage pipeline
//

import nextflow.Nextflow

class WorkflowTaxtriage {

    //
    // SRA / ENA accession detection.
    //
    // Single source of truth for "is this fastq_1 value an accession rather than a
    // path?", used by workflows/taxtriage.nf (to skip its file-existence pre-flight
    // check) and subworkflows/local/input_check.nf (to route the row through the
    // download path). Mirrors the same patterns in bin/resolve_sra.py and
    // bin/check_samplesheet.py.
    //
    // Anything containing a path separator, dot or ';' is treated as a path, never
    // an accession, so a local file named "SRR13191702.fastq.gz" still resolves
    // normally.
    //
    public static boolean isAccession(value) {
        if (!value) {
            return false
        }
        def v = value.toString().trim()
        if (v.contains('/') || v.contains('\\') || v.contains('.') || v.contains(';')) {
            return false
        }
        return v ==~ /(?i)^(SRR|ERR|DRR|SRX|ERX|DRX|SRS|ERS|DRS|SRP|ERP|DRP)\d{5,}$/ ||
               v ==~ /(?i)^SAM(N|EA|EG|D)\d+$/ ||
               v ==~ /(?i)^PRJ(NA|EB|EA|DA|DB)\d+$/
    }

    //
    // ── Sequencing platform aliases ──────────────────────────────────────────
    //
    // Downstream filters only understand ILLUMINA / OXFORD / PACBIO. Common
    // aliases (ONT, Nanopore, MinION, PB, HiFi, MiSeq, …) are mapped onto those.
    // Keys are compared after upper-casing and dropping every non-alphanumeric
    // character, so "Oxford Nanopore", "oxford-nanopore" and "OXFORD_NANOPORE"
    // all match. Keep in sync with PLATFORM_ALIASES in bin/check_samplesheet.py.
    //
    public static final List<String> CANONICAL_PLATFORMS = ['ILLUMINA', 'OXFORD', 'PACBIO']
    public static final Map<String, String> PLATFORM_ALIASES = [
        // Illumina
        ILLUMINA: 'ILLUMINA', ILMN: 'ILLUMINA', MISEQ: 'ILLUMINA', NEXTSEQ: 'ILLUMINA',
        NOVASEQ: 'ILLUMINA', HISEQ: 'ILLUMINA', ISEQ: 'ILLUMINA',
        // Oxford Nanopore
        OXFORD: 'OXFORD', ONT: 'OXFORD', NANOPORE: 'OXFORD', OXFORDNANOPORE: 'OXFORD',
        OXFORDNANOPORETECHNOLOGIES: 'OXFORD', MINION: 'OXFORD', GRIDION: 'OXFORD',
        PROMETHION: 'OXFORD', FLONGLE: 'OXFORD',
        // PacBio
        PACBIO: 'PACBIO', PB: 'PACBIO', PACBIOSMRT: 'PACBIO', PACIFICBIOSCIENCES: 'PACBIO',
        HIFI: 'PACBIO', SEQUEL: 'PACBIO', REVIO: 'PACBIO',
    ]

    // Canonical platform for `value`, '' when blank, or null when unrecognised.
    public static String normalizePlatform(value) {
        if (value == null || !value.toString().trim()) {
            return ''
        }
        def key = value.toString().toUpperCase().replaceAll(/[^A-Z0-9]/, '')
        return PLATFORM_ALIASES[key]
    }

    public static String platformHelp() {
        return CANONICAL_PLATFORMS.collect { c ->
            def aliases = PLATFORM_ALIASES.findAll { k, v -> v == c && k != c }.keySet().sort()
            "  ${c.padRight(9)} (also accepted: ${aliases.join(', ')})"
        }.join('\n')
    }

    // Canonical platform, or exit with an error naming where the bad value came from.
    public static String requirePlatform(value, String source) {
        def canonical = normalizePlatform(value)
        if (canonical == null) {
            Nextflow.error(
                "Invalid sequencing platform '${value.toString().trim()}' (${source}).\n" +
                "Platform must be one of the following (case-insensitive; spaces, '-' and '_' are ignored):\n" +
                platformHelp() + "\nLeave it blank to default to ILLUMINA."
            )
        }
        return canonical
    }

    //
    // Rewrite --platform / --background_platform to their canonical value. Called
    // before schema validation so an alias such as `--platform ONT` passes the
    // schema enum, and a genuinely wrong value gets the clear error above instead
    // of a generic enum failure.
    //
    public static void normalizePlatformParams(params) {
        ['platform', 'background_platform'].each { key ->
            if (params.containsKey(key) && params[key]) {
                def canonical = requirePlatform(params[key], "--${key}")
                if (canonical) {
                    params.put(key, canonical)
                }
            }
        }
    }

    //
    // ── Flye preset normalization & resolution ────────────────────────────────
    //
    // Accepted bare Flye mode names (without leading `--`, matching minimap2_preset).
    // Leading `--` is stripped during normalization so config/samplesheet values like
    // `--nano-hq` and `nano-hq` both work seamlessly.
    //
    public static final List<String> VALID_FLYE_PRESETS = [
        'nano-raw', 'nano-corr', 'nano-hq',
        'pacbio-raw', 'pacbio-corr', 'pacbio-hifi'
    ]

    public static String normalizeFlyePreset(value) {
        if (value == null) {
            return ''
        }
        def s = value.toString().trim()
        if (!s || s.equalsIgnoreCase('null')) {
            return ''
        }
        def bare = s.toLowerCase().replaceFirst('^--?', '')
        return VALID_FLYE_PRESETS.contains(bare) ? bare : null
    }

    public static String requireFlyePreset(value, String source) {
        def canonical = normalizeFlyePreset(value)
        if (canonical == null) {
            Nextflow.error(
                "Invalid Flye preset '${value.toString().trim()}' (${source}).\n" +
                "Valid presets are: ${VALID_FLYE_PRESETS.join(', ')} " +
                "(e.g. 'nano-hq' for ONT R10/Q20+, 'nano-raw' for legacy R9 ONT, 'pacbio-hifi' for PacBio HiFi)."
            )
        }
        return canonical
    }

    public static void normalizeFlyePresetParam(params) {
        if (params.containsKey('flye_preset') && params.flye_preset != null) {
            def canonical = requireFlyePreset(params.flye_preset, '--flye_preset')
            params.put('flye_preset', canonical ?: null)
        }
    }

    // Resolve the Flye CLI mode flag (e.g. '--nano-hq') for a long-read sample.
    // Priority:
    //   1. meta.flye_preset     (per-sample samplesheet column)
    //   2. params.flye_preset   (run-wide --flye_preset CLI param)
    //   3. meta.minimap2_preset (lr:hq -> --nano-hq, map-hifi -> --pacbio-hifi,
    //                            map-pb -> --pacbio-raw, map-ont -> --nano-raw)
    //   4. meta.platform        (PACBIO -> --pacbio-hifi, OXFORD/default -> --nano-raw)
    public static String resolveFlyeMode(Map meta, params) {
        def metaPreset = requireFlyePreset(meta?.flye_preset, "samplesheet 'flye_preset' for sample '${meta?.id}'")
        if (metaPreset) {
            return '--' + metaPreset
        }
        def paramPreset = requireFlyePreset(params?.flye_preset, '--flye_preset')
        if (paramPreset) {
            return '--' + paramPreset
        }
        def mm2 = meta?.minimap2_preset ? meta.minimap2_preset.toString().trim().toLowerCase() : ''
        if (mm2 == 'lr:hq' || mm2 == 'lr:hqae') {
            return '--nano-hq'
        }
        if (mm2 == 'map-hifi') {
            return '--pacbio-hifi'
        }
        if (mm2 == 'map-pb') {
            return '--pacbio-raw'
        }
        if (mm2 == 'map-ont') {
            return '--nano-raw'
        }
        if (meta?.platform && (meta.platform.toString() =~ /(?i)pacbio/)) {
            return '--pacbio-hifi'
        }
        return '--nano-raw'
    }

    //
    // Check and validate parameters
    //
    //
    // ── Empty read files ──────────────────────────────────────────────────────
    //
    // A sample whose reads were ALL host (or all filtered out by the kraken2
    // de-hosting filter) comes out of HOST_REMOVAL as an EMPTY fastq. Every read
    // QC tool downstream -- trimgalore, porechop, fastp -- exits non-zero on an
    // empty input, and with the default `finish` error strategy that one dead-end
    // sample used to take the whole run down with it. Such samples are dropped
    // before trimming instead (see workflows/taxtriage.nf), so the rest of the
    // run completes.
    //
    // Size, not record count, on purpose: the channel holds Paths that may live in
    // a bucket, so `.size()` is a cheap HEAD request while counting records would
    // mean pulling every fastq onto the head node. An empty gzip member is 20-30
    // bytes (gzip writes 20-25, bgzip's EOF block is 28); a single 20 bp read
    // already gzips to ~59 bytes and a usable sample is orders of magnitude bigger,
    // so the threshold below separates "no records at all" from "some data" without
    // ever having to decompress anything.
    //
    public static final int EMPTY_READS_BYTES = 100

    //
    // True when every read file in the entry holds at least one record. A pair with
    // one empty mate counts as empty: the mates would no longer be in sync, and the
    // paired tools fail on that just as hard as on a fully empty input.
    //
    public static boolean hasReads(reads) {
        if (!reads) { return false }
        def files = (reads instanceof List) ? reads : [reads]
        if (!files) { return false }
        return files.every { f ->
            if (!f) { return false }
            def sz = -1
            try { sz = f.size() } catch (Exception e) { return true }  // unreadable here -> let the task decide
            return f.toString().endsWith('.gz') ? sz > EMPTY_READS_BYTES : sz > 0
        }
    }

    // True when a non-FASTA sample still carries any uncompressed read file.
    public static boolean needsCompression(Map meta, reads) {
        if (!reads || meta?.is_fasta == true) { return false }
        def files = (reads instanceof List) ? reads : [reads]
        return files.any { f -> f != null && !f.toString().endsWith('.gz') }
    }

    // True when a paired/multi-file entry mixes .gz and uncompressed FASTQ files.
    public static boolean hasMixedGzipPair(reads) {
        if (!(reads instanceof List) || reads.size() < 2) { return false }
        def gzFlags = reads.findAll { it != null }.collect { it.toString().endsWith('.gz') }
        return gzFlags.contains(true) && gzFlags.contains(false)
    }

    //
    // ── Where auto-downloaded databases are cached ────────────────────────────
    //
    // The caches are `storeDir` targets: the download happens once and every
    // later run that resolves to the same directory skips the process outright.
    // That only works if the directory is (a) writable by the executor, (b) the
    // SAME path on the next run, and (c) a path the task launcher will accept.
    //
    // Nothing auto-derived satisfies all three off a developer laptop:
    //   * `${projectDir}` is a throwaway per-revision clone inside the head job
    //     when the pipeline is PULLED rather than checked out, so it is head-node
    //     only and keyed by commit.
    //   * `${workDir}` is node-local scratch on Seqera (/nftass/scratch/<id>),
    //     which the Fusion script launcher rejects outright:
    //       Unexpected path for Fusion script launcher: /nftass/scratch/.../dbs/kaiju/viral
    //
    // So the default is NO storeDir -- the same contract as the main --db
    // (DOWNLOAD_DB has no storeDir either, which is exactly why `--db <alias>`
    // has always worked everywhere). Caching is opt-in.
    //
    // Resolution order:
    //   1. the per-backend override (--novelty_kaiju_db_cache, ...)   - explicit wins
    //   2. --db_cache_dir <base>/<kind>                               - one base for all
    //   3. <projectDir>/dbs/<kind>   ONLY for a genuine local checkout - historical
    //      behaviour, so an existing local dbs/ folder is still picked up
    //   4. null -> no storeDir; the db lands in the task work dir, like --db
    //
    // Any candidate that is a plain local path while the work dir is a bucket URI
    // is dropped (see usableStoreDir): cloud workers, and Fusion in particular,
    // cannot reach it.
    //
    public static String dbCacheDir(params, workflow, String kind) {
        def override = null
        switch (kind) {
            case 'mmseqs':  override = params.novelty_db_cache;         break
            case 'kaiju':   override = params.novelty_kaiju_db_cache;   break
            case 'kraken2': override = params.novelty_kraken2_db_cache; break
        }
        if (override) {
            return usableStoreDir(override.toString(), workflow)
        }
        if (params.db_cache_dir) {
            return usableStoreDir("${params.db_cache_dir}/${kind}".toString(), workflow)
        }

        // NO IMPLICIT CACHE. This is the --db behaviour, deliberately: DOWNLOAD_DB has
        // no storeDir at all, the db lands in the task work dir, and that is why
        // `--db <alias>` works on every executor (Seqera/Fusion, AWS Batch, local)
        // while an auto-derived `--novelty_db` cache did not.
        //
        // The old default was `<workDir>/dbs/<kind>` when projectDir was not a local
        // checkout. On Seqera the head job's work dir is a node-local scratch path
        // (e.g. /nftass/scratch/<id>), so that produced a storeDir like
        // `/nftass/scratch/<id>/dbs/kaiju/viral` -- an absolute POSIX path that the
        // Fusion script launcher rejects outright:
        //     Unexpected path for Fusion script launcher: /nftass/scratch/.../dbs/kaiju/viral
        // Fusion only accepts paths under its own mount (bucket-backed), so any local
        // path handed to it kills the task before it starts.
        //
        // A cache across runs is now strictly opt-in: --db_cache_dir (or the
        // per-backend --novelty_{,kaiju_,kraken2_}db_cache), pointed at something the
        // executor can actually reach -- an s3://... prefix on cloud, a shared mount
        // on a cluster, a plain folder locally.
        //
        // The one exception is a genuine local checkout, where `<projectDir>/dbs/<kind>`
        // has always worked and an existing dbs/ folder should keep being picked up.
        def projectDir = workflow.projectDir.toString()
        if (isLocalCheckout(projectDir)) {
            return usableStoreDir("${projectDir}/dbs/${kind}".toString(), workflow)
        }
        return null
    }

    //
    // A storeDir is only usable if the TASKS can reach it. When the work dir is a
    // bucket URI (s3://, gs://, az://) the tasks run on cloud workers -- possibly
    // behind Fusion, which refuses any path outside its own mount -- so a plain
    // local POSIX path is not a cache, it is a hard failure. Drop it and let the
    // download land in the work dir, exactly like DOWNLOAD_DB (--db) does.
    //
    private static String usableStoreDir(String dir, workflow) {
        if (!dir) { return null }
        def isRemote = { String p -> p ==~ /^[a-zA-Z0-9+.-]+:\/\/.*/ && !p.startsWith('file://') }
        if (isRemote(workflow.workDir.toString()) && !isRemote(dir)) {
            return null
        }
        return dir
    }

    //
    // True only for a genuine local clone of the pipeline the user controls -- never
    // for the copy Nextflow (or Seqera) stages when the pipeline is pulled by name.
    //
    private static boolean isLocalCheckout(String projectDir) {
        if (!projectDir || projectDir =~ /^[a-zA-Z0-9+.-]+:\/\//) {
            return false
        }
        def nxfHome = System.getenv('NXF_HOME') ?: "${System.getProperty('user.home')}/.nextflow".toString()
        def dir = new File(projectDir)
        def canon = null
        try { canon = dir.canonicalPath } catch (Exception e) { canon = projectDir }
        if (canon.startsWith(new File(nxfHome).absolutePath) ||
            canon.contains('/assets/') || canon.contains('/clones/') || canon.contains('/.nextflow/')) {
            return false
        }
        return dir.isDirectory() && dir.canWrite() &&
               (new File(dir, '.git').exists() || new File(dir, 'nextflow.config').canWrite())
    }

    //
    // The storeDir value for an auto-downloaded db, or null when no safe store
    // directory exists (see dbCacheDir). Modules call this directly so a null
    // cache dir drops the directive instead of producing the string "null/<name>".
    //
    public static String dbStoreDir(params, workflow, String kind, db_name) {
        def base = dbCacheDir(params, workflow, kind)
        if (!base) { return null }
        return "${base}/${db_name.toString().replaceAll('[^A-Za-z0-9._-]', '_')}".toString()
    }

    //
    // Human-readable description of where a db download will land, for the
    // up-front console messages.
    //
    public static String dbCacheDescription(params, workflow, String kind) {
        def base = dbCacheDir(params, workflow, kind)
        return base ? "cached at ${base}" : 'staged in the work directory (set --db_cache_dir to cache it across runs)'
    }

    public static void initialise(params, log) {
        checkMode(params, log)
        genomeExistsError(params, log)
        mergeHostTaxids(params, log)
        warnRemovedFastpFlag(params, log)

        // if (!params.fasta) {
        //     log.error "Genome fasta file not specified with e.g. '--fasta genome.fa' or via a detectable config file."
        //     System.exit(1)
        // }
    }

    //
    // --mode: parameter presets loaded by nextflow.config from conf/modes/ (docs/modes.md).
    // The config only loads known names, so an unknown one would otherwise be silently ignored.
    //
    public static final List<String> MODES = ['default', 'targeted', 'insilico']

    public static void checkMode(params, log) {
        if (params.mode == null || params.mode.toString() == '') {
            return
        }
        def m = params.mode.toString()
        if (!MODES.contains(m)) {
            Nextflow.error("Invalid --mode '${m}'. Choose one of: ${MODES.join(', ')} (see docs/modes.md).")
        }
        def what = [
            default : 'Kraken2 + alignment + TASS + report with the shipped sample-type weights',
            targeted: "TASS weights for targeted / capture panels (${params.thresholds_json}, ungated MinHash)",
            insilico: 'classify and make the in-silico datasets, then stop (no alignment, TASS or report); ' +
                      "summary in ${params.outdir}/simulation/summary",
        ][m]
        log.info "Mode: ${m} -- ${what}. Kraken2 DB: ${params.db}. Command-line parameters override the mode."
        if (m == 'insilico' && !params.skip_realignment) {
            log.warn "--mode insilico with --skip_realignment false: the run will also align and report the datasets."
        }
    }

    //
    // fastp / fastplong used to run by default and was turned off with --skip_fastp.
    // It is now opt-in via --enable_fastp, so --skip_fastp no longer does anything.
    // Say so explicitly rather than letting it pass as a generic "unexpected param".
    //
    public static void warnRemovedFastpFlag(params, log) {
        if (!params.containsKey('skip_fastp')) { return }
        def v = params.skip_fastp
        def skipRequested = (v instanceof String) ? v.toBoolean() : (v as boolean)
        if (skipRequested) {
            log.warn "--skip_fastp has been removed: fastp is now OFF by default, so this flag is no longer needed. " +
                     "Use --enable_fastp to turn fastp/fastplong quality filtering on."
        } else {
            log.warn "--skip_fastp has been removed and is ignored. fastp is now OFF by default; " +
                     "use --enable_fastp to turn fastp/fastplong quality filtering on."
        }
    }

    //
    // Named host targets (conf/hosts.config) declare the taxids that go with the
    // genomes they de-host against.  Read removal is never perfect, so those
    // taxids are also merged into:
    //   --remove_taxids                 -> dropped from the classification report
    //   --report_flag_exclude_taxids    -> never counted as a detection
    // so a handful of surviving host reads cannot show up as an organism call.
    //
    // A value the user explicitly set to an empty string is left alone: that is
    // how you opt out ("count host like any other organism").
    //
    public static void mergeHostTaxids(params, log) {
        if (!params.genome || !params.genomes || !params.genomes.containsKey(params.genome)) {
            return
        }
        def entry = params.genomes[params.genome]
        if (!entry || !entry.taxids) {
            return
        }
        def host_taxids = entry.taxids.toString().split(/[\s,]+/).findAll { it }
        if (!host_taxids) {
            return
        }

        def merge = { current ->
            def existing = (current == null) ? [] : current.toString().split(/[\s,]+/).findAll { it }
            return (existing + host_taxids).unique().join(' ')
        }

        if (!(params.remove_taxids instanceof String && params.remove_taxids.trim() == '')) {
            params.remove_taxids = merge(params.remove_taxids)
        }
        if (!(params.report_flag_exclude_taxids instanceof String && params.report_flag_exclude_taxids.trim() == '')) {
            // null here means "the report's own default (9606)"; make that explicit
            // before adding the host taxids so human is not silently dropped.
            def base = (params.report_flag_exclude_taxids == null) ? '9606' : params.report_flag_exclude_taxids
            params.report_flag_exclude_taxids = merge(base)
        }

        log.info "Host target '${params.genome}': taxids ${host_taxids.join(', ')} merged into " +
                 "--remove_taxids ('${params.remove_taxids}') and " +
                 "--report_flag_exclude_taxids ('${params.report_flag_exclude_taxids}')."
    }

    //
    // Get workflow summary for MultiQC
    //
    public static String paramsSummaryMultiqc(workflow, summary) {
        String summary_section = ''
        for (group in summary.keySet()) {
            def group_params = summary.get(group)  // This gets the parameters of that particular group
            if (group_params) {
                summary_section += "    <p style=\"font-size:110%\"><b>$group</b></p>\n"
                summary_section += "    <dl class=\"dl-horizontal\">\n"
                for (param in group_params.keySet()) {
                    summary_section += "        <dt>$param</dt><dd><samp>${group_params.get(param) ?: '<span style=\"color:#999999;\">N/A</a>'}</samp></dd>\n"
                }
                summary_section += "    </dl>\n"
            }
        }

        String yaml_file_text  = "id: '${workflow.manifest.name.replace('/','-')}-summary'\n"
        yaml_file_text        += "description: ' - this information is collected when the pipeline is started.'\n"
        yaml_file_text        += "section_name: '${workflow.manifest.name} Workflow Summary'\n"
        yaml_file_text        += "section_href: 'https://github.com/${workflow.manifest.name}'\n"
        yaml_file_text        += "plot_type: 'html'\n"
        yaml_file_text        += "data: |\n"
        yaml_file_text        += "${summary_section}"
        return yaml_file_text
    }

    //
    // Exit pipeline if incorrect --genome key provided
    //
    private static void genomeExistsError(params, log) {
        if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
            log.error "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n" +
                "  Genome '${params.genome}' not found in any config files provided to the pipeline.\n" +
                "  Currently, the available genome keys are:\n" +
                "  ${params.genomes.keySet().join(", ")}\n" +
                "~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~"
            System.exit(1)
        }
    }

    //
    // ── Initialisation helpers ────────────────────────────────────────────────
    //
    // These used to live inline at the top of `workflow TAXTRIAGE`. They were moved
    // here because Nextflow captures each workflow body's source verbatim as a
    // string constant in the compiled class, and the JVM class-file format caps a
    // string at 65,535 bytes -- the body had grown past that and the pipeline no
    // longer compiled ("Module compilation error ... String too long"). Keeping
    // pure param validation/resolution in this class keeps the workflow body well
    // under the cap. Behaviour is unchanged.
    //

    // Flags that may arrive as strings on NF v26 and must be coerced before
    // schema validation.
    private static final List<String> BOOLEAN_PARAMS = [
        'annotate', 'centrifuge', 'trim', 'skip_trimming', 'downsample', 'low_memory',
        'download_taxdump', 'download_db', 'add_irregular_top_hits',
        'save_output_fastqs', 'save_unaligned', 'remove_commensal',
        'save_k2_read_assignment', 'save_classified_fastq',
        'include_singletons_hostremoval', 'include_singletons_removal',
        'split_prefix', 'use_megahit_longreads', 'use_bt2', 'use_hisat2',
        'use_diamond', 'use_denovo', 'skip_report', 'skip_consensus',
        'skip_variants', 'skip_realignment', 'skip_confidence',
        'enable_genbank', 'get_pathogens', 'conf_sens', 'disable_auto_weights',
        'auto_score_power', 'fuzzy', 'refresh_download', 'igenomes_ignore',
        'recursive_reference', 'decompress_pre_megahit', 'skip_plots', 'enable_plots',
        'skip_stats', 'enable_fastp', 'skip_kraken2', 'skip_refpull',
        'skip_krona', 'skip_kraken_summaries', 'skip_versions_dump', 'skip_features', 'skip_pathogens', 'unknown_sample',
        'ignore_missing', 'reference_assembly', 'pathogenicity', 'get_features',
        'get_variants', 'compress_species', 'fast', 'enable_matrix', 'no_subkey',
        'sort_alphabetical', 'show_potentials', 'show_opportunistics',
        'show_commensals', 'show_unidentified', 'integrate_strain_table',
        'skip_multiqc', 'email_on_fail', 'plaintext_email', 'monochrome_logs',
        'help', 'validate_params', 'show_hidden_params', 'enable_conda',
        'report_admin', 'mask_products', 'mask_compare', 'mask_compare_parallel', 'ungated_minhash',
        'adaptive_tass'
    ]

    public static void coerceBooleanParams(params) {
        BOOLEAN_PARAMS.each { p ->
            if (params[p] instanceof String) { params[p] = params[p].toBoolean() }
        }
    }

    //
    // ── Reference FASTA inputs ───────────────────────────────────────────────
    // Every user-supplied reference must look like a FASTA, optionally gzipped.
    // Tools differ in what they can read: minimap2 and deacon read .gz natively;
    // bowtie2-build / hisat2-build, bcftools, bedtools and htslib faidx (pysam)
    // need plain (or, for htslib, bgzip) FASTA. The workflow decompresses where a
    // consumer needs it, so users can pass either. See docs/troubleshooting.md.
    //
    public static final String FASTA_EXT_PATTERN = /(?i).*\.(fa|fasta|fna|fas|fsa|ffn|frn|mfa)(\.(gz|bgz))?$/
    public static final String FASTA_EXT_HELP =
        '.fa, .fasta, .fna, .fas, .fsa, .ffn, .frn or .mfa, each optionally compressed as .gz / .bgz'

    public static String baseName(value) {
        return value == null ? '' : value.toString().replaceAll('/+$', '').tokenize('/\\')[-1]
    }

    public static boolean isFastaName(value) {
        return value != null && (baseName(value) ==~ FASTA_EXT_PATTERN)
    }

    public static boolean isGzName(value) {
        return value != null && (baseName(value).toLowerCase() ==~ /.*\.(gz|bgz)$/)
    }

    /**
     * File name minus any .gz/.bgz suffix and then its last extension, so a
     * reference gets the same id/prefix whether or not it is compressed:
     * x.fasta.gz -> x, x.fasta -> x, GCF_1.2.fna.bgz -> GCF_1.2
     * (for an uncompressed file this equals Nextflow's getBaseName()).
     */
    public static String fastaStem(value) {
        def n = baseName(value).replaceAll(/(?i)\.(gz|bgz)$/, '')
        def i = n.lastIndexOf('.')
        return i > 0 ? n.substring(0, i) : n
    }

    /** Split a multi-value path param on commas and/or whitespace. */
    /**
     * On-disk size of a sample's input reads, as supplied in the samplesheet
     * (fastq_1 may be a ';'-list or a directory; BAM/CRAM rows use the bam
     * column). Returns [bytes, [file names]], or [null, []] when the size can't
     * be read (simulated samples, remote paths without size support, ...).
     * Used only for reporting (match_paths metadata.input_data).
     */
    public static List inputSize(Map meta) {
        try {
            if (meta == null || meta.insilico) { return [null, []] }
            def paths = []
            if (meta.is_bam && meta.bam) {
                paths << meta.bam.toString()
            } else {
                if (meta.fastq_1) { paths.addAll(meta.fastq_1.toString().split(';')*.trim()) }
                if (meta.fastq_2) { paths.addAll(meta.fastq_2.toString().split(';')*.trim()) }
            }
            long total = 0
            def names = []
            paths.findAll { it }.each { p ->
                def f = Nextflow.file(p)
                if (f instanceof List) { f = f[0] }
                if (f.isDirectory()) {
                    f.eachFileRecurse { c ->
                        if (c.isFile() && c.getName() =~ /(?i)\.(fastq|fq|fasta|fa|fna)(\.gz)?$/) {
                            total += c.size(); names << c.getName()
                        }
                    }
                } else {
                    total += f.size(); names << f.getName()
                }
            }
            return [total > 0 ? total : null, names]
        } catch (Exception e) {
            return [null, []]
        }
    }

    public static List<String> splitPaths(value) {
        if (value == null || value == true || value == false) { return [] }
        return value.toString().split(/[,\s]+/).collect { it.trim() }.findAll { it }
    }

    /**
     * Fail early, with a useful message, when a reference param points at
     * something that is not a FASTA (e.g. a FASTQ or BAM passed by mistake).
     *   allowDirs  directories are allowed (scanned for FASTA files later)
     *   allowIdx   a Deacon .idx is allowed (--remove_reference_file with --use_deacon)
     * Remote paths (s3://, https://, ...) are checked by name only.
     */
    public static void checkFastaParam(value, String param, boolean allowDirs = false, boolean allowIdx = false) {
        splitPaths(value).each { entry ->
            def remote = entry ==~ /^[a-zA-Z][a-zA-Z0-9+.-]*:\/\/.*/
            if (!remote) {
                def f = Nextflow.file(entry.replaceFirst('^~', System.getProperty('user.home')))
                if (!f.exists()) {
                    Nextflow.error("${param}: '${entry}' does not exist.")
                }
                if (f.isDirectory()) {
                    if (!allowDirs) {
                        Nextflow.error("${param}: '${entry}' is a directory; give FASTA file(s) (${FASTA_EXT_HELP}).")
                    }
                    return
                }
            }
            if (allowIdx && entry.toLowerCase().endsWith('.idx')) { return }
            if (!isFastaName(entry)) {
                Nextflow.error(
                    "${param}: '${entry}' is not a FASTA file name. Accepted extensions: ${FASTA_EXT_HELP}" +
                    (allowIdx ? ' (or a Deacon .idx index with --use_deacon)' : '') + '.')
            }
        }
    }

    public static void validateReferenceInputs(params) {
        checkFastaParam(params.reference_fasta, '--reference_fasta', true)
        checkFastaParam(params.remove_reference_file, '--remove_reference_file', false, params.use_deacon as boolean)
        checkFastaParam(params.cram_reference, '--cram_reference')
        if (params.containsKey('mask_fasta')) {
            checkFastaParam(params.mask_fasta, '--mask_fasta')
        }
        def genome_entry = (params.genome && params.genomes) ? params.genomes[params.genome] : null
        if (genome_entry?.fasta) {
            checkFastaParam(genome_entry.fasta, "--genome ${params.genome} (fasta)")
        }
    }

    //
    // Container engine / classifier / input pre-flight checks.
    //
    public static void validateInputs(params, workflow, log) {
        validateReferenceInputs(params)

        if (workflow.containerEngine != 'singularity' && workflow.containerEngine != 'docker') {
            Nextflow.error("Neither Docker or Singularity was selected as the container engine. Please specify with `-profile docker` or `-profile singularity`. Exiting...")
        }

        if (params.classifier != 'kraken2' && params.classifier != 'centrifuge' && params.classifier != 'metaphlan') {
            Nextflow.error("Classifier must be either kraken2, centrifuge or metaphlan")
        }

        println "Working Directory: ${workflow.workDir}"

        if (params.bam) {
            if (!Nextflow.file(params.bam).exists()) {
                Nextflow.error("ERROR: bam file does not exist: ${params.bam}")
            }
        } else if (params.fastq_1) {
            // An SRA/ENA accession is not a path -- nothing exists on disk yet, it is
            // downloaded by INPUT_CHECK. Skip the existence pre-flight for those.
            if (isAccession(params.fastq_1)) {
                println "Detected SRA/ENA accession for --fastq_1: ${params.fastq_1} (reads will be downloaded)"
                if (params.fastq_2) {
                    log.warn "--fastq_2 is ignored when --fastq_1 is an accession; paired-end layout is detected from the archive."
                }
            } else {
                if (!Nextflow.file(params.fastq_1).exists()) {
                    Nextflow.error("ERROR: fastq_1 file does not exist: ${params.fastq_1}")
                }
                if (params.fastq_2 && !Nextflow.file(params.fastq_2).exists()) {
                    Nextflow.error("ERROR: fastq_2 file does not exist: ${params.fastq_2}")
                }
            }
        } else if (!params.input) {
            Nextflow.error('ERROR: Please specify an input samplesheet (--input), a fastq_1 file (--fastq_1) or an alignment (--bam)!')
        }
    }

    //
    // PRE-ALIGNED (BAM) INPUT
    // Peek at the samplesheet up front so a BAM-only run can relax the checks that
    // exist purely for the read-based path (Kraken2 DB, QC, reference download) and
    // warn about flags that cannot apply without raw reads.
    //
    //
    // Per-sample reference / mask columns (fasta, mask_fasta, mask_bed): peek at the
    // samplesheet up front, like scanBamSamplesheet, so run-level checks and the
    // REPORT masking branch know whether any row brings its own reference or mask.
    //   fasta_any / fasta_all : some / every row has a `fasta`
    //   mask_any              : some row has a `mask_fasta` or `mask_bed`
    //   hop_any               : some row has an `index_hopping` table
    //
    public static Map scanSampleReferenceColumns(infile) {
        def scan = [fasta_any: false, fasta_all: false, mask_any: false, first_fasta: null, hop_any: false]
        if (!infile) { return scan }
        try {
            def f = Nextflow.file(infile)
            if (!f.exists()) { return scan }
            def lines = f.readLines().findAll { it != null && it.trim() }
            if (lines.size() < 2) { return scan }
            def sep = lines[0].contains('\t') ? '\t' : ','
            def hdr = lines[0].split(sep, -1).collect { it.trim().replaceAll('\\uFEFF', '') }
            def filled = { String col ->
                def idx = hdr.indexOf(col)
                lines[1..-1].collect { l ->
                    def cols = l.split(sep, -1)
                    (idx >= 0 && idx < cols.size() && cols[idx] != null && cols[idx].trim()) ? true : false
                }
            }
            def fa = filled('fasta')
            def fidx = hdr.indexOf('fasta')
            if (fidx >= 0) {
                scan.first_fasta = lines[1..-1].collect { l -> l.split(sep, -1) }
                    .findResult { c -> (fidx < c.size() && c[fidx]?.trim()) ? c[fidx].trim() : null }
            }
            scan.fasta_any = fa.any { it }
            scan.fasta_all = fa.every { it }
            scan.mask_any  = filled('mask_fasta').any { it } || filled('mask_bed').any { it }
            // Illumina index-hopping table on any row (subworkflows/local/report.nf)
            scan.hop_any   = filled('index_hopping').any { it }
        /* groovylint-disable-next-line CatchException */
        } catch (Exception e) {
            println "WARNING: could not pre-scan ${infile} for fasta/mask columns: ${e.message}"
        }
        return scan
    }

    public static Map scanBamSamplesheet(infile) {
        def scan = [any: false, all: false]
        if (!infile) { return scan }
        try {
            def f = Nextflow.file(infile)
            if (!f.exists()) { return scan }
            def lines = f.readLines().findAll { it != null && it.trim() }
            if (lines.size() < 2) { return scan }
            def sep = lines[0].contains('\t') ? '\t' : ','
            // strip a UTF-8 BOM if the samplesheet was saved from Excel
            def hdr = lines[0].split(sep, -1).collect { it.trim().replaceAll('\\uFEFF', '') }
            def bidx = hdr.indexOf('bam')
            if (bidx < 0) { return scan }
            def flags = lines[1..-1].collect { l ->
                def cols = l.split(sep, -1)
                (bidx < cols.size() && cols[bidx] != null && cols[bidx].trim()) ? true : false
            }
            scan.any = flags.any { it }
            scan.all = flags.every { it }
        /* groovylint-disable-next-line CatchException */
        } catch (Exception e) {
            println "WARNING: could not pre-scan ${infile} for a bam column: ${e.message}"
        }
        return scan
    }

    //
    // match_paths.py needs the reference(s) the BAM was aligned against: the FASTA
    // for sourmash / shared-window / ANI comparison and the derived accession->taxid
    // map for -m.  A BAM header carries reference NAMES and LENGTHS but no bases, so
    // when no reference is supplied we reconstruct one by calling consensus off the
    // alignment itself (BAM_CONSENSUS).  --bam_consensus false opts out and instead
    // runs without the minhash / conflict component.
    //
    public static boolean resolveBamConsensusMode(params, boolean has_bam_samples) {
        if (!has_bam_samples) { return false }
        def consensus_opt_out = (params.bam_consensus != null && !params.bam_consensus)
        if (!params.reference_fasta && !params.get_pathogens) {
            if (consensus_opt_out) {
                println 'WARNING: pre-aligned input without --reference_fasta and --bam_consensus false: ' +
                        'no reference sequence is available, so sourmash/ANI comparison and conflict-based ' +
                        'read removal are disabled. Set --minhash_weight 0 to rebalance the TASS weights.'
                return false
            }
            println 'NOTE: pre-aligned input without --reference_fasta -> reconstructing reference ' +
                    'sequence from the alignment (samtools consensus).'
            println 'WARNING: consensus-derived references only cover positions with aligned reads, and ' +
                    'multi-mapping reads contribute to every reference they were placed on, which ' +
                    'overstates similarity between related organisms and makes conflict-driven read ' +
                    'removal more aggressive. Pass --reference_fasta whenever the true reference is available.'
            return true
        }
        if (params.bam_consensus) {
            println 'NOTE: --bam_consensus set explicitly; consensus sequence will be derived from the ' +
                    'alignment in addition to the supplied reference.'
            return true
        }
        return false
    }

    //
    // Flags that need raw reads / de novo contigs are turned off for a BAM-only run.
    //
    public static void applyBamOnlyOverrides(params, boolean bam_only_run, boolean has_bam_samples) {
        if (bam_only_run) {
            println 'BAM-only run detected: skipping read QC, trimming, host removal, classification and reference download.'
            // Nothing to classify and nothing to select references from.
            params.skip_kraken2 = true
            params.skip_refpull = true
            [
                'use_denovo', 'use_diamond', 'annotate', 'microbert', 'novelty',
                'generate_iss', 'generate_nanosim', 'reference_assembly', 'get_variants'
            ].each { flag ->
                if (params[flag]) {
                    println "WARNING: --${flag} is not supported for pre-aligned (BAM) input and has been disabled."
                    params[flag] = false
                }
            }
        } else if (has_bam_samples) {
            println 'Mixed FASTQ/BAM samplesheet detected: pre-aligned samples bypass QC, ' +
                    'classification, reference download, de novo assembly, MicrobeRT and novelty.'
        }
    }

    //
    // Database requirements. Pre-aligned samples are exempt: the references are
    // already fixed by the BAM, and their sequence comes either from
    // --reference_fasta or from BAM_CONSENSUS.
    //
    public static void requireDatabases(params, boolean has_bam_samples, boolean all_rows_have_fasta = false) {
        if (!params.skip_kraken2 && !params.db && !params.download_db) {
            Nextflow.error("If --skip_kraken2 is false, you must provide --db or --download_db")
        }
        // A samplesheet whose every row carries its own `fasta` column is a complete
        // reference source on its own.
        if (params.skip_kraken2 && !has_bam_samples && !all_rows_have_fasta && !params.reference_fasta && !params.get_pathogens && !params.organisms && !params.organisms_file) {
            Nextflow.error("If you are skipping kraken2, you must provide a reference fasta (--reference_fasta, or a `fasta` column on every samplesheet row), --get_pathogens to pull the pathogens file, organisms, or organisms_file")
        }
    }

    //
    // Per-sample `fasta` rows are aligned with minimap2 (default) or bowtie2
    // (--use_bt2: each distinct row FASTA gets its own BOWTIE2_BUILD). They are not
    // indexed for hisat2. Fail early and clearly.
    //
    public static void checkSampleFastaAligner(params, boolean has_sample_fastas) {
        if (has_sample_fastas && params.use_hisat2) {
            Nextflow.error("The samplesheet `fasta` column (per-sample reference) is supported with minimap2 (default) " +
                           "and --use_bt2 only; remove --use_hisat2 or use --reference_fasta instead.")
        }
    }

    //
    // --pathogens override -> the sheet to read, else the bundled default.
    //
    public static String resolvePathogensSheet(params, projectDir) {
        if (!params.pathogens) {
            return "${projectDir}/assets/pathogen_sheet.csv".toString()
        }
        if (!(params.pathogens.endsWith('.csv') || params.pathogens.endsWith('.txt'))) {
            Nextflow.error("Pathogens file must end with .csv or .txt i.e. it is a .csv (comma-delimited) file!")
        }
        return params.pathogens.toString()
    }

    //
    // --assembly (+ optional --assembly_summary_genbank) -> a Path, a List of Paths,
    // or null when the summaries should be downloaded instead.
    //
    // Local RefSeq summary: --assembly or its alias --assembly_summary_refseq.
    public static String localRefseqSummary(params) {
        return params.assembly ?: params.assembly_summary_refseq ?: null
    }

    // Returns the local summary file(s) when NOTHING needs downloading, else null
    // (GET_ASSEMBLIES then downloads whatever is missing and the workflow mixes
    // in any local files). RefSeq is always element [0], GenBank [1].
    public static Object resolveAssemblyFiles(params) {
        def refseq  = localRefseqSummary(params)
        def genbank = params.assembly_summary_genbank
        def need_genbank_download = params.enable_genbank && !genbank
        if (!refseq || need_genbank_download) {
            println 'Assembly summaries: ' +
                (refseq  ? "RefSeq local (${refseq})" : 'RefSeq download') + ', ' +
                (genbank ? "GenBank local (${genbank})" : (params.enable_genbank ? 'GenBank download' : 'GenBank disabled (enable with --enable_genbank or --assembly_summary_genbank)'))
            return null
        }
        println "Assembly file present, using it to pull genomes from... ${refseq}"
        def files = [Nextflow.file(refseq, checkIfExists: true)]
        if (genbank) {
            println "GenBank assembly file also provided: ${genbank}"
            files << Nextflow.file(genbank, checkIfExists: true)
        }
        return files.size() == 1 ? files[0] : files
    }
    //
    // INTERACTIVE REPORT — Admin panel feeds
    //
    // The report's Admin dialog shows the run's Nextflow metadata and EVERY
    // pipeline parameter grouped by its nextflow_schema.json section (like the
    // MultiQC "Workflow Summary", but complete and with each param's default so
    // the dialog can mark what was changed). Built here, not in the workflow
    // body, to keep that body under the JVM's 64 KB class-constant limit.
    //

    // Longest JSON a single param value may take before it is elided. Stops
    // config-sized maps (e.g. igenomes' params.genomes) bloating the report.
    private static final int REPORT_PARAM_MAX_CHARS = 4000

    // Make any value JSON-serialisable: Paths, GStrings, dates -> String;
    // maps and lists recursed.
    private static Object reportJsonSafe(v) {
        if (v == null || v instanceof Boolean || v instanceof Number || v instanceof String) { return v }
        if (v instanceof Map) { return v.collectEntries { k, x -> [(k.toString()): reportJsonSafe(x)] } }
        if (v instanceof Collection) { return v.collect { reportJsonSafe(it) } }
        if (v.getClass().isArray()) { return (v as List).collect { reportJsonSafe(it) } }
        return v.toString()
    }

    private static Object reportClip(v) {
        def safe = reportJsonSafe(v)
        if (safe == null || safe instanceof Boolean || safe instanceof Number) { return safe }
        def txt = (safe instanceof String) ? safe : groovy.json.JsonOutput.toJson(safe)
        if (txt.length() > REPORT_PARAM_MAX_CHARS) {
            return "(${txt.length()} characters — omitted from the report)".toString()
        }
        return safe
    }

    // nf-core's notion of "changed": a schema default that differs, or (no
    // default) any non-empty value.
    private static boolean reportParamChanged(value, dflt) {
        if (dflt == null) { return !(value == null || value == '' || value == false) }
        return value?.toString() != dflt?.toString()
    }

    public static String reportRunInfoJson(workflow, params) {
        def wf = [
            runName         : workflow.runName,
            sessionId       : workflow.sessionId?.toString(),
            start           : workflow.start?.toString(),
            resume          : workflow.resume,
            commandLine     : workflow.commandLine,
            profile         : workflow.profile,
            pipeline        : workflow.manifest?.name,
            pipelineVersion : PipelineVersion.resolve(workflow),   // tag / git describe / commit, see lib/PipelineVersion.groovy
            pipelineVersionSource : PipelineVersion.info(workflow).source,
            manifestVersion : workflow.manifest?.version,
            repository      : workflow.repository,
            revision        : workflow.revision,
            commitId        : workflow.commitId,
            nextflowVersion : workflow.nextflow?.version?.toString(),
            nextflowBuild   : workflow.nextflow?.build?.toString(),
            containerEngine : workflow.containerEngine,
            container       : reportClip(workflow.container),
            launchDir       : workflow.launchDir?.toString(),
            workDir         : workflow.workDir?.toString(),
            projectDir      : workflow.projectDir?.toString(),
            outdir          : params.outdir?.toString(),
            userName        : workflow.userName,
            configFiles     : (workflow.configFiles ?: []).collect { it.toString() },
        ]

        // Every param, grouped by schema section. Anything set but absent from
        // the schema lands in a trailing "Other" group so nothing is hidden.
        def groups = []
        def seen   = [] as Set
        try {
            def schema = new groovy.json.JsonSlurper().parseText(
                new File("${workflow.projectDir}/nextflow_schema.json").text)
            def defs = (schema.get('definitions') ?: schema.get('$defs') ?: [:]) as Map
            defs.each { gid, g ->
                def rows = []
                ((g.get('properties') ?: [:]) as Map).each { name, spec ->
                    seen << name
                    def value = params.containsKey(name) ? params.get(name) : null
                    rows << [
                        name       : name,
                        value      : reportClip(value),
                        'default'  : reportClip(spec.get('default')),
                        type       : reportJsonSafe(spec.type),
                        description: spec.description,
                        hidden     : spec.hidden ? true : false,
                        changed    : reportParamChanged(value, spec.get('default')),
                    ]
                }
                if (rows) { groups << [id: gid, title: g.get('title') ?: gid, description: g.get('description'), params: rows] }
            }
        } catch (Exception e) {
            // No / unreadable schema: everything falls through to "Other".
        }
        // Nextflow mirrors a kebab-case CLI flag (--foo-bar) as camelCase
        // (fooBar); skip both spellings when a snake_case form is the real one.
        def kebab = params.keySet().findAll { it.toString().contains('-') }
        def camelOfKebab = kebab.collect { k -> k.toString().replaceAll(/-(\w)/) { m -> m[1].toUpperCase() } } as Set
        def other = params.keySet().collect { it.toString() }.findAll { k ->
            !seen.contains(k) && !k.contains('-') && !camelOfKebab.contains(k)
        }.sort().collect { k ->
            [name: k, value: reportClip(params.get(k)), 'default': null, type: null,
             description: null, hidden: false, changed: true]
        }
        if (other) {
            groups << [id: 'other', title: 'Other (not in nextflow_schema.json)',
                       description: 'Params set by a config file or the command line that the schema does not declare.',
                       params: other]
        }

        return groovy.json.JsonOutput.toJson([
            captured_at: java.time.OffsetDateTime.now().toString(),
            workflow   : reportJsonSafe(wf),
            param_groups: groups,
        ])
    }

    //
    // --report_config: JSON or YAML -> JSON text for make_report.py.
    // YAML is parsed here with the SnakeYAML that ships inside Nextflow, so the
    // report container never needs PyYAML. Returns null when SnakeYAML is not
    // on the classpath; the caller then stages the raw file instead and
    // make_report.py parses it itself.
    //
    public static String reportConfigJson(path) {
        def f = Nextflow.file(path.toString(), checkIfExists: true)
        def text = f.text
        def name = f.name.toLowerCase()
        def parsed
        try {
            if (name.endsWith('.json')) {
                parsed = new groovy.json.JsonSlurper().parseText(text)
            } else {
                def yamlCls
                try {
                    yamlCls = Class.forName('org.yaml.snakeyaml.Yaml')
                } catch (Throwable t) {
                    return null
                }
                parsed = yamlCls.getDeclaredConstructor().newInstance().load(text)
            }
        } catch (Exception e) {
            Nextflow.error("--report_config ${path}: could not parse (${e.message ?: e.class.simpleName}). Expected a JSON or YAML mapping.")
        }
        if (parsed != null && !(parsed instanceof Map)) {
            Nextflow.error("--report_config ${path}: the top level must be a mapping (e.g. `tabs:` / `admin:`), got ${parsed.getClass().simpleName}.")
        }
        return groovy.json.JsonOutput.toJson(reportJsonSafe(parsed ?: [:]))
    }
}
