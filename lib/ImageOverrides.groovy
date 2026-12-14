//
// --image_overrides: site-specific container images and ext.args per process.
//
// The file is a 3-column, long-format table (one row per process / step):
//
//     process <TAB> image <TAB> ext_args
//
//   process   process name as shown in image_manifest/modules.tsv ("process" column),
//             e.g. SAMTOOLS_INDEX, FILTERED_SAMTOOLS_INDEX, TOP_HITS. Anything Nextflow's
//             `withName:` accepts works: a fully qualified name
//             (NFCORE_TAXTRIAGE:TAXTRIAGE:...:TOP_HITS) or a regex (`.*SAMTOOLS_.*`).
//             A module name also matches its aliases, but Nextflow applies alias-level
//             selectors after module-name ones, so for ext_args name the alias exactly when
//             conf/modules.config configures that alias.
//   image     container to use instead of the pipeline default: a registry image
//             (myregistry.local/samtools:1.19.2-patched), or for Singularity/Apptainer an
//             absolute path to a local .sif. Blank = keep the default image.
//   ext_args  replaces the step's task.ext.args (defaults live in conf/modules.config).
//             Blank = keep the default args. Only affects modules that read task.ext.args.
//
// A header row (first non-comment row, first cell `process` or `step`) is optional; `#` lines and blank lines are
// skipped. `.csv` files are comma-separated, anything else tab-separated. The line is split
// into at most 3 fields, so ext_args may itself contain commas (CSV) or spaces.
//
// Why here and not in nextflow.config: the config has to stay valid for the strict
// config parser (default from Nextflow 26.04), which forbids loops and file reading.
// The rows are added to the session's process config as `withName:` selectors before
// any process is created, after conf/modules.config, so they take precedence over it
// (and over -profile settings). A row for a process that is not part of the run is
// harmless; it is reported in the log so typos are visible.
//

import nextflow.Nextflow

class ImageOverrides {

    static final List<String> HEADER_WORDS = ['process', 'step', 'name']

    /** Parse the override file into [[process:, image:, ext_args:, line:], ...]. */
    static List<Map> parse(String path) {
        def file = Nextflow.file(path)
        if (!file.exists()) {
            Nextflow.error("--image_overrides: file not found: ${path}")
        }
        def sep = file.name.toLowerCase().endsWith('.csv') ? ',' : '\t'
        def rows = []
        def seen = [:]
        int lineNo = 0
        boolean firstRow = true
        file.eachLine { String raw ->
            lineNo++
            def line = raw.replaceAll(/\r$/, '')
            if (!line.trim() || line.trim().startsWith('#')) return
            def cells = line.split(java.util.regex.Pattern.quote(sep), 3) as List
            cells = cells.collect { it.trim() }
            while (cells.size() < 3) cells << ''
            def (proc, image, args) = cells
            boolean isFirst = firstRow
            firstRow = false
            if (isFirst && proc.toLowerCase() in HEADER_WORDS) return   // optional header row
            // strip one pair of surrounding quotes (spreadsheet exports)
            image = unquote(image)
            args  = unquote(args)
            if (!proc) {
                Nextflow.error("--image_overrides line ${lineNo}: empty process name")
            }
            if (proc.contains(' ')) {
                Nextflow.error("--image_overrides line ${lineNo}: process name '${proc}' contains a space " +
                    "(is the file ${sep == ',' ? 'comma' : 'tab'}-separated?)")
            }
            if (seen.containsKey(proc)) {
                Nextflow.error("--image_overrides line ${lineNo}: '${proc}' is listed twice (first on line ${seen[proc]})")
            }
            seen[proc] = lineNo
            if (!image && !args) return   // nothing to change
            rows << [process: proc, image: image, ext_args: args, line: lineNo]
        }
        return rows
    }

    private static String unquote(String s) {
        if (s && s.length() >= 2 && s[0] == s[-1] && (s[0] == '"' || s[0] == "'")) {
            return s[1..-2]
        }
        return s
    }

    /**
     * Apply the overrides to the running session. Call from the entry workflow before any
     * process is invoked.
     */
    static void apply(params, log) {
        if (!params.image_overrides) return
        def rows = parse(params.image_overrides.toString())
        if (!rows) {
            log.warn "--image_overrides ${params.image_overrides}: no rows with an image or ext_args; nothing changed"
            return
        }
        def session = nextflow.Global.session as nextflow.Session
        Map processCfg = (Map) session.config.process
        if (processCfg == null) {
            processCfg = [:]
            session.config.process = processCfg
        }
        def summary = []
        rows.each { Map r ->
            String key = "withName:${r.process}".toString()
            // Remove and re-insert so the selector is applied last (selectors are applied in
            // map order, later ones win), whatever conf/modules.config already set for it.
            Map sel = new LinkedHashMap((Map) (processCfg.remove(key) ?: [:]))
            if (r.image) {
                sel.container = r.image
            }
            if (r.ext_args) {
                Map ext = new LinkedHashMap((Map) (sel.ext ?: [:]))
                ext.args = r.ext_args
                sel.ext = ext
            }
            processCfg.put(key, sel)
            summary << "  ${r.process.padRight(32)} ${r.image ?: '(default image)'}${r.ext_args ? "  ext.args='${r.ext_args}'" : ''}"
        }
        log.info "Image overrides from ${params.image_overrides} (${rows.size()} process(es)):\n" + summary.join('\n')
    }
}
