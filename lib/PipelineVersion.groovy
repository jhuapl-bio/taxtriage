//
// Resolve the pipeline version shown in software_versions.yml, the ODR (Run info),
// the startup banner and the completion email - from the code that actually ran,
// rather than the hand-maintained manifest.version.
//
// Order (first hit wins):
//   1. -r vX.Y.Z                       -> "X.Y.Z"
//   2. git describe in projectDir      -> "X.Y.Z" on a tagged commit,
//                                         "X.Y.Z-N-gSHA" N commits past the tag,
//                                         "...-dirty" with uncommitted edits
//   3. workflow.commitId (no tags)     -> "<manifest.version>-gSHA"
//   4. manifest.version                -> e.g. a tarball download with no git
//
// git is optional: any failure (not installed, not a repo, no tags, Nextflow's
// multi-revision asset cache) falls through to the next step. Resolved once per run.
//

class PipelineVersion {

    private static final String TAG_RE = /^v?(\d+\.\d+\.\d+[0-9A-Za-z.\-+]*)$/
    private static Map cached = null

    // The version string, e.g. "3.3.13" or "3.3.13-51-g62f206ac".
    public static String resolve(workflow) {
        return info(workflow).version as String
    }

    // [version: ..., source: 'tag'|'git'|'commit'|'manifest']
    public static synchronized Map info(workflow) {
        if (cached == null) cached = compute(workflow)
        return cached
    }

    private static Map compute(workflow) {
        def manifest = (workflow?.manifest?.version ?: 'unknown') as String

        // 1. Launched with an explicit release tag.
        def rev = workflow?.revision as String
        def m = rev ? (rev =~ TAG_RE) : null
        if (m && m.matches()) return [version: m.group(1), source: 'tag']

        // 2. Describe the checked-out code.
        def described = gitDescribe(workflow?.projectDir?.toString())
        if (described) return [version: described, source: 'git']

        // 3. Commit known (remote pull) but no tags reachable.
        def sha = workflow?.commitId as String
        if (sha && sha != 'local' && sha ==~ /[0-9a-fA-F]{7,40}/) {
            return [version: "${manifest}-g${sha.take(8)}".toString(), source: 'commit']
        }

        // 4. Nothing better.
        return [version: manifest, source: 'manifest']
    }

    // "v3.3.13-0-g62f206ac" -> "3.3.13"; "v3.3.13-51-g62f206ac-dirty" -> "3.3.13-51-g62f206ac-dirty".
    // Only release-shaped tags (vX.Y.Z) count. Returns null when git can't answer.
    static String gitDescribe(String dir) {
        if (!dir || !new File(dir).exists()) return null
        try {
            // No --dirty: it refreshes the index and writes .git/index.lock, which fails on
            // read-only/shared installs. diff-index below is read-only.
            def d = run(['git', '-C', dir, 'describe', '--tags', '--long', '--abbrev=8',
                         '--match', 'v[0-9]*.[0-9]*.[0-9]*'])
            if (d.code != 0) return null
            def dirty = run(['git', '-C', dir, 'diff-index', '--quiet', 'HEAD', '--']).code == 1
            return parseDescribe(d.out.trim() + (dirty ? '-dirty' : ''))
        } catch (Exception e) {
            return null
        }
    }

    private static Map run(List cmd) {
        def proc = cmd.execute()
        def out = new StringBuilder(), err = new StringBuilder()
        proc.consumeProcessOutput(out, err)
        proc.waitForOrKill(5000)
        return [code: proc.exitValue(), out: out.toString()]
    }

    static String parseDescribe(String s) {
        def m = s =~ /^v?(\d+\.\d+\.\d+[0-9A-Za-z.\-+]*?)-(\d+)-g([0-9a-f]+)(-dirty)?$/
        if (!m.matches()) return null
        def (tag, n, sha, dirty) = [m.group(1), m.group(2) as int, m.group(3), m.group(4)]
        if (n == 0 && !dirty) return tag
        return n == 0 ? "${tag}${dirty}".toString() : "${tag}-${n}-g${sha}${dirty ?: ''}".toString()
    }
}
