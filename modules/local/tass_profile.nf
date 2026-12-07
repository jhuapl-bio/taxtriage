// EXPERIMENTAL: TASS feature profiles from the in-silico datasets (--tass_profile).
//
// Every simulated dataset's match_paths JSON is turned into a profile TSV: one row per organism node
// with the inputs TASS is built from, the stored TASS, coverage, ANI neighbours and a truth label
// (simulated community / spike-in sheet). From those it suggests weights for a sample type without
// HMP data ('unknown|<platform>', bin/tass_profile.py fit) and builds the TASS Weight Lab page
// (assets/tass_weight_lab.html) where the weights can be explored and exported as a --thresholds_json.
// Nothing here feeds back into the run: the profiles, the suggestion and the lab are outputs only.
process TASS_PROFILE {
    label 'process_low'

    conda (params.enable_conda ? "bioconda::pysam conda-forge::numpy conda-forge::scipy" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.1' :
        'jhuaplbio/taxtriage_confidence:2.1' }"

    input:
    path(jsons, stageAs: 'jsons/*')
    path(manifests, stageAs: 'manifests/*')
    path(truth, stageAs: 'truth/*')
    path(lab_template)
    path(d3)

    output:
    path("tass_profiles/*.tsv")         , optional: true, emit: profiles
    path("tass_profile_suggested.json") , optional: true, emit: suggested
    path("tass_weight_lab.html")        , optional: true, emit: lab
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def d3_arg = d3.name.startsWith('NO_FILE') ? ' --cdn ' : " --d3 ${d3} "
    """
    tass_profile.py extract --json-dir jsons --manifest-dir manifests --sim-dir truth -o tass_profiles

    if ls tass_profiles/*.tass_profile.tsv >/dev/null 2>&1; then
        # suggestion for sample types without HMP data, one per platform (skipped when nothing is labelled)
        tass_profile.py fit tass_profiles/*.tass_profile.tsv --by-platform --sampletype unknown \\
            -o tass_profile_suggested.json || echo "[tass_profile] no suggestion: not enough labelled calls"
        SUGG=""
        [ -s tass_profile_suggested.json ] && SUGG="--suggested tass_profile_suggested.json"
        tass_profile.py lab tass_profiles/*.tass_profile.tsv \$SUGG --template ${lab_template} ${d3_arg} -o tass_weight_lab.html
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
        tass_profile: experimental
    END_VERSIONS
    """
}
