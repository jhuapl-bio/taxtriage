// Summary of the in-silico datasets a run made (--mode insilico, or --insilico_summary).
//
// One self-contained HTML page (plus the same as Markdown): every simulated / subsampled / spiked
// dataset with its counts and files, the simulated community of each source sample (the truth for
// any later run on those reads), the dilution / spike-in series, and the simulation settings. Also
// writes insilico_samplesheet.csv, which feeds the reads back into TaxTriage.
// Output only: nothing downstream reads it.
process INSILICO_SUMMARY {
    label 'process_low'

    conda (params.enable_conda ? "conda-forge::python=3.11" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.1' :
        'jhuaplbio/taxtriage_confidence:2.1' }"

    input:
    path(datasets)                              // insilico_datasets.tsv (one row per dataset)
    path(reads, stageAs: 'reads/?/*')           // the dataset FASTQs (sizes, read counts)
    path(manifests, stageAs: 'manifests/*')     // subsample / spike-in manifests
    path(truth, stageAs: 'truth/*')             // <sample>.sim_truth.tsv
    path(maps, stageAs: 'maps/?/*')             // merged accession maps (names, taxids)
    path(sim_params)                            // insilico_settings.json

    output:
    path("insilico_summary.html")             , emit: html
    path("insilico_summary.md")               , emit: md
    path("insilico_summary.communities.tsv")  , optional: true, emit: communities
    path("insilico_samplesheet.csv")          , emit: samplesheet
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // absolute (or s3://...) so the samplesheet works from any directory
    def outdir_hint = params.outdir ? file(params.outdir).toUriString() : 'results'
    """
    shopt -s nullglob
    insilico_summary.py \\
        --datasets ${datasets} \\
        --truth truth/* \\
        --manifests manifests/* \\
        --maps maps/*/* \\
        --reads reads \\
        --params ${sim_params} \\
        --outdir-hint '${outdir_hint}' \\
        -o insilico_summary

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """
}
