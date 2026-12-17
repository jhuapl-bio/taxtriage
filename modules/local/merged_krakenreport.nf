process MERGEDKRAKENREPORT {
    label 'process_medium'
    tag 'MergeKrakenReportsAllSamples'

    conda (params.enable_conda ? "conda-forge::python=3.8.3" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.3' :
        'jhuaplbio/taxtriage_confidence:2.3' }"


    input:
    file reports

    output:
    path("*krakenreport*.merged_mqc.tsv"), optional:false, emit: krakenreport

    script:

    """
    merge_tsvs.py \\
        -o ./krakenreport.merged_mqc.tsv \\
        -i $reports

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python3: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """
}
