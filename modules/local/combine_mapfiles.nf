process COMBINE_MAPFILES {
    tag "$meta.id"
    label 'process_single'

    conda (params.enable_conda ? "conda-forge::python=3.8.3" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.3' :
        'jhuaplbio/taxtriage_confidence:2.3' }"

    input:
    tuple val(meta), path(gcfmaps), path(gcfids)

    output:
    tuple val(meta), path("*.combined.gcfmap.tsv"), path("*.combined.gcfids.txt"), optional: false, emit: mergefiles
    path "versions.yml" , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """


    cat ${gcfids} | sort | uniq > ${meta.id}.combined.gcfids.txt
    cat ${gcfmaps} | sort | uniq  > ${meta.id}.combined.gcfmap.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sort: \$(sort --version 2>/dev/null | head -n1 | grep -oE '[0-9.]+\$' || echo busybox)
    END_VERSIONS
    """
}
