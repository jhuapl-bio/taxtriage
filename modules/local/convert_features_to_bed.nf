process FEATURES_TO_BED {
    tag "$meta.id"
    label 'process_low'

    conda (params.enable_conda ? "conda-forge::gawk" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.3' :
        'jhuaplbio/taxtriage_confidence:2.3' }"

    input:
    tuple val(meta), path(features)

    output:
    tuple val(meta),  path("*.features.bed"), optional: false, emit: bed
    path "versions.yml"                               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    awk -F '\t' '\$1 == "CDS" && \$8 < \$9 { print \$7"\t"\$8"\t"\$9"\t"\$14 }' \\
        ${features} > ${meta.id}.features.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        awk: \$(awk --version 2>/dev/null | sed -n '1s/^GNU Awk //; 1s/,.*//; 1p' | grep . || echo busybox)
    END_VERSIONS
    """
}
