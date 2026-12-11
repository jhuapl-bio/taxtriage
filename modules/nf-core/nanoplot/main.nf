process NANOPLOT {
    tag "$meta.id"
    errorStrategy 'ignore'
    label 'process_low'

    conda (params.enable_conda ? 'bioconda::nanoplot=1.41.0' : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/nanoplot:1.42.0--pyhdfd78af_0' :
        'biocontainers/nanoplot:1.42.0--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(ontfile)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.png") , optional: true,  emit: png
    tuple val(meta), path("*.txt") , emit: txt
    tuple val(meta), path("*.log") , emit: log
    path  "versions.yml"           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def ont_name = ontfile.toString()
    def input_file = (ont_name ==~ /(?i).*\.(fastq|fq)(\.gz)?$/) ? "--fastq \"${ontfile}\"" :
        (ont_name ==~ /(?i).*\.txt(\.gz)?$/) ? "--summary \"${ontfile}\"" : ''
    """
    NanoPlot \\
        $args -p ${meta.id}_ \\
        -t $task.cpus \\
        $input_file
    cat <<-END_VERSIONS >| versions.yml
    "${task.process}":
        nanoplot: \$(echo \$(NanoPlot --version 2>&1) | sed 's/^.*NanoPlot //; s/ .*\$//')
    END_VERSIONS
    """
}
