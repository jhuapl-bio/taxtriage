process GENERATE_SAMPLESHEET {
    tag "generate_temp_samplesheet"
    label 'process_single'
    conda (params.enable_conda ? "conda-forge::python=3.8.3" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.3' :
        'jhuaplbio/taxtriage_confidence:2.3' }"

    input:
    val(meta) // a map with all fields

    output:
    path 'temp_samplesheet.csv', emit: csv
    path "versions.yml", emit: versions

    script:
    def sampleName = meta.sampleName ?: 'sample'
    def platform   = meta.platform ?: 'ILLUMINA'
    def fastq_1    = meta.fastq_1    ?: ''
    def fastq_2    = meta.fastq_2    ?: ''
    def bam        = meta.bam        ?: ''
    def seq_sum    = meta.seq_summary ?: ''
    def trim       = meta.trim       ?: 'false'
    def type       = meta.type       ?: 'UNKNOWN'

    """
    echo "sample,platform,fastq_1,fastq_2,bam,sequencing_summary,trim,type" > temp_samplesheet.csv
    echo "${sampleName},${platform},${fastq_1},${fastq_2},${bam},${seq_sum},${trim},${type}" >> temp_samplesheet.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS

    """
}
