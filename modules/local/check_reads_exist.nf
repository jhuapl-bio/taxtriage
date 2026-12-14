process CHECK_GZIPPED_READS {
    tag "${meta.id}"
    label 'process_low'
    conda "bioconda::samtools=1.24"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0' :
        'biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0' }"

    input:
    tuple val(meta), path(fastq_files)
    val(minimum_reads_check)

    output:
    tuple val(meta), path("{emptyfile,minimum_reads_check}.txt"), optional: true, emit: check_result


    script:
    def file_list = (fastq_files instanceof List ? fastq_files : [fastq_files]).collect { "\"${it}\"" }.join(' ')

    """
    # One write only: the pipeline shell runs with noclobber (-C) and pipefail.
    # Short-circuit after ${minimum_reads_check} lines instead of decompressing the entire FASTQ,
    # explicitly guarding SIGPIPE (exit 141) when head closes the pipe early.
    echo 'Checking if FASTQ files contain at least ${minimum_reads_check} lines...'
    {
        for fq in ${file_list}; do
            if [[ "\$fq" == *.gz ]]; then
                n=\$( { gzip -dc "\$fq" || [ \$? -eq 141 ]; } | head -n ${minimum_reads_check} | wc -l )
            else
                n=\$( head -n ${minimum_reads_check} "\$fq" | wc -l )
            fi
            if [ "\$n" -ge ${minimum_reads_check} ]; then
                echo "\${fq} passed minimum_reads_check (${minimum_reads_check} lines)"
                break
            fi
        done
    } > minimum_reads_check.tmp
    if [ -s minimum_reads_check.tmp ]; then
        mv minimum_reads_check.tmp minimum_reads_check.txt
    else
        rm minimum_reads_check.tmp
        touch emptyfile.txt
    fi
    """

    stub:
    """
    echo "stub passed" > minimum_reads_check.txt
    """
}
