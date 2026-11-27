process KRAKEN2_KRAKEN2 {
    tag "$meta.id"
    label 'process_high'

    conda (params.enable_conda ? 'bioconda::kraken2=2.1.2 conda-forge::pigz=2.6' : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-5799ab18b5fc681e75923b2450abaa969907ec98:87fc08d11968d081f3e8a37131c1f1f6715b6542-0' :
        'biocontainers/mulled-v2-5799ab18b5fc681e75923b2450abaa969907ec98:87fc08d11968d081f3e8a37131c1f1f6715b6542-0' }"

    input:
    tuple val(meta), path(reads)
    path  db
    val save_output_fastqs
    val save_reads_assignment

    output:
    tuple val(meta), path('*classified*')     , optional:true, emit: classified_reads_fastq
    tuple val(meta), path('*unclassified*')   , optional:true, emit: unclassified_reads_fastq
    tuple val(meta), path('*classifiedreads*'), optional:true, emit: classified_reads_assignment
    tuple val(meta), path('*report.txt')                     , emit: report
    path "versions.yml"                                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // --paired only for genuine short-read pairs: exactly two input files and not
    // a long-read platform. Relying on meta.single_end alone sent --paired with a
    // single ONT FASTQ when the flag was wrong upstream.
    def read_list  = reads instanceof List ? reads : [reads]
    def long_read  = meta.platform in ['OXFORD', 'PACBIO']
    def is_paired  = !meta.single_end && !long_read && read_list.size() == 2
    def paired       = is_paired ? "--paired" : ""
    // get basename of the db
    def db_basename = db.getName()

    def classified   = !is_paired ? "${prefix}.${db_basename}.classified.fastq"   : "${prefix}.${db_basename}.classified#.fastq"
    def unclassified = !is_paired ? "${prefix}.${db_basename}.unclassified.fastq" : "${prefix}.${db_basename}.unclassified#.fastq"
    def classified_command = save_output_fastqs ? "--classified-out ${classified}" : ""
    def confidence = params.k2_confidence ? "--confidence ${params.k2_confidence}" : ""
    def unclassified_command = save_output_fastqs ? "--unclassified-out ${unclassified}" : ""
    def readclassification_command = save_reads_assignment ? "--output ${prefix}.kraken2.classifiedreads.txt" : ""
    def compress_reads_command = save_output_fastqs ? "pigz -p $task.cpus *.fastq" : ""
    def minimum_hit_groups = params.k2_minimum_hit_groups ? "--minimum-hit-groups ${params.k2_minimum_hit_groups}" : ""

    // Stream gzip-compressed inputs (.fastq.gz / .fa.gz) through pigz -dc FIFOs in
    // ${TMPDIR:-/tmp} rather than kraken2 --gzip-compressed so C++ single-threaded
    // zlib decompression does not starve Kraken2's OpenMP classification threads.
    // Plain uncompressed inputs (.fa / .fasta / .fna / .fastq) are passed directly.
    def is_gzipped = read_list.every { it.name.endsWith('.gz') }
    def read_args  = read_list.collect { "\"${it}\"" }.join(' ')

    if (is_gzipped) {
        """
        set -euo pipefail

        FIFO_DIR=""
        PIGZ_PIDS=()
        cleanup() {
            rc=\$?
            if [[ \${#PIGZ_PIDS[@]} -gt 0 ]]; then
                for pid in "\${PIGZ_PIDS[@]}"; do
                    kill "\$pid" 2>/dev/null || true
                done
            fi
            if [[ -n "\${FIFO_DIR}" ]]; then
                rm -rf "\${FIFO_DIR}" 2>/dev/null || true
            fi
            exit \$rc
        }
        trap cleanup EXIT

        READ_INPUTS=(${read_args})
        USE_FIFO=1
        for f in "\${READ_INPUTS[@]}"; do
            first_byte=\$(set +o pipefail; pigz -dc -p 1 "\$f" 2>/dev/null | head -c 1 | wc -c | tr -d ' ')
            if [[ "\${first_byte:-0}" -eq 0 ]]; then
                USE_FIFO=0
                break
            fi
        done

        if [[ "\$USE_FIFO" -eq 1 ]]; then
            FIFO_DIR=\$(mktemp -d "\${TMPDIR:-/tmp}/kraken2_fifo.XXXXXX")
            KR_INPUTS=()
            idx=0
            for f in "\${READ_INPUTS[@]}"; do
                base=\$(basename "\${f%.gz}")
                fifo="\${FIFO_DIR}/in_\${idx}_\${base}"
                mkfifo "\$fifo"
                ( exec pigz -dc -p 2 "\$f" > "\$fifo" ) &
                PIGZ_PIDS+=("\$!")
                KR_INPUTS+=("\$fifo")
                idx=\$((idx + 1))
            done

            kraken2 \\
                --db $db \\
                --threads $task.cpus \\
                --report ${prefix}.kraken2.report.txt \\
                $unclassified_command \\
                $classified_command \\
                $minimum_hit_groups \\
                $readclassification_command \\
                $paired $confidence \\
                $args \\
                "\${KR_INPUTS[@]}" > /dev/null

            for pid in "\${PIGZ_PIDS[@]}"; do
                wait "\$pid"
            done
            PIGZ_PIDS=()
            rm -rf "\$FIFO_DIR"
            FIFO_DIR=""
        else
            kraken2 \\
                --db $db \\
                --threads $task.cpus \\
                --report ${prefix}.kraken2.report.txt \\
                --gzip-compressed \\
                $unclassified_command \\
                $classified_command \\
                $minimum_hit_groups \\
                $readclassification_command \\
                $paired $confidence \\
                $args \\
                "\${READ_INPUTS[@]}" > /dev/null
        fi

        $compress_reads_command

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            kraken2: \$(echo \$(kraken2 --version 2>&1) | sed 's/^.*Kraken version //; s/ .*\$//')
            pigz: \$( pigz --version 2>&1 | sed 's/pigz //g' )
        END_VERSIONS
        """
    } else {
        """
        set -euo pipefail

        kraken2 \\
            --db $db \\
            --threads $task.cpus \\
            --report ${prefix}.kraken2.report.txt \\
            $unclassified_command \\
            $classified_command \\
            $minimum_hit_groups \\
            $readclassification_command \\
            $paired $confidence \\
            $args \\
            ${read_args} > /dev/null

        $compress_reads_command

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            kraken2: \$(echo \$(kraken2 --version 2>&1) | sed 's/^.*Kraken version //; s/ .*\$//')
            pigz: \$( pigz --version 2>&1 | sed 's/pigz //g' )
        END_VERSIONS
        """
    }
}