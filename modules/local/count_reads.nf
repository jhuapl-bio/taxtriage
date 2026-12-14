process COUNT_READS {
    tag { meta instanceof Map ? meta.id : meta }
    label 'process_low'

    conda ( params.enable_conda ? "conda-forge::pigz=2.8" : null )
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.2' :
        'jhuaplbio/taxtriage_confidence:2.2' }"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*_count.txt"), emit: count

    script:
    def sample_id     = meta instanceof Map ? meta.id : meta
    def read_list     = reads instanceof List ? reads : [reads]
    def quoted_reads  = read_list.collect { "\"${it}\"" }.join(' ')
    def per_file_cpus = Math.min(4, Math.max(1, ((task.cpus ?: 1) / Math.max(1, read_list.size())) as int))

    """
    set -euo pipefail

    pids=()
    idx=0
    for f in ${quoted_reads}; do
        [[ -s "\$f" ]] || { echo "Missing or empty file: \$f" >&2; exit 1; }
        idx=\$(( idx + 1 ))
        (
            if [[ "\$f" == *.gz ]]; then
                # pigz when the image has it, otherwise plain gzip
                if command -v pigz >/dev/null 2>&1; then
                    lines=\$(pigz -dc -p ${per_file_cpus} "\$f" | wc -l)
                else
                    lines=\$(gzip -dc "\$f" | wc -l)
                fi
            else
                lines=\$(wc -l < "\$f")
            fi
            echo \$(( (lines + 3) / 4 )) > ".cnt.\${idx}.tmp"
        ) &
        pids+=( \$! )
    done

    for pid in \${pids[@]+"\"\${pids[@]}\""}; do
        wait "\$pid"
    done

    total=0
    i=1
    while [ "\$i" -le "\$idx" ]; do
        cnt=\$(cat ".cnt.\${i}.tmp")
        total=\$(( total + cnt ))
        rm -f ".cnt.\${i}.tmp"
        i=\$(( i + 1 ))
    done

    echo "\$total" > "${sample_id}_count.txt"
    """

    stub:
    def sample_id = meta instanceof Map ? meta.id : meta
    """
    echo "0" > "${sample_id}_count.txt"
    """
}
