process PIGZ_COMPRESS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pigz:2.8':
        'biocontainers/pigz:2.8' }"

    input:
    tuple val(meta), path(raw_file)

    output:
    tuple val(meta), path("*.gz", includeInputs: true), emit: archive
    path "versions.yml"                               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    # Note: needs --stdout for pigz to avoid the following issue:
    #   pigz: skipping: ${raw_file} is a symbolic link
    # Skip already-gzipped inputs (mixed paired-end edge case); includeInputs: true
    # ensures they are emitted alongside newly compressed mates.
    for f in $raw_file; do
        if [[ "\$f" == *.gz ]]; then
            continue
        fi
        pigz --processes $task.cpus --stdout --force ${args} "\$f" > "\${f}.gz"
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pigz:\$(echo \$(pigz --version 2>&1) | sed 's/^.*pigz\\w*//' )
    END_VERSIONS
    """

    stub:
    """
    for f in $raw_file; do
        if [[ "\$f" == *.gz ]]; then
            continue
        fi
        printf '@stub_read_1 desc=alpha_01\\nACGTGGTCAACCTTGGCCAAATTTGGGCCCATGCTAGCTAGTCGATCGTAGCTAGCTAGCATGCATGCTACGATCGATC\\n+\\n0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789ABCDEFG\\n@stub_read_2 desc=beta_02\\nTGCAACGTCTAGGCATTCGGAATTCCGGATCGTAGCTAGGCCTTAAGGCCTTAAGCGATCGATTCGGAATTCCGGAATT\\n+\\nzyxwvutsrqponmlkjihgfedcbaZYXWVUTSRQPONMLKJIHGFEDCBA9876543210zyxwvutsrqponmlkj\\n' | gzip -c > "\${f}.gz"
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pigz: 2.8
    END_VERSIONS
    """
}
