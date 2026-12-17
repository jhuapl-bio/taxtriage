// ##############################################################################################
// # Copyright 2022 The Johns Hopkins University Applied Physics Laboratory LLC
// # All rights reserved.
// # Permission is hereby granted, free of charge, to any person obtaining a copy of this
// # software and associated documentation files (the "Software"), to deal in the Software
// # without restriction, including without limitation the rights to use, copy, modify,
// # merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
// # permit persons to whom the Software is furnished to do so.
// #
// # THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
// # INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
// # PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
// # LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
// # TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE
// # OR OTHER DEALINGS IN THE SOFTWARE.
// #

//
// Normalise a user-supplied alignment file (BAM / CRAM / SAM) so it matches what
// the rest of the pipeline expects from ALIGNMENT:
//   * converted to BAM (CRAM/SAM inputs are decoded; CRAM needs --reference)
//   * coordinate sorted (skipped when the header already says SO:coordinate)
//   * CSI indexed (same index flavour SAMTOOLS_INDEX produces with `-c`)
//   * optionally MAPQ filtered, matching the aligner-side --minmapq behaviour
// Also reports the number of primary reads, which stands in for COUNT_READS since
// no FASTQ ever exists for these samples.
//
process PREPARE_BAM {
    tag "$meta.id"
    label 'process_medium'

    conda (params.enable_conda ? "bioconda::samtools=1.24" : null)
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0' :
        'biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:ad4c240457048f1d3cc0bd8c8fa39bf27d222eb7-0' }"

    input:
    tuple val(meta), path(alignment)
    path(reference)

    output:
    tuple val(meta), path("*.prepared.bam"), path("*.prepared.bam.csi"), emit: bam
    tuple val(meta), path("*.readcount.txt")                           , emit: count
    path "versions.yml"                                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    // Only filter when the user actually asked for it; params.minmapq defaults to 5
    // for the aligner but a pre-aligned BAM should be taken as given unless
    // --bam_minmapq is set explicitly.
    def mapq    = params.bam_minmapq ? " -q ${params.bam_minmapq} " : ""
    def ref_arg = (reference && reference.name != 'NO_FILE') ? " --reference ${reference} " : ""

    """
    set -euo pipefail

    IN="${alignment}"
    OUT="${prefix}.prepared.bam"

    # CRAM without --cram_reference: HTSlib >= 1.22 no longer falls back to EBI's reference
    # server by default, so restore that fallback (what samtools <= 1.21 did) unless the
    # environment already sets REF_PATH (e.g. a local ref-cache for offline sites).
    if [ -z "${ref_arg.trim()}" ] && [ -z "\${REF_PATH:-}" ]; then
        export REF_PATH="https://www.ebi.ac.uk/ena/cram/md5/%s"
    fi
    IDX="${prefix}.prepared.bam.csi"

    sort_order=\$(samtools view -H ${ref_arg} "\${IN}" | awk -F'\\t' '/^@HD\\t/ && !seen { seen = 1; for (i = 2; i <= NF; i++) if (substr(\$i, 1, 3) == "SO:") print substr(\$i, 4) }')

    is_bam=false
    case "\${IN}" in
        *.bam|*.BAM) is_bam=true ;;
    esac

    if [ "\${sort_order:-unknown}" != "coordinate" ]; then
        echo "Sort order of ${alignment} is '\${sort_order:-unknown}'; coordinate sorting."
        if [ -n "${mapq}" ] || [ -n "${ref_arg}" ] || [ "\${is_bam}" != "true" ]; then
            samtools view ${ref_arg} -@ 2 ${mapq} -u -h "\${IN}" \\
                | samtools sort -@ ${task.cpus} $args --write-index -o "\${OUT}##idx##\${IDX}" -
        else
            samtools sort -@ ${task.cpus} $args --write-index -o "\${OUT}##idx##\${IDX}" "\${IN}"
        fi
    elif [ -n "${mapq}" ] || [ "\${is_bam}" != "true" ]; then
        samtools view ${ref_arg} -@ ${task.cpus} ${mapq} -b -h --write-index -o "\${OUT}##idx##\${IDX}" "\${IN}"
    else
        ln -sf "\$(readlink -f "\${IN}")" "\${OUT}"
        samtools index -c -@ ${task.cpus} "\${OUT}"
    fi

    # Primary, non-supplementary reads — the closest analogue to the FASTQ read
    # count that COUNT_READS provides for read-based samples.
    samtools view -@ ${task.cpus} -c -F 0x900 "\${OUT}" >| "${prefix}.readcount.txt"

    cat <<-END_VERSIONS >| versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.prepared.bam
    touch ${prefix}.prepared.bam.csi
    echo 0 > ${prefix}.readcount.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//' )
    END_VERSIONS
    """
}
