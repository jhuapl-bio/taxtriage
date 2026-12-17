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
process ORGANISM_MERGE_REPORT {
    tag "$meta.id"
    label 'process_medium'
    publishDir "${params.outdir}/report", mode: 'copy'

    conda (params.enable_conda ? "bioconda::pysam" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.3' :
        'jhuaplbio/taxtriage_confidence:2.3' }"

    input:
    tuple val(meta), file(files_of_pathogens), file(distributions)
    val(missing_samples)
    // Simulated (meta.insilico) datasets are comparison inputs, not deliverables:
    // called with txt_only = true they emit the plain-text summary and nothing
    // else, so no .odr.pdf / .odr.xlsx is ever produced for synthetic samples.
    // Real samples pass false and get the full set.
    val(txt_only)
    // path(annotate_report)

    output:
        path "versions.yml"           , emit: versions
        path("*odr.txt")    , optional: true, emit: report
        path("*odr.pdf")    , optional: true, emit: pdf
        path("*.odr.xlsx")              , optional: true, emit: annot_xlsx

    when:
    task.ext.when == null || task.ext.when

    script: // This script is bundled with the pipeline, in nf-core/taxtriage/bin/

    def txt_only_flag = txt_only as boolean
    def output_txt = "${meta.id}.odr.txt"
    def output_pdf = "${meta.id}.odr.pdf"

    def output_annot_xlsx = "${meta.id}.odr.xlsx"
    def distribution_arg = distributions.name != "NO_FILE" ? " -d $distributions " : ""
    distribution_arg = ""
    def min_conf = params.min_conf || params.min_conf == 0 ? " -c $params.min_conf " : ""
    def missing_arg = ''
    if (missing_samples) {
        missing_arg = "-m \"${missing_samples.join(' ')}\""
    }
    def show_potentials = params.show_potentials ? " --show_potentials " : ""
    def show_commensals = params.show_commensals ? " --show_commensals " : ""
    def show_unidentified = params.show_unidentified ? " --show_unidentified " : ""
    def show_opportunistics = params.show_opportunistics ? " --show_opportunistic " : ""
    // def taxdump = taxdump.name != "NO_FILE" ? " --taxdump $taxdump " : ""
    def sort_alphabetical = params.sort_alphabetical ? " --sort_alphabetical " : ""
    def integrate_strain_table = params.integrate_strain_table ? " --show_strains_table " : ""
    def rank = params.rank ? " --rank $params.rank " : ""
    def no_subkey = params.no_subkey ? " --no_subkey " : ""
    // txt-only runs (simulated datasets) skip the PDF and XLSX renderers entirely —
    // the args are dropped rather than the files deleted afterwards, so create_report.py
    // never spends time building deliverables nobody wants.
    def pdf_arg  = txt_only_flag ? "" : "-o ${output_pdf}"
    def xlsx_arg = txt_only_flag ? "" : "--output_annot_xlsx ${output_annot_xlsx}"
    // removing the VF/AMR filed by removing --output_annot_xlsx , will address later
    // def annotate_report_arg = annotate_report.name != "NO_FILE_annotate_report" ? " --annotate_report ${annotate_report} " : " "

    """

    create_report.py -i $files_of_pathogens -u $output_txt  \\
        $pdf_arg \\
        $show_potentials \\
        $show_commensals \\
        $show_unidentified \\
        $show_opportunistics \\
        $distribution_arg \\
        $min_conf \\
        $missing_arg \\
        $sort_alphabetical \\
        $integrate_strain_table \\
        $rank \\
        $no_subkey \\
        $xlsx_arg \\

    cat <<-END_VERSIONS > versions.yml
        "${task.process}":
        awk: \$(awk --version 2>&1)
        pipeline_repo: "${workflow.repository}"
        pipeline_revision: "${workflow.revision ?: 'NA'}"
        pipeline_commit: "${workflow.commitId ?: 'NA'}"
        nextflow_version: "${nextflow.version}"
    END_VERSIONS

    """
}


