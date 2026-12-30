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
process DOWNLOAD_TAXDUMP {

    label 'process_single'

    conda (params.enable_conda ? "conda-forge::python=3.8.3" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://quay.io/jhuaplbio/taxtriage_confidence:2.3' :
        'jhuaplbio/taxtriage_confidence:2.3' }"

    output:
        path("names.dmp"), optional: false, emit: names
        path("nodes.dmp"), optional: false, emit: nodes
        // Only the declared files reach the next steps on cloud work directories, which
        // read the whole directory (.parent), so list everything that is used from it.
        path("merged.dmp"), optional: true, emit: merged
        path("host.dmp"), optional: true, emit: hosts    // potential hosts (bin/taxon_info.py)
        path("images.dmp"), optional: true, emit: images // organism pictures (bin/taxon_info.py)

    when:
    task.ext.when == null || task.ext.when

    script: // This script is bundled with the pipeline, in nf-core/taxtriage/bin/
    // new_taxdump = the same names/nodes plus host.dmp and more. Its lineage files
    // (about 2 GB unpacked) are not used and are left out.
    def url = 'https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/new_taxdump/new_taxdump.tar.gz'
    """
    wget $url --no-check-certificate -O taxdump.tar.gz
    tar -xvzf taxdump.tar.gz --exclude='*lineage.dmp'
    rm taxdump.tar.gz
    """
}
