# TaxTriage Python image: replaces both
#   jhuaplbio/reportlab-pdf:4.0.9        (docker/report/Dockerfile)
#   jhuaplbio/taxtriage_confidence:2.2   (docker/taxtriage_confidence/Dockerfile)
# Both used the same base, so this is the union of their pip packages, plus PyYAML
# (bin/report_admin.py reads a raw-YAML --report_config).
FROM quay.io/biocontainers/biopython:1.81

RUN python3 -m pip install --no-cache-dir \
        # alignment / confidence scoring (was taxtriage_confidence)
        pysam sourmash intervaltree tqdm \
        # FIPS-safe OpenSSL handling in match_paths.py / create_report.py
        cryptography pyOpenSSL \
        # PDF / report generation (was reportlab-pdf); pinned to the old image tag
        reportlab==4.0.9 \
        # shared data / plotting stack
        biopython pandas numpy scipy scikit-learn \
        matplotlib seaborn openpyxl tables regex \
        pyyaml \
    && python3 -c "import Bio, pysam, sourmash, intervaltree, reportlab, pandas, numpy, scipy, sklearn, matplotlib, seaborn, openpyxl, tables, regex, yaml, tqdm, OpenSSL"
