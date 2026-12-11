#!/usr/bin/env python

##############################################################################################
# Copyright 2022 The Johns Hopkins University Applied Physics Laboratory LLC
# All rights reserved.
# Permission is hereby granted, free of charge, to any person obtaining a copy of this
# software and associated documentation files (the "Software"), to deal in the Software
# without restriction, including without limitation the rights to use, copy, modify,
# merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
# permit persons to whom the Software is furnished to do so.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
# INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
# PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
# LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
# TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE
# OR OTHER DEALINGS IN THE SOFTWARE.
#

"""Provide a command line tool to validate and transform tabular samplesheets."""

import os
import argparse
import csv
import logging
import sys
from collections import Counter
from pathlib import Path
import gzip
import re

logger = logging.getLogger()


# ── SRA/ENA accessions ──────────────────────────────────────────────────────
# fastq_1 may hold an accession instead of a path. Those rows skip file-format
# validation here; input_check.nf detects them with the same patterns and routes
# them through SRA_RESOLVE / SRA_FETCH_* before anything downstream sees them.
# Anything containing a path separator or a dot is a path, never an accession,
# so a local file named "SRR123456.fastq.gz" still resolves normally.
_ACCESSION_RE = re.compile(
    r"^(?:(?:SRR|ERR|DRR|SRX|ERX|DRX|SRS|ERS|DRS|SRP|ERP|DRP)\d{5,}"
    r"|SAM(?:N|EA|EG|D)\d+"
    r"|PRJ(?:NA|EB|EA|DA|DB)\d+)$",
    re.IGNORECASE,
)


def is_accession(value):
    """Return True when *value* looks like an SRA/ENA accession rather than a path."""
    if not value:
        return False
    value = value.strip()
    if any(c in value for c in "/\\.;"):
        return False
    return bool(_ACCESSION_RE.match(value))


# ── Sequencing platform ─────────────────────────────────────────────────────
# Downstream steps only understand the canonical values ILLUMINA, OXFORD and
# PACBIO (e.g. `meta.platform == 'OXFORD'` filters in workflows/taxtriage.nf).
# Any other value used to pass through silently, match none of those filters,
# and drop every sample, leaving MultiQC to fail with no useful message.
# Common aliases are mapped to the canonical value here; anything else is a
# hard error. Keys are compared after upper-casing and stripping everything
# that is not a letter or digit, so "Oxford Nanopore", "oxford-nanopore" and
# "OXFORD_NANOPORE" all match "OXFORDNANOPORE".
# Keep in sync with PLATFORM_ALIASES in lib/WorkflowTaxtriage.groovy.
CANONICAL_PLATFORMS = ("ILLUMINA", "OXFORD", "PACBIO")
PLATFORM_ALIASES = {
    # Illumina
    "ILLUMINA": "ILLUMINA",
    "ILMN": "ILLUMINA",
    "MISEQ": "ILLUMINA",
    "NEXTSEQ": "ILLUMINA",
    "NOVASEQ": "ILLUMINA",
    "HISEQ": "ILLUMINA",
    "ISEQ": "ILLUMINA",
    # Oxford Nanopore
    "OXFORD": "OXFORD",
    "ONT": "OXFORD",
    "NANOPORE": "OXFORD",
    "OXFORDNANOPORE": "OXFORD",
    "OXFORDNANOPORETECHNOLOGIES": "OXFORD",
    "MINION": "OXFORD",
    "GRIDION": "OXFORD",
    "PROMETHION": "OXFORD",
    "FLONGLE": "OXFORD",
    # PacBio
    "PACBIO": "PACBIO",
    "PB": "PACBIO",
    "PACBIOSMRT": "PACBIO",
    "PACIFICBIOSCIENCES": "PACBIO",
    "HIFI": "PACBIO",
    "SEQUEL": "PACBIO",
    "REVIO": "PACBIO",
}


def normalize_platform(value):
    """Map a platform name or alias to ILLUMINA / OXFORD / PACBIO.

    Returns "" for a blank value (the pipeline then defaults to ILLUMINA) and
    None when the value is not a recognised platform.
    """
    if value is None or not str(value).strip():
        return ""
    key = re.sub(r"[^A-Z0-9]", "", str(value).upper())
    return PLATFORM_ALIASES.get(key)


def platform_help():
    """Human-readable list of accepted platform values, for error messages."""
    lines = []
    for canonical in CANONICAL_PLATFORMS:
        aliases = sorted(k for k, v in PLATFORM_ALIASES.items() if v == canonical and k != canonical)
        lines.append(f"  {canonical:<9} (also accepted: {', '.join(aliases)})")
    return "\n".join(lines)


class RowChecker:
    """
    Define a service that can validate and transform each given row.

    Attributes:
        modified (list): A list of dicts, where each dict corresponds to a previously
            validated and transformed row. The order of rows is maintained.

    """

    VALID_FORMATS = (
        ".fq.gz",
        ".fastq.gz",
        ".fastq.clean.gz",
        ".fq.clean.gz",
        ".fastq",
        ".fq",
        # FASTA formats — these inputs skip QC steps (fastp, fastqc, trimming, host removal)
        ".fa",
        ".fasta",
        ".fna",
        ".fa.gz",
        ".fasta.gz",
        ".fna.gz",
    )

    FASTA_FORMATS = (
        ".fa",
        ".fasta",
        ".fna",
        ".fa.gz",
        ".fasta.gz",
        ".fna.gz",
    )

    # Pre-aligned inputs.  Samples supplying one of these in the `bam` column
    # skip every upfront step (QC, trimming, host removal, classifier, reference
    # download) and go straight to coverage stats + match_paths.py.
    BAM_FORMATS = (
        ".bam",
        ".cram",
        ".sam",
    )

    def __init__(
        self,
        sample_col="sample",
        first_col="fastq_1",
        second_col="fastq_2",
        single_col="single_end",
        dir_col="directory",
        needscompressing="needscompressing",
        bam_col="bam",
        **kwargs,
    ):
        """
        Initialize the row checker with the expected column names.

        Args:
            sample_col (str): The name of the column that contains the sample name
                (default "sample").
            first_col (str): The name of the column that contains the first (or only)
                FASTQ file path (default "fastq_1").
            second_col (str): The name of the column that contains the second (if any)
                FASTQ file path (default "fastq_2").
            single_col (str): The name of the new column that will be inserted and
                records whether the sample contains single- or paired-end sequencing
                reads (default "single_end").
            dir_col (str): The name of the new column that will be inserted and
                records whether the sample is a directory of fastq files or not.

        """
        super().__init__(**kwargs)
        self._sample_col = sample_col
        self._first_col = first_col
        self._second_col = second_col
        self._dir_col = dir_col
        self._single_col = single_col
        self._needscompressing = needscompressing
        self._bam_col = bam_col
        self._seen = set()
        self.modified = []

    def validate_and_transform(self, row):
        """
        Perform all validations on the given row and insert the read pairing status.

        Args:
            row (dict): A mapping from column headers (keys) to elements of that row
                (values).

        """
        self._validate_sample(row)
        self._validate_reference_columns(row)

        # ── Pre-aligned (BAM/CRAM) input ──────────────────────────────────────
        # When the `bam` column is populated the sample bypasses every upfront
        # read-processing step.  fastq_1 is optional (and ignored) for these rows.
        if self._validate_bam(row):
            # pre-aligned input is never an SRA/ENA accession
            row['is_sra'] = False
            for key in row:
                if isinstance(row[key], str):
                    row[key] = row[key].strip()
            self.modified.append(row)
            return

        # ── Multi-file support ────────────────────────────────────────────────
        # fastq_1 may contain multiple file paths separated by ';', e.g.:
        #   reads1.fa;reads2.fa;reads3.fa
        # Each path is validated individually.  All paths must be the same type
        # (all FASTA or all FASTQ); mixing raises an error.
        # The normalised ';'-joined string is written back to the field so that
        # downstream parsing in input_check.nf just needs to split on ';'.
        # ─────────────────────────────────────────────────────────────────────
        raw_value = row.get(self._first_col, '') or ''
        raw_paths = [p.strip() for p in raw_value.split(';') if p.strip()]
        is_multi = len(raw_paths) > 1

        # ── SRA/ENA accession ─────────────────────────────────────────────────
        # No file exists yet, so every path-based check is skipped. single_end is
        # left unset here on purpose: the real answer comes from ENA's file
        # listing (or fasterq-dump's output) once the run has been resolved.
        if not is_multi and raw_paths and is_accession(raw_paths[0]):
            row[self._first_col] = raw_paths[0].strip()
            row['is_sra'] = True
            row['is_fasta'] = False
            row[self._dir_col] = False
            row[self._single_col] = True
            row[self._needscompressing] = None
            if row.get(self._second_col):
                logger.warning(
                    "fastq_2 is ignored for accession '%s' — paired-end layout is "
                    "detected from the archive.", raw_paths[0]
                )
                row[self._second_col] = None
            self._seen.add((row[self._sample_col], row[self._first_col]))

        # Single path with no recognised extension → directory (ONT/ARTIC mode)
        elif (not is_multi and raw_paths
                and not any(raw_paths[0].endswith(ext) for ext in self.VALID_FORMATS)):
            row[self._single_col] = True
            row[self._dir_col] = True
            row['is_fasta'] = False
            row[self._needscompressing] = None
            self._seen.add((row[self._sample_col], row[self._first_col]))

        elif raw_paths and all(any(p.endswith(ext) for ext in self.FASTA_FORMATS)
                               for p in raw_paths):
            # One or more FASTA files
            row[self._single_col] = True
            row[self._dir_col] = False
            row['is_fasta'] = True
            row[self._needscompressing] = None
            # FASTA inputs are always single-end; ignore fastq_2 if present
            if row.get(self._second_col):
                row[self._second_col] = None
            row[self._first_col] = ';'.join(raw_paths)
            self._seen.add((row[self._sample_col], row[self._first_col]))

        elif raw_paths and any(any(p.endswith(ext) for ext in self.FASTA_FORMATS)
                               for p in raw_paths):
            # Mixed FASTA + FASTQ → not supported
            raise AssertionError(
                f"fastq_1 contains a mix of FASTA and FASTQ files, which is not "
                f"supported: {raw_value}"
            )

        else:
            # All FASTQ (single or multiple files)
            row[self._single_col] = True
            row[self._dir_col] = False
            row['is_fasta'] = False
            if is_multi:
                # Multiple FASTQ files → validate each path individually.
                # Force single_end and clear fastq_2 (pairing with a 2nd column
                # is ambiguous when fastq_1 already contains multiple files).
                needs_compress = False
                for p in raw_paths:
                    result = self._validate_fastq_format(p)
                    if result:
                        needs_compress = True
                row[self._needscompressing] = True if needs_compress else None
                row[self._first_col] = ';'.join(raw_paths)
                if row.get(self._second_col):
                    row[self._second_col] = None
            else:
                # Single FASTQ file — existing single/paired-end logic
                self._validate_first(row)
                self._validate_second(row)
                self._validate_pair(row)
            self._seen.add((row[self._sample_col], row[self._first_col]))
        # Every non-accession branch above leaves is_sra unset
        row.setdefault('is_sra', False)
        # for each attribute in row, strip spaces on either side
        for key in row:
            if isinstance(row[key], str):
                row[key] = row[key].strip()
                # if row[key] == 'trim':
                # uppercase the trim value
                # row[key] = row[key].upper()
        self.modified.append(row)

    # ── Per-sample reference / mask columns (all optional) ────────────────────
    # fasta               alignment reference for THIS row only (replaces
    #                     --reference_fasta for it). One FASTA, .gz allowed.
    # mask_fasta          masked copy of the reference(s): masked bases are not
    #                     scored for this row (post-alignment, match_paths.py).
    # mask_bed            BED of regions to ignore (exclude) or to score (target).
    #                     mask_fasta / mask_bed accept several ';'-separated files.
    # mask_mode           exclude | target          (default: --mask_mode)
    # mask_fasta_case     hard | soft | both        (default: --mask_fasta_case)
    # mask_penalty_power  float >= 0                (default: --mask_penalty_power)
    # See docs/samplesheet.md "Per-sample references and masks".
    BED_FORMATS = (".bed", ".bed.gz")
    HOP_FORMATS = (".csv", ".tsv", ".txt", ".xlsx", ".csv.gz", ".tsv.gz", ".txt.gz")

    def _validate_reference_columns(self, row):
        sample = row.get(self._sample_col, '')

        def paths(col):
            return [p.strip() for p in (row.get(col) or '').split(';') if p.strip()]

        fa = paths('fasta')
        if fa:
            assert len(fa) == 1, (
                f"Sample '{sample}': the fasta column takes ONE reference FASTA "
                f"(concatenate several into one file): {row.get('fasta')}")
            assert any(fa[0].lower().endswith(ext) for ext in self.FASTA_FORMATS), (
                f"Sample '{sample}': fasta must end with one of {', '.join(self.FASTA_FORMATS)}: {fa[0]}")
            row['fasta'] = fa[0]
        for p in paths('mask_fasta'):
            assert any(p.lower().endswith(ext) for ext in self.FASTA_FORMATS), (
                f"Sample '{sample}': mask_fasta must end with one of {', '.join(self.FASTA_FORMATS)}: {p}")
        for p in paths('mask_bed'):
            assert any(p.lower().endswith(ext) for ext in self.BED_FORMATS), (
                f"Sample '{sample}': mask_bed must end with .bed or .bed.gz: {p}")
        if 'mask_fasta' in row:
            row['mask_fasta'] = ';'.join(paths('mask_fasta'))
        if 'mask_bed' in row:
            row['mask_bed'] = ';'.join(paths('mask_bed'))
        mode = (row.get('mask_mode') or '').strip().lower()
        if mode:
            assert mode in ('exclude', 'target'), (
                f"Sample '{sample}': mask_mode must be 'exclude' or 'target', got '{row.get('mask_mode')}'")
            assert mode != 'target' or paths('mask_bed'), (
                f"Sample '{sample}': mask_mode 'target' needs the regions to score in mask_bed")
            row['mask_mode'] = mode
        case = (row.get('mask_fasta_case') or '').strip().lower()
        if case:
            assert case in ('hard', 'soft', 'both'), (
                f"Sample '{sample}': mask_fasta_case must be hard, soft or both, got '{row.get('mask_fasta_case')}'")
            row['mask_fasta_case'] = case
        pen = (row.get('mask_penalty_power') or '').strip()
        if pen:
            try:
                assert float(pen) >= 0
            except (ValueError, AssertionError):
                raise AssertionError(
                    f"Sample '{sample}': mask_penalty_power must be a number >= 0, got '{pen}'")
        # index_hopping: this row's Illumina index-hopping table(s) (bcl-convert
        # Index_Hopping_Counts as CSV / TSV / XLSX; ';'-separated); overrides
        # --index_hopping. index_sample_id: the row's SampleID in that table when
        # it is not the `sample` name. See docs/index-hopping.md.
        hop = paths('index_hopping')
        for p in hop:
            assert any(p.lower().endswith(ext) for ext in self.HOP_FORMATS), (
                f"Sample '{sample}': index_hopping must end with one of "
                f"{', '.join(self.HOP_FORMATS)}: {p}")
        if 'index_hopping' in row:
            row['index_hopping'] = ';'.join(hop)
        if 'index_sample_id' in row:
            row['index_sample_id'] = (row.get('index_sample_id') or '').strip()

    def _validate_bam(self, row):
        """Handle a pre-aligned row.

        Returns True when the row carries a BAM/CRAM/SAM file (in which case all
        FASTQ validation is skipped), False otherwise.
        """
        bam_value = (row.get(self._bam_col) or '').strip()
        row['is_bam'] = False
        if not bam_value:
            return False

        assert any(bam_value.lower().endswith(ext) for ext in self.BAM_FORMATS), (
            f"The alignment file has an unrecognized extension: {bam_value}\n"
            f"It should be one of: {', '.join(self.BAM_FORMATS)}"
        )
        row[self._bam_col] = bam_value
        row['is_bam'] = True
        row['is_fasta'] = False
        row[self._single_col] = True
        row[self._dir_col] = False
        row[self._needscompressing] = None
        # fastq columns are meaningless for pre-aligned input
        row[self._first_col] = ''
        if self._second_col in row:
            row[self._second_col] = None
        # trimming never applies to an already-aligned file
        row['trim'] = 'false'
        self._seen.add((row[self._sample_col], bam_value))
        return True

    def _validate_sample(self, row):
        """Assert that the sample name exists and convert spaces to underscores."""
        assert len(row[self._sample_col]) > 0, "Sample input is required."
        # Sanitize samples slightly.
        row[self._dir_col] = False
        row[self._sample_col] = row[self._sample_col].replace(" ", "_")
        for char in ['/', '\\', ':', '*', '?', '"', '<', '>', '|', '(', ')', '[', ']', '{', '}', '#', '%', '&', '+', '!', '@', '$', '^', '`', '~', ';', ',']:
            row[self._sample_col] = row[self._sample_col].replace(char, "")
    def compress_fastq(self,  fastqfile):
        # use gzip to compress the fastq file
        gzipfile = fastqfile + ".gz"
        with open(fastqfile, 'rb') as f_in:
            with gzip.open(gzipfile, 'wb') as f_out:
                f_out.writelines(f_in)
            f_out.close()
        f_in.close()
        return

    def _validate_first(self, row):
        """Assert that the first FASTQ entry is non-empty and has the right format."""
        assert len(row[self._first_col]) > 0, "At least the first FASTQ file is required."
        row[self._needscompressing] = self._validate_fastq_format(row[self._first_col])
        return row

    def _validate_second(self, row):
        """Assert that the second FASTQ entry has the right format if it exists."""

        if self._second_col not in row:
            row[self._second_col] = None
        if row[self._second_col] and len(row[self._second_col]) > 0:
            row[self._needscompressing] = self._validate_fastq_format(row[self._second_col])
        return row

    def _validate_pair(self, row):
        """Assert that read pairs have the same file extension. Report pair status."""
        if row[self._first_col] and row[self._second_col]:
            row[self._single_col] = False
            assert (
                Path(
                    row[self._first_col]).suffixes[-2:] == Path(row[self._second_col]).suffixes[-2:]
            ), "FASTQ pairs must have the same file extensions."
        else:
            row[self._single_col] = True
        return row

    def _validate_fastq_format(self, filename):
        """Assert that a given filename has one of the expected FASTQ extensions."""
        assert any(filename.endswith(extension) for extension in self.VALID_FORMATS), (
            f"The FASTQ file has an unrecognized extension: {filename}\n"
            f"It should be one of: {', '.join(self.VALID_FORMATS)}"
        )

        if filename.endswith('.gz'):
            return None
        elif filename.endswith('.fastq') or filename.endswith('.fq'):
            return True
        else:
            raise ValueError("The fastq file must be compressed with gzip and in fq or fastq format.")

    def validate_unique_samples(self):
        """
        Assert that the combination of sample name and FASTQ filename is unique.

        In addition to the validation, also rename the sample if more than one sample,
        FASTQ file combination exists.

        """
        assert len(self._seen) == len(
            self.modified), "The pair of sample name and FASTQ must be unique."
        if len({pair[0] for pair in self._seen}) < len(self._seen):
            counts = Counter(pair[0] for pair in self._seen)
            seen = Counter()
            for row in self.modified:
                sample = row[self._sample_col]
                seen[sample] += 1
                if counts[sample] > 1:
                    row[self._sample_col] = f"{sample}_T{seen[sample]}"


def sniff_format(handle):
    """
    Detect the tabular format.

    Args:
        handle (text file): A handle to a `text file`_ object. The read position is
        expected to be at the beginning (index 0).

    Returns:
        csv.Dialect: The detected tabular format.

    .. _text file:
        https://docs.python.org/3/glossary.html#term-text-file

    """
    header = handle.readline().rstrip()
    # header = f"{header},single_end,directory"
    # peek = handle.read(2048)
    sniffer = csv.Sniffer()
    if not sniffer.has_header(header):
        logger.critical(
            f"The given sample sheet does not appear to contain a header.")
        # sys.exit(1)
    dialect = sniffer.sniff(header)
    handle.seek(0)
    return dialect


# Columns that belong to the pipeline infrastructure, not sample metadata
_PIPELINE_COLS = {"fastq_1", "fastq_2", "platform", "type", "molecule", "sequencing_summary", "negative", "trim", "positive", "background",
                  "single_end", "directory", "needscompressing", "is_fasta", "is_sra", "minimap2_preset", "flye_preset",
                  "bam", "is_bam",
                  # per-sample reference / mask columns (see _validate_reference_columns)
                  "fasta", "mask_fasta", "mask_bed", "mask_mode", "mask_fasta_case", "mask_penalty_power",
                  # Illumina index hopping (see _validate_reference_columns)
                  "index_hopping", "index_sample_id"}

VALID_FLYE_PRESETS = ("nano-raw", "nano-corr", "nano-hq", "pacbio-raw", "pacbio-corr", "pacbio-hifi")


def normalize_flye_preset(value):
    """Normalize an optional samplesheet flye_preset value.

    Returns '' when blank, the canonical bare preset name when valid (stripping
    optional leading '--'), or None when unrecognised.
    """
    if value is None:
        return ""
    raw = str(value).strip()
    if not raw:
        return ""
    raw_l = raw.lower()
    if raw_l.startswith("--"):
        bare = raw_l[2:]
    elif raw_l.startswith("-"):
        bare = raw_l[1:]
    else:
        bare = raw_l
    return bare if bare in VALID_FLYE_PRESETS else None


def check_samplesheet(file_in, file_out, file_meta=None):
    """
    Check that the tabular samplesheet has the structure expected by nf-core pipelines.

    Validate the general shape of the table, expected columns, and each row. Also add
    an additional column which records whether one or two FASTQ reads were found.

    Args:
        file_in (pathlib.Path): The given tabular samplesheet. The format can be either
            CSV, TSV, or any other format automatically recognized by ``csv.Sniffer``.
        file_out (pathlib.Path): Where the validated and transformed samplesheet should
            be created; always in CSV format.

    Example:
        This function checks that the samplesheet follows the following structure,
        see also the `viral recon samplesheet`_::

            sample,fastq_1,fastq_2
            SAMPLE_PE,SAMPLE_PE_RUN1_1.fastq.gz,SAMPLE_PE_RUN1_2.fastq.gz
            SAMPLE_PE,SAMPLE_PE_RUN2_1.fastq.gz,SAMPLE_PE_RUN2_2.fastq.gz
            SAMPLE_SE,SAMPLE_SE_RUN1_1.fastq.gz,



    """
    # `sample` is always required; the read source may be either fastq_1 or bam.
    required_columns = {"sample"}
    # See https://docs.python.org/3.9/library/csv.html#id3 to read up on `newline=""`.
    with file_in.open(newline="", encoding='utf-8-sig') as in_handle:
        reader = csv.DictReader(in_handle, dialect=sniff_format(in_handle))
        # Validate the existence of the expected header columns.
        if not required_columns.issubset(reader.fieldnames):
            logger.critical(
                f"The sample sheet **must** contain the column headers: {', '.join(required_columns)}.")
            sys.exit(1)
        if "fastq_1" not in reader.fieldnames and "bam" not in reader.fieldnames:
            logger.critical(
                "The sample sheet **must** contain either a 'fastq_1' or a 'bam' column.")
            sys.exit(1)
        # Validate each row.
        checker = RowChecker()
        platform_errors = []
        flye_preset_errors = []
        for i, row in enumerate(reader):
            # Platform is checked across ALL rows first so a sheet with several
            # bad values reports every one of them in a single error.
            if "platform" in row:
                raw_platform = row.get("platform")
                canonical = normalize_platform(raw_platform)
                if canonical is None:
                    platform_errors.append(
                        f"  line {i + 2}: sample '{(row.get('sample') or '').strip()}' "
                        f"has platform '{(raw_platform or '').strip()}'"
                    )
                else:
                    if canonical and canonical != (raw_platform or "").strip():
                        logger.info(
                            "Line %d: platform '%s' interpreted as '%s'.",
                            i + 2, (raw_platform or "").strip(), canonical,
                        )
                    row["platform"] = canonical
            if "flye_preset" in row:
                raw_fp = row.get("flye_preset")
                canonical_fp = normalize_flye_preset(raw_fp)
                if canonical_fp is None:
                    flye_preset_errors.append(
                        f"  line {i + 2}: sample '{(row.get('sample') or '').strip()}' "
                        f"has flye_preset '{(raw_fp or '').strip()}'"
                    )
                else:
                    row["flye_preset"] = canonical_fp
            try:
                checker.validate_and_transform(row)
            except AssertionError as error:
                logger.critical(f"{str(error)} On line {i + 2}.")
                sys.exit(1)
        if platform_errors:
            logger.critical(
                "Invalid sequencing platform in the samplesheet "
                f"({len(platform_errors)} row(s)):\n"
                + "\n".join(platform_errors)
                + "\nThe 'platform' column must be one of the following "
                "(case-insensitive; spaces, '-' and '_' are ignored):\n"
                + platform_help()
                + "\nLeave the column blank to default to ILLUMINA."
            )
            sys.exit(1)
        if flye_preset_errors:
            logger.critical(
                "Invalid Flye preset in the samplesheet "
                f"({len(flye_preset_errors)} row(s)):\n"
                + "\n".join(flye_preset_errors)
                + f"\nThe 'flye_preset' column must be one of: {', '.join(VALID_FLYE_PRESETS)} "
                "(or left blank for automatic selection)."
            )
            sys.exit(1)
        checker.validate_unique_samples()
    header = list(reader.fieldnames)
    if "fastq_1" not in header:
        header.insert(1, "fastq_1")
    if "fastq_2" not in header:
        header.insert(1, "fastq_2")
    if "bam" not in header:
        header.insert(1, "bam")
    if "trim" not in header:
        header.insert(1, "trim")
    header.insert(1, "single_end")
    header.insert(1, "directory")
    header.insert(1, "needscompressing")
    if "is_fasta" not in header:
        header.insert(1, "is_fasta")
    if "is_sra" not in header:
        header.insert(1, "is_sra")
    if "is_bam" not in header:
        header.insert(1, "is_bam")
    # remove any header that is empty string
    header = [x for x in header if x != '']
    # See https://docs.python.org/3.9/library/csv.html#id3 to read up on `newline=""`.
    with file_out.open(mode="w", newline="") as out_handle:
        writer = csv.DictWriter(out_handle, header, delimiter=",")
        writer.writeheader()
        for row in checker.modified:
            # remove any key that is empty string
            row = {k: v for k, v in row.items() if k != ''}
            writer.writerow(row)

    # Write metadata file if requested: sample + all non-pipeline input columns
    if file_meta is not None:
        input_cols = list(reader.fieldnames or [])
        meta_cols = [c for c in input_cols if c not in _PIPELINE_COLS and c != '']
        if "sample" not in meta_cols:
            meta_cols.insert(0, "sample")
        # Nothing to write if the only column is 'sample'
        if meta_cols == ["sample"]:
            return
        Path(file_meta).parent.mkdir(parents=True, exist_ok=True)
        with open(file_meta, mode="w", newline="") as meta_handle:
            writer = csv.DictWriter(meta_handle, meta_cols, delimiter=",",
                                    extrasaction="ignore")
            writer.writeheader()
            for row in checker.modified:
                writer.writerow({k: row.get(k, "") for k in meta_cols})


def parse_args(argv=None):
    """Define and immediately parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="Validate and transform a tabular samplesheet.",
        epilog="Example: python check_samplesheet.py samplesheet.csv samplesheet.valid.csv",
    )
    parser.add_argument(
        "file_in",
        metavar="FILE_IN",
        type=Path,
        help="Tabular input samplesheet in CSV or TSV format.",
    )
    parser.add_argument(
        "file_out",
        metavar="FILE_OUT",
        type=Path,
        help="Transformed output samplesheet in CSV format.",
    )
    parser.add_argument(
        "-l",
        "--log-level",
        help="The desired log level (default WARNING).",
        choices=("CRITICAL", "ERROR", "WARNING", "INFO", "DEBUG"),
        default="WARNING",
    )
    parser.add_argument(
        "-m",
        "--meta",
        help="valid metadata csv with sample and appropriate columns",
        default=None,
    )
    return parser.parse_args(argv)


def main(argv=None):
    """Coordinate argument parsing and program execution."""
    args = parse_args(argv)
    logging.basicConfig(level=args.log_level,
                        format="[%(levelname)s] %(message)s")
    if not args.file_in.is_file():
        logger.error(f"The given input file {args.file_in} was not found!")
        sys.exit(2)
    args.file_out.parent.mkdir(parents=True, exist_ok=True)
    file_meta = Path(args.meta) if args.meta else None
    check_samplesheet(args.file_in, args.file_out, file_meta=file_meta)


if __name__ == "__main__":
    sys.exit(main())
