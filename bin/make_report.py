#!/usr/bin/env python3
##############################################################################################
# Copyright 2025 The Johns Hopkins University Applied Physics Laboratory LLC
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

"""
make_report.py
==============
Build the all.comparison.report.html from either:
  a) one or more *.paths.json files produced by ALIGNMENT_PER_SAMPLE  (preferred)
  b) a single TSV/XLSX tabular file produced by ORGANISM_MERGE_REPORT (fallback)

Optionally accepts one or more protein-annotation XLSX files produced by the
--annotate_proteins / --annotate_meta steps (NOT use_diamond / get_features).
"""

import argparse
import csv
import datetime
import glob
import json
import math
import os
import re
import sys
from collections import defaultdict

import pandas as pd

from microbial_category import normalize_category, canonicalize_categories
from odr_selection import (
    ODR_SHOW_FLAGS, odr_categories, odr_listed_rows, odr_use_subkey, get_sample_min_conf,
    _scale_tass_in_tree,
)
from organism_names import annotate_names
from taxon_info import annotate_taxon_info
from hmp_outliers import HMP_COLUMNS, HMP_HIDDEN_COLUMNS, annotate_rows, annotate_rows_from_json

# Raw per-organism HMP fields match_paths.py writes into the paths JSON (only
# meaningful when it ran with --hmp). Keyed by (sample, taxid, level, name) so
# the report can fall back to them when no --distributions table is given.
_HMP_JSON_KEYS = ("zscore", "hmp_mean", "hmp_std", "hmp_num_samples",
                  "hmp_site_count", "normalized_sample_site")
_HMP_JSON_SRC = {}


def _hmp_row_key(r):
    return (str(r.get("Specimen ID", "")), str(r.get("Taxonomic ID #", "")),
            str(r.get("Level", "")), str(r.get("Detected Organism", "")))


# ──────────────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────────────

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Build TaxTriage multi-run comparison HTML report.",
    )
    parser.add_argument(
        "-i", "--input", required=True, nargs="+",
        metavar="FILE",
        help="Input file(s): one or more .paths.json files  OR  a single "
             "TSV/XLSX tabular report (auto-detected by extension).",
    )
    parser.add_argument(
        "-p", "--protein_annotations", nargs="*", default=[],
        metavar="XLSX",
        help="Optional: protein-annotation XLSX file(s) produced by "
             "--annotate_proteins / --annotate_meta. "
             "Do NOT pass files from use_diamond or get_features here.",
    )
    parser.add_argument(
        "--annotate_reports", nargs="*", default=[],
        metavar="TSV",
        help="Optional: standalone per-sample annotation report TSV(s) produced by "
             "annotate_report.py (published under <outdir>/annotate/<sample>.annotate_report.tsv). "
             "These carry de-novo / unaligned VF-AMR hits for samples that have NO reference "
             "alignment, so their annotation is otherwise lost from the merged report. Only "
             "samples NOT already present in --protein_annotations are supplemented (no double-count).",
    )
    parser.add_argument(
        "--mintass", default=1.0, type=float,
        help="Minimum TASS score for inclusion in the report (default: 1.0, i.e. include all). "
             "This is a hard filter; organisms below this threshold will be excluded entirely. "
             "Note that the UI filter slider is pre-populated from best_cutoffs in the input data, "
             "so you can use that to set a more conservative default while still allowing users to see all organisms if they wish."
    )
    parser.add_argument(
        "-c", "--min_conf", default=None, type=float,
        help="Explicit TASS confidence cutoff (0-100). When set, this overrides the "
             "auto-computed best_cutoffs for every sample, so the global filter slider "
             "AND every per-sample-type slider in the UI default to this value instead "
             "of the thresholds-JSON-derived recommendation. Does not hard-filter data "
             "(use --mintass for that) -- it only changes the sliders' starting position."
    )
    parser.add_argument(
        "-t", "--template",
        metavar="TEMPLATE", default="heatmap.html",
        help="Input HTML template file (default: heatmap.html).",
    )
    parser.add_argument(
        "--offline_report", action="store_true",
        help="Download the report's CDN libraries (d3, xlsx, jspdf, Leaflet, "
             "Font Awesome) at build time and embed them inline so the report "
             "opens with no internet access. Requires network at build time.",
    )
    parser.add_argument(
        "--offline_report_files", default=None, metavar="DIR",
        help="Directory containing local copies of the CDN libraries (and any "
             "fonts/marker images they reference). When given, those files are "
             "embedded inline instead of downloading — a fully offline build. "
             "Takes precedence over --offline_report.",
    )
    parser.add_argument(
        "-pident", '--pident', default=0.0, type=float,
        help="Minimum percent identity (0-100) for inclusion in the report (default: 0.0, i.e. include all). Only used if you have VF/AMR results"
    )
    parser.add_argument(
        "-o", "--output",
        metavar="OUTPUT", default="all.comparison.report.html",
        help="Output HTML file.",
    )
    parser.add_argument(
        "-x", "--output_xlsx",
        metavar="XLSX", default=None,
        help="Optional: also write the merged data to this XLSX path. NOTE: this is "
             "NOT what -p/--protein_annotations does -- that flag takes XLSX INPUT "
             "file(s) to read, it does not produce output. Writes a 'Detections' "
             "sheet (same rows/columns as the HTML report's table), a 'Metadata' "
             "sheet when --metadata was loaded, and 'Genus Summary' / 'Per-Gene "
             "Hits' / 'Sample Overview' / 'AMR Genes' sheets when "
             "--protein_annotations / --annotate_reports were loaded.",
    )
    # ── Combined multi-tab data export (bin/export_data.py) ──────────────────
    # The report's "Export Data" panel can pull tables from several tabs into one
    # spreadsheet. These flags do the same thing at pipeline time, so the tables
    # land on disk without anyone opening the HTML.
    parser.add_argument(
        "--export_data", default=None, metavar="DIR",
        help="Also write the combined multi-tab data export into this directory: the "
             "detections, per-sample summary, cross-sample organism rollup, coverage, "
             "VF/AMR, novelty, run metadata and in-silico tables the report's 'Export "
             "Data' panel offers. Superset of --output_xlsx.",
    )
    parser.add_argument(
        "--export_data_formats", default="xlsx", metavar="LIST",
        help="Comma-separated shapes for --export_data: 'xlsx' (one workbook, a sheet "
             "per table), 'wide' (one table joined on Specimen ID x Organism, written "
             "as .xlsx and .csv), 'csv' (one CSV per table), 'stacked' (every table in "
             "one CSV with a Dataset column). Default: xlsx.",
    )
    parser.add_argument(
        "--export_data_datasets", default=None, metavar="LIST",
        help="Comma-separated dataset ids for --export_data, or 'all'. Default: every "
             "dataset the run carries data for. Run `export_data.py --list-datasets` "
             "for the catalog.",
    )
    parser.add_argument(
        "--export_data_prefix", default="taxtriage", metavar="NAME",
        help="File-name prefix for --export_data output (default: taxtriage).",
    )
    parser.add_argument(
        "--export_data_columns", default=None, metavar="SPEC",
        help="Narrow the columns of one or more exported tables: "
             "'<dataset>:<col>,<col>[;<dataset>:<col>,...]', e.g. "
             "\"detections:Specimen ID,Detected Organism,TASS Score\". Tables not "
             "named keep every column. `export_data.py -i <report> --list-columns all` "
             "prints what each table offers.",
    )
    parser.add_argument(
        "--export_data_pivot", default=None, metavar="FIELD",
        help="With 'pivot' in --export_data_formats: the run-metadata field to cross the "
             "detections against (e.g. location, host_disease, sample_origin_country). "
             "Answers 'how many hits to organism X came from each site / host'. Omit for "
             "a plain rollup with totals only. `export_data.py -i <report> --list-fields` "
             "lists what a run carries.",
    )
    parser.add_argument(
        "--export_data_pivot_rows", default="organism", metavar="DIM",
        choices=["organism", "organism_taxid", "genus", "category", "domain", "sample", "sample_type"],
        help="Row axis of the pivot (default: organism).",
    )
    parser.add_argument(
        "--export_data_pivot_measure", default="detections", metavar="MEASURE",
        choices=["detections", "specimens", "organisms", "reads", "mean_tass", "max_tass"],
        help="What each pivot cell counts (default: detections).",
    )
    parser.add_argument(
        "--export_data_pivot_shape", default="wide", metavar="SHAPE",
        choices=["wide", "long"],
        help="'wide' = one column per metadata value (a crosstab); 'long' = one row per "
             "pair, tidy for R / pandas / plotting. Default: wide.",
    )
    parser.add_argument(
        "--export_data_level", default=None, metavar="LEVEL",
        choices=["Strain", "Species", "Genus"],
        help="Restrict --export_data to one taxonomic level. The report carries a row "
             "per organism at Strain, Species AND Genus; picking one level stops a "
             "spreadsheet from counting the same reads three times.",
    )
    parser.add_argument(
        "--export_data_min_tass", default=None, type=float, metavar="FLOAT",
        help="Drop detections below this TASS score from --export_data output. "
             "Independent of --mintass, which filters the report itself.",
    )
    parser.add_argument(
        "-mc", "--microbial_category", nargs="+",
        default=["all"],
        metavar="CAT",
        help="Microbial category filter (default: Primary). "
             "Accepted values: Primary, Commensal, Opportunistic, Potential, Uncategorized "
             "(not in the pathogen sheet; 'Unknown' is accepted as a legacy alias). "
             "Use 'all' to include every category. "
             "Multiple values are allowed, e.g. -mc Primary Potential",
    )
    parser.add_argument(
        "-n", "--novelty", default=None, metavar="JSON",
        help="Optional: combined all.novelty.json produced by NOVELTY_COLLECT. When given, the "
             "report shows a Novelty Detection panel (per-sample score/flag + candidate taxa).",
    )
    parser.add_argument(
        "--novelty-downloads", nargs="*", default=[], metavar="FILE",
        help="Optional: per-sample + combined novelty JSON/XLSX files to expose as download links. "
             "Only their basenames are used (the files are published alongside the report).",
    )
    parser.add_argument(
        "--pathogens", default=None, metavar="CSV",
        help="Optional: pathogen reference sheet (assets/pathogen_sheet.csv). When given, novelty "
             "candidates and VF/AMR hits are cross-referenced against it so the report can flag "
             "listed pathogens that have NO reference alignment (taxid, then name, then genus rollup).",
    )
    parser.add_argument(
        "--taxdump", default=None, metavar="DIR",
        help="Optional: NCBI new_taxdump directory (names.dmp, host.dmp, images.dmp). Adds the names, "
             "potential hosts and pictures of each taxid when the input JSONs were made before "
             "match_paths.py stored them.",
    )
    parser.add_argument(
        "--metadata", nargs="*", default=[], metavar="FILE",
        help="Optional: sample metadata CSV/TSV/XLSX, the same file you would drag onto the "
             "report's Metadata & Mapping tab. Must have a 'sample' (or 'sample_name') column; "
             "every other column is carried through as-is. A 'specimen' column groups a "
             "specimen's DNA/RNA libraries so the report can merge them. Rows whose sample id "
             "is not in the run are reported and skipped (see --metadata-add-unmatched).",
    )
    parser.add_argument(
        "--metadata-add-unmatched", action="store_true",
        help="With --metadata, also create entries for metadata rows whose sample id is not in "
             "the run. Off by default: an unmatched id is nearly always an id-format mismatch, "
             "and inventing samples hides that.",
    )
    parser.add_argument(
        "--metadata-sheet", default=None, metavar="NAME",
        help="With an XLSX --metadata file, the worksheet to read. Defaults to a sheet named "
             "'metadata' (case-insensitive) if present, else the first sheet.",
    )
    parser.add_argument(
        "--rename-samples", default=None, metavar="FILE",
        help="Optional: a 2-column CSV/TSV/XLSX mapping original sample names (1st "
             "column) to display names (2nd column). Applied after all data is loaded "
             "-- every occurrence of a matched sample name (records, metadata, contig "
             "data, protein/VF-AMR annotations, novelty) is renamed before the HTML is "
             "written. A header row is auto-detected and skipped if present.",
    )
    # ── Sample-QC flag defaults ──────────────────────────────────────────────
    # These seed the report's whole-SAMPLE rule set (the "Sample QC / Flags"
    # panel). They never drop data: every sample is still written to the report,
    # it is just marked -- or, with --flag-action hide, additionally removed from
    # the views. Users can edit every rule live in the report.
    flg = parser.add_argument_group("sample QC flags (report defaults)")
    flg.add_argument(
        "--flag-min-reads", default=None, type=float, metavar="N",
        help="Flag a sample whose total_reads is below N.",
    )
    flg.add_argument(
        "--flag-min-aligned-reads", default=None, type=float, metavar="N",
        help="Flag a sample whose aligned_reads is below N.",
    )
    flg.add_argument(
        "--flag-min-organisms", default=None, type=float, metavar="N",
        help="Flag a sample with fewer than N DISTINCT organisms scoring at or above "
             "--flag-organism-tass.",
    )
    flg.add_argument(
        "--flag-organism-tass", default=None, type=float, metavar="TASS",
        help="TASS cutoff used by --flag-min-organisms (default: --min_conf if given, else 75).",
    )
    flg.add_argument(
        "--flag-min-detections", default=None, type=float, metavar="N",
        help="Flag a sample with fewer than N detections passing their own threshold.",
    )
    flg.add_argument(
        "--flag-metadata", default=None, metavar="SPEC",
        help="Metadata criteria, ';'-separated. Each is 'field:op:value' (or the shorthand "
             "'field=value', which means equals). Operators: == != contains !contains regex "
             "empty !empty < <= > >=. Example: "
             "\"sample_type:==:nasal;host_disease:contains:influenza;site:!empty:\". "
             "The field is looked up in the run metadata first, then in the sample metadata.",
    )
    flg.add_argument(
        "--flag-logic", default="any", choices=["any", "all"],
        help="Flag a sample when ANY rule matches (default) or only when ALL of them do.",
    )
    flg.add_argument(
        "--flag-action", default="flag", choices=["flag", "hide"],
        help="What happens to a matching sample: 'flag' marks it in the Heatmap / Table / "
             "Metadata & Mapping / Summary tabs but leaves it fully visible (default); "
             "'hide' also removes it from every chart and table (reversible in the report).",
    )
    flg.add_argument(
        "--flag-view", default="all", choices=["all", "hide", "only"],
        help="Which samples the report OPENS on: 'all' (default; a rule with action 'hide' "
             "still hides its own matches), 'hide' (every flagged sample hidden) or 'only' "
             "(show the flagged samples and hide everything that passed). Switchable in the "
             "report's sidebar.",
    )
    flg.add_argument(
        "--flag-exclude-taxids", default=None, metavar="IDS",
        help="Taxids (or organism names) that never count toward a detection figure -- the "
             "distinct-organism counts, the detection counts and any aggregated column. "
             "Defaults to '9606' (human), so --flag-min-organisms means the same thing on a "
             "run with dehosting and one without. Comma- or space-separated; pass '' (empty) "
             "to count everything, including host.",
    )
    flg.add_argument(
        "--flag-missing", action="store_true",
        help="Treat a missing / blank value as a match. Off by default, so a rule can never "
             "flag a sample purely because the field was never populated.",
    )
    flg.add_argument(
        "--flag-rules", default=None, metavar="JSON",
        help="A JSON file holding the full rule list -- either a bare list of rule objects or "
             "{\"logic\":…, \"missing_fails\":…, \"rules\":[…]}. Each rule is "
             "{source, field, op, value[, agg, tass, action]} with source one of "
             "meta | derived | runmeta | data. Replaces every other --flag-* criterion.",
    )
    # ── Organism-QC flag defaults ────────────────────────────────────────────
    # Per-DETECTION counterpart of the sample flags above: seeds the report's
    # "Organism QC / Flags" rule set. Never drops data -- a matching organism
    # row is highlighted, or (action 'hide') removed from the report's views.
    ofl = parser.add_argument_group("organism QC flags (report defaults)")
    ofl.add_argument(
        "--org-flag-min-reads", default=None, type=float, metavar="N",
        help="Flag an organism (one detection in one sample) with fewer than N reads aligned.",
    )
    ofl.add_argument(
        "--org-flag-min-tass", default=None, type=float, metavar="TASS",
        help="Flag an organism whose TASS score is below TASS.",
    )
    ofl.add_argument(
        "--org-flag-ani", default=None, type=float, metavar="PCT",
        help="Flag an organism sharing at least PCT %% ANI with another hit in the same sample "
             "(requires the pipeline's --enable_matrix; partners are only recorded at or above "
             "--ani_threshold). See --org-flag-ani-partner.",
    )
    ofl.add_argument(
        "--org-flag-ani-partner", default="stronger", choices=["stronger", "any"],
        help="'stronger' (default): only a partner with MORE reads (then higher TASS) counts, so of "
             "two near-identical references only the weaker one is flagged. 'any': both are.",
    )
    ofl.add_argument(
        "--org-flag-genus", default=None, metavar="GENERA",
        help="Comma-separated genus names. Restricts every --org-flag-* criterion above to "
             "organisms of these genera (e.g. 'Streptococcus' + --org-flag-min-reads 50 = "
             "Streptococcus hits with <50 reads). On its own it flags every organism in them.",
    )
    ofl.add_argument(
        "--org-flag-criteria", default=None, metavar="SPEC",
        help="Free-form organism rules. Rules are ';'-separated; the conditions of one rule are "
             "'&'-separated and must ALL hold. Each condition is 'field:op:value' where field is a "
             "detection column (e.g. '# Reads Aligned', Genus, Family, 'TASS Score') or an "
             "in-sample field: " + ", ".join(sorted(["ani_max", "ani_partners", "genus_reads", "genus_share",
                                                   "genus_rank", "genus_members", "sample_read_share",
                                                   "k2_ratio", "prevalence", "lineage"])) +
             ". Ops: == != contains !contains in !in regex empty !empty < <= > >=. Example: "
             "\"Genus:in:Streptococcus,Staphylococcus & # Reads Aligned:<:50; genus_rank:>:1 & genus_share:<:5\".",
    )
    ofl.add_argument(
        "--org-flag-action", default="flag", choices=["flag", "hide"],
        help="What happens to a matching organism row: 'flag' highlights it (default); 'hide' also "
             "removes it from every chart and table (reversible in the report).",
    )
    ofl.add_argument(
        "--org-flag-view", default="all", choices=["all", "hide", "only"],
        help="Which organism rows the report opens on: 'all' (default; flagged rows highlighted, "
             "rules with action 'hide' still hide), 'hide' (every flagged row hidden) or 'only' "
             "(nothing but the flagged rows).",
    )
    parser.add_argument(
        "--controls", default="hide", choices=["show", "hide"],
        help="Negative / positive control samples (metadata control_type): open the "
             "report with them hidden (default) or 'show' them. Either way the report's "
             "'Show controls' switch above the sample list toggles them. A report whose "
             "samples are all controls always opens with them shown.",
    )
    parser.add_argument(
        "--vfamr-taxids", default=None, metavar="TSV",
        help="Optional: bvbrc specialty-gene reference TSV "
             "(assets/bvbrc_specialty_genes_with_sequences_taxids_and_sites.tsv). Used to recover "
             "each VF/AMR hit's taxids from its Source ID so pathogen matching can key on taxid "
             "instead of the merged sheet's (often mis-parsed) Genus/Species text.",
    )
    parser.add_argument(
        "--insilico_params", default=None, metavar="JSON",
        help="Optional: JSON file of the in-silico subsampling run parameters "
             "(mode, series counts, replicates, seed, sim_nreads, iss_model, ...). "
             "Populates the provenance panel on the In-Silico suite tab. When absent, "
             "the params are inferred from the subsample sample names/metadata.",
    )
    parser.add_argument(
        "--distributions", "--hmp", dest="distributions", default=None, metavar="TSV[.gz]",
        help="Optional: HMP healthy-abundance table (assets/taxid_abundance_stats.hmp.tsv.gz). "
             "When given, every detection whose sample type maps to an HMP body site (stool, "
             "oral, nasal, skin, throat, vaginal and their synonyms) is compared against the "
             "healthy abundance distribution for that organism -- the same outlier information "
             "the ODR PDF shows (faded rows + the ◆ n (p%%) healthy-sample marker). Without it the "
             "report falls back to any HMP fields already present in the paths JSON.",
    )
    parser.add_argument(
        "--hmp_zscore_threshold", type=float, default=2.0, metavar="Z",
        help="HMP abundance z-score at/above which a detection is 'Elevated' relative to "
             "healthy subjects; below it the row is 'Within healthy range' and faded. "
             "Matches create_report.py --zscore_threshold (default 2.0). Adjustable in the report.",
    )
    parser.add_argument(
        "--keep_insilico_rows", action="store_true",
        help="Debugging escape hatch: keep simulated datasets (ISS / NanoSim / "
             "spike-into-background) as ordinary samples in the detections table "
             "and cross-sample heatmap. By default they are split out and appear "
             "ONLY as per-organism insilico comparisons on the real samples and in "
             "the In-Silico suite tab.",
    )
    parser.add_argument(
        "--insilico_json", nargs="*", default=[], metavar="JSON",
        help="Optional: per-dataset .paths.json file(s) for the in-silico subsample datasets "
             "(from ALIGNMENT_PER_SAMPLE_INSILICO). These are used ONLY to build the In-Silico "
             "suite tab (expected-vs-reality + dilution-series LoD); they are NOT added to the "
             "main multi-run heatmap/table so they don't skew cross-sample views.",
    )
    parser.add_argument(
        "--insilico_manifests", nargs="*", default=[], metavar="TSV",
        help="Optional: *_subsample_manifest.tsv file(s) produced by SUBSAMPLE_INSILICO. "
             "Provide authoritative target/actual read counts, total master reads and per-dataset "
             "seeds for the In-Silico suite tab. When absent, target counts are parsed from the "
             "subsample sample names.",
    )
    adm = parser.add_argument_group(
        "Report config / Admin dialog",
        "Tab visibility and the Admin dialog (run info, all params, software versions).",
    )
    adm.add_argument(
        "--report_config", default=None, metavar="JSON|YAML",
        help="Report config: hide / disable / reorder / rename tabs, the opening tab, Admin "
             "dialog options. See bin/report_admin.py or assets/report_config.example.yml.",
    )
    parser.add_argument(
        "--alignment_trends_json", default=None, metavar="JSON",
        help="all.alignment_trends.json from bin/alignment_trends.py (--alignment_trends). Embedded "
             "so the Trends > Alignment Trends sub-tab can show the pipeline's cross-sample "
             "comparison next to the live, adjustable analysis.",
    )
    odr = parser.add_argument_group(
        "ODR (PDF) view",
        "Pass the SAME --show_* flags given to create_report.py so the report's "
        "'PDF (ODR) view' toggle lists exactly the organisms the PDF lists. Primary "
        "organisms are always listed; --min_conf (above) is shared too.",
    )
    odr.add_argument("--show_commensals", action="store_true",
                     help="The ODR PDF also lists Commensal organisms.")
    odr.add_argument("--show_potentials", action="store_true",
                     help="The ODR PDF also lists Potential pathogens.")
    odr.add_argument("--show_opportunistic", action="store_true",
                     help="The ODR PDF also lists Opportunistic pathogens.")
    odr.add_argument("--show_unidentified", action="store_true",
                     help="The ODR PDF also lists Uncategorized organisms.")
    odr.add_argument("--no_subkey", action="store_true",
                     help="The ODR PDF uses the flat one-row-per-strain layout (create_report.py --no_subkey).")
    adm.add_argument(
        "--run_info", default=None, metavar="JSON",
        help="Nextflow run metadata + every param grouped by schema section "
             "(WorkflowTaxtriage.reportRunInfoJson). Shown in the Admin dialog.",
    )
    adm.add_argument(
        "--software_versions", default=None, metavar="YML",
        help="Concatenated nf-core versions.yml files. Shown in the Admin dialog.",
    )
    adm.add_argument(
        "--no_admin", action="store_true",
        help="Leave run info / params / versions out of the HTML and hide the Admin dialog.",
    )
    return parser.parse_args(argv)


# ──────────────────────────────────────────────────────────────────────────────
# Sample QC flags  (whole-sample rules baked into the report as defaults)
# ──────────────────────────────────────────────────────────────────────────────
# The report evaluates these client-side (assets/src/js/41_sample_flags.js), so
# all we do here is translate the --flag-* CLI surface into the rule objects that
# module understands and hand them over in the bootstrap payload. Nothing is
# filtered out of the data: a rule only decides how a sample is PRESENTED.
#
#   rule = {source, field, op, value, agg, tass, action}
#     source  meta     SAMPLE_META metric (total_reads, aligned_reads, platform…)
#             derived  computed from the detections (organisms above TASS, …)
#             runmeta  a metadata column (run metadata first, sample metadata as
#                      a fallback)
#             data     a numeric detection column, aggregated per sample by `agg`
#     action  flag  -> marked in the report   |   hide -> also removed from views

_FLAG_OPS = {
    "==", "!=", "contains", "!contains", "regex",
    "empty", "!empty", "<", "<=", ">", ">=",
}
_FLAG_SOURCES = {"meta", "derived", "runmeta", "data"}


def _parse_metadata_flag_specs(spec, action):
    """Parse --flag-metadata into runmeta rules.

    Accepts 'field:op:value' and the shorthand 'field=value' (equals), separated
    by ';'. A malformed clause is reported and skipped rather than raising --
    a typo in one criterion must not cost the user the whole report.
    """
    rules = []
    for raw in str(spec).split(";"):
        clause = raw.strip()
        if not clause:
            continue
        field = op = value = None
        if ":" in clause:
            parts = clause.split(":", 2)
            if len(parts) == 3 and parts[1].strip() in _FLAG_OPS:
                field, op, value = parts[0].strip(), parts[1].strip(), parts[2]
            elif len(parts) >= 2 and parts[1].strip() in ("empty", "!empty"):
                field, op, value = parts[0].strip(), parts[1].strip(), ""
        if field is None and "=" in clause:
            field, value = clause.split("=", 1)
            field, op = field.strip(), "=="
        if not field or op not in _FLAG_OPS:
            print(f"[make_report] WARNING: cannot parse --flag-metadata clause {clause!r}; "
                  f"expected 'field:op:value' with op in {sorted(_FLAG_OPS)}, or 'field=value'",
                  file=sys.stderr)
            continue
        rules.append({
            "source": "runmeta",
            "field": field,
            "op": op,
            "value": "" if value is None else str(value).strip(),
            "action": action,
        })
    return rules


def _normalize_flag_rule(rule, default_action):
    """Coerce one rule dict from a --flag-rules JSON file. Returns None if unusable."""
    if not isinstance(rule, dict):
        return None
    source = str(rule.get("source", "")).strip()
    field = str(rule.get("field", "")).strip()
    op = str(rule.get("op", "")).strip()
    if source not in _FLAG_SOURCES or not field or op not in _FLAG_OPS:
        print(f"[make_report] WARNING: skipping malformed flag rule {rule!r}", file=sys.stderr)
        return None
    out = {
        "on": rule.get("on", True) is not False,
        "source": source,
        "field": field,
        "op": op,
        "value": "" if rule.get("value") is None else str(rule.get("value")),
        "action": "hide" if str(rule.get("action", default_action)) == "hide" else "flag",
    }
    if source == "data":
        out["agg"] = str(rule.get("agg") or "max")
    if rule.get("tass") is not None:
        out["tass"] = float(rule["tass"])
    # Minimum classifier reads for the unsupported_k2_organisms field, the way
    # `tass` qualifies the distinct-organism counts.
    if rule.get("k2min") is not None:
        out["k2min"] = float(rule["k2min"])
    return out


def _flag_value(v):
    """Render a threshold for the rule payload without a spurious ".0".

    The --flag-* thresholds parse as float (so 0.5 works), which turns a plain
    count like 2000000000 into "2000000000.0" — noise in the report's rule
    editor and in every "actual:" line it prints.
    """
    if isinstance(v, float) and v.is_integer():
        return str(int(v))
    return str(v)


#: Host, by default. See --flag-exclude-taxids.
FLAG_EXCLUDE_DEFAULT = ["9606"]


def _parse_flag_exclude(spec):
    """Split --flag-exclude-taxids into a list; None means "use the default".

    An explicitly empty string is honoured as "exclude nothing" -- that is how a
    user asks for host to be counted like any other organism.
    """
    if spec is None:
        return list(FLAG_EXCLUDE_DEFAULT)
    out, seen = [], set()
    for tok in re.split(r"[,;\s]+", str(spec)):
        tok = tok.strip()
        if not tok or tok.lower() in seen:
            continue
        seen.add(tok.lower())
        out.append(tok)
    return out


def build_sample_flag_config(args):
    """Turn the --flag-* arguments into the report's default rule set.

    Returns None when nothing was requested, so a run with no flag parameters
    ships a report identical to what it produced before this feature existed.
    """
    action = getattr(args, "flag_action", "flag") or "flag"
    logic = getattr(args, "flag_logic", "any") or "any"
    missing = bool(getattr(args, "flag_missing", False))
    rules = []

    # A rules file replaces every individual criterion (the module docs and the
    # nextflow param both say so) -- it is the escape hatch for rule sets that
    # the flat CLI surface cannot express.
    rules_path = getattr(args, "flag_rules", None)
    if rules_path:
        try:
            with open(rules_path) as fh:
                blob = json.load(fh)
        except Exception as exc:
            print(f"[make_report] WARNING: could not read --flag-rules {rules_path}: {exc}",
                  file=sys.stderr)
            blob = None
        if isinstance(blob, dict):
            logic = blob.get("logic", logic)
            missing = bool(blob.get("missing_fails", missing))
            # A rules file may also carry the two whole-report settings.
            if blob.get("view") is not None:
                args.flag_view = blob.get("view")
            elif blob.get("hide_all"):
                args.flag_view = "hide"
            if blob.get("exclude_taxids") is not None:
                ex = blob.get("exclude_taxids")
                args.flag_exclude_taxids = ",".join(str(x) for x in ex) if isinstance(ex, list) else str(ex)
            raw_rules = blob.get("rules") or []
        elif isinstance(blob, list):
            raw_rules = blob
        else:
            raw_rules = []
        for r in raw_rules:
            norm = _normalize_flag_rule(r, action)
            if norm:
                rules.append(norm)
    else:
        if args.flag_min_reads is not None:
            rules.append({"source": "meta", "field": "total_reads", "op": "<",
                          "value": _flag_value(args.flag_min_reads), "action": action})
        if args.flag_min_aligned_reads is not None:
            rules.append({"source": "meta", "field": "aligned_reads", "op": "<",
                          "value": _flag_value(args.flag_min_aligned_reads), "action": action})
        if args.flag_min_organisms is not None:
            # The organism count is only meaningful next to a score cutoff; fall
            # back to --min_conf so "organisms above TASS" means the same thing
            # here as the slider the report opens with.
            tass = args.flag_organism_tass
            if tass is None:
                tass = args.min_conf if args.min_conf is not None else 75.0
            rules.append({"source": "derived", "field": "unique_taxids_above_tass", "op": "<",
                          "value": _flag_value(args.flag_min_organisms), "tass": float(tass),
                          "action": action})
        if args.flag_min_detections is not None:
            rules.append({"source": "derived", "field": "passing_detections", "op": "<",
                          "value": _flag_value(args.flag_min_detections), "action": action})
        if args.flag_metadata:
            rules.extend(_parse_metadata_flag_specs(args.flag_metadata, action))

    if not rules:
        return None
    view = getattr(args, "flag_view", "all") or "all"
    if view not in ("all", "hide", "only"):
        view = "all"
    return {
        "enabled": True,
        "logic": "all" if str(logic) == "all" else "any",
        "missing_fails": missing,
        "view": view,
        # Kept in step with `view` so a report built by this version still opens
        # correctly in anything that only knows the old boolean.
        "hide_all": view == "hide",
        "exclude_taxids": _parse_flag_exclude(getattr(args, "flag_exclude_taxids", None)),
        "rules": rules,
    }

# ──────────────────────────────────────────────────────────────────────────────
# Organism QC flags  (per-detection rules baked into the report as defaults)
# ──────────────────────────────────────────────────────────────────────────────
# Evaluated client-side by assets/src/js/48_organism_flags.js. A rule is a list
# of conditions that must all hold; rules are independent (any one trips):
#
#   rule = {action, conds: [{source, field, op, value[, peer]}]}
#     source  col      a detection column on the row itself
#             derived  in-sample context computed by the report (see below)

ORG_FLAG_DERIVED = {
    "ani_max", "ani_partners", "genus_reads", "genus_share", "genus_rank",
    "genus_members", "sample_read_share", "k2_ratio", "prevalence", "lineage",
}
_ORG_FLAG_OPS = _FLAG_OPS | {"in", "!in"}


def _org_cond(field, op, value="", peer=None):
    field = str(field).strip()
    src = "derived" if field in ORG_FLAG_DERIVED else "col"
    c = {"source": src, "field": field, "op": op, "value": "" if value is None else str(value)}
    if field in ("ani_max", "ani_partners"):
        c["peer"] = "any" if peer == "any" else "stronger"
    return c


def _parse_org_flag_criteria(spec, action, peer="stronger"):
    """Parse --org-flag-criteria: ';' between rules, '&' between conditions."""
    rules = []
    for raw_rule in str(spec).split(";"):
        raw_rule = raw_rule.strip()
        if not raw_rule:
            continue
        conds, ok = [], True
        for raw in raw_rule.split("&"):
            clause = raw.strip()
            if not clause:
                continue
            parts = clause.split(":", 2)
            if len(parts) >= 2 and parts[1].strip() in ("empty", "!empty"):
                conds.append(_org_cond(parts[0], parts[1].strip(), "", peer))
            elif len(parts) == 3 and parts[1].strip() in _ORG_FLAG_OPS and parts[0].strip():
                conds.append(_org_cond(parts[0], parts[1].strip(), parts[2].strip(), peer))
            else:
                print(f"[make_report] WARNING: cannot parse --org-flag-criteria clause {clause!r}; "
                      f"expected 'field:op:value' with op in {sorted(_ORG_FLAG_OPS)}", file=sys.stderr)
                ok = False
        # Never install half a rule: dropping one condition would silently widen it.
        if ok and conds:
            rules.append({"action": action, "conds": conds})
    return rules


def _normalize_org_rule(rule, default_action):
    """Coerce one organism rule from a rules JSON file. Returns None if unusable."""
    if not isinstance(rule, dict):
        return None
    raw = rule.get("conds") or rule.get("conditions") or [rule]
    conds = []
    for c in raw if isinstance(raw, list) else []:
        if not isinstance(c, dict):
            return None
        field = str(c.get("field", "")).strip()
        op = str(c.get("op", "")).strip()
        source = str(c.get("source") or ("derived" if field in ORG_FLAG_DERIVED else "col"))
        if not field or op not in _ORG_FLAG_OPS or source not in ("col", "derived") or \
                (source == "derived" and field not in ORG_FLAG_DERIVED):
            print(f"[make_report] WARNING: skipping malformed organism flag rule {rule!r}", file=sys.stderr)
            return None
        cc = {"source": source, "field": field, "op": op,
              "value": "" if c.get("value") is None else str(c.get("value"))}
        if field in ("ani_max", "ani_partners"):
            cc["peer"] = "any" if c.get("peer") == "any" else "stronger"
        conds.append(cc)
    if not conds:
        return None
    return {"on": rule.get("on", True) is not False,
            "action": "hide" if str(rule.get("action", default_action)) == "hide" else "flag",
            "conds": conds}


def build_organism_flag_config(args):
    """Turn the --org-flag-* arguments (or a rules file's `organism_rules`) into
    the report's default organism rule set. None when nothing was requested."""
    action = getattr(args, "org_flag_action", "flag") or "flag"
    view = getattr(args, "org_flag_view", "all") or "all"
    peer = getattr(args, "org_flag_ani_partner", "stronger") or "stronger"
    enabled = True
    rules = []

    # A --flag-rules file may carry an `organism_rules` block; like the sample
    # rules, a file replaces every individual criterion.
    blob = None
    rules_path = getattr(args, "flag_rules", None)
    if rules_path:
        try:
            with open(rules_path) as fh:
                blob = json.load(fh)
        except Exception:
            blob = None  # build_sample_flag_config already warned
    org_blob = blob.get("organism_rules") if isinstance(blob, dict) else None
    if org_blob is not None:
        if isinstance(org_blob, dict):
            view = org_blob.get("view", view)
            enabled = org_blob.get("enabled", True) is not False
            raw = org_blob.get("rules") or []
        else:
            raw = org_blob if isinstance(org_blob, list) else []
        for r in raw:
            norm = _normalize_org_rule(r, action)
            if norm:
                rules.append(norm)
    else:
        genera = [g.strip() for g in re.split(r"[,;]+", str(getattr(args, "org_flag_genus", None) or ""))
                  if g.strip()]
        scope = [_org_cond("Genus", "in", ", ".join(genera))] if genera else []
        crit = []
        if getattr(args, "org_flag_min_reads", None) is not None:
            crit.append(_org_cond("# Reads Aligned", "<", _flag_value(args.org_flag_min_reads)))
        if getattr(args, "org_flag_min_tass", None) is not None:
            crit.append(_org_cond("TASS Score", "<", _flag_value(args.org_flag_min_tass)))
        if getattr(args, "org_flag_ani", None) is not None:
            crit.append(_org_cond("ani_max", ">=", _flag_value(args.org_flag_ani), peer))
        # Each criterion is its own rule (any one trips), all scoped to the genera.
        for c in crit:
            rules.append({"action": action, "conds": scope + [c]})
        if scope and not crit:
            rules.append({"action": action, "conds": scope})
        if getattr(args, "org_flag_criteria", None):
            rules.extend(_parse_org_flag_criteria(args.org_flag_criteria, action, peer))

    if not rules:
        return None
    if view not in ("all", "hide", "only"):
        view = "all"
    return {"enabled": enabled, "view": view, "rules": rules}


# ──────────────────────────────────────────────────────────────────────────────
# Sample metadata (CSV / TSV / XLSX)
# ──────────────────────────────────────────────────────────────────────────────
# Build-time equivalent of dragging a metadata file onto the report's
# Metadata & Mapping tab. The parsing rules below deliberately mirror
# _rowToMetaRecord / _applyMetaRecords in assets/src/js/28_meta_csv.js so the
# same file produces the same report either way — if you change one, change the
# other, and scripts/test_metadata_cli.py will tell you if they drift.
#
# Rules (from the browser implementation):
#   • headers are lower-cased and trimmed; spaces are NOT converted
#   • the key column is "sample" or "sample_name"; whitespace → underscores
#   • every other column is carried through untouched
#   • "", "null", "na" (any case) become None
#   • latitude / longitude / depth / salinity are parsed as floats
_META_NUM_FIELDS = {"latitude", "longitude", "depth", "salinity"}
_META_NULL_STRINGS = {"", "null", "na"}


def _meta_read_table(path, sheet=None):
    """Read a metadata file into a list of dicts with lower-cased headers."""
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls", ".xlsm"):
        # Match the browser: prefer a sheet literally named "metadata".
        if sheet is None:
            try:
                names = pd.ExcelFile(path).sheet_names
            except Exception:
                names = []
            sheet = next((n for n in names if str(n).strip().lower() == "metadata"), 0)
        df = pd.read_excel(path, sheet_name=sheet, dtype=str)
    elif ext in (".tsv", ".tab"):
        df = pd.read_csv(path, sep="\t", dtype=str)
    else:
        df = pd.read_csv(path, dtype=str)
    df.columns = [str(c).strip().lower() for c in df.columns]
    return df.where(pd.notna(df), None).to_dict("records")


def _meta_row_to_record(row):
    """One parsed row → a metadata record, or None when it has no sample id."""
    raw = row.get("sample") or row.get("sample_name") or ""
    sample = re.sub(r"\s+", "_", str(raw).strip())
    if not sample or sample.lower() in _META_NULL_STRINGS:
        return None
    rec = {"sample_name": sample}
    for k, v in row.items():
        if k in ("sample", "sample_name"):
            continue
        sv = "" if v is None else str(v).strip()
        if sv.lower() in _META_NULL_STRINGS:
            rec[k] = None
        elif k in _META_NUM_FIELDS:
            try:
                rec[k] = float(sv)
            except ValueError:
                rec[k] = None
        else:
            rec[k] = sv
    return rec


def load_sample_metadata(paths, sample_meta, known_samples=None, add_unmatched=False, sheet=None):
    """Merge metadata file(s) into sample_meta, in place.

    `known_samples` supplements sample_meta's keys when deciding whether a row
    matches the run. This matters for the tabular input path, where
    load_tabular_input() returns an EMPTY sample_meta — the samples are real,
    they're just only named in the data rows, and without this every metadata
    row would be reported as unmatched.

    Returns a summary dict for reporting. Unmatched rows are the failure mode
    worth surfacing: the file parses perfectly but its sample ids don't line up
    with the run, which otherwise shows up only as a report with no metadata.
    """
    summary = {"files": 0, "rows": 0, "matched": 0, "unmatched": [], "added": 0,
               "columns": set(), "specimens": 0}
    if not paths:
        return summary

    known = set(sample_meta.keys()) | set(known_samples or ())
    for path in paths:
        if not path or not str(path).strip():
            continue
        try:
            rows = _meta_read_table(path, sheet=sheet)
        except Exception as exc:
            print(f"[make_report] ERROR reading metadata {path!r}: {exc}", file=sys.stderr)
            continue
        summary["files"] += 1
        for row in rows:
            rec = _meta_row_to_record(row)
            if rec is None:
                continue
            summary["rows"] += 1
            name = rec["sample_name"]
            if name not in known:
                if not add_unmatched:
                    summary["unmatched"].append(name)
                    continue
                known.add(name)
                summary["added"] += 1
            else:
                summary["matched"] += 1
            target = sample_meta.setdefault(name, {"sample_name": name})
            for k, v in rec.items():
                if k == "sample_name":
                    continue
                summary["columns"].add(k)
                # A None from the metadata file means "blank cell". Don't let it
                # erase a value the pipeline already established for this sample.
                if v is None and target.get(k) not in (None, ""):
                    continue
                target[k] = v

    # How many multi-sample specimens the grouping column actually produced —
    # the number that tells you whether merge will do anything in the report.
    groups = {}
    for name, meta in sample_meta.items():
        spec = None
        for field in ("specimen", "specimen_id", "specimen id", "specimenid",
                      "specimen_group", "specimen group"):
            val = meta.get(field)
            if val is not None and str(val).strip():
                spec = str(val).strip()
                break
        groups.setdefault(spec or name, []).append(name)
    summary["specimens"] = sum(1 for members in groups.values() if len(members) > 1)
    return summary


# ──────────────────────────────────────────────────────────────────────────────
# Sample rename map (CSV / TSV / XLSX) — original name -> display name
# ──────────────────────────────────────────────────────────────────────────────
_RENAME_HEADER_STRINGS = {
    "old", "old_name", "original", "original_name", "sample", "sample_name",
    "new", "new_name", "renamed", "rename", "display_name", "display",
}


def load_sample_rename_map(path):
    """Read a 2-column CSV/TSV/XLSX into an {original_name: new_name} dict.

    The first column is the sample name as it appears in the input JSON/TSV
    (metadata.sample_name), the second is the desired display name. Extra
    columns are ignored. A header row is auto-detected (either cell matching
    a common header word) and skipped; otherwise every row is treated as data.
    """
    mapping = {}
    if not path:
        return mapping
    p = path.strip()
    if not p:
        return mapping
    if not os.path.isfile(p):
        print(f"[make_report] WARNING: --rename-samples file not found: {p}", file=sys.stderr)
        return mapping

    ext = os.path.splitext(p)[1].lower()
    try:
        if ext in (".xlsx", ".xls", ".xlsm"):
            df = pd.read_excel(p, dtype=str, header=None)
        elif ext in (".tsv", ".tab"):
            df = pd.read_csv(p, sep="\t", dtype=str, header=None)
        else:
            df = pd.read_csv(p, dtype=str, header=None)
    except Exception as exc:  # noqa: BLE001
        print(f"[make_report] WARNING: cannot read --rename-samples file {p}: {exc}", file=sys.stderr)
        return mapping

    if df.shape[1] < 2:
        print(f"[make_report] WARNING: --rename-samples file {p} needs at least 2 columns; ignoring.",
              file=sys.stderr)
        return mapping

    df = df.iloc[:, :2]
    df.columns = ["old", "new"]

    # Skip an obvious header row.
    if len(df) and (
        str(df.iloc[0]["old"]).strip().lower() in _RENAME_HEADER_STRINGS
        or str(df.iloc[0]["new"]).strip().lower() in _RENAME_HEADER_STRINGS
    ):
        df = df.iloc[1:]

    for _, row in df.iterrows():
        old = "" if row["old"] is None else str(row["old"]).strip()
        new = "" if row["new"] is None else str(row["new"]).strip()
        if not old or old.lower() in _META_NULL_STRINGS:
            continue
        if not new or new.lower() in _META_NULL_STRINGS:
            continue
        mapping[old] = new
    return mapping


def apply_sample_renames(rename_map, rows, sample_meta, contig_data, prot_data, novelty_data):
    """Rename sample identifiers everywhere they appear, in place. Returns a summary dict."""
    summary = {"applied": set(), "unmatched": []}
    if not rename_map:
        return {"applied": 0, "unmatched": []}

    def _new(name):
        if name in rename_map:
            summary["applied"].add(name)
            return rename_map[name]
        return name

    # Detection rows: "Specimen ID"
    for r in rows:
        old = r.get("Specimen ID")
        if old in rename_map:
            r["Specimen ID"] = _new(old)

    # Per-sample metadata, keyed by sample name.
    new_sample_meta = {}
    for name, meta in sample_meta.items():
        new_name = _new(name)
        meta = dict(meta)
        meta["sample_name"] = new_name
        if new_name in new_sample_meta:
            new_sample_meta[new_name].update(meta)
        else:
            new_sample_meta[new_name] = meta
    sample_meta.clear()
    sample_meta.update(new_sample_meta)

    # Contig data: keys are "<sample>||<organism>||<taxon_id>", entries carry "sample".
    new_contig_data = {}
    for key, entry in contig_data.items():
        old_sample = entry.get("sample", "")
        new_sample = _new(old_sample)
        entry = dict(entry)
        entry["sample"] = new_sample
        _, _, rest = key.partition("||")
        new_key = f"{new_sample}||{rest}" if rest else new_sample
        new_contig_data[new_key] = entry
    contig_data.clear()
    contig_data.update(new_contig_data)

    # Protein/VF-AMR annotation rows carry "Specimen ID" (or occasionally "Sample").
    for lst in prot_data.values():
        for r in lst:
            for field in ("Specimen ID", "Sample", "sample"):
                if field in r and r[field] in rename_map:
                    r[field] = _new(r[field])

    # Novelty payload: {"samples": {<sample>: {...}}}.
    if novelty_data and isinstance(novelty_data.get("samples"), dict):
        new_samples = {}
        for name, sdata in novelty_data["samples"].items():
            new_samples[_new(name)] = sdata
        novelty_data["samples"] = new_samples

    summary["unmatched"] = [old for old in rename_map if old not in summary["applied"]]
    summary["applied"] = len(summary["applied"])
    return summary


# ──────────────────────────────────────────────────────────────────────────────
# JSON ingestion
# ──────────────────────────────────────────────────────────────────────────────

_TAX_RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus"]


def _collect_best_cutoffs(sample_meta):
    """Aggregate best_cutoffs across all loaded samples.

    For each granularity level (key/subkey/toplevelkey), takes the minimum
    best_threshold so the UI starts at the most conservative recommended cutoff.
    Returns a dict in the same shape as a single sample's best_cutoffs, or None.
    """
    levels = ("key", "subkey", "toplevelkey")
    aggregated = {}
    for level in levels:
        thresholds = []
        for meta in sample_meta.values():
            bc = meta.get("best_cutoffs") or {}
            t = (bc.get(level) or {}).get("best_threshold")
            if t is not None:
                thresholds.append(float(t))
        if thresholds:
            # Use the sample whose best_threshold is the minimum as the representative
            best_meta = min(
                (m for m in sample_meta.values() if (m.get("best_cutoffs") or {}).get(level)),
                key=lambda m: float((m.get("best_cutoffs", {}).get(level) or {}).get("best_threshold") or 9999),
            )
            aggregated[level] = dict((best_meta.get("best_cutoffs") or {}).get(level) or {})
            aggregated[level]["best_threshold"] = min(thresholds)
    return aggregated or None

_VALID_MICROBIAL_CATS = {"Primary", "Commensal", "Opportunistic", "Potential", "Uncategorized"}
# Blank, unrecognised or legacy ("Unknown") categories become "Uncategorized"
# (microbial_category.py).
_mcat = normalize_category


def _resolve_microbial_cats(cat_args):
    """Return a set of accepted microbial categories, or None to mean 'all'."""
    if not cat_args:
        return None
    lowered = [c.strip().lower() for c in cat_args]
    if "all" in lowered:
        return None  # no filtering
    result = set()
    for raw in cat_args:
        canon = raw.strip().capitalize()
        # handle "opportunistic" -> "Opportunistic", title-case normalisation
        # do a case-insensitive lookup against valid set
        matched = next(
            (v for v in _VALID_MICROBIAL_CATS
             if v.lower() == raw.strip().lower() or (raw.strip().lower() == "unknown" and v == "Uncategorized")),
            None,
        )
        if matched:
            result.add(matched)
        else:
            print(
                f"[make_report] WARNING: --microbial_category value {raw!r} is not recognised "
                f"(valid: {sorted(_VALID_MICROBIAL_CATS)} or 'all'); ignoring.",
                file=sys.stderr,
            )
    return result or None  # if everything was invalid, fall back to no filter


# Text columns made from NCBI taxdump fields of the paths JSON (organism_names.py, taxon_info.py).
_TAXDUMP_COLS = ("Scientific Name", "Common Name", "Equivalent Names", "Potential Hosts")


def _taxdump_cols(node):
    """Columns for the taxdump fields a node carries. assets/src/js/27_file_upload.js
    (_taxdumpCols) mirrors this for uploads."""
    cols = {
        "Scientific Name":  str(node.get("scientific_name") or ""),
        "Common Name":      str(node.get("common_name") or ""),
        "Equivalent Names": "; ".join(node.get("equivalent_names") or []),
        "Potential Hosts":  ", ".join(node.get("hosts") or []),
        "NCBI Image":       (node.get("images") or [])[:3],  # hidden column
    }
    return {c: v for c, v in cols.items() if v}


def _flatten_organism(org, sample_name, sample_type, total_reads,
                      species_parent=None, genus_parent=None, level="Strain"):
    """
    Flatten one organism entry (any hierarchy level) into a flat dict
    suitable for the tabular view and all plots.

    species_parent / genus_parent: the subkey (species) and toplevelkey (genus)
    group objects this organism rolls up into. Their tass_score is attached as
    Species TASS / Genus TASS so the UI can show that a strain failing its own
    threshold may still be detected at the species or genus level (LCA-aware
    rollup). For a row that IS already the species/genus level, the parent of
    that same level points to itself.
    """
    strain_reads = float(org.get("numreads", 0) or 0)
    pct = strain_reads / max(1, total_reads) * 100.0
    covered = int(org.get("covered_bases", 0) or 0)
    genome_len = int(org.get("length", 0) or 0)
    breadth_pct = round(min(100.0, covered / genome_len * 100), 2) if genome_len > 0 else 0.0
    tass = float(org.get("tass_score", 0) or 0)

    tax = org.get("taxonomy", {})

    # ── ANI annotation (set by match_paths.py when the ANI matrix is enabled) ──
    # Presence of the 'high_ani_matches' key — even as an empty list — signals
    # that ANI was computed for this run. Its absence means the data predates
    # ANI support, so ANI-dependent views fall back to an "out of date /
    # unsupported" state for this sample.
    _ani_annotated = 'high_ani_matches' in org
    _ani_list = [
        {"key": str(m.get("key", "")), "ani_pct": round(float(m.get("ani_pct", 0) or 0), 2)}
        for m in (org.get('high_ani_matches') or []) if isinstance(m, dict)
    ]

    # Parent-level TASS (species = subkey, genus = toplevelkey). Fall back to the
    # organism's own TASS when a parent level is absent so the rollup never
    # under-reports the row itself.
    _species_src = species_parent if species_parent is not None else org
    _genus_src = genus_parent if genus_parent is not None else (species_parent if species_parent is not None else org)
    species_tass = float(_species_src.get("tass_score", tass) or 0)
    genus_tass = float(_genus_src.get("tass_score", tass) or 0)
    species_name = str(_species_src.get("name", org.get("name", "")) or "")
    genus_name = str(_genus_src.get("name", "") or tax.get("genus", "") or "")

    # The record that partitioned its presence score across this row: the
    # species for a strain row, the genus for a species row. A genus row has no
    # parent, so it carries no assignment verdict.
    if level == "Strain":
        _assign_src = species_parent if species_parent is not None else {}
    elif level == "Species":
        _assign_src = genus_parent if genus_parent is not None else {}
    else:
        _assign_src = {}

    # ── Region masking (match_paths --mask_bed / --fcs) ──────────────────
    # Present only in masked runs. "Genome Length (bp)" / "Breadth %" above
    # are then over the SCORED (unmasked or targeted) bases; these columns say
    # how much was taken out. Rows from unmasked samples get blanks (see
    # _MASK_COLS fill in main) so mixed runs still line up.
    _mask_cols = {}
    if "mask_reads_total" in org or "length_full" in org:
        _mt = float(org.get("mask_reads_total", 0) or 0)
        _mm = float(org.get("mask_reads_masked", 0) or 0)
        _mask_cols = {
            "Masked Reads":            int(_mm),
            "Masked Reads %":          round(100.0 * _mm / _mt, 2) if _mt > 0 else 0.0,
            "Full Genome Length (bp)": int(org.get("length_full", genome_len) or 0),
            "Masked bp":               int(org.get("masked_bp", 0) or 0),
            "Masked bp %":             round(100.0 * float(org.get("mask_bp_fraction", 0) or 0), 3),
            "Mask Penalty":            round(float(org.get("mask_penalty", 1.0) or 0), 4),
        }
    # Before/after TASS (match_paths --mask_compare): the same organism scored
    # WITHOUT the mask. The report shows these on hover / behind a right-panel
    # toggle; the Table tab lists them with the other masking columns.
    _mc = org.get("mask_compare")
    if isinstance(_mc, dict):
        _mask_cols.update({
            "TASS (unmasked)":       round(float(_mc.get("tass_unmasked", 0) or 0), 4),
            "TASS Change (mask)":    round(float(_mc.get("tass_delta", 0) or 0), 4),
            "Reads (unmasked)":      int(float(_mc.get("reads_unmasked", 0) or 0)),
            "Breadth % (unmasked)":  round(float(_mc.get("breadth_unmasked", 0) or 0), 2),
        })
    # Adaptive TASS (match_paths --adaptive_tass): an ADDITIONAL score beside the
    # standard TASS ("TASS Score" stays standard and drives every cutoff), the
    # change from standard, and why. Absent from default runs.
    _ad = org.get("adaptive_tass")
    if isinstance(_ad, dict):
        _av = org.get("tass_score_adaptive")
        _av = float(_av) if _av is not None else None
        _mask_cols.update({
            "TASS (adaptive)":        round(_av, 4) if _av is not None else None,
            "TASS Change (adaptive)": round(_av - tass, 4) if _av is not None else None,
            "Adaptive Penalty":       round(float(_ad.get("penalty", 1.0) or 0), 4),
            "Adaptive Cutoff Shift":  _ad.get("cutoff_shift"),
            "Adaptive Reasons":       "; ".join(_ad.get("reasons") or []),
        })
    _fcs = org.get("fcs_assembly") or {}
    if _fcs:
        _mask_cols["FCS Assembly"] = _fcs.get("assembly", "")
        _mask_cols["FCS Contaminated bp"] = (int(_fcs["contaminant_bp"])
                                             if _fcs.get("contaminant_bp") not in (None, "") else None)

    # ── Illumina index hopping (bin/index_hopping.py, --index_hopping) ────
    # Present only on samples matched in an index-hopping table. Flag only:
    # TASS / Passes Threshold above are unchanged. Back-filled on every row
    # (_HOP_COLS in main) so mixed runs still line up.
    _hop_cols = {}
    _hop = org.get("index_hop")
    if isinstance(_hop, dict):
        _rate = _hop.get("top_donor_rate")
        _hop_cols = {
            "Index Hop Suspect":        bool(_hop.get("suspect", False)),
            "Index Hop Expected Reads": round(float(_hop.get("expected_reads", 0) or 0), 2),
            "Index Hop Explained %":    round(100.0 * float(_hop.get("explained_fraction", 0) or 0), 1),
            "Index Hop p":              round(float(_hop.get("p_value", 0) or 0), 4),
            "Index Hop Source":         _hop.get("top_donor") or "",
            "Index Hop Source Reads":   (int(_hop["top_donor_reads"])
                                         if _hop.get("top_donor_reads") is not None else None),
            "Index Hop Rate %":         round(100.0 * float(_rate), 5) if _rate is not None else None,
            "Index Hop Rate Source":    _hop.get("rate_source") or "",
        }
    # Donor side: this organism's reads may have hopped INTO flagged detections
    # of other samples (a light note, never a flag).
    _src = org.get("index_hop_source")
    if isinstance(_src, dict) and _src.get("recipients"):
        _hop_cols["Index Hop Source Of"] = index_hop_source_text(_src)
        _hop_cols["Index Hop Reads Out"] = round(float(_src.get("expected_out", 0) or 0), 2)

    # Strain behind a species-taxid reference (bin/reference_strain.py). A separate
    # column: "Detected Organism" is a join key across the report.
    _ref_cols = ({"Reference Strain": str(org["reference_strain"])}
                 if level == "Strain" and org.get("reference_strain") else {})
    # NCBI's names, hosts and pictures: separate columns for the same reason.
    _ref_cols.update(_taxdump_cols(org))

    if int(org.get("hmp_site_count", 0) or 0) > 0:
        _HMP_JSON_SRC[(str(sample_name), str(org.get("key", "")), str(level),
                       str(org.get("name", "Unknown")))] = {k: org.get(k) for k in _HMP_JSON_KEYS}

    return {
        "Specimen ID":         sample_name,
        "Sample Type":         sample_type,
        "Detected Organism":   org.get("name", "Unknown"),
        "TASS Score":          round(tass, 100),  # 4th col — 0–100 scale for display
        "Taxonomic ID #":      str(org.get("key", "")),
        "Subkey":              str(org.get("subkey", org.get("key", ""))),
        "Microbial Category":  _mcat(org.get("microbial_category")),
        "Ann Class":           org.get("annClass", ""),
        "IsAnnotated":         "Yes" if org.get("is_annotated", "No") == "Yes" else "No",
        "High Consequence":    bool(org.get("high_cons", False)),
        "Mol Type":            org.get("mol_type", ""),
        "Status":              org.get("status", ""),
        "# Reads Aligned":     int(strain_reads),
        "% Reads":             round(pct, 4),
        "Coverage":            round(min(100.0, (org.get("coverage", 0) or 0) * 100), 1),
        "Covered Bases":       covered,
        "Genome Length (bp)":  genome_len,
        "Breadth %":           breadth_pct,
        "Mean Depth":          round(float(org.get("meandepth", 0) or 0), 2),
        "Gini Coefficient":    round(float(org.get("gini_coefficient", 0) or 0), 3),
        "Mean MapQ":           round(float(org.get("meanmapq", 0) or 0), 1),
        "Mean BaseQ":          round(float(org.get("meanbaseq", 0) or 0), 1),
        "Minhash Score":       round(float(org.get("minhash_reduction", 0) or 0), 3),
        "Breadth Score":       round(float(org.get("breadth_log_score", 0) or 0), 3),
        "MapQ Score":          round(float(org.get("mapq_score", 0) or 0), 3),
        "Disparity Score":     round(float(org.get("disparity", 0) or 0), 3),
        "Diamond Identity":    round(float(org.get("diamond_identity", 0) or 0), 1),
        # MicrobeRT (mmbert) classifier probability + model name. mmbert is a
        # 0–1 probability; surfaced here as a 0–100 % to match the PDF report.
        # Kept None when absent so the column renders blank rather than 0.
        "MicrobeRT Probability": (round(float(org.get("mmbert")) * 100, 2)
                                  if org.get("mmbert") not in (None, "")
                                  else None),
        "MicrobeRT Model":     org.get("mmbert_model") or "",
        "K2 Reads":            int(org.get("k2_reads", 0) or 0),
        "RPM":                 round(float(org.get("rpm", 0) or 0), 2),
        "RPKM":                round(float(org.get("rpkm", 0) or 0), 4),
        "Passes Threshold":    bool(org.get("passes_threshold", False)),
        # ANI annotation: capability flag + list of high-ANI partner taxa
        # ({key, ani_pct}). Consumed by the cross-sample Feature Compare view and
        # by client-side capability detection (absence ⇒ ANI unsupported).
        "ANI Annotated":       _ani_annotated,
        "High ANI Matches":    _ani_list,
        # Taxonomic rollup level of this row: "Strain" (key), "Species" (subkey),
        # or "Genus" (toplevelkey). Lets the UI switch the view granularity and
        # surface a species/genus summary row when its children fail their own
        # threshold. Strain rows are the default view.
        "Level":               level,
        # Parent-level rollup TASS — lets the UI show a strain that fails its own
        # threshold but is still detected at the species (subkey) or genus
        # (toplevelkey) level. Pass/fail itself is computed client-side against
        # the active threshold, so only the scores are emitted here.
        "Species TASS":        round(species_tass, 4),
        "Genus TASS":          round(genus_tass, 4),
        # ── Presence vs assignment ────────────────────────────────────────
        # "TASS Score" answers "is this taxon present?" and is monotone up the
        # tree, so N conspecific strains of a present species all score high.
        # These answer the different question "given the parent is present,
        # which child is it?" -- a partition of the parent's confidence weighted
        # by each child's DISCRIMINATING read evidence. Near-identical siblings
        # share it out and drop away; the parent stays high. Status is the
        # parent's verdict on whether a child-level call is supportable at all
        # (resolved / ambiguous / unresolved).
        "Assignment Confidence": round(float(org.get("assignment_confidence", tass) or 0), 4),
        "Assignment Share":      round(float(org.get("assignment_share", 1.0) or 0), 4),
        "Discriminating Fraction": round(float(org.get("discriminating_fraction", 1.0) or 0), 4),
        "Assignment Status":     str(_assign_src.get("child_assignment_status", "") or ""),
        "Child Discriminability": round(float(_assign_src.get("child_discriminability", 0) or 0), 4),
        "Species Name":        species_name,
        "Genus Name":          genus_name,
        # taxonomy
        "Kingdom":             tax.get("kingdom", ""),
        "Domain":             tax.get("domain", ""),
        "Superkingdom":        tax.get("superkingdom", ""),
        "Phylum":              tax.get("phylum", ""),
        "Class":               tax.get("class", ""),
        "Order":               tax.get("order", ""),
        "Family":              tax.get("family", ""),
        "Genus":               tax.get("genus", ""),
        # Inputs for the Metrics > Weight Explorer live re-scoring (hidden column)
        "TASS Inputs":         _tass_inputs(org),
        **_mask_cols,
        **_hop_cols,
        **_ref_cols,
    }

def _tass_inputs(org):
    """Per-organism TASS inputs for the report's Weight Explorer (Metrics tab),
    which re-scores every organism live from these with user-dragged weights
    (assets/src/js/61_weight_explorer.js mirrors compute_tass_score). Compact
    keys keep the payload small; the column is hidden from the table.
      b breadth_log_score  m minhash_reduction (as gated)  g gini_coefficient
      d disparity  h hmp_percentile  q mapq_score  k k2_disparity_score
      i diamond identity  a abundance_confidence  p plasmid_score
      s score_power_scale  mk mask_penalty  r rescue_penalty
      c own score before the monotone rollup floor (0-100; parent levels only)"""
    def _f(v, d=0.0):
        try:
            return round(float(v), 6) if v is not None else d
        except (TypeError, ValueError):
            return d
    _dia = org.get("diamond") if isinstance(org.get("diamond"), dict) else {}
    out = {
        "b": _f(org.get("breadth_log_score")),
        "m": _f(org.get("minhash_reduction")),
        "g": _f(org.get("gini_coefficient")),
        "d": _f(org.get("disparity")),
        "h": _f(org.get("hmp_percentile")),
        "q": _f(org.get("mapq_score")),
        "k": _f(org.get("k2_disparity_score")),
        "i": _f(_dia.get("identity", org.get("diamond_identity"))),
        "a": _f(org.get("abundance_confidence")),
        "p": _f(org.get("plasmid_score")),
        "s": _f(org.get("score_power_scale"), 1.0),
        "mk": _f(org.get("mask_penalty"), 1.0),
        "r": _f(org.get("rescue_penalty"), 1.0),
    }
    if org.get("tass_score_computed") is not None:
        out["c"] = _f(org.get("tass_score_computed"))
    return out


# Columns _flatten_organism adds only for masked samples / FCS-annotated
# organisms. main() back-fills them on every row when any row has them, so
# they appear in the table (whose column list comes from the first row).
_MASK_COLS = ["Masked Reads", "Masked Reads %", "Full Genome Length (bp)", "Masked bp",
              "Masked bp %", "Mask Penalty", "FCS Assembly", "FCS Contaminated bp",
              "TASS (unmasked)", "TASS Change (mask)", "Reads (unmasked)", "Breadth % (unmasked)",
              # --adaptive_tass
              "TASS (adaptive)", "TASS Change (adaptive)", "Adaptive Penalty",
              "Adaptive Cutoff Shift", "Adaptive Reasons"]

# Columns _flatten_organism adds only for samples matched in an index-hopping
# table (bin/index_hopping.py). Back-filled like _MASK_COLS.
_HOP_COLS = ["Index Hop Suspect", "Index Hop Expected Reads", "Index Hop Explained %", "Index Hop p",
             "Index Hop Source", "Index Hop Source Reads", "Index Hop Rate %", "Index Hop Rate Source",
             "Index Hop Source Of", "Index Hop Reads Out"]


def index_hop_source_text(src):
    """'Negative_Control_Miseq (~16.6), S2 (~0.8)' -- samples this organism's reads
    may have hopped into (flagged there), with the expected reads. Mirrored by
    _ttHopSourceText in assets/src/js/54_index_hopping.js."""
    return ", ".join(f"{r.get('sample', '')} (~{float(r.get('expected_reads', 0) or 0):.1f})"
                     for r in (src.get("recipients") or []))

# Default organism rule installed when any detection is an index-hop suspect.
INDEX_HOP_FLAG_RULE = {"on": True, "action": "flag",
                       "conds": [{"source": "col", "field": "Index Hop Suspect", "op": "==", "value": "true"}]}


# ── ODR (PDF) membership ──────────────────────────────────────────────────────
# The fields odr_selection reads. The selection runs on a light copy of the tree
# because create_report.py rescales TASS (<= 1 → x100) and we must not touch the
# values the HTML report shows.
_ODR_NODE_FIELDS = (
    "name", "key", "subkey", "subkeyname", "toplevelkey", "toplevelname", "tass_score",
    "microbial_category", "numreads", "sampletype", "normalized_sample_site",
    "is_annotated", "sample_name",
)


def _odr_shadow(node):
    s = {k: node[k] for k in _ODR_NODE_FIELDS if k in node}
    s["_orig"] = node
    if node.get("members"):
        s["members"] = [_odr_shadow(m) for m in node["members"]]
    return s


def odr_listed_ids(json_data, odr):
    """id() of every organism node in this paths JSON that the ODR PDF draws as
    a row of its main table — a strain row, or a species (subkey) summary row —
    via the same odr_selection calls create_report.py makes. None when ``odr``
    (the parsed args) is None."""
    if odr is None:
        return None
    shadows = [_odr_shadow(g) for g in (json_data.get("organisms") or []) if isinstance(g, dict)]
    _scale_tass_in_tree(shadows)
    meta = json_data.get("metadata") or {}
    per_meta = {meta["sample_name"]: meta} if meta.get("sample_name") else {}
    by_sample = {}
    for sg in shadows:
        by_sample.setdefault(sg.get("sample_name", "Unknown Sample"), []).append(sg)
    ids = set()
    # The PDF picks its layout per create_report.py call; the pipeline makes one
    # per sample, so decide it per paths JSON.
    use_subkey = odr_use_subkey(shadows, no_subkey=bool(getattr(odr, "no_subkey", False)))
    for sn, sgs in by_sample.items():
        min_conf, _src = get_sample_min_conf(sn, sgs, getattr(odr, "min_conf", None), input_metadata=per_meta)
        for _kind, node in odr_listed_rows(sgs, odr, min_conf, use_subkey=use_subkey):
            orig = node.get("_orig")  # None for legacy flat data's synthetic groups
            if orig is not None:
                ids.add(id(orig))
    return ids


def odr_payload(args):
    """BOOT.odr: what the report's PDF (ODR) view needs to explain itself and to
    tag rows that arrive without an ``In ODR`` flag (browser uploads)."""
    return {
        "categories": odr_categories(args),
        "show": {f: bool(getattr(args, f, False)) for f in ODR_SHOW_FLAGS},
        "min_conf": getattr(args, "min_conf", None),
        "no_subkey": bool(getattr(args, "no_subkey", False)),
    }


def _iter_organisms(json_data, sample_name, mintass=0, microbial_cats=None, odr=None):
    """Yield flat organism dicts from a parsed paths JSON.

    microbial_cats: set of accepted microbial_category strings, or None to allow all.
    odr: parsed args carrying min_conf + the --show_* flags; when given, every row
         gets two flags:
           "ODR Row" — the ODR PDF draws a row for exactly this record (a strain
                       row, or a species summary row);
           "In ODR"  — this record or anything under it is drawn (what the
                       Species / Genus views filter on).
    """
    meta = json_data.get("metadata", {})
    sample_type = meta.get("sample_type", "unknown")
    total_reads = int(meta.get("total_reads", 1) or 1)
    _odr_ids = odr_listed_ids(json_data, odr)

    def _subtree(node):
        out = [node]
        for k in node.get("members") or []:
            out.extend(_subtree(k))
        return out

    def _flat(org, *a, **kw):
        row = _flatten_organism(org, *a, **kw)
        if _odr_ids is not None:
            row["ODR Row"] = id(org) in _odr_ids
            row["In ODR"] = any(id(n) in _odr_ids for n in _subtree(org))
        return row

    def _cat_ok(org):
        if microbial_cats is None:
            return True
        return _mcat(org.get("microbial_category")) in microbial_cats

    # grp = toplevelkey (genus) group; sk_m = subkey (species) group; strain = key.
    #
    # Leaf nodes (the organisms actually shown in the default view) are emitted as
    # Level="Strain". For every group that has children we ALSO emit a summary row
    # one level up — Level="Species" for a subkey group with strain members, and
    # Level="Genus" for a genus group with members — carrying that group's own
    # aggregate TASS/coverage. These summary rows let the UI roll up to the
    # species/genus level and surface a species hit even when every child strain
    # falls below the active cutoff. They are hidden in the default Strain view
    # unless promoted by the rollup.
    for grp in json_data.get("organisms", []):
        grp_has_members = bool(grp.get("members"))
        for sk_m in grp.get("members", []):
            sk_has_members = bool(sk_m.get("members"))
            for strain in sk_m.get("members", []):
                if float(strain.get("tass_score", 0) or 0) >= mintass and _cat_ok(strain):
                    yield _flat(strain, sample_name, sample_type, total_reads,
                                            species_parent=sk_m, genus_parent=grp,
                                            level="Strain")
            if sk_has_members:
                # species summary row over its strain members
                if float(sk_m.get("tass_score", 0) or 0) >= mintass and _cat_ok(sk_m):
                    yield _flat(sk_m, sample_name, sample_type, total_reads,
                                            species_parent=sk_m, genus_parent=grp,
                                            level="Species")
            else:
                # no nested strains: the subkey node is itself the leaf
                if float(sk_m.get("tass_score", 0) or 0) >= mintass and _cat_ok(sk_m):
                    yield _flat(sk_m, sample_name, sample_type, total_reads,
                                            species_parent=sk_m, genus_parent=grp,
                                            level="Strain")
        if grp_has_members:
            # genus summary row over its species/strain members
            if float(grp.get("tass_score", 0) or 0) >= mintass and _cat_ok(grp):
                yield _flat(grp, sample_name, sample_type, total_reads,
                                        species_parent=grp, genus_parent=grp,
                                        level="Genus")
        else:
            # no members at all: the genus node is itself the leaf
            if float(grp.get("tass_score", 0) or 0) >= mintass and _cat_ok(grp):
                yield _flat(grp, sample_name, sample_type, total_reads,
                                        species_parent=grp, genus_parent=grp,
                                        level="Strain")


def load_json_inputs(paths, mintass=0, microbial_cats=None, odr=None):
    """Return flat organism rows, per-sample metadata, and per-organism contig data."""
    rows = []
    sample_meta = {}
    # contig_data: dict keyed by "<sample>||<organism_name>||<taxon_id>"
    # value: {contigs: [...], depth_histogram: {...}}
    contig_data = {}

    for path in paths:
        path = path.strip()
        if not os.path.isfile(path):
            # A path that isn't a file but globs to itself (e.g. a dangling
            # symlink) would recurse forever below -- treat it as missing.
            expanded = [p for p in glob.glob(path) if p != path]
            if not expanded:
                print(f"[make_report] WARNING: cannot find {path!r}, skipping", file=sys.stderr)
                continue
            for p in expanded:
                rows_, sm_, cd_ = load_json_inputs([p], mintass=mintass, microbial_cats=microbial_cats, odr=odr)
                rows.extend(rows_)
                sample_meta.update(sm_)
                contig_data.update(cd_)
            continue

        try:
            with open(path) as fh:
                data = json.load(fh)
        except Exception as exc:
            print(f"[make_report] WARNING: failed to parse {path}: {exc}", file=sys.stderr)
            continue

        # ── Combined all.samples.json: expand into per-sample loads ──────────
        if data.get("taxtriage_combined") and isinstance(data.get("samples"), list):
            print(f"[make_report] Detected combined JSON {path!r} with "
                  f"{len(data['samples'])} sample(s); expanding...")
            for sample_data in data["samples"]:
                s_meta = sample_data.get("metadata", {})
                s_name = s_meta.get("sample_name",
                                     os.path.basename(path).split(".")[0])
                sample_meta[s_name] = s_meta
                for row in _iter_organisms(sample_data, s_name,
                                           mintass=mintass,
                                           microbial_cats=microbial_cats,
                                           odr=odr):
                    rows.append(row)
                _STRIP = {'members', 'subkey', 'key', 'toplevelkey'}
                for grp in sample_data.get("organisms", []):
                    for sk_m in grp.get("members", []):
                        if float(sk_m.get('tass_score', 0) or 0) < mintass:
                            continue
                        if microbial_cats is not None and _mcat(sk_m.get('microbial_category')) not in microbial_cats:
                            continue
                        for strain in sk_m.get("members", []):
                            if float(strain.get('tass_score', 0) or 0) < mintass:
                                continue
                            if microbial_cats is not None and _mcat(strain.get('microbial_category')) not in microbial_cats:
                                continue
                            _contigs = strain.get("contigs")
                            _dhist   = strain.get("depth_histogram")
                            _bhist   = strain.get("breadth_histogram")
                            if _contigs or _dhist or _bhist:
                                _key = f"{s_name}||{strain.get('name','')}||{strain.get('key','')}"
                                _cd_entry = {
                                    "sample":          s_name,
                                    "organism":        strain.get("name", "Unknown"),
                                    "taxon_id":        str(strain.get("key", "")),
                                    "contigs":         [{k: v for k, v in c.items() if k not in _STRIP} for c in (_contigs or [])],
                                    "depth_histogram": _dhist or {},
                                }
                                if _bhist:
                                    _cd_entry["breadth_histogram"] = _bhist
                                if strain.get("depth_profile"):
                                    _cd_entry["depth_profile"] = strain["depth_profile"]
                                contig_data[_key] = _cd_entry
            continue

        meta = data.get("metadata", {})
        sample_name = meta.get("sample_name", os.path.basename(path).split(".")[0])
        sample_meta[sample_name] = meta

        for row in _iter_organisms(data, sample_name, mintass=mintass, microbial_cats=microbial_cats, odr=odr):
            rows.append(row)

        # Extract per-contig and depth-histogram data from each strain
        _STRIP = {'members', 'subkey', 'key', 'toplevelkey'}
        for grp in data.get("organisms", []):
            for sk_m in grp.get("members", []):
                if float(sk_m.get('tass_score', 0) or 0) < mintass:
                    continue
                if microbial_cats is not None and _mcat(sk_m.get('microbial_category')) not in microbial_cats:
                    continue
                for strain in sk_m.get("members", []):
                    if float(strain.get('tass_score', 0) or 0) < mintass:
                        continue
                    if microbial_cats is not None and _mcat(strain.get('microbial_category')) not in microbial_cats:
                        continue
                    _contigs = strain.get("contigs")
                    _dhist   = strain.get("depth_histogram")
                    _bhist   = strain.get("breadth_histogram")
                    if _contigs or _dhist or _bhist:
                        _key = f"{sample_name}||{strain.get('name','')}||{strain.get('key','')}"
                        _cd_entry = {
                            "sample":          sample_name,
                            "organism":        strain.get("name", "Unknown"),
                            "taxon_id":        str(strain.get("key", "")),
                            "contigs":         [{k: v for k, v in c.items() if k not in _STRIP} for c in (_contigs or [])],
                            "depth_histogram": _dhist or {},
                        }
                        if _bhist:
                            _cd_entry["breadth_histogram"] = _bhist
                        if strain.get("depth_profile"):
                            _cd_entry["depth_profile"] = strain["depth_profile"]
                        contig_data[_key] = _cd_entry

    return rows, sample_meta, contig_data


# ──────────────────────────────────────────────────────────────────────────────
# TSV / XLSX fallback ingestion
# ──────────────────────────────────────────────────────────────────────────────

def load_tabular_input(path, mintass=0, microbial_cats=None):
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        df = pd.read_excel(path, dtype=str)
    else:
        df = pd.read_csv(path, sep="\t", dtype=str)
    df = df[df['TASS Score'].astype(float) >= mintass].copy()
    if microbial_cats is not None and 'Microbial Category' in df.columns:
        df = df[df['Microbial Category'].isin(microbial_cats)].copy()
    df.columns = df.columns.str.strip()
    if "Detected Organism" in df.columns:
        df["Detected Organism"] = df["Detected Organism"].str.replace("°", "", regex=False).str.strip()
    if "Index" in df.columns:
        df = df.drop(columns=["Index"], errors="ignore")
    if "index" in df.columns:
        df = df.drop(columns=["index"], errors="ignore")
    df = df.where(pd.notnull(df), None)
    return df.to_dict(orient="records"), {}


# ──────────────────────────────────────────────────────────────────────────────
# Protein annotation ingestion  (only --annotate_proteins / --annotate_meta)
# ──────────────────────────────────────────────────────────────────────────────

def load_novelty(novelty_json, download_paths):
    """
    Read the combined all.novelty.json (NOVELTY_COLLECT) and return
      (novelty_payload, downloads)
    where novelty_payload = {"samples": {<sample>: {"summary": {...}, "candidates": [...]}}}
    and downloads = [{"label": <sample or "All samples">, "kind": "json"|"xlsx",
                      "filename": <basename>}, ...] for the report's download links.
    Returns ({"samples": {}}, []) when nothing usable is provided.
    """
    payload = {"samples": {}, "classifier": ""}
    if novelty_json:
        p = novelty_json.strip()
        if p and os.path.isfile(p):
            try:
                with open(p, encoding="utf-8") as fh:
                    data = json.load(fh)
                payload["samples"] = data.get("samples", {}) or {}
                payload["classifier"] = data.get("classifier", "") or ""
            except Exception as exc:  # noqa: BLE001
                print(f"[make_report] WARNING: cannot read novelty json {p}: {exc}",
                      file=sys.stderr)

    # Build download link descriptors from the staged files (basenames only — the files are
    # published next to all.odr.html, so relative links resolve).
    downloads = []
    seen = set()
    for path in (download_paths or []):
        name = os.path.basename((path or "").strip())
        if not name or name in seen or name.startswith("NO_FILE") or name.startswith("~"):
            continue
        if not (name.endswith(".json") or name.endswith(".xlsx")):
            continue
        seen.add(name)
        kind = "xlsx" if name.endswith(".xlsx") else "json"
        if name.startswith("all.novelty"):
            label = "All samples (combined)"
        else:
            # strip the .novelty.json / .novelty.xlsx suffix to recover the sample name
            label = name.split(".novelty.")[0]
        downloads.append({"label": label, "kind": kind, "filename": name})

    # Stable order: combined first, then per-sample alphabetical, xlsx before json within a group.
    downloads.sort(key=lambda d: (not d["filename"].startswith("all.novelty"),
                                  d["label"].lower(), d["kind"]))
    return payload, downloads


# ──────────────────────────────────────────────────────────────────────────────
# Pathogen reference sheet (assets/pathogen_sheet.csv)
# ──────────────────────────────────────────────────────────────────────────────

# Severity ranking used when a genus rolls up many species with mixed status.
_PATH_SEVERITY = {"primary": 4, "opportunistic": 3, "potential": 2, "commensal": 1}

# Ranks for which a first-token / name genus rollup is meaningful. Deliberately
# excludes "no rank" so phage / environmental / clade entries (e.g. "Bacillus
# phage SPBc2") are NOT mis-attributed to a host genus. Exact taxid/name matches
# still apply to every candidate regardless of rank.
_PATH_ROLLUP_RANKS = {"genus", "species", "subspecies", "strain", "serotype", "serovar"}


def load_pathogens(path):
    """
    Read the pathogen reference sheet into compact lookups the report can use to
    flag novelty candidates and VF/AMR hits that correspond to listed pathogens
    even when nothing aligned. Returns:

      {
        "by_taxid": {"<taxid>": {n,c,s,hc,g}, ...},   # exact NCBI taxid
        "by_name":  {"<lower name>": {n,c,s,hc,g}, ...},
        "by_genus": {"<lower genus>": {c,hc,n}, ...},  # genus rollup (most-severe class)
      }

    where each record carries: n=name, c=general_classification (lower),
    s=status, hc=high_consequence (bool), g=genus (lower).
    Returns empty lookups when no sheet is supplied or it cannot be read.
    """
    out = {"by_taxid": {}, "by_name": {}, "by_genus": {}}
    if not path:
        return out
    p = path.strip()
    if not p or not os.path.isfile(p):
        if p:
            print(f"[make_report] WARNING: pathogen sheet not found: {p}", file=sys.stderr)
        return out

    by_taxid, by_name, by_genus = out["by_taxid"], out["by_name"], out["by_genus"]
    try:
        with open(p, newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                taxid = (r.get("taxid") or "").strip()
                name = (r.get("name") or "").strip()
                cls = (r.get("general_classification") or "").strip().lower()
                status = (r.get("status") or "").strip()
                hc = (r.get("high_consequence") or "").strip().upper() in ("TRUE", "1", "YES", "Y")
                genus = (r.get("genus") or "").strip()
                gl = genus.lower()
                rec = {"n": name, "c": cls, "s": status, "hc": hc, "g": gl}
                if taxid:
                    by_taxid.setdefault(taxid, rec)
                if name:
                    by_name.setdefault(name.lower(), rec)
                if gl:
                    g = by_genus.get(gl)
                    if g is None:
                        by_genus[gl] = {"c": cls, "hc": hc, "n": 1}
                    else:
                        g["n"] += 1
                        if _PATH_SEVERITY.get(cls, 0) > _PATH_SEVERITY.get(g["c"], 0):
                            g["c"] = cls
                        g["hc"] = g["hc"] or hc
    except Exception as exc:  # noqa: BLE001
        print(f"[make_report] WARNING: cannot read pathogen sheet {p}: {exc}", file=sys.stderr)
    return out


def _match_pathogen(taxid, name, rank, paths):
    """
    Resolve a (taxid, name, rank) triple against the pathogen lookups.
    Order: exact taxid -> exact name -> genus rollup (genus-rank uses the name;
    species/strain uses the first name token). Returns a compact descriptor or None.
    """
    by_taxid, by_name, by_genus = paths["by_taxid"], paths["by_name"], paths["by_genus"]
    taxid = str(taxid or "").strip()
    name = str(name or "").strip()
    rank = str(rank or "").strip().lower()

    if taxid and taxid in by_taxid:
        h = by_taxid[taxid]
        return {"match": "taxid", "name": h["n"], "class": h["c"], "status": h["s"], "hc": bool(h["hc"])}
    if name and name.lower() in by_name:
        h = by_name[name.lower()]
        return {"match": "name", "name": h["n"], "class": h["c"], "status": h["s"], "hc": bool(h["hc"])}
    if name and by_genus and rank in _PATH_ROLLUP_RANKS:
        if rank == "genus":
            gkey = name.lower()
        else:
            # First-token rollup for species/strain. Skip phage/host-virus/satellite
            # species (e.g. "Escherichia phage D6") so they are NOT mis-attributed to
            # the host bacterial genus; an exact taxid/name match would already win.
            low = name.lower()
            gkey = "" if any(w in low for w in (" phage", "prophage", " virus", " satellite")) \
                else name.split()[0].lower()
        if gkey and gkey in by_genus:
            g = by_genus[gkey]
            return {"match": "genus", "name": gkey.capitalize(), "class": g["c"],
                    "status": "", "hc": bool(g["hc"]), "genus_n": g.get("n", 0)}
    return None


def annotate_novelty_pathogens(novelty_data, paths):
    """
    Stamp each novelty candidate that corresponds to a listed pathogen with a
    `pathogen` descriptor (in place). No-op when no pathogen sheet was loaded.
    Returns the number of candidates flagged.
    """
    if not (paths["by_taxid"] or paths["by_name"] or paths["by_genus"]):
        return 0
    n = 0
    for _sname, sdata in (novelty_data.get("samples") or {}).items():
        for c in (sdata.get("candidates") or []):
            hit = _match_pathogen(c.get("taxid"), c.get("name"), c.get("rank"), paths)
            if hit:
                c["pathogen"] = hit
                n += 1
    return n


# ──────────────────────────────────────────────────────────────────────────────
# VF/AMR taxid resolution (bvbrc specialty-gene reference) + pathogen stamping
# ──────────────────────────────────────────────────────────────────────────────

def load_source_taxids(path):
    """
    Read the bvbrc specialty-gene reference TSV into a lookup
        source_id -> {"species_taxid": .., "taxon_id": .., "genus_taxid": ..}
    so VF/AMR hits (which carry a Source ID but lose their taxids in the merged
    Per-Gene Hits / AMR Genes sheets) can be re-associated with a canonical taxid.
    Returns {} when no file is supplied / readable.
    """
    out = {}
    if not path:
        return out
    p = path.strip()
    if not p or not os.path.isfile(p):
        if p:
            print(f"[make_report] WARNING: VF/AMR source-taxid TSV not found: {p}", file=sys.stderr)
        return out
    try:
        with open(p, newline="", encoding="utf-8-sig") as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            for row in rdr:
                sid = (row.get("source_id") or "").strip()
                if not sid or sid in out:
                    continue
                out[sid] = {
                    "species_taxid": (row.get("species_taxid") or "").strip(),
                    "taxon_id": (row.get("taxon_id") or "").strip(),
                    "genus_taxid": (row.get("genus_taxid") or "").strip(),
                }
    except Exception as exc:  # noqa: BLE001
        print(f"[make_report] WARNING: cannot read VF/AMR source-taxid TSV {p}: {exc}", file=sys.stderr)
    return out


def _match_pathogen_taxids(taxids, name, genus, paths):
    """
    Pathogen-sheet match for a VF/AMR hit. Tries, in order: each candidate taxid
    (species_taxid → taxon_id → genus_taxid) against the sheet's taxid index, then
    the species name (exact, then 'Genus species' two-token), then the genus name.
    Returns a compact descriptor (carrying the canonical sheet genus, so genus
    rollup works even when the merged sheet's Genus column is mis-parsed) or None.
    """
    by_taxid, by_name, by_genus = paths["by_taxid"], paths["by_name"], paths["by_genus"]
    for t in taxids:
        t = str(t or "").strip()
        if t and t in by_taxid:
            h = by_taxid[t]
            return {"match": "taxid", "name": h["n"], "class": h["c"], "status": h["s"],
                    "hc": bool(h["hc"]), "genus": h["g"], "taxid": t}
    nl = str(name or "").strip().lower()
    if nl and nl in by_name:
        h = by_name[nl]
        return {"match": "name", "name": h["n"], "class": h["c"], "status": h["s"],
                "hc": bool(h["hc"]), "genus": h["g"]}
    if nl:
        two = " ".join(nl.split()[:2])
        if two and two in by_name:
            h = by_name[two]
            return {"match": "name", "name": h["n"], "class": h["c"], "status": h["s"],
                    "hc": bool(h["hc"]), "genus": h["g"]}
    gl = str(genus or "").strip().lower()
    if gl and gl in by_genus:
        g = by_genus[gl]
        return {"match": "genus", "name": gl.capitalize(), "class": g["c"], "status": "",
                "hc": bool(g["hc"]), "genus": gl, "genus_n": g.get("n", 0)}
    return None


def annotate_protein_pathogens(prot_data, source_taxids, paths):
    """
    Stamp each VF/AMR row (Per-Gene Hits + AMR Genes) with a `pathogen` descriptor
    and the taxids resolved from its Source ID (via the bvbrc reference). Lets the
    report flag listed pathogens by canonical taxid instead of relying on the merged
    sheet's (often mis-parsed) Genus/Species text. Returns the number of rows flagged.
    """
    if not (paths["by_taxid"] or paths["by_name"] or paths["by_genus"]):
        return 0
    n = 0
    for key in ("per_gene_hits", "amr_genes"):
        for r in (prot_data.get(key) or []):
            sid = str(r.get("Source ID") or r.get("source_id") or "").strip()
            st = source_taxids.get(sid, {})
            taxids = [st.get("species_taxid"), st.get("taxon_id"), st.get("genus_taxid")]
            if any(taxids):
                r["taxids"] = {k: v for k, v in st.items() if v}
            hit = _match_pathogen_taxids(
                taxids, r.get("Species") or r.get("species"),
                r.get("Genus") or r.get("genus"), paths,
            )
            if hit:
                r["pathogen"] = hit
                n += 1
    return n


# Keys of prot_data that actually carry VF/AMR annotation.
#   PROT_HIT_KEYS        — per-hit rows; a sample present here genuinely has hits.
#   PROT_ANNOTATION_KEYS — the above plus the genus rollup; any of these being
#                          non-empty means the VF/AMR tab has something to draw.
# "sample_overview" is deliberately excluded from both: create_report.py writes
# that sheet for every run (it is the TASS organism table), so treating it as
# annotation makes has_prot always True and marks every sample as covered.
PROT_HIT_KEYS = ("per_gene_hits", "amr_genes")
PROT_ANNOTATION_KEYS = PROT_HIT_KEYS + ("genus_summary",)


def load_embedded_feeds(paths):
    """
    Pull the VF/AMR and novelty payloads embedded in a combined all.odr.json.

    COMBINE_SAMPLES_JSON writes "prot_data"/"has_prot" and "novelty"/"has_novelty"
    alongside "samples" precisely so ONE file can repopulate every tab when it is
    dropped on the report. The browser reads them; make_report.py used to build
    prot_data only from -p/--annotate_reports and novelty only from -n, so
    rebuilding a report (or the demo payload) from all.odr.json alone silently
    lost the VF/AMR and Novelty tabs.

    Returns (prot_data, novelty) — either may be empty. Explicit flags win; this
    only fills gaps.
    """
    prot = {k: [] for k in ("genus_summary", "per_gene_hits", "sample_overview", "amr_genes")}
    novelty = {}
    for path in paths or []:
        path = (path or "").strip()
        if not path or not path.endswith(".json") or not os.path.isfile(path):
            continue
        try:
            with open(path, encoding="utf-8") as fh:
                data = json.load(fh)
        except Exception:
            continue  # load_json_inputs already warned about unparseable inputs
        if not isinstance(data, dict) or not data.get("taxtriage_combined"):
            continue
        embedded = data.get("prot_data")
        if isinstance(embedded, dict):
            for k in prot:
                rows = embedded.get(k)
                if isinstance(rows, list):
                    prot[k].extend(rows)
        nov = data.get("novelty")
        if isinstance(nov, dict) and nov.get("samples"):
            if not novelty:
                novelty = {"samples": {}, "classifier": nov.get("classifier", "") or ""}
            novelty["samples"].update(nov.get("samples") or {})
    return prot, novelty


def load_protein_annotations(paths, pident=0):
    """
    Read one or more protein-annotation XLSX files (sheets: Genus Summary,
    Per-Gene Hits, Sample Overview, AMR Genes) and return a dict:
      {
        "genus_summary":   [row, ...],
        "per_gene_hits":   [row, ...],
        "sample_overview": [row, ...],
        "amr_genes":       [row, ...],
      }
    Rows from multiple files are concatenated.
    """
    out = {
        "genus_summary": [],
        "per_gene_hits": [],
        "sample_overview": [],
        "amr_genes": [],
    }
    sheet_map = {
        "Genus Summary":   "genus_summary",
        "Per-Gene Hits":   "per_gene_hits",
        "Sample Overview": "sample_overview",
        "AMR Genes":       "amr_genes",
    }

    for path in (paths or []):
        path = path.strip()
        if not path or not os.path.isfile(path):
            continue
        try:
            wb = pd.read_excel(path, sheet_name=None, dtype=str)
        except Exception as exc:
            print(f"[make_report] WARNING: cannot read {path}: {exc}", file=sys.stderr)
            continue
        for sheet_name, key in sheet_map.items():
            if sheet_name in wb:
                df = wb[sheet_name].where(pd.notnull(wb[sheet_name]), None)
                # filter where %id is >= pident (if that column exists)
                if '%id' in df.columns:
                    df = df[df['%id'].astype(float) >= pident].copy()
                out[key].extend(df.to_dict(orient="records"))
    return out


def _is_amr_annotation(prop, antibiotics_class, antibiotics, source):
    """Heuristic: does an annotation row describe Antimicrobial Resistance?

    The merged report keeps VF / Drug Target / Transporter hits in "Per-Gene Hits"
    and AMR hits in "AMR Genes". The standalone annotate_report.tsv mixes them in
    one table, so route each row by its property / antibiotics fields / source.
    """
    def _s(v):
        if v is None:
            return ""
        if isinstance(v, float) and math.isnan(v):
            return ""
        return str(v)
    p = _s(prop).strip().lower()
    if any(w in p for w in ("resist", "amr", "antibiotic", "antimicrobial")):
        return True
    if _s(antibiotics_class).strip() or _s(antibiotics).strip():
        return True
    if any(w in _s(source).strip().lower() for w in ("card", "ncbiamr", "resfinder", "argannot", "amrfinder")):
        return True
    return False


def load_standalone_annotations(paths, covered_samples, pident=0):
    """
    Build supplemental VF/AMR annotation rows from standalone annotate_report.tsv
    files (annotate_report.py output) for samples NOT already represented in the
    merged protein-annotation XLSX. Samples with no reference alignment never get
    an organism hierarchy, so their de-novo annotation is otherwise dropped.

    Returns a dict shaped like load_protein_annotations()
    ({genus_summary, per_gene_hits, sample_overview, amr_genes}). Rows are emitted
    in the same column shape the report's prot_data expects, so they merge cleanly
    and still get pathogen-stamped by annotate_protein_pathogens().
    """
    out = {"genus_summary": [], "per_gene_hits": [], "sample_overview": [], "amr_genes": []}
    covered = {str(s) for s in (covered_samples or set())}
    # genus rollup accumulator: (sample, genus, property) -> {genes:set, ids:[%id], evals:[]}
    roll = {}

    expanded = []
    for path in (paths or []):
        path = (path or "").strip()
        if not path:
            continue
        if os.path.isfile(path):
            expanded.append(path)
        else:
            expanded.extend(glob.glob(path))

    for path in expanded:
        name = os.path.basename(path)
        if name.startswith("NO_FILE") or name.startswith("~"):
            continue
        # Recover the sample name from "<sample>.annotate_report.tsv/.xlsx".
        sample = name.split(".annotate_report")[0]
        if not sample or sample in covered:
            continue  # already supplied by the merged XLSX — avoid double counting
        try:
            if path.endswith(".xlsx") or path.endswith(".xls"):
                df = pd.read_excel(path, dtype=str)
            else:
                df = pd.read_csv(path, sep="\t", dtype=str)
        except Exception as exc:  # noqa: BLE001
            print(f"[make_report] WARNING: cannot read annotate report {path}: {exc}", file=sys.stderr)
            continue
        df = df.where(pd.notnull(df), None)
        for r in df.to_dict(orient="records"):
            def g(*keys):
                for k in keys:
                    v = r.get(k)
                    if v is None or v == "":
                        continue
                    # Empty cells can survive as NaN floats despite dtype=str.
                    if isinstance(v, float) and math.isnan(v):
                        continue
                    return v
                return None
            pid_raw = g("pident", "%id")
            try:
                if pid_raw is not None and float(pid_raw) < pident:
                    continue
            except (TypeError, ValueError):
                pass
            prop = g("property", "Property")
            abx_class = g("antibiotics_class", "Antibiotics Class")
            abx = g("antibiotics", "Antibiotics")
            source = g("source", "Source")
            gene = g("gene_name", "Gene", "Gene Name")
            genus = g("genus", "Genus") or "Unknown"
            species = g("species", "Species")
            row = {
                "Specimen ID":       sample,
                "Genus":             genus,
                "Species":           species,
                "Gene":              gene,
                "Product":           g("product", "Product"),
                "Property":          prop,
                "Description":       g("function", "product", "Description"),
                "Antibiotics Class": abx_class,
                "Antibiotics":       abx,
                "Source":            source,
                "Source ID":         g("source_id", "Source ID"),
                "%id":               pid_raw,
                "E-value":           g("evalue", "E-value"),
                "Bitscore":          g("bitscore", "Bitscore"),
                "Reference Organism": g("organism", "Reference Organism"),
                "Level":             g("level", "Level"),
                "taxids": {
                    k: v for k, v in {
                        "species_taxid": g("species_taxid"),
                        "taxon_id":      g("taxon_id"),
                        "genus_taxid":   g("genus_taxid"),
                    }.items() if v
                },
            }
            if _is_amr_annotation(prop, abx_class, abx, source):
                out["amr_genes"].append(row)
            else:
                out["per_gene_hits"].append(row)
            # genus rollup
            rk = (sample, genus, prop or "")
            acc = roll.setdefault(rk, {"genes": set(), "ids": [], "evals": []})
            if gene:
                acc["genes"].add(str(gene))
            try:
                acc["ids"].append(float(pid_raw))
            except (TypeError, ValueError):
                pass
            ev = g("evalue", "E-value")
            if ev is not None:
                acc["evals"].append(str(ev))

    for (sample, genus, prop), acc in roll.items():
        ids = acc["ids"]
        out["genus_summary"].append({
            "Sample":         sample,
            "Genus":          genus,
            "Property":       prop,
            "Genes":          ", ".join(sorted(acc["genes"])) if acc["genes"] else None,
            "# Hits":         str(len(acc["evals"]) or len(acc["genes"]) or 1),
            "Best %id":       (str(round(max(ids), 1)) if ids else None),
            "Avg %id":        (str(round(sum(ids) / len(ids), 1)) if ids else None),
            "Avg E-value":    (acc["evals"][0] if acc["evals"] else None),
            "Median E-value": (acc["evals"][len(acc["evals"]) // 2] if acc["evals"] else None),
        })

    return out


# ──────────────────────────────────────────────────────────────────────────────
# JSON sanitisation helpers
# ──────────────────────────────────────────────────────────────────────────────

def _sanitize(obj):
    if isinstance(obj, dict):
        return {k: _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize(v) for v in obj]
    try:
        if pd.isna(obj):
            return None
    except Exception:
        pass
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if hasattr(obj, "item"):       # numpy scalar
        return obj.item()
    return obj


# ──────────────────────────────────────────────────────────────────────────────
# In-Silico subsampling suite  (spike-in / dilution-series: expected vs reality)
# ──────────────────────────────────────────────────────────────────────────────

# Subsample dataset sample ids look like:
#   <parent>_insilico_<iss|nanosim>_ss_<mode>_c<count>_r<rep>   (synthetic)
#   <parent>_background_ss_<mode>_c<count>_r<rep>               (natural background)
_SS_ID_RE = re.compile(
    r'^(?P<parent>.+?)_'
    r'(?:insilico_(?P<isstok>iss|nanosim)|background)'
    r'_ss_(?P<mode>consistent|randomized)_c(?P<count>\d+)_r(?P<rep>\d+)$'
)


# Fallback id patterns for datasets produced before match_paths.py stamped
# metadata["insilico"] into the per-sample JSON. The flag is authoritative; these
# only catch legacy files.
_LEGACY_SIM_ID_RE = re.compile(
    r'(?:_insilico_(?:iss|nanosim)\b|_background(?:_ss_|$))'
)


def is_simulated_sample(sample_id, smeta=None):
    """
    True when a sample is a simulated dataset (ISS, NanoSim or spike-into-background)
    rather than a real sample of the run.

    Simulated datasets are comparison inputs: they belong in the In-Silico suite
    payload, which drives both the In-Silico tab and the per-organism comparison
    badges the report computes client-side (insilicoCompareFor in
    assets/src/js/46_insilico_compare.js). They are never rows in the detections
    table or columns in the cross-sample heatmap.

    The metadata flag written by match_paths.py --insilico wins; the id pattern is a
    fallback so JSONs generated before that flag existed still classify correctly.
    """
    if isinstance(smeta, dict):
        val = smeta.get("insilico")
        if isinstance(val, str):
            val = val.strip().lower() in ("true", "yes", "1", "y")
        if val:
            return True
        # An explicit False from a stamped JSON is authoritative — don't let the
        # id pattern override a real sample that merely has a confusing name.
        if smeta.get("insilico") is False and smeta.get("parent_id") in (None, ""):
            return bool(_SS_ID_RE.match(str(sample_id or "")))
    sid = str(sample_id or "")
    return bool(_SS_ID_RE.match(sid) or _LEGACY_SIM_ID_RE.search(sid))


def split_simulated(rows, sample_meta):
    """
    Partition (rows, sample_meta) into real and simulated halves.

    Returns (real_rows, real_meta, sim_rows, sim_meta).
    """
    sim_ids = {
        sid for sid in sample_meta
        if is_simulated_sample(sid, sample_meta.get(sid))
    }
    # Rows can reference a sample that has no sample_meta entry; classify those by id.
    for r in rows:
        sid = r.get("Specimen ID")
        if sid not in sim_ids and is_simulated_sample(sid, sample_meta.get(sid)):
            sim_ids.add(sid)
    if not sim_ids:
        return rows, sample_meta, [], {}
    real_rows = [r for r in rows if r.get("Specimen ID") not in sim_ids]
    sim_rows = [r for r in rows if r.get("Specimen ID") in sim_ids]
    real_meta = {k: v for k, v in sample_meta.items() if k not in sim_ids}
    sim_meta = {k: v for k, v in sample_meta.items() if k in sim_ids}
    return real_rows, real_meta, sim_rows, sim_meta


def _load_insilico_params(path):
    """Load the optional in-silico params JSON. Returns {} on any problem."""
    if not path:
        return {}
    try:
        with open(path) as fh:
            data = json.load(fh)
        return data if isinstance(data, dict) else {}
    except Exception as exc:
        print(f"[make_report] WARNING: could not read --insilico_params {path!r}: {exc}",
              file=sys.stderr)
        return {}


def _load_insilico_manifests(paths):
    """Parse *_subsample_manifest.tsv files → {dataset_id: {row fields}}."""
    out = {}
    for p in paths or []:
        try:
            with open(p) as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                for row in reader:
                    did = (row.get("dataset_id") or "").strip()
                    if did:
                        out[did] = row
        except Exception as exc:
            print(f"[make_report] WARNING: could not read manifest {p!r}: {exc}",
                  file=sys.stderr)
    return out


def _f1(precision, recall):
    return (2 * precision * recall / (precision + recall)) if (precision + recall) > 0 else 0.0


def _spike_expectations(items, manifests):
    """
    Map each spike-in dataset to what was actually spiked into it.

    Returns {dataset_id: {"total": int, "by_name": {lower name: reads},
                          "by_acc": {accession: reads}}}, read from the
    spike_detail JSON the mixing step writes. Organism identity is carried as an
    accession plus whatever name the user put in the sheet, so matching to a
    detected organism is by name where one was given.
    """
    out = {}
    for sname, _d in items:
        man = manifests.get(sname) or {}
        if (man.get("kind") or "") != "spikein":
            continue
        entry = {"total": 0, "by_name": {}, "by_acc": {}, "by_taxid": {},
                 "is_control": str(man.get("is_control") or "0") == "1"}
        try:
            detail = json.loads(man.get("spike_detail") or "[]")
        except Exception:
            detail = []
        for d in detail:
            got = int(d.get("spiked") or d.get("requested") or 0)
            entry["total"] += got
            acc = str(d.get("accession") or "")
            if acc:
                entry["by_acc"][acc] = entry["by_acc"].get(acc, 0) + got
            # Taxid is the reliable key: the sheet's name column is optional and
            # usually blank, so name matching silently fails on real sheets.
            # A taxid is not required, though: `match_keys` (from the mixing step)
            # splits the row's reads over detection keys — the taxid when known,
            # else the record ACCESSION, which is exactly how match_paths.py keys
            # a reference with no taxid. Older manifests without match_keys fall
            # back to the single taxid.
            mk = d.get("match_keys") or {}
            if not mk:
                tid = str(d.get("taxid") or "").strip()
                mk = {tid: 1.0} if tid else {}
            for key, frac in mk.items():
                key = str(key).strip()
                if key:
                    entry["by_taxid"][key] = entry["by_taxid"].get(key, 0) + got * float(frac)
            nm = str(d.get("name") or "").strip().lower()
            if nm:
                entry["by_name"][nm] = entry["by_name"].get(nm, 0) + got
        if not entry["total"]:
            try:
                entry["total"] = int(man.get("spiked_count") or 0)
            except Exception:
                entry["total"] = 0
        out[sname] = entry
    return out


def _spiked_taxids(spike_expect):
    """Every taxid that was spiked anywhere in this group's series."""
    out = set()
    for e in spike_expect.values():
        out.update(e.get("by_taxid") or {})
    return out


def _sweep_cutoff(datasets_obs, control_obs, spiked, background_tids,
                  lo=0.0, hi=100.0, step=0.5):
    """
    Recommend a TASS cutoff from the spike-in results by maximising F1.

    The level-0 control is the BLANK: it contains the matrix and nothing spiked, so
    at each candidate cutoff,

      TP = a spiked organism called in a dataset it was spiked into,
      FN = a spiked organism missed where it was spiked,
      FP = a spiked organism called in the blank (limit-of-blank violation:
           the score cannot tell the spike from the matrix at this cutoff),
           plus any call in a spiked dataset that is neither spiked nor part of
           the matrix (noise the spike-in introduced).

    Matrix organisms are not themselves penalised — they are genuinely present,
    which is the point of running against a real background. Without the blank
    term nothing would penalise a low cutoff and the sweep would always recommend
    zero.

    Among cutoffs that tie on F1 the MIDPOINT of the widest tied run is chosen: it
    is the operating point furthest from both failure modes, whereas taking the
    first or last of a plateau sits right against an edge.

    Returns {"threshold", "f1", "precision", "recall", "curve": [...]}, or None.
    """
    if not datasets_obs or not spiked:
        return None
    curve = []
    n = int(round((hi - lo) / step)) + 1
    for i in range(n):
        thr = round(lo + i * step, 3)
        tp = fp = fn = 0
        for d in datasets_obs:
            called = {t for t, v in d["obs"].items() if v >= thr}
            want = d["spiked_tids"]
            tp += len(want & called)
            fn += len(want - called)
            fp += len({t for t in called if t not in want and t not in background_tids})
        for c in control_obs:
            # A spiked organism showing up in the blank at this cutoff.
            fp += len({t for t, v in c.items() if v >= thr and t in spiked})
        prec = tp / (tp + fp) if (tp + fp) else 0.0
        rec = tp / (tp + fn) if (tp + fn) else 0.0
        curve.append({"threshold": thr, "tp": tp, "fp": fp, "fn": fn,
                      "precision": round(prec, 4), "recall": round(rec, 4),
                      "f1": round(_f1(prec, rec), 4)})
    best_f1 = max(r["f1"] for r in curve)
    if best_f1 <= 0:
        return None
    # widest contiguous run at the best F1 -> take its midpoint
    runs, cur = [], []
    for r in curve:
        if r["f1"] == best_f1:
            cur.append(r)
        elif cur:
            runs.append(cur); cur = []
    if cur:
        runs.append(cur)
    widest = max(runs, key=len)
    best = widest[len(widest) // 2]
    return {"threshold": best["threshold"], "f1": best["f1"],
            "precision": best["precision"], "recall": best["recall"],
            "tp": best["tp"], "fp": best["fp"], "fn": best["fn"],
            "plateau": [widest[0]["threshold"], widest[-1]["threshold"]],
            "curve": curve}


def build_insilico_suite(rows, sample_meta, params_file=None, manifest_files=None,
                         detect_threshold=None):
    """
    Assemble the In-Silico subsampling suite payload: run parameters plus, for
    each (parent sample, platform) group, a per-dataset expected-vs-reality table
    and a per-organism dilution-series / limit-of-detection view.

    "Reality" comes from the subsample datasets already present in `rows` (each
    subsample flows through the pipeline as its own sample). An organism counts as
    *detected* when its TASS score clears `detect_threshold` (the same recommended
    cutoff the report uses — best_cutoffs.subkey.best_threshold — NOT the raw
    per-row passes_threshold flag, which is computed client-side and is unset in
    the JSON). "Expected" is the truth set of organisms detected at full depth; its
    composition is scaled to each dataset's target read count. Authoritative
    target/actual/total counts are taken from the subsample manifest when supplied.

    Rows are collapsed to a SINGLE taxonomic level (Species when available, else
    Strain) so the same reads are not triple-counted across strain/species/genus
    rollup rows.

    Returns None when no subsample datasets are present (feature off).
    """
    thr = float(detect_threshold) if detect_threshold not in (None, "") else 0.0

    # Each dataset is judged at ITS OWN recommended cutoff (best_cutoffs at its
    # preferred granularity — the value its .odr.txt/.xlsx/.pdf "Passes
    # Threshold" column uses), falling back to the run-level `thr`. Previously
    # every dataset used the run-level MINIMUM across samples, so a spike into an
    # "unknown"-type background (own cutoff 75) was scored against a blood
    # sample's 25 and the tab disagreed with the dataset's own report.
    def _own_thr(sn):
        m = sample_meta.get(sn) or {}
        bc = m.get("best_cutoffs") or {}
        gran = m.get("preferred_granularity") or "subkey"
        t = (bc.get(gran) or {}).get("best_threshold")
        if t is None:
            t = (bc.get("subkey") or {}).get("best_threshold")
        try:
            return float(t) if t is not None else thr
        except (TypeError, ValueError):
            return thr

    # ── Identify subsample datasets from the sample-id pattern ────────────────
    datasets = {}   # sname -> {parent, plat, mode, count, rep}
    sample_names = set(r.get("Specimen ID") for r in rows)
    sample_names.update(sample_meta.keys())
    for sname in sample_names:
        if not sname:
            continue
        m = _SS_ID_RE.match(str(sname))
        if m:
            datasets[sname] = {
                "parent": m.group("parent"),
                "plat": m.group("isstok") or "background",
                "mode": m.group("mode"),
                "count": int(m.group("count")),
                "rep": int(m.group("rep")),
            }
    if not datasets:
        return None

    # Pairing (read pairs vs reads) is best taken from the sample's platform
    # metadata; fall back to the platform token (iss = paired Illumina).
    def _is_paired(sname, plat):
        p = str((sample_meta.get(sname) or {}).get("platform", "")).upper()
        if p:
            return p == "ILLUMINA"
        return plat == "iss"

    manifests = _load_insilico_manifests(manifest_files)

    # ── Choose ONE taxonomic level to avoid triple-counting rollup rows ───────
    subsample_rows = [r for r in rows if r.get("Specimen ID") in datasets]
    _levels = {r.get("Level") for r in subsample_rows}
    level_pick = "Species" if "Species" in _levels else ("Strain" if "Strain" in _levels else None)

    # ── Observed organisms per dataset (taxid -> observed metrics) ────────────
    # Subsampling selects records: for paired-end an index is a read PAIR, so the
    # target/actual counts are in pairs, while the aligner counts each mate
    # separately (≈ 2× reads). Normalise observed read counts back to records
    # (÷2 for paired) so they are directly comparable to the target read counts.
    # Weight Explorer (61_weight_explorer.js) re-scores the suite live from each
    # organism's TASS inputs. At Species level the score carries the monotone
    # rollup floor (max of its strains), so the strains' inputs ride along too.
    _kid_inputs = defaultdict(list)   # (sample, subkey) -> [strain TASS Inputs]
    if level_pick == "Species":
        for r in subsample_rows:
            if r.get("Level") == "Strain" and r.get("TASS Inputs"):
                _kid_inputs[(r.get("Specimen ID"), str(r.get("Subkey") or ""))].append(r["TASS Inputs"])

    obs = defaultdict(dict)
    for r in subsample_rows:
        if level_pick is not None and r.get("Level") != level_pick:
            continue
        sn = r.get("Specimen ID")
        tid = str(r.get("Taxonomic ID #", "") or "")
        if not tid:
            continue
        rpr = 2 if _is_paired(sn, datasets[sn]["plat"]) else 1
        tass = float(r.get("TASS Score", 0) or 0)
        obs[sn][tid] = {
            "name": r.get("Detected Organism", "Unknown"),
            "reads": int(round(int(r.get("# Reads Aligned", 0) or 0) / rpr)),
            # Raw aligned READS (every mate). Spike-in groups use this: reads/2 is
            # only a pair count when both mates align, which holds for simulated
            # spike pairs but not for background noise (mostly single-mate hits),
            # so ÷2 under-stated the level-0 baseline.
            "reads_raw": int(r.get("# Reads Aligned", 0) or 0),
            "rpr": rpr,
            "tass": tass,
            "passes": tass >= _own_thr(sn),   # detection vs this dataset's own recommended cutoff
            "category": _mcat(r.get("Microbial Category")),
            # Lineage labels so the report can roll the suite up to Species or
            # Genus, and so a Strain-level detection can still be matched to a
            # series that was collapsed to Species.
            "species": str(r.get("Species Name", "") or ""),
            "genus": str(r.get("Genus Name", "") or ""),
            "inp": (dict(r["TASS Inputs"], kids=_kid_inputs[(sn, tid)])
                    if r.get("TASS Inputs") and _kid_inputs.get((sn, tid))
                    else r.get("TASS Inputs")),
        }

    # ── Group datasets by (parent, platform) ──────────────────────────────────
    groups = defaultdict(list)
    for sname, d in datasets.items():
        groups[(d["parent"], d["plat"])].append((sname, d))

    suite_groups = []
    all_counts = set()
    all_modes = set()
    max_rep = 1

    for (parent, plat), items in sorted(groups.items()):
        items.sort(key=lambda x: (x[1]["count"], x[1]["rep"]))
        mode = items[0][1]["mode"]
        all_modes.add(mode)

        # ── Spike-in series? ─────────────────────────────────────────────────
        # A spike-in series holds the background fixed and varies how many organism
        # reads are mixed in, so c<N> in the dataset id is a SPIKE AMOUNT, not a
        # sequencing depth, and the expected reads at each level are stated
        # outright by the manifest rather than inferred from composition.
        _kinds = {(manifests.get(sn) or {}).get("kind", "") for sn, _ in items}
        is_spike = "spikein" in _kinds
        spike_expect = _spike_expectations(items, manifests) if is_spike else {}
        # The suite compares ONE level (level_pick), but a spike is keyed by the
        # taxid of the reference it came from — usually a strain/no-rank taxid
        # (e.g. MPXV 10244, whose species is now 3431483). Roll each spike key up to
        # the taxid its detection carries AT level_pick, using this group's own
        # rows, or the spike can never match and plots as 0 aligned.
        spike_alias = {}
        if is_spike and level_pick in ("Species", "Genus"):
            _gsn = {sn for sn, _ in items}
            _grows = [r for r in subsample_rows if r.get("Specimen ID") in _gsn]
            _genus_tid = {}
            for r in _grows:
                if r.get("Level") == "Genus":
                    _genus_tid[str(r.get("Genus Name") or r.get("Detected Organism") or "")] = \
                        str(r.get("Taxonomic ID #") or "")
            for r in _grows:
                lv, tid = r.get("Level"), str(r.get("Taxonomic ID #") or "")
                if not tid or lv == level_pick:
                    continue
                if level_pick == "Species" and lv == "Strain":
                    tgt = str(r.get("Subkey") or "")
                elif level_pick == "Genus" and lv in ("Strain", "Species"):
                    tgt = _genus_tid.get(str(r.get("Genus Name") or ""), "")
                else:
                    tgt = ""
                if tgt and tgt != tid:
                    spike_alias.setdefault(tid, tgt)
            if spike_alias:
                for e in spike_expect.values():
                    merged = {}
                    for k, v in (e.get("by_taxid") or {}).items():
                        k2 = spike_alias.get(k, k)
                        merged[k2] = merged.get(k2, 0) + v
                    e["by_taxid"] = merged
                _used = {k: v for k, v in spike_alias.items()
                         if any(k in (d.get("match_keys") or {d.get("taxid"): 1})
                                for sn, _ in items
                                for d in json.loads((manifests.get(sn) or {}).get("spike_detail") or "[]"))}
                if _used:
                    print(f"[make_report] spike-in {parent}: rolled spike keys up to {level_pick}: "
                          + ", ".join(f"{k}->{v}" for k, v in _used.items()), file=sys.stderr)
        # Spike-in groups count observed READS and scale the spiked count (records
        # = pairs for paired data) to reads, so observed, expected, baseline and
        # the Detections table all share one unit. Depth series keep pairs.
        _rpr_g = 2 if _is_paired(items[0][0], plat) else 1
        rk = "reads_raw" if is_spike else "reads"

        # The level-0 dataset is the background with nothing spiked in. Everything
        # detected there is matrix, so it defines what a false positive is and gives
        # the real samples a baseline. Detected at ANY score is deliberate: an
        # organism that is faintly present in the background is still present, and
        # calling it later must not count against the spike-in.
        control_snames = [sn for sn, _ in items
                          if (spike_expect.get(sn) or {}).get("is_control")]
        background_tids = set()
        background_profile = []
        for sn in control_snames:
            for tid, ov in obs.get(sn, {}).items():
                background_tids.add(tid)
                background_profile.append({
                    "taxid": tid, "name": ov["name"], "category": ov["category"],
                    "reads": ov[rk], "tass": round(ov["tass"], 2),
                    "passes": bool(ov["passes"]),
                })
        background_profile.sort(key=lambda r: -r["reads"])

        # ── Truth set ────────────────────────────────────────────────────────
        # SPIKE-IN: the truth is exactly what the sheet says was spiked. The rest of
        # what is detected is the background matrix, which is context, not signal —
        # deriving the truth from the deepest dataset (as the dilution series does)
        # would make every background organism "expected" and turn precision/recall
        # into a statement about the matrix rather than about the assay.
        if is_spike:
            spiked_tids = _spiked_taxids(spike_expect)
            # Reads per spiked organism at the deepest level, only to order the cards.
            deepest_count = max(d["count"] for _, d in items)
            deepest_snames = [sn for sn, d in items if d["count"] == deepest_count]
            exp_reads_by_tid = defaultdict(float)
            name_by_tid, cat_by_tid, sp_by_tid, gen_by_tid = {}, {}, {}, {}
            for tid in spiked_tids:
                exp_reads_by_tid[tid] = max(
                    (e.get("by_taxid", {}).get(tid, 0) for e in spike_expect.values()),
                    default=0,
                )
            # Labels come from the detection when we have one, else from the sheet.
            for sn, _d in items:
                for tid, ov in obs.get(sn, {}).items():
                    if tid in spiked_tids and tid not in name_by_tid:
                        name_by_tid[tid] = ov["name"]
                        cat_by_tid[tid] = ov["category"]
                        sp_by_tid[tid] = ov["species"]
                        gen_by_tid[tid] = ov["genus"]
            for sname, _d in items:
                for d in json.loads((manifests.get(sname) or {}).get("spike_detail") or "[]"):
                    keys = list((d.get("match_keys") or {}).keys()) or [str(d.get("taxid") or "")]
                    for tid in keys:
                        tid = spike_alias.get(str(tid or ""), str(tid or ""))
                        if tid and tid not in name_by_tid:
                            # Single-key rows take the sheet name; a split row names each
                            # key by itself (a taxid, or the accession it is keyed by).
                            label = d.get("name") if len(keys) == 1 else ""
                            name_by_tid[tid] = label or (f"taxid {tid}" if tid.isdigit() else tid)
                            cat_by_tid[tid] = "Uncategorized"
                            sp_by_tid[tid] = label or ""
                            gen_by_tid[tid] = ""
            _tot = sum(exp_reads_by_tid.values()) or 1.0
            expected_fraction = {t: v / _tot for t, v in exp_reads_by_tid.items()}
            expected_set = set(expected_fraction)
            counts_sorted = sorted({d["count"] for _, d in items})
            by_count = defaultdict(list)
            for sname, d in items:
                by_count[d["count"]].append(sname)

        # DILUTION: truth set = organisms DETECTED at full depth (deepest dataset),
        # i.e. TASS clears the cutoff. Composition (expected read fraction) is taken
        # from their full-depth reads. Organisms present only as low-depth noise are
        # excluded. (The spike-in branch above has already set all of this.)
        if not is_spike:
            deepest_count = max(d["count"] for _, d in items)
            deepest_snames = [sn for sn, d in items if d["count"] == deepest_count]
            exp_reads_by_tid = defaultdict(float)
            name_by_tid, cat_by_tid, sp_by_tid, gen_by_tid = {}, {}, {}, {}
            for sn in deepest_snames:
                for tid, ov in obs.get(sn, {}).items():
                    if not ov["passes"]:
                        continue   # only organisms confidently detected at full depth
                    exp_reads_by_tid[tid] += ov["reads"]
                    name_by_tid[tid] = ov["name"]
                    cat_by_tid[tid] = ov["category"]
                    sp_by_tid[tid] = ov["species"]
                    gen_by_tid[tid] = ov["genus"]
            # Fallback: if the cutoff excluded everything at full depth, use all
            # organisms present at full depth so the tab still shows the pool.
            if not exp_reads_by_tid:
                for sn in deepest_snames:
                    for tid, ov in obs.get(sn, {}).items():
                        exp_reads_by_tid[tid] += ov["reads"]
                        name_by_tid[tid] = ov["name"]
                        cat_by_tid[tid] = ov["category"]
                        sp_by_tid[tid] = ov["species"]
                        gen_by_tid[tid] = ov["genus"]
            total_deep = sum(exp_reads_by_tid.values()) or 1.0
            expected_fraction = {tid: v / total_deep for tid, v in exp_reads_by_tid.items()}
            expected_set = set(expected_fraction)
            counts_sorted = sorted({d["count"] for _, d in items})
            by_count = defaultdict(list)
            for sname, d in items:
                by_count[d["count"]].append(sname)

        # Per-dataset (count × rep) expected-vs-reality rows.
        dataset_rows = []
        sweep_obs = []
        for sname, d in items:
            o = obs.get(sname, {})
            observed_total = sum(v[rk] for v in o.values())
            detected_set = {tid for tid, v in o.items() if v["passes"]}
            if is_spike:
                # Expected here = what THIS dataset was spiked with. The level-0
                # control expects nothing, so it scores no TP/FN and any call it
                # makes is matrix rather than a miss.
                want = set((spike_expect.get(sname) or {}).get("by_taxid") or {})
                tp = len(want & detected_set)
                fn = len(want - detected_set)
                # Matrix organisms are genuinely present, so only calls that are
                # neither spiked nor in the background control count against us.
                fp = len({t for t in detected_set
                          if t not in want and t not in background_tids})
                if (spike_expect.get(sname) or {}).get("is_control"):
                    # In the blank, any SPIKED organism that gets called is a false
                    # positive: nothing was spiked, so the score cannot be telling
                    # the spike apart from the matrix.
                    fp += len(detected_set & _spiked_taxids(spike_expect))
                if want:
                    sweep_obs.append({
                        "spiked_tids": want,
                        "obs": {t: v["tass"] for t, v in o.items()},
                    })
            else:
                tp = len(expected_set & detected_set)
                fp = len(detected_set - expected_set)
                fn = len(expected_set - detected_set)
            precision = tp / (tp + fp) if (tp + fp) else 0.0
            recall = tp / (tp + fn) if (tp + fn) else 0.0
            man = manifests.get(sname, {})
            # Where this dataset's aligned reads went, per organism, for the tab's
            # click-through breakdown. Compact rows [taxid, name, reads, tass,
            # category], largest first; roles (TP/FP/background/…) are assigned in
            # the browser so they follow the tab's live cutoff slider.
            _bd = sorted(
                ([t, v["name"], int(v[rk]), round(float(v["tass"]), 2), v["category"]]
                 for t, v in o.items() if v[rk] > 0),
                key=lambda r: -r[2])
            if is_spike:
                _exp_tids = sorted((spike_expect.get(sname) or {}).get("by_taxid") or {})
            else:
                _exp_tids = sorted(expected_set)
            dataset_rows.append({
                "id": sname,
                "replicate": d["rep"],
                "target_count": int(man.get("target_count") or d["count"]),
                "actual_count": int(man["actual_count"]) if man.get("actual_count") else d["count"],
                "total_master_reads": int(man["total_master_reads"]) if man.get("total_master_reads") else None,
                "seed": man.get("seed"),
                "observed_total_reads": observed_total,
                "n_detected": len(detected_set),
                "tp": tp, "fp": fp, "fn": fn,
                "precision": round(precision, 4),
                "recall": round(recall, 4),
                "f1": round(_f1(precision, recall), 4),
                "breakdown": _bd,
                "expected_tids": _exp_tids,
                # Weight Explorer: per-organism TASS inputs + the weights this dataset
                # was scored with, so the tab can be re-scored with other weights.
                "tass_inputs": {t: v["inp"] for t, v in o.items() if v.get("inp")},
                "weights": (sample_meta.get(sname) or {}).get("weights"),
                # the cutoff this dataset's calls were made at (its own best_cutoffs)
                "cutoff": round(_own_thr(sname), 4),
                "is_control": bool(is_spike and (spike_expect.get(sname) or {}).get("is_control")),
            })
            all_counts.add(d["count"])
            max_rep = max(max_rep, d["rep"])

        # Per-count aggregation across replicates (for the LoD chart).
        counts_sorted = sorted({d["count"] for _, d in items})
        by_count = defaultdict(list)
        for sname, d in items:
            by_count[d["count"]].append(sname)

        organisms = []
        for tid, frac in sorted(expected_fraction.items(), key=lambda kv: -kv[1]):
            series = []
            lod = None
            for c in counts_sorted:
                reps = by_count[c]
                obs_reads_vals, tass_vals, det_flags = [], [], []
                for sn in reps:
                    ov = obs.get(sn, {}).get(tid)
                    obs_reads_vals.append(ov[rk] if ov else 0)
                    tass_vals.append(ov["tass"] if ov else 0.0)
                    det_flags.append(bool(ov and ov["passes"]))
                mean_obs = sum(obs_reads_vals) / len(obs_reads_vals)
                mean_tass = sum(tass_vals) / len(tass_vals)
                det_rate = sum(1 for f in det_flags if f) / len(det_flags)
                detected = det_rate >= 0.5
                # Depth series: expected = this organism's share of the pool at that
                # depth. Spike series: expected = what was actually spiked at that
                # level (matched by organism name, falling back to the dataset's
                # spike total when only one organism was spiked).
                if is_spike:
                    exp_vals = []
                    for sn in reps:
                        se = spike_expect.get(sn) or {}
                        nm = (name_by_tid.get(tid, "") or "").strip().lower()
                        v = se.get("by_name", {}).get(nm)
                        if v is None and len(se.get("by_acc", {})) == 1 and len(expected_fraction) == 1:
                            v = se.get("total", 0)
                        exp_vals.append(v if v is not None else frac * se.get("total", c))
                    # spiked records -> reads (x2 for pairs)
                    expected_reads = sum(exp_vals) / max(1, len(exp_vals)) * _rpr_g
                else:
                    expected_reads = frac * c
                series.append({
                    "count": c,
                    "expected_reads": round(expected_reads, 1),
                    "observed_reads": round(mean_obs, 1),
                    "tass": round(mean_tass, 2),
                    # Every replicate's TASS, so the report can recompute detection
                    # (and therefore the LoD) live when the cutoff slider moves,
                    # instead of being frozen at the cutoff used at build time.
                    "tass_reps": [round(t, 2) for t in tass_vals],
                    "detection_rate": round(det_rate, 3),
                    "detected": detected,
                    "n_reps": len(reps),
                })
                if detected and lod is None:
                    lod = c
            organisms.append({
                "taxid": tid,
                "name": name_by_tid.get(tid, "Unknown"),
                "category": cat_by_tid.get(tid, "Uncategorized"),
                # Lineage for the report's Species/Genus rollups and for matching
                # a Strain-level detection against a Species-level series.
                "species": sp_by_tid.get(tid, ""),
                "genus": gen_by_tid.get(tid, ""),
                "expected_fraction": round(frac, 6),
                "lod_count": lod,
                "series": series,
            })

        # Group pairing: use the first dataset's platform metadata.
        _grp_paired = _is_paired(items[0][0], plat)
        suite_groups.append({
            "parent": parent,
            "platform": plat,
            # The single level the series rows were collapsed to (Species when
            # available, else Strain). The report labels its plots with this and
            # uses it to explain Strain->Species matches.
            "level": level_pick or "Strain",
            "source": "background" if plat == "background" else "insilico",
            "mode": mode,
            "n_datasets": len(items),
            "counts": counts_sorted,
            # Unit that target/observed counts are expressed in. Paired-end
            # subsamples read pairs; observed reads are normalised to pairs above.
            "read_unit": "read pairs" if _grp_paired else "reads",
            # Unit of observed / expected / baseline counts. Spike-in groups: reads
            # (spiked count x reads_per_record); depth series: same as read_unit.
            "observed_unit": "reads" if is_spike else ("read pairs" if _grp_paired else "reads"),
            "reads_per_record": _rpr_g if is_spike else 1,
            # "depth"  -> c<N> is a sequencing depth (subsampling series)
            # "spikein" -> c<N> is how many organism reads were mixed into a fixed
            #              background; the x axis is organism load, not depth.
            "series_kind": "spikein" if is_spike else "depth",
            # The level-0 background-only control: what the matrix contributes on
            # its own. Drives the false-positive definition and the real-sample
            # baseline comparison in the tab.
            "control_dataset": (control_snames[0] if is_spike and control_snames else None),
            "background_profile": background_profile if is_spike else None,
            # Matrix organisms (anything seen in the level-0 blank) and every taxid
            # spiked anywhere in the series — the breakdown dialog's role rules.
            "background_tids": sorted(background_tids) if is_spike else [],
            "spiked_tids": sorted(_spiked_taxids(spike_expect)) if is_spike else [],
            # Cutoff recommended by maximising F1 over spiked vs matrix across the
            # whole series — the LoD curves choosing the operating point.
            "recommended_cutoff": (
                _sweep_cutoff(sweep_obs,
                              [{t: v["tass"] for t, v in (obs.get(sn) or {}).items()}
                               for sn in control_snames],
                              _spiked_taxids(spike_expect), background_tids)
                if is_spike else None
            ),
            "background_reads": (
                int((manifests.get(items[0][0]) or {}).get("background_reads") or 0)
                if is_spike else None
            ),
            "background_name": (
                ((manifests.get(items[0][0]) or {}).get("background_name") or parent)
                if is_spike else None
            ),
            "datasets": dataset_rows,
            "organisms": organisms,
            "detection_threshold": round(_own_thr(items[0][0]), 2),
        })

    # ── Parameters (explicit file overrides inferred) ─────────────────────────
    _kinds_all = {g.get("series_kind") for g in suite_groups}
    inferred = {
        "mode": "/".join(sorted(all_modes)) if all_modes else None,
        "series_counts": sorted(all_counts),
        "replicates": max_rep,
        # One group (or all groups agreeing) -> that group's own cutoff, so the
        # tab's "as built" cutoff is the one the datasets were actually judged at.
        "detection_threshold": (
            suite_groups[0]["detection_threshold"]
            if suite_groups and len({g["detection_threshold"] for g in suite_groups}) == 1
            else round(thr, 2)
        ),
        # What the series varies. Mixed runs (a depth series AND a spike-in series
        # in one report) are reported as "depth + spikein" so the panel is honest
        # about the tab holding two different kinds of experiment.
        "series_kind": " + ".join(sorted(k for k in _kinds_all if k)) or "depth",
    }
    params = dict(inferred)
    params.update({k: v for k, v in _load_insilico_params(params_file).items() if v is not None})

    return {
        "enabled": True,
        "params": params,
        "groups": suite_groups,
    }


# ──────────────────────────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    # ── detect input mode ─────────────────────────────────────────────────────
    is_json_mode = all(
        f.strip().endswith(".json")
        for f in args.input
        if f.strip()
    )

    microbial_cats = _resolve_microbial_cats(args.microbial_category)
    if microbial_cats is None:
        print("[make_report] Microbial category filter: all")
    else:
        print(f"[make_report] Microbial category filter: {sorted(microbial_cats)}")

    # All organisms with TASS > 0 are always included; the UI pre-populates its
    # filter slider from best_cutoffs baked into the BOOT payload at load time.
    mintass = args.mintass
    print("[make_report] TASS threshold: 0.0 (all organisms included; UI filter set from best_cutoffs)")

    if is_json_mode:
        rows, sample_meta, contig_data = load_json_inputs(
            args.input, mintass=mintass, microbial_cats=microbial_cats, odr=args
        )
        _n_odr = sum(1 for r in rows if r.get("ODR Row"))
        print(f"[make_report] ODR (PDF) view: {_n_odr} row(s) drawn in the PDF main tables "
              f"(categories: {', '.join(odr_categories(args))})")
        print(f"[make_report] Loaded {len(rows)} organism rows from "
              f"{len(args.input)} JSON file(s); {len(contig_data)} organisms have contig data")
    else:
        contig_data = {}
        if len(args.input) > 1:
            print("[make_report] WARNING: multiple non-JSON inputs given; "
                  "using only the first.", file=sys.stderr)
        rows, sample_meta = load_tabular_input(args.input[0], mintass, microbial_cats=microbial_cats)
        print(f"[make_report] Loaded {len(rows)} rows from tabular file "
              f"{args.input[0]!r}")

    # ── Simulated datasets never become samples of the run ───────────────────
    # report.nf feeds only non-control samples to -i, but the combined
    # all.odr.json embeds every per-sample JSON (that is what makes the In-Silico
    # tab work from a single drag-and-drop file), and users pass dataset JSONs to
    # -i directly. So the split happens here, on the data, rather than relying on
    # the caller: anything flagged insilico (or matching a legacy subsample id) is
    # pulled out of the records/sample_meta that drive the detections table, the
    # cross-sample heatmap and the metadata tab, and is handed to the In-Silico
    # suite instead. Nothing is lost: the report derives its per-organism in-silico
    # comparison badges from insilico_suite, and the sample-level
    # insilico_controls_used / missing_insilico_controls fields ride along on the
    # real samples' own metadata.
    sim_rows, sim_meta = [], {}
    if not args.keep_insilico_rows:
        rows, sample_meta, sim_rows, sim_meta = split_simulated(rows, sample_meta)
        if sim_meta:
            print(f"[make_report] Simulated datasets: {len(sim_meta)} dataset(s), "
                  f"{len(sim_rows)} organism row(s) held out of the sample tables "
                  f"(In-Silico tab + per-organism comparisons only)")
            print(f"[make_report] Real samples remaining: {len(sample_meta)} "
                  f"({len(rows)} organism rows)")
    else:
        print("[make_report] --keep_insilico_rows: simulated datasets are being "
              "rendered as ordinary samples")

    # ── optional sample metadata file ─────────────────────────────────────────
    # Merged into sample_meta BEFORE run_metadata_records is derived below, so
    # the extra columns flow into the report's metadata table, map and specimen
    # grouping exactly as they would had the file been dropped on the tab.
    if args.metadata:
        # Sample ids as they appear in the loaded detections — the authoritative
        # list of what this run actually contains.
        _run_samples = {
            str(r.get("Specimen ID")) for r in rows if r.get("Specimen ID") not in (None, "")
        }
        meta_summary = load_sample_metadata(
            args.metadata, sample_meta,
            known_samples=_run_samples,
            add_unmatched=args.metadata_add_unmatched,
            sheet=args.metadata_sheet,
        )
        cols = sorted(meta_summary["columns"])
        print(f"[make_report] Metadata: {meta_summary['rows']} row(s) from "
              f"{meta_summary['files']} file(s); {meta_summary['matched']} matched this run"
              + (f", {meta_summary['added']} added" if meta_summary["added"] else ""))
        if cols:
            print(f"[make_report] Metadata columns: {', '.join(cols)}")
        if meta_summary["specimens"]:
            print(f"[make_report] Specimen grouping: {meta_summary['specimens']} "
                  f"multi-sample specimen(s) — merge will be available in the report")
        elif any(c.startswith("specimen") for c in cols):
            print("[make_report] WARNING: a specimen column was read but no two samples "
                  "share a specimen value, so nothing will merge.", file=sys.stderr)
        if meta_summary["unmatched"]:
            _u = meta_summary["unmatched"]
            print(f"[make_report] WARNING: {len(_u)} metadata row(s) did not match any sample "
                  f"in this run and were skipped: {', '.join(_u[:5])}"
                  + (" …" if len(_u) > 5 else ""), file=sys.stderr)
            if not meta_summary["matched"]:
                print("[make_report] WARNING: NO metadata row matched this run — check that the "
                      "'sample' column uses the same ids as the pipeline.", file=sys.stderr)

    # ── HMP healthy-abundance outliers ────────────────────────────────────────
    # Same information the ODR PDF marks with faded rows + "◆ n (p%)": how this
    # detection's abundance compares with healthy subjects at the body site.
    # Computed here (report time) so it never touches TASS scoring.
    hmp_payload = None
    try:
        if args.distributions and os.path.isfile(args.distributions):
            hmp_payload = annotate_rows(rows, args.distributions, args.hmp_zscore_threshold)
        else:
            if args.distributions:
                print(f"[make_report] WARNING: HMP table {args.distributions!r} not found; "
                      "falling back to HMP fields in the JSON input", file=sys.stderr)
            _src = {id(r): _HMP_JSON_SRC.get(_hmp_row_key(r)) for r in rows}
            hmp_payload = annotate_rows_from_json(rows, _src, args.hmp_zscore_threshold)
    except Exception as exc:  # never let the optional HMP layer break the report
        print(f"[make_report] WARNING: HMP outlier annotation failed: {exc}", file=sys.stderr)
        hmp_payload = None
    if hmp_payload is None:
        for r in rows:
            for c in list(HMP_COLUMNS) + list(HMP_HIDDEN_COLUMNS):
                r.pop(c, None)
        print("[make_report] HMP outliers: none (no HMP table, or no sample type maps to an HMP body site)")
    else:
        _st = defaultdict(int)
        for r in rows:
            _st[r.get("HMP Status") or "n/a"] += 1
        print(f"[make_report] HMP outliers (z >= {args.hmp_zscore_threshold:g} = elevated): "
              + ", ".join(f"{k}={v}" for k, v in sorted(_st.items()))
              + f"; {len(hmp_payload.get('ref', {}))} reference distribution(s) embedded")

    # ── masking columns: present on some rows -> present (blank) on all ──────
    _present_mask_cols = [c for c in _MASK_COLS if any(c in r for r in rows)]
    if _present_mask_cols:
        for r in rows:
            for c in _present_mask_cols:
                r.setdefault(c, None)
        _n_masked = sum(1 for m in sample_meta.values()
                        if ((m or {}).get("masking") or {}).get("applied"))
        _n_adaptive = sum(1 for m in sample_meta.values()
                          if ((m or {}).get("adaptive_tass") or {}).get("applied"))
        print(f"[make_report] region masking: {_n_masked}/{len(sample_meta)} sample(s) masked; "
              f"adaptive TASS: {_n_adaptive}/{len(sample_meta)}; "
              f"columns added: {', '.join(_present_mask_cols)}")

    # ── index-hopping columns: present on some rows -> present (blank) on all ─
    _present_hop_cols = [c for c in _HOP_COLS if any(c in r for r in rows)]
    if _present_hop_cols:
        for r in rows:
            for c in _present_hop_cols:
                r.setdefault(c, None)
        _n_hop = sum(1 for m in sample_meta.values()
                     if ((m or {}).get("index_hopping") or {}).get("applied"))
        _n_sus = sum(1 for r in rows if r.get("Index Hop Suspect") and r.get("Level") == "Strain")
        print(f"[make_report] index hopping: {_n_hop}/{len(sample_meta)} sample(s) matched; "
              f"{_n_sus} strain-level detection(s) flagged as possible index hops")

    # ── names, hosts, pictures: fill what the JSON does not carry from --taxdump ─
    if args.taxdump:
        _sheet = {t: p["n"] for t, p in load_pathogens(args.pathogens)["by_taxid"].items()}
        _taxa = {str(r.get("Taxonomic ID #", "")): {"key": r.get("Taxonomic ID #"),
                                                    "subkey": r.get("Subkey") if r.get("Level") == "Strain" else None}
                 for r in rows}
        _n_named = annotate_names(_taxa.values(), args.taxdump, _sheet)
        _n_host, _n_img = annotate_taxon_info(_taxa.values(), args.taxdump)
        for r in rows:
            for _col, _v in _taxdump_cols(_taxa[str(r.get("Taxonomic ID #", ""))]).items():
                r.setdefault(_col, _v)
        print(f"[make_report] taxdump: names for {_n_named} taxid(s), hosts for {_n_host}, pictures for {_n_img}")

    # ── text columns present on some rows -> present (blank) on all ──────────
    _text_cols = [c for c in ("Reference Strain", *_TAXDUMP_COLS) if any(c in r for r in rows)]
    for r in rows:
        for c in _text_cols:
            r.setdefault(c, None)

    # ── derive column lists ────────────────────────────────────────────────────
    # These fields are carried on each record for client-side analysis (the
    # Feature Compare view + capability detection) but are NOT human-displayable
    # table columns — 'High ANI Matches' is a nested list — so keep them out of
    # the column picker / detections table.
    _NON_DISPLAY_COLS = {"High ANI Matches", "ANI Annotated", "TASS Inputs", "NCBI Image", "In ODR", "ODR Row"} | set(HMP_HIDDEN_COLUMNS)
    all_cols = [c for c in (rows[0].keys() if rows else []) if c not in _NON_DISPLAY_COLS]
    numeric_cols = []
    if rows:
        for col in all_cols:
            if col in _text_cols:  # a name, even when it looks numeric ("168")
                continue
            vals = [r[col] for r in rows if r.get(col) is not None]
            if vals and all(
                isinstance(v, (int, float)) or
                (isinstance(v, str) and _is_numeric_str(v))
                for v in vals[:50]
            ):
                numeric_cols.append(col)

    # ── protein annotations ───────────────────────────────────────────────────
    # NOTE: "sample_overview" is the TASS organism table, NOT VF/AMR annotation —
    # create_report.py writes that sheet unconditionally, even when annotation was
    # disabled or matched nothing. Only the annotation-bearing sheets may be used
    # to decide "does this run have VF/AMR data?" or "is this sample covered?";
    # counting sample_overview made has_prot True for every run (rendering an empty
    # VF/AMR tab) and marked every sample as already covered (silently discarding
    # the --annotate_reports fallback below).
    prot_data = load_protein_annotations(args.protein_annotations, pident=args.pident)
    has_prot = any(len(prot_data.get(k, [])) > 0 for k in PROT_ANNOTATION_KEYS)

    # Nothing from -p/--annotate_reports? A combined all.odr.json carries the same
    # feed inline (that is what makes it a one-file drag-and-drop), so use it
    # rather than dropping the VF/AMR tab from a report rebuilt off that file.
    _embedded_prot, _embedded_novelty = (
        load_embedded_feeds(args.input) if is_json_mode else ({}, {})
    )
    if not has_prot and any((_embedded_prot or {}).get(k) for k in PROT_ANNOTATION_KEYS):
        prot_data = _embedded_prot
        has_prot = True
        print(f"[make_report] VF/AMR: recovered "
              f"{sum(len(prot_data.get(k, [])) for k in PROT_ANNOTATION_KEYS)} annotation row(s) "
              f"embedded in the combined JSON input")
    print(f"[make_report] Protein annotations loaded: {has_prot} "
          f"({sum(len(v) for v in prot_data.values())} total rows; "
          f"{sum(len(prot_data.get(k, [])) for k in PROT_ANNOTATION_KEYS)} annotation rows)")

    # ── standalone annotation reports (de-novo / unaligned samples) ────────────
    # Samples with no reference alignment never get an organism hierarchy, so their
    # VF/AMR annotation is absent from the merged XLSX. Supplement prot_data from the
    # per-sample annotate_report.tsv files for any sample not already covered.
    if args.annotate_reports:
        # A sample counts as "covered" only if the merged XLSX carried actual VF/AMR
        # rows for it. Appearing in sample_overview means nothing — every sample in
        # the run is listed there regardless of whether annotation matched.
        covered = set()
        for _k in PROT_HIT_KEYS:
            for _r in prot_data.get(_k, []):
                _s = _r.get("Specimen ID") or _r.get("Sample") or _r.get("sample")
                if _s not in (None, ""):
                    covered.add(str(_s))
        supp = load_standalone_annotations(args.annotate_reports, covered, pident=args.pident)
        _n_supp = sum(len(v) for v in supp.values())
        if _n_supp:
            for _k in prot_data:
                prot_data[_k].extend(supp.get(_k, []))
            has_prot = any(len(prot_data.get(k, [])) > 0 for k in PROT_ANNOTATION_KEYS)
            _supp_samples = sorted({
                (r.get("Specimen ID") or r.get("Sample") or r.get("sample"))
                for k in ("per_gene_hits", "amr_genes") for r in supp.get(k, [])
            } - {None, ""})
            print(f"[make_report] Supplemented annotation for {len(_supp_samples)} unaligned "
                  f"sample(s) from standalone reports: {_supp_samples} ({_n_supp} rows)")
        else:
            print("[make_report] No standalone annotation rows to supplement "
                  "(all samples already covered or files empty)")

    # ── novelty detection (reference-free LCA) ────────────────────────────────
    novelty_data, novelty_downloads = load_novelty(args.novelty, args.novelty_downloads)
    # Same gap as VF/AMR above: -n was not given, but the combined JSON has it.
    if not (novelty_data or {}).get("samples") and (_embedded_novelty or {}).get("samples"):
        novelty_data = _embedded_novelty
        print(f"[make_report] Novelty: recovered {len(novelty_data['samples'])} sample(s) "
              f"embedded in the combined JSON input")
    has_novelty = bool(novelty_data.get("samples"))
    print(f"[make_report] Novelty loaded: {has_novelty} "
          f"({len(novelty_data.get('samples', {}))} sample(s), "
          f"{len(novelty_downloads)} download link(s))")

    # ── pathogen reference cross-reference ────────────────────────────────────
    # Load the pathogen sheet, pre-flag novelty candidates that are listed
    # pathogens, and ship the lookups so the report can also flag VF/AMR hits
    # (genus/species) that have no reference alignment.
    pathogens = load_pathogens(args.pathogens)
    has_pathogens = bool(pathogens["by_taxid"] or pathogens["by_name"] or pathogens["by_genus"])
    n_flagged = annotate_novelty_pathogens(novelty_data, pathogens) if has_pathogens else 0
    # Resolve VF/AMR taxids from the bvbrc reference (Source ID -> taxids) and stamp
    # each VF/AMR row with its pathogen match by canonical taxid.
    source_taxids = load_source_taxids(args.vfamr_taxids) if has_pathogens else {}
    n_prot_flagged = annotate_protein_pathogens(prot_data, source_taxids, pathogens) if has_pathogens else 0
    print(f"[make_report] Pathogen sheet loaded: {has_pathogens} "
          f"({len(pathogens['by_taxid'])} taxid / {len(pathogens['by_genus'])} genus entries; "
          f"{n_flagged} novelty candidate(s), {n_prot_flagged} VF/AMR row(s) flagged; "
          f"{len(source_taxids)} bvbrc source-id taxids)")

    # ── optional sample rename map ────────────────────────────────────────────
    # Applied last, after every data source (records, metadata, contig data,
    # protein/VF-AMR annotations, novelty) has been loaded and merged, so a
    # single rename touches all of them consistently before the HTML is built.
    if args.rename_samples:
        rename_map = load_sample_rename_map(args.rename_samples)
        if rename_map:
            rn_summary = apply_sample_renames(
                rename_map, rows, sample_meta, contig_data, prot_data, novelty_data
            )
            print(f"[make_report] Sample rename: {len(rename_map)} mapping(s) loaded from "
                  f"{args.rename_samples!r}; {rn_summary['applied']} applied")
            if rn_summary["unmatched"]:
                _u = rn_summary["unmatched"]
                print(f"[make_report] WARNING: {len(_u)} rename entry(ies) matched no sample "
                      f"in this run: {', '.join(_u[:5])}" + (" …" if len(_u) > 5 else ""),
                      file=sys.stderr)
        else:
            print(f"[make_report] WARNING: --rename-samples {args.rename_samples!r} produced no "
                  f"usable mappings", file=sys.stderr)

    # ── extract run-level metadata for map / metadata panel ──────────────────
    # These fields are part of the fixed pipeline/sample identity — not run metadata.
    _META_PIPELINE_KEYS = {
        "sample_name", "sample_type", "platform", "workflow_revision", "commit_id",
        "total_reads", "aligned_reads", "total_organism_reads", "num_species_groups",
        "num_keys", "num_subkeys", "num_toplevelkeys", "minmapq", "mapq_breadth_power",
        "weights", "min_conf_applied", "best_cutoffs", "best_cutoffs_source",
        "preferred_granularity", "control_type", "negative_controls_used",
        "positive_controls_used", "control_fold_threshold", "missing_positive_controls",
        "insilico_controls_used", "insilico_simulator_types", "missing_insilico_controls",
        "missing_insilico_by_type", "index_hopping",
        "adaptive_tass",
    }
    run_metadata_records = []
    for sname, smeta in sample_meta.items():
        rec = {"sample_name": sname}
        # Include ALL metadata fields that are not fixed pipeline/identity fields
        for k, v in smeta.items():
            if k not in _META_PIPELINE_KEYS and k != "sample_name":
                rec[k] = v
        # Only add to records if at least one field has a non-null, non-empty value
        if any(v is not None and v != "" for k, v in rec.items() if k != "sample_name"):
            run_metadata_records.append(rec)

    has_geo = any(
        r.get("latitude") is not None and r.get("longitude") is not None
        for r in run_metadata_records
    )

    # ── derive global pipeline revision / commit ─────────────────────────────
    # Mirrors the ODR PDF logic: pick first non-empty value; "local" is valid
    # for commit_id; "NA" is treated as absent for both fields.
    def _first_val(vals, exclude_upper=("NA", "NULL", "NONE", "")):
        for v in vals:
            sv = str(v).strip() if v is not None else ""
            if sv.upper() not in exclude_upper:
                return sv
        return None

    _all_revisions = [m.get("workflow_revision") for m in sample_meta.values()]
    _all_commits   = [m.get("commit_id")         for m in sample_meta.values()]

    # revision: None when all NA → display as "Not Specified or Local Build"
    pipeline_revision = _first_val(_all_revisions)
    # commit: "local" is a valid value (not filtered); None only if all NA/empty
    pipeline_commit   = _first_val(_all_commits)

    # When commit is None or "local", try git to get the actual hash
    if not pipeline_commit or pipeline_commit.lower() == "local":
        try:
            import subprocess as _sp
            _git_hash = _sp.check_output(
                ["git", "rev-parse", "HEAD"], stderr=_sp.DEVNULL, cwd=os.path.dirname(__file__)
            ).decode().strip()
            if _git_hash:
                pipeline_commit = _git_hash
        except Exception:
            pass
        if not pipeline_commit:
            pipeline_commit = "local"

    print(f"[make_report] Pipeline revision: {pipeline_revision or 'Not Specified or Local Build'}  commit: {pipeline_commit}")

    # ── explicit --min_conf override ──────────────────────────────────────────
    # If the user passed --min_conf, stamp it into every sample's best_cutoffs
    # (all granularities) so BOTH the global filter slider (which reads the
    # aggregated best_cutoffs below) AND the per-sample-type sliders (which read
    # each sample's own best_cutoffs directly, see _defaultTassForType in
    # 03_sample_sidebar.js) default to this value instead of the auto-computed
    # thresholds-JSON recommendation.
    if args.min_conf is not None:
        for smeta in sample_meta.values():
            smeta["best_cutoffs"] = {
                level: {"best_threshold": args.min_conf}
                for level in ("key", "subkey", "toplevelkey")
            }
            smeta["best_cutoffs_source"] = "user-specified (--min_conf)"
            smeta["min_conf_applied"] = args.min_conf
        print(f"[make_report] --min_conf={args.min_conf} overriding all sample/type slider defaults")

    # ── in-silico subsampling suite (spike-in / dilution-series) ──────────────
    # The subsample datasets are kept OUT of the main heatmap/table (report.nf feeds
    # only non-control samples to -i). Load their JSONs here on a SEPARATE track so
    # the suite tab can be built without adding them to the cross-sample records.
    insil_rows, insil_meta = [], {}
    _insil_json = [f for f in (args.insilico_json or [])
                   if f and f.strip().endswith(".json") and not os.path.basename(f).startswith("NO_FILE")]
    if _insil_json:
        try:
            insil_rows, insil_meta, _ = load_json_inputs(
                _insil_json, mintass=mintass, microbial_cats=microbial_cats
            )
            print(f"[make_report] Loaded {len(insil_rows)} in-silico subsample organism rows "
                  f"from {len(_insil_json)} dataset JSON(s)")
        except Exception as exc:
            print(f"[make_report] WARNING: could not load --insilico_json inputs: {exc}",
                  file=sys.stderr)
    # Union with main rows is harmless — the suite only picks rows whose sample id
    # matches the subsample pattern, so non-subsample rows are ignored. This also
    # lets the suite work if a user passes subsample JSONs straight to -i.
    # rows/sample_meta are real samples only by this point; the simulated datasets
    # split out above rejoin here, on the suite track, together with anything given
    # via --insilico_json.
    _suite_rows = rows + insil_rows + sim_rows
    _suite_meta = dict(sample_meta); _suite_meta.update(insil_meta); _suite_meta.update(sim_meta)
    # Detection cutoff for the suite: use the SAME recommended TASS threshold the
    # report defaults to (best_cutoffs.subkey → key), so "detected" here matches
    # what the user sees elsewhere. Fall back to the --mintass hard filter.
    _suite_bc = _collect_best_cutoffs(_suite_meta) or {}
    _suite_thr = ((_suite_bc.get("subkey") or {}).get("best_threshold")
                  or (_suite_bc.get("key") or {}).get("best_threshold"))
    if _suite_thr is None:
        _suite_thr = mintass if (mintass and mintass > 1) else 0.0
    insilico_suite = build_insilico_suite(
        _suite_rows, _suite_meta,
        params_file=args.insilico_params,
        manifest_files=args.insilico_manifests,
        detect_threshold=_suite_thr,
    )
    if insilico_suite:
        _ng = len(insilico_suite["groups"])
        _nd = sum(len(g["datasets"]) for g in insilico_suite["groups"])
        print(f"[make_report] In-Silico suite: {_ng} group(s), {_nd} subsample dataset(s)")
    else:
        print("[make_report] In-Silico suite: no subsample datasets detected (tab hidden)")

    # ── collect best_cutoffs for UI pre-population ────────────────────────────
    best_cutoffs_payload = _collect_best_cutoffs(sample_meta)
    if best_cutoffs_payload:
        thresh = (best_cutoffs_payload.get("subkey") or {}).get("best_threshold")
        print(f"[make_report] UI will pre-set TASS filter to: {thresh} (from best_cutoffs.subkey)")
    else:
        print("[make_report] No best_cutoffs found; UI TASS filter will default to 0")

    # ── sample QC flag defaults ───────────────────────────────────────────────
    sample_flags = build_sample_flag_config(args)
    if sample_flags:
        _acts = {r["action"] for r in sample_flags["rules"]}
        print(f"[make_report] Sample QC: {len(sample_flags['rules'])} default rule(s), "
              f"logic={sample_flags['logic']}, action(s)={'/'.join(sorted(_acts))}")
        for _r in sample_flags["rules"]:
            _t = f" (TASS {_r['tass']:g})" if _r.get("tass") is not None else ""
            _a = f" agg={_r['agg']}" if _r.get("agg") else ""
            print(f"[make_report]   - {_r['source']}.{_r['field']}{_t}{_a} "
                  f"{_r['op']} {_r['value']} -> {_r['action']}")
    else:
        print("[make_report] Sample QC: no default rules (no --flag-* criteria given); "
              "the report's Sample QC panel will start empty.")

    # ── organism QC flag defaults ─────────────────────────────────────────────
    organism_flags = build_organism_flag_config(args)
    # Index hopping: highlight the suspects by default (the user can switch the
    # rule off or to "hide" in the report's Organism QC panel).
    if any(r.get("Index Hop Suspect") for r in rows):
        if organism_flags is None:
            organism_flags = {"enabled": True, "view": "all", "rules": []}
        if not any(c.get("field") == "Index Hop Suspect"
                   for r in organism_flags["rules"] for c in r.get("conds", [])):
            organism_flags["rules"].append(json.loads(json.dumps(INDEX_HOP_FLAG_RULE)))
    if organism_flags:
        print(f"[make_report] Organism QC: {len(organism_flags['rules'])} default rule(s), "
              f"view={organism_flags['view']}")
        for _r in organism_flags["rules"]:
            _c = " AND ".join(f"{c['field']} {c['op']} {c['value']}".strip() for c in _r["conds"])
            print(f"[make_report]   - {_c} -> {_r['action']}")
        _uses_ani = any(c["field"] in ("ani_max", "ani_partners")
                        for r in organism_flags["rules"] for c in r["conds"])
        if _uses_ani and not any(r.get("ANI Annotated") for r in rows):
            print("[make_report] WARNING: an organism QC rule tests shared ANI, but no detection "
                  "carries ANI data -- re-run with --enable_matrix, or the rule can never match.",
                  file=sys.stderr)
    else:
        print("[make_report] Organism QC: no default rules (no --org-flag-* criteria given).")

    # ── report config + Admin dialog ─────────────────────────────────────────
    import report_admin as _ra
    _rc_raw = None
    if args.report_config and not os.path.basename(args.report_config).startswith("NO_FILE"):
        _rc_raw = _ra.load_config_file(args.report_config)
    report_config, _rc_warn = _ra.normalize_config(
        _rc_raw, os.path.basename(args.report_config) if _rc_raw is not None else None)
    for _w in _rc_warn:
        print(f"[make_report] WARNING: report config: {_w}", file=sys.stderr)
    if args.no_admin:
        report_config["admin"]["enabled"] = False
    if _rc_raw is not None:
        _t = report_config["tabs"]
        print(f"[make_report] Report config: hidden={_t['hidden'] or '-'} disabled={_t['disabled'] or '-'} "
              f"default={_t['default'] or '-'} admin={'on' if report_config['admin']['enabled'] else 'off'}")
    _run_info = None
    if args.run_info and not os.path.basename(args.run_info).startswith("NO_FILE"):
        try:
            _run_info = _ra.load_run_info(args.run_info)
        except Exception as exc:
            print(f"[make_report] WARNING: could not read --run_info: {exc}", file=sys.stderr)
    _versions = []
    if args.software_versions and not os.path.basename(args.software_versions).startswith("NO_FILE"):
        try:
            _versions = _ra.parse_versions(args.software_versions)
        except Exception as exc:
            print(f"[make_report] WARNING: could not read --software_versions: {exc}", file=sys.stderr)
    admin_payload = _ra.build_admin_payload(
        report_config, run_info=_run_info, versions=_versions,
        argv=[os.path.basename(sys.argv[0])] + sys.argv[1:], disabled=args.no_admin,
    )
    if admin_payload:
        _np = sum(len(g.get("params") or []) for g in admin_payload["param_groups"])
        print(f"[make_report] Admin dialog: run info {'captured' if _run_info else 'not supplied'}, "
              f"{_np} param(s), {len(_versions)} software version row(s)")
    else:
        print("[make_report] Admin dialog: disabled (no run info embedded)")

    # ── Pipeline-side alignment trends (--alignment_trends) ───────────────────
    # The per-window table is dropped (the report recomputes windows live from
    # each JSON's depth_profile); the reference summary, recurrent regions and
    # per-sample rows are what the "Pipeline results" view needs.
    alignment_trends = None
    _atj = args.alignment_trends_json
    if _atj and not os.path.basename(_atj).startswith("NO_FILE") and os.path.isfile(_atj):
        try:
            with open(_atj) as fh:
                _at = json.load(fh)
            _MAX_AT_REGIONS = 20000
            _regs = _at.get("regions") or []
            alignment_trends = {
                "params":     _at.get("params") or {},
                "n_samples":  _at.get("n_samples"),
                "references": _at.get("references") or [],
                "regions":    _regs[:_MAX_AT_REGIONS],
                "n_regions":  len(_regs),
                "samples":    _at.get("samples") or [],
                "source":     os.path.basename(_atj),
            }
            print(f"[make_report] Alignment trends: {len(alignment_trends['references'])} reference(s), "
                  f"{len(_regs)} recurrent region(s) embedded"
                  + (f" (capped at {_MAX_AT_REGIONS})" if len(_regs) > _MAX_AT_REGIONS else ""))
        except Exception as exc:
            print(f"[make_report] WARNING: could not read --alignment_trends_json: {exc}", file=sys.stderr)

    # ── build bootstrap payload ───────────────────────────────────────────────
    payload = _sanitize({
        "records":               rows,
        "all_cols":              all_cols,
        "numeric_cols":          numeric_cols,
        "sample_meta":           sample_meta,
        "prot_data":             prot_data,
        "has_prot":              has_prot,
        "contig_data":           list(contig_data.values()),   # list of organism contig objects
        "best_cutoffs":          best_cutoffs_payload,         # for UI filter pre-population
        "run_metadata_records":  run_metadata_records,         # per-sample run metadata
        "has_geo":               has_geo,                      # true if any sample has lat/lon
        "novelty":               novelty_data,                 # {samples: {<s>: {summary, candidates}}}
        "has_novelty":           has_novelty,                  # true if any novelty sample present
        "novelty_downloads":     novelty_downloads,            # [{label, kind, filename}] for links
        "pathogens":             pathogens,                    # {by_taxid, by_name, by_genus} pathogen lookups
        "has_pathogens":         has_pathogens,                # true if a pathogen sheet was loaded
        "sample_flags":          sample_flags,                 # default whole-sample QC rules (None when unconfigured)
        "organism_flags":        organism_flags,               # default per-detection QC rules (None when unconfigured)
        "controls_view":         getattr(args, "controls", "hide"),  # "show" | "hide": initial state of the report's "Show controls" switch
        "report_generated_at":   datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "pipeline_revision":     pipeline_revision,            # global branch/tag or "local"
        "pipeline_commit":       pipeline_commit,              # global commit hash or None
        "insilico_suite":        insilico_suite,               # spike-in/dilution suite or None
        "has_insilico_suite":    bool(insilico_suite),         # true when subsample datasets present
        "hmp":                   hmp_payload,                  # HMP healthy-abundance reference (None when unavailable)
        "report_config":         report_config,                # tab visibility / Admin dialog options (normalised)
        "run_info":              admin_payload,                # Admin dialog: run metadata, params, versions (None = disabled)
        "alignment_trends":      alignment_trends,             # pipeline --alignment_trends results (None when not run)
        "odr":                   odr_payload(args),            # PDF (ODR) view: listed categories + --min_conf
    })

    # Every category the report shows is one of the five standard labels.
    canonicalize_categories(payload)
    bootstrap_json = json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
    # The payload is inlined in a <script>: a sample/organism/metadata string
    # containing "</script" or "<!--" would otherwise end or derail the element.
    # Both escapes are no-ops for the JSON value once parsed.
    bootstrap_json = bootstrap_json.replace("</", "<\\/").replace("<!--", "<\\u0021--")

    # Build inline JS instead of writing a separate heatmap_boot.js file
    bootstrap_script = f"<script>\nwindow.HEATMAP_BOOT = {bootstrap_json};\n</script>"

    # ── render template ───────────────────────────────────────────────────────
    # heatmap.html is a thin shell that references its CSS/JS as external parts
    # under assets/src/. inline_template() folds those back in so the report is
    # one self-contained file. (See bin/report_template.py.)
    # offline_report / offline_report_files fold the CDN libraries inline so the
    # report opens with no internet access. Default leaves them as CDN links.
    from report_template import inline_template
    tpl = inline_template(
        args.template,
        offline=args.offline_report,
        offline_dir=args.offline_report_files,
    )

    # Use a function replacement (not a plain string) so backslashes / `\g`-like
    # sequences inside the JSON payload are inserted verbatim and never treated
    # as regex backreferences.
    _repl = lambda m: bootstrap_script

    # ── Strip the pages.js demo loader (active or commented) ──────────────────
    # The real dataset is injected inline below. pages.js is not copied next to
    # the report, so a leftover tag 404s in the browser console.
    html = re.sub(
        r'[ \t]*<!--\s*<script[^>]+src=["\']pages\.js["\'][^>]*>\s*</script>\s*-->[ \t]*\n?',
        '', tpl, flags=re.IGNORECASE,
    )
    html = re.sub(
        r'[ \t]*<script[^>]+src=["\']pages\.js["\'][^>]*>\s*</script>[ \t]*\n?',
        '', html, flags=re.IGNORECASE,
    )

    # ── Inject the inline bootstrap at the heatmap_boot.js anchor ─────────────
    # Handle the commented placeholder, an active tag, or an existing BOOTSTRAP
    # block. A *commented* anchor MUST be matched together with its <!-- … -->
    # so the boot script is not left commented out — that would blank the report.
    anchor_patterns = [
        r'<!--\s*<script[^>]+src=["\']heatmap_boot\.js["\'][^>]*>\s*</script>\s*-->',
        r'<script[^>]+src=["\']heatmap_boot\.js["\'][^>]*>\s*</script>',
        r'<!--\s*<script id=["\']BOOTSTRAP["\'][^>]*>.*?</script>\s*-->',
        r'<script id=["\']BOOTSTRAP["\'][^>]*>.*?</script>',
    ]
    n_replaced = 0
    for pat in anchor_patterns:
        html, n_replaced = re.subn(pat, _repl, html, count=1, flags=re.DOTALL | re.IGNORECASE)
        if n_replaced:
            break

    if not n_replaced and "__BOOTSTRAP_SCRIPT__" in html:
        # Fallback: explicit placeholder token.
        html = html.replace("__BOOTSTRAP_SCRIPT__", bootstrap_script)
        n_replaced = 1

    if not n_replaced:
        raise SystemExit(
            "[make_report] ERROR: no heatmap_boot.js / BOOTSTRAP anchor found in template"
        )

    # ── Guard: the boot script must not have landed inside an HTML comment ────
    _idx = html.find("window.HEATMAP_BOOT =")
    if _idx != -1:
        _open = html.rfind("<!--", 0, _idx)
        _close = html.rfind("-->", 0, _idx)
        if _open != -1 and _open > _close:
            raise SystemExit(
                "[make_report] ERROR: bootstrap script was inserted inside an HTML "
                "comment — the report would be blank. Check the template anchor."
            )

    with open(args.output, "w", encoding="utf-8") as fh:
        fh.write(html)

    print(f"[make_report] Written: {args.output}")

    # ── optional combined XLSX export ─────────────────────────────────────────
    # Separate from --protein_annotations (-p), which is XLSX *input*. This is
    # the only flag that makes make_report.py *write* an XLSX file.
    if args.output_xlsx:
        def _sheet_df(records, cols=None):
            if not records:
                return pd.DataFrame(columns=cols or [])
            df = pd.DataFrame(records)
            if cols:
                # Keep report column order; include any extra keys at the end.
                extra = [c for c in df.columns if c not in cols]
                df = df.reindex(columns=list(cols) + extra)
            return df

        _xlsx_sheets = [("Detections", _sheet_df(rows, all_cols))]
        if run_metadata_records:
            _xlsx_sheets.append(("Metadata", _sheet_df(run_metadata_records)))
        if has_prot:
            for _key, _sheet_name in (
                ("genus_summary",   "Genus Summary"),
                ("per_gene_hits",   "Per-Gene Hits"),
                ("sample_overview", "Sample Overview"),
                ("amr_genes",       "AMR Genes"),
            ):
                _recs = prot_data.get(_key, [])
                if _recs:
                    _xlsx_sheets.append((_sheet_name, _sheet_df(_recs)))

        with pd.ExcelWriter(args.output_xlsx, engine="openpyxl") as writer:
            for _sheet_name, _df in _xlsx_sheets:
                # Excel sheet names are capped at 31 characters.
                _df.to_excel(writer, sheet_name=_sheet_name[:31], index=False)

        print(f"[make_report] Written: {args.output_xlsx} "
              f"({len(_xlsx_sheets)} sheet(s): {', '.join(n for n, _ in _xlsx_sheets)})")


    # ── combined multi-tab data export ────────────────────────────────────────
    # Same catalog the report's "Export Data" panel offers, built from the very
    # payload that was just embedded in the HTML -- so the spreadsheet and the
    # report can never disagree about what a run contained.
    if args.export_data:
        from export_data import write_exports, parse_column_spec

        _ds = None
        if args.export_data_datasets and args.export_data_datasets.strip().lower() != "all":
            _ds = [d.strip() for d in args.export_data_datasets.split(",") if d.strip()]
        write_exports(
            payload, args.export_data,
            formats=[f for f in args.export_data_formats.split(",")],
            datasets=_ds,
            prefix=args.export_data_prefix,
            min_tass=args.export_data_min_tass,
            level=args.export_data_level,
            source=os.path.basename(args.output),
            pivot_field=args.export_data_pivot,
            pivot_rows=args.export_data_pivot_rows,
            pivot_measure=args.export_data_pivot_measure,
            pivot_shape=args.export_data_pivot_shape,
            columns=parse_column_spec(args.export_data_columns),
        )


def _is_numeric_str(s):
    try:
        float(s)
        return True
    except (ValueError, TypeError):
        return False


if __name__ == "__main__":
    main()
