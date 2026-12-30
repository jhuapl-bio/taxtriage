#!/usr/bin/env python3

##############################################################################################
# Copyright 2026 The Johns Hopkins University Applied Physics Laboratory LLC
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

# ---------------------------------------------------------------------------
# FIPS-safe environment setup (must run before ANY imports that touch OpenSSL)
# On HPC systems with FIPS mode enforced at the kernel level, the OpenSSL
# library inside containers may fail the FIPS self-test and SIGABRT the
# process.  Setting OPENSSL_CONF to /dev/null skips the FIPS provider
# entirely.  We also ensure matplotlib and fontconfig have writable cache
# directories so they don't emit warnings on read-only home filesystems.
# ---------------------------------------------------------------------------
import os as _os
import tempfile as _tempfile

if not _os.environ.get("OPENSSL_CONF"):
    _os.environ["OPENSSL_CONF"] = "/dev/null"

if not _os.environ.get("MPLCONFIGDIR"):
    _mpl_tmp = _os.path.join(_tempfile.gettempdir(), "matplotlib_cache")
    _os.makedirs(_mpl_tmp, exist_ok=True)
    _os.environ["MPLCONFIGDIR"] = _mpl_tmp

if not _os.environ.get("FONTCONFIG_PATH"):
    _os.environ["FONTCONFIG_PATH"] = _tempfile.gettempdir()

if not _os.environ.get("XDG_CACHE_HOME"):
    _os.environ["XDG_CACHE_HOME"] = _tempfile.gettempdir()
# ---------------------------------------------------------------------------

"""Provide a command line tool to fetch a list of refseq genome ids to a single file, useful for kraken2 database building or alignment purposes"""
from collections import defaultdict
import sys
import pandas as pd

import time
from distributions import import_distributions, body_site_map
from body_site_normalization import normalize_body_site
import argparse
import json as _json
import re
import csv
import math
import os
from conflict_regions import determine_conflicts, generate_ani_matrix
import pysam
import random
from ground_truth import optimize_weights, compute_tp_fp_counts_by_taxid
from optimize_weights import annotate_aggregate_dict, compute_assignment_confidence, compute_scores_per, calculate_aggregate_scores, calculate_classes, calculate_normalized_groups, compute_tass_score, pathogen_label, normalize_category, canonicalize_categories, breadth_score_sigmoid, getGiniCoeff, load_control_data, compute_control_comparison, find_missing_positive_controls
from map_taxid import load_taxdump, load_names, get_root
from reference_strain import annotate_reference_strains
from organism_names import annotate_names
from taxon_info import annotate_taxon_info
from utils import taxid_to_rank, calculate_var, load_matchfile


def _find_sample_only_organisms(final_json, control_index):
    """Identify organisms present in the sample but absent from the control index.

    Returns a set of toplevelkey IDs that exist in the sample but not in the
    control (e.g. insilico) data.
    """
    sample_tlks = set()
    for grp in final_json:
        tlk = str(grp.get('toplevelkey', grp.get('key', '')))
        if tlk:
            sample_tlks.add(tlk)

    ctrl_tlks = set(control_index.get('by_toplevelkey', {}).keys())
    return sample_tlks - ctrl_tlks


def parse_args(argv=None):
    """Define and immediately parse command line arguments."""
    parser = argparse.ArgumentParser(
        description="Validate and transform a tabular samplesheet.",
        epilog="Example: python check_samplesheet.py samplesheet.csv samplesheet.valid.csv",
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        metavar="INPUT",
        help="BAM File to process",
    )
    parser.add_argument(
        "-b",
        "--bedgraph",
        metavar="BEDGRAPH",
        default=None,
        help="Depth BEDGRAPH rather than 1 based per positions",
    )
    parser.add_argument(
        "-f",
        "--fasta",
        metavar="FASTAFILE",
        nargs='+',
        default=[],
        help="The fasta file(s) used for alignment originally. Optional but used for the signature creation step if you dont want to make signatures of all reads. Dramatically improves memory and speed",
    )
    parser.add_argument(
        "-d",
        "--depth",
        metavar="DEPTH",

        help="Depth File (from samtools) corresponding to your sample",
    )
    parser.add_argument(
        "-m",
        "--match",
        metavar="MATCH",
        help="Reference accessions match, 2 cols min: accession (NZ/NC), name",
    )
    parser.add_argument(
        "-r",
        "--min_reads_align",
        metavar="MINREADSALIGN",
        default=3,
        type=int,
        help="Filter for minimum reads aligned to reference per organism. Default is 1",
    )
    parser.add_argument(
        "--min_cds_found",
        metavar="MINCDSFOUND",
        default=3,
        type=int,
        help="Filter for minimum coding regions found per organism post denovo assembly. Default is 3",
    )
    parser.add_argument(
        "--k2",
        metavar="K2FILE",
        default=None,
        help="Provide kraken2 output report to match taxid to reference",
    )
    parser.add_argument(
        "-v",
        "--mincoverage",
        metavar="Minimum coverage value to consider acceptable cutoff for confidence. Anything above == confidence",
        default=1,
        type=int,
    )
    parser.add_argument(
        "--diamond",
        metavar="Output of diamond txt file (outfmt:6)",
        default=None,
        type=str,
        help="DIAMOND BLASTX Output file",
    )
    parser.add_argument(
        "--annotate_report",
        default=None,
        type=str,
        help="Annotation report TSV (merged DIAMOND hits + metadata from annotate_report.py). "
             "Used to attach protein annotation data (gene names, classification, resistance info) "
             "to each organism in the output JSON, matched by species_taxid to the subkey.",
    )
    parser.add_argument(
        "-c",
        "--capval",
        metavar="Cap val for depth for entropy calculation. Default: 15",
        default=15,
        type=int,
        help="At what threshold to cutoff for determining shannon entropy stats for organism depth of cov. Default is 15, -1 for no cap value",
    )
    parser.add_argument(
        "--parent_k2_match",
        metavar="PARENTK2MATCH",
        default="G",
        type=str,
        choices=["G", "F", "O", "C", "P", "K", "D", "R"],
        help="Which parent to match for k2 hierarchy of taxonomy for disparity across genus, family, etc calls",
    )
    parser.add_argument(
        "--pident",
        metavar="Minimum percent identity (0-100 scale)",
        default=90,
        type=float,
        help="Filter rows where %id ÷ 100 ≥ this value (default is 90%)",
    )
    parser.add_argument(
        "-a",
        "--accessioncol",
        metavar="ACCCOL",
        default=0,
        type=int,
        help="Index of the column in mapfile (if specified) to match to the reference accession. 0 index start",
    )
    parser.add_argument(
        "--orgcol",
        metavar="ORGCOL",
        type=int,
        default=2, required =False,
        help="Index of the organism name column, used as a fallback to match organism name if taxid is missing for merged accessions & taxid no present",
    )
    parser.add_argument(
        "-q",
        "--taxcol",
        metavar="TAXCOL",
        type=int,
        default=4, required =False,
        help="Index of the column in mapfile (if specified) to add taxid col",
    )
    parser.add_argument(
        "-n",
        "--namecol",
        default=3,
        type=int,
        metavar="NAMECOL",
        help="Index of the column in mapfile (if specified) to match to the name. 0 index start",
    )
    parser.add_argument(
        "-j",
        "--taxdump",
        metavar="TAXDUMP",
        default=None, required=False,
        help="Taxdump directory containing nodes.dmp and names.dmp files (and host.dmp / images.dmp when it is NCBI's new_taxdump)",
    )
    parser.add_argument(
        "--compare_references", default=False,  help="Compress species to species level",  action='store_true'
    )
    parser.add_argument(
        "-k",  "--rank",  help="Specify the taxonomic rank to group all entries on (e.g., species, genus, family)",  default=None, type=str
    )
    parser.add_argument(
        "--subrank",  help="Specify the taxonomic sub-rank to group all entries on. Default is species. Entries in the final report will have 1 species per row. If set to None or a non-standard ranking, then ignored. If the subrank and rank are equal, subrank is ignore as well.", choices=['domain', "kingdom", "phylum", "class", "order", "family", "genus", "species", "strain", "none"], default="species", type=str
    )
    parser.add_argument(
        "--sensitive", default=False,  help="Use sensitive mode to detect greater array of variants",  action='store_true'
    )
    parser.add_argument(
        "-t",
        "--sampletype",
        metavar="SAMPLETYPE",
        default='Unknown',
        help="Sample Type to process. If Empty, defaults to null",
    )
    parser.add_argument(
        "--insilico", action="store_true",
        help="Mark this sample as a simulated/in-silico dataset (ISS, NanoSim or "
             "spike-into-background). The flag is written into the output JSON's "
             "metadata so downstream consumers — make_report.py, the interactive "
             "report, anything reading all.odr.json — can keep simulated datasets "
             "out of the sample tables and render them only as per-organism "
             "comparisons and in the In-Silico tab.",
    )
    parser.add_argument(
        "--parent_sample", default=None, metavar="ID",
        help="For a simulated dataset, the id of the real sample it was derived "
             "from. Written to the output JSON metadata as 'parent_id'.",
    )
    parser.add_argument(
        "-s",
        "--samplename",
        metavar="SAMPLENAME",
        default="No_Name",
        help="Name of the sample to process. If Empty, defaults to 'No_Name'",
    )
    parser.add_argument(
        "--platform",
        type=str,
        default="unknown",
        help="Sequencing platform (e.g. illumina, nanopore, pacbio, ion_torrent). "
             "Stored in output JSON metadata. Default: unknown.",
    )
    parser.add_argument(
        "--workflow_revision",
        type=str,
        default=None,
        help="Nextflow workflow revision string stored in output JSON metadata.",
    )
    parser.add_argument(
        "--commit_id",
        type=str,
        default=None,
        help="Pipeline commit/version ID stored in output JSON metadata.",
    )
    parser.add_argument(
        "--run_metadata",
        type=str,
        default=None,
        help=(
            "JSON string with run-level metadata fields to embed in output JSON. "
            "Accepted keys include: run_id, latitude, longitude, depth, salinity, "
            "collection_time, location, and the AMD-P/Talos standard fields "
            "(organism, sample_id, submitter_organization_name, sample_origin_country, "
            "sample_origin_state_province_territory, "
            "host_scientific_name, environmental_site, host_disease, "
            "library_preparation_kit, sequencing_instrument, "
            "sequencing_protocol_primer_set, sequencing_platform). Any other keys "
            "are passed through verbatim. "
            "Example: '{\"run_id\":\"run_001\",\"latitude\":37.5,\"longitude\":-122.5}'"
        ),
    )
    parser.add_argument(
        "--meta_csv",
        type=str,
        default=None,
        help=(
            "Path to a CSV file with run-level metadata. Must have a 'sample' or "
            "'sample_name' column whose value matches this sample's name (spaces and "
            "underscores are treated as equivalent). Any other columns are embedded "
            "in the output JSON metadata. Takes precedence over --run_metadata."
        ),
    )
    parser.add_argument(
        "-p",
        "--pathogens",
        metavar="PATHOGENS",
        help="TXT File to process. Must be in header format: ",
    )
    parser.add_argument(
        "-o",
        "--output",
        metavar="OUTPUT",
        type=str,
        help="Name of output directory for feature table files",
    )
    parser.add_argument("--output_dir", required=False, help="Output directory for results.")
    parser.add_argument(
        "--disparity_score_weight",
        metavar="DISPARITYSCOREWEIGHT",
        type=float,
        default=0.0,
        help="value of weight for disparity reads vs other organisms in final TASS Score",
    )
    parser.add_argument(
        "--alpha",
        metavar="MAPQWEIGHT",
        type=float,
        default=1,
        help="alpha value for lorenz curve with gini calculation",
    )
    parser.add_argument(
        "-X",
        '--cpu_count',
        metavar="CPUCOUNT",
        type=int,
        default=None,
        help="Overwrite the number of CPUs to use.",
    )
    parser.add_argument(
        "--hmp",
        metavar="HMP",
        type=str,
        default=None,
        help="HMP distribution of abundances of organisms on a per-sample basis. Optional but useful for some sample types that are highly diverse in content",
    )
    parser.add_argument(
        "--input_bytes",
        default=None,
        type=int,
        metavar="BYTES",
        help="Size on disk of the sample's input read file(s), as supplied (recorded in metadata.input_data).",
    )
    parser.add_argument(
        "--input_files",
        default=None,
        metavar="NAMES",
        help="Comma-separated names of the sample's input read file(s) (recorded in metadata.input_data).",
    )
    parser.add_argument(
        "--readcount",
        default=None,
        metavar="READCOUNT",
        type=float,
        help="What is the full read count, overwrites the total count from the BAM alignment.",
    )
    parser.add_argument(
        "--mapq_weight",
        metavar="MAPQWEIGHT",
        type=float,
        default=0.00,
        help="value of weight for disparity ofmapq in final TASS Score",
    )
    parser.add_argument(
        "--gt",
        metavar="GTFILE",
        type=bool,
        default=None,
        help="You want to provide a gt file to see how well you fare with the detections",
    )
    parser.add_argument("--optimize", action="store_true",
                        help="Optimize breadth/minhash/disparity/gini weights using BAM-derived TP/FP labels.")
    parser.add_argument("--optimize_maxiter", type=int, default=80,
                        help="Max iterations for the global stage (differential evolution).")
    parser.add_argument("--optimize_local_maxiter", type=int, default=200,
                        help="Max iterations for the local refinement stage (SLSQP).")
    parser.add_argument("--optimize_seed", type=int, default=1,
                        help="RNG seed for optimizer reproducibility.")
    parser.add_argument("--optimize_pos_weight", type=float, default=0.5,
                        help="Relative weight of true-positive term in the objective.")
    parser.add_argument("--optimize_neg_weight", type=float, default=0.5,
                        help="Relative weight of false-positive term in the objective.")
    parser.add_argument("--optimize_reg", type=float, default=0.01,
                        help="L2 regularization strength to keep weights near the starting values.")
    parser.add_argument("--optimize_entropy", type=float, default=0.1,
                        help="Entropy regularization strength to prevent a single weight from dominating. "
                             "Higher values produce more balanced weights. 0 = disabled. Recommended: 0.05-0.3.")
    parser.add_argument("--optimize_min_weight", type=float, default=0.00,
                        help="Minimum weight floor for each scoring component during optimization. "
                             "Prevents any weight from going to 0. Range: 0.0-0.15. Default: 0.05.")
    parser.add_argument("--optimize_tp_target", type=float, default=None,
                    help="Optional target for TP mean score (0-1). If set, adds a penalty when TP mean is below target.")
    parser.add_argument("--optimize_tp_target_weight", type=float, default=0.0,
                    help="Penalty weight for TP target shortfall. Higher values push TP mean upward.")
    parser.add_argument("--optimize_tp_target_scope", type=str, default="taxa",
                    choices=["taxa", "reads", "hybrid"],
                    help="Which TP mean to target: taxa, reads, or hybrid.")
    parser.add_argument("--optimize_mode", type=str, default="taxids",
                    choices=["taxids", "reads", "hybrid"],
                    help="Optimization objective mode. 'taxids' weights each organism equally, "
                            "'reads' weights by read count, 'hybrid' blends both via --optimize_hybrid_lambda. "
                            "Default: taxids.")
    parser.add_argument("--optimize_youden_weight", type=float, default=0.0,
                    help="Penalty weight to maximize Youden J (TP retention - FP retention). Higher values push FP down." )
    parser.add_argument("--optimize_fp_cutoff", type=float, default=None,
                    help="Optional TASS cutoff to penalize FP retention at/above this threshold (0-1).")
    parser.add_argument("--optimize_fp_cutoff_weight", type=float, default=0.0,
                    help="Penalty weight for FP retention at the fixed cutoff.")
    parser.add_argument("--optimize_curve_scope", type=str, default="taxa",
                    choices=["taxa", "reads", "hybrid"],
                    help="Which retention curves to use for Youden/cutoff penalties.")
    parser.add_argument("--optimize_tp_floor", type=float, default=0.7,
                    help="TP score floor: all TP organisms should score above this. Default: 0.7")
    parser.add_argument("--optimize_tp_floor_weight", type=float, default=0.0,
                    help="Penalty weight for TP score floor hinge loss. Pushes individual TP organisms "
                         "above the floor. Recommended: 1.0-5.0. 0 = disabled.")
    parser.add_argument("--optimize_fp_ceiling", type=float, default=0.15,
                    help="FP score ceiling: all FP organisms should score below this. Default: 0.15")
    parser.add_argument("--optimize_fp_ceiling_weight", type=float, default=0.0,
                    help="Penalty weight for FP score ceiling hinge loss. Pushes individual FP organisms "
                         "below the ceiling. Recommended: 1.0-5.0. 0 = disabled.")
    parser.add_argument("--optimize_separation_weight", type=float, default=0.0,
                    help="Multi-threshold retention shape penalty. Penalizes TP dropout and FP leakage "
                         "across thresholds [0.1, 0.2, 0.3, 0.5, 0.7]. Recommended: 0.5-2.0. 0 = disabled.")
    parser.add_argument("--optimize_weight_prior", type=str, default=None,
                    help="JSON string or file path specifying target weight values the optimizer "
                         "should bias toward, e.g. '{\"breadth_weight\": 0.4}'. "
                         "Used with --optimize_weight_prior_lambda to control pull strength.")
    parser.add_argument("--optimize_weight_prior_lambda", type=float, default=0.0,
                    help="Strength of the weight-prior pull. Higher values more aggressively "
                         "bias the optimizer toward the target weights. Recommended: 0.5-5.0. 0 = disabled.")
    parser.add_argument("--optimize_report", type=str, default=None,
                        help="Optional path to write a TSV report of TP/FP counts and scores for the best weights.")
    parser.add_argument("--optimize_granularity", type=str, default="subkey",
                        choices=["key", "subkey", "toplevelkey"],
                        help="Preferred granularity level for selecting optimized weights. "
                             "The optimizer runs at all levels but prefers this one unless another "
                             "level has a significantly lower loss. Also controls which "
                             "best_threshold from --thresholds_json is used for the TASS cutoff "
                             "in the report. Default: subkey.")
    parser.add_argument("--optimize_hybrid_lambda", type=float, default=0.5,
                        help="Blend factor when --optimize_mode hybrid. 1.0 = pure taxid-level, "
                             "0.0 = pure read-level. Default: 0.5.")
    parser.add_argument("--optimize_categories", nargs='+', default=None,
                        choices=["Primary", "Potential", "Opportunistic", "Commensal", "Uncategorized",
                                 "Unknown"],
                        help="Restrict weight optimization to only these microbial categories. "
                             "Accepts one or more of: Primary, Potential, Opportunistic, Commensal, "
                             "Uncategorized (organisms not in the pathogen sheet; 'Unknown' is accepted "
                             "as a legacy alias). "
                             "If not set, all categories are included in the optimization objective.")
    # ── Site-aware breadth sigmoid tuning ────────────────────────────────
    parser.add_argument("--breadth_midpoint", type=float, default=0.0005,
                        help="Breadth sigmoid midpoint (fraction of genome covered at 50%% score). "
                             "Lower values make the sigmoid more sensitive to low-coverage organisms. "
                             "For sterile/blood sites use 0.001 or 0.0001. Default: 0.0005 (0.05%% coverage).")
    parser.add_argument("--breadth_steepness", type=float, default=50000,
                        help="Breadth sigmoid steepness. Higher = sharper transition. "
                             "When lowering --breadth_midpoint, increase steepness proportionally "
                             "(e.g. midpoint=0.001 → steepness=120000). Default: 50000.")
    # ── Low-abundance confidence (sterile-site boost) ────────────────────
    parser.add_argument("--abundance_confidence_weight", type=float, default=None,
                        help="Weight for the low-abundance confidence component in TASS score. "
                             "This component uses log-RPM to boost organisms that are meaningful "
                             "at low read counts (e.g. pathogens in sterile/blood sites). "
                             "Recommended: 0.15-0.30 for sterile sites. 0 = disabled. Default: 0.20.")
    parser.add_argument("--abundance_rpm_midpoint", type=float, default=5.0,
                        help="Expected RPM for a meaningful detection in this site type. "
                             "For sterile/blood: 1.0-5.0. For gut/skin: 50-200. Default: 5.0.")
    parser.add_argument("--abundance_rpm_steepness", type=float, default=2.0,
                        help="Steepness of the log-RPM sigmoid for abundance confidence. Default: 2.0.")
    parser.add_argument("--abundance_gate", action="store_true", default=False,
                        help="Use abundance_confidence as a multiplicative gate on the entire "
                             "TASS score.  Organisms with trivially low RPM (e.g. 3 reads in a "
                             "deep sample) get their score crushed toward 0, preventing noise "
                             "from accumulating small metric contributions into inflated scores. "
                             "The gate uses the same log-RPM sigmoid controlled by "
                             "--abundance_rpm_midpoint and --abundance_rpm_steepness. "
                             "Default: disabled.")
    parser.add_argument("--score_power", type=float, default=None,
                        help="Power transform (gamma) applied to TASS scores. "
                             "Values < 1 lift compressed scores: 0.09^0.5=0.30, 0.09^0.3=0.52. "
                             "Preserves monotonic ordering so thresholds still separate TP/FP. "
                             "Default: 1.0 (no transform).")
    parser.add_argument("--auto_score_power", action="store_true", default=False,
                        help="Automatically compute score_power after optimization so that "
                             "the mean TP TASS score hits --optimize_tp_target. "
                             "Requires --optimize and --optimize_tp_target. "
                             "Overrides --score_power if both are set.")
    # ── Youden J minimum threshold floor ─────────────────────────────────
    parser.add_argument("--youden_min_threshold", type=float, default=None,
                        help="Minimum allowed TASS threshold for Youden J cutoff. "
                             "Prevents the optimizer from selecting unreasonably low cutoffs "
                             "for sterile sites. E.g. 0.05 means Youden J can never return "
                             "a threshold below 0.05. Default: None (no floor).")
    parser.add_argument(
        '--breadth_weight',
        metavar="BREADTHSCORE",
        type=float,
        default=None,
        help="value of weight for breadth of coverage in final TASS Score",
    )
    parser.add_argument(
        "--minhash_weight",
        metavar="MINHASHSCORE",
        type=float,
        default=None,
        help="value of weight for minhash signature reduction in final TASS Score",
    )
    parser.add_argument(
        "--gini_weight",
        metavar="GINIWEIGHT",
        type=float,
        default=None,
        help="value of weight for gini coefficient in final TASS Score",
    )
    parser.add_argument(
        "--k2_disparity_weight",
        metavar="DISPARITYSCOREWEIGHT",
        type=float,
        default=0.0,
        help="value of weight for disparity of k2 and alignment in final TASS Score",
    )
    parser.add_argument("--disparity_weight", type=float, default=None,
        help="Weight applied to disparity_score in tass_score (optimized if --optimize).")
    parser.add_argument(
        "--diamond_identity_weight",
        metavar="DIAMONDIDENTITYWEIGHT",
        type=float,
        default=0.0,
        help="value of weight for disparity of diamond_identity in final TASS Score",
    )
    parser.add_argument(
        "--hmp_weight",
        metavar="HMPWEIGHT",
        type=float,
        default=None,
        help="value of weight for hmp abundance in final TASS Score",
    )
    parser.add_argument(
        "--plasmid_bonus_weight",
        type=float,
        default=None,
        help="Additive TASS bonus for strains with strong plasmid coverage "
             "relative to sibling strains in the same species. Applied outside "
             "the normalized weight pool. 0 = disabled. Default: 0.05",
    )
    parser.add_argument(
        "--dispersion_factor",
        metavar="DISP_FACTOR",
        type=float,
        default=0.50,
        help="The disperion factor boost for determining the positve nature of spread out regions of coverage, used during the gini coeff. calculations. ",
    )
    parser.add_argument(
        "--reward_factor",
        metavar="REWARD_FACTOR",
        type=float,
        default=2,
        help="Factor the reward used for the overall confidence in gini. Boosts it, essentially",
    )
    parser.add_argument(
        "--min_similarity_comparable",
        type=float,
        default=0.0,
        help="Minimum ANI threshold to consider references comparable (default=0.7)"
    )
    parser.add_argument(
        "-y",
        "--microbert",
        required=False,
        metavar="MICROBERT",
        help="OPTIONAL: Microbert Predictions on downsampled dataset. Contains columns for each rank, e.g. superkingdom, phylum, class, order, family, genus, species and avg, median, and std probablity columns",
    )
    parser.add_argument("--only_filter", required=False, action='store_true', help="Stop after creating a filtered bamfile")
    parser.add_argument("--matrix", required=False, help="A Matrix file for ANI in long format from fastANI")
    parser.add_argument("--enable_matrix", required=False, action='store_true', help="Enable loading the ANI matrix file")
    parser.add_argument(
        "--ani_threshold",
        type=float,
        default=0.97,
        help="ANI threshold above which two organisms are considered highly similar (default=0.97). "
             "Used to annotate each member in the output JSON with a 'high_ani_matches' list.",
    )
    parser.add_argument("--comparisons", required=False, help="Skip comparison metrics if present, can be either csv, tsv, or xlsx")
    parser.add_argument("--failed_reads", required=False, help="Load a 2 col tsv of reference   read_id that is to be the passed reads. Remove all others and update bedgraph and cov file(s)")
    parser.add_argument("--scaled", type=int, default=5000, help="scaled factor for MinHash.")
    parser.add_argument("--kmer_size", type=int, default=51, help="k-mer size for MinHash.")
    parser.add_argument("--window_size", type=int, default=900_000,
                        help="Window size (bp) for shared-region sketching in conflict detection. "
                             "Smaller values give finer positional resolution. Default: 500,000.")
    parser.add_argument("--step_size", type=int, default=900_000,
                        help="Step size (bp) between windows for shared-region sketching. "
                             "Use window_size/2 for 50%% overlap. Default: 500,000.")
    parser.add_argument("--coverage_length", type=int, default=500, help="Length of each coverage chunk.")
    parser.add_argument("--coverage_spacing", type=int, default=4, help="Allowed gap of zero coverage in a chunk.")
    parser.add_argument("--breadth_bin_size", type=int, default=2000,
                        help="Bin size (bp) for the positional breadth/depth histogram embedded in the JSON "
                             "output and rendered as a coverage track in heatmap.html. Larger values reduce "
                             "JSON size; 2000 bp is a good default for bacterial genomes. Set to 0 to disable.")
    parser.add_argument("--depth_profile_windows", type=int, default=400,
                        help="Target number of windows per strain for the cross-sample depth_profile embedded "
                             "in the JSON (read by alignment_trends.py and the report's Alignment Trends tab). "
                             "Window size is the smallest 100*2^k bp giving <= this many windows over the "
                             "strain's total reference length. Set to 0 to disable.")
    # ── Region masking (targeted / FCS-masked scoring) ───────────────────────
    # See docs/masking.md.  Off unless --mask_bed is given.
    parser.add_argument("--mask_bed", nargs='+', default=None,
                        help="One or more BED files (0-based, half-open; .gz ok) of regions used to "
                             "restrict TASS scoring. With --mask_mode exclude (default) the regions are "
                             "IGNORED (e.g. NCBI FCS contaminant spans from build_mask.py); with "
                             "--mask_mode target ONLY these regions are scored. Accessions are matched "
                             "version- and NZ_-prefix-tolerantly.")
    parser.add_argument("--mask_exclude_bed", nargs='+', default=None,
                        help="Extra BED(s) of regions that must never be scored, whatever --mask_mode is "
                             "(typically NCBI FCS contaminant spans). exclude mode: merged into the mask. "
                             "target mode: subtracted from the targets.")
    parser.add_argument("--mask_mode", choices=["exclude", "target"], default="exclude",
                        help="exclude = score everything except the BED regions; target = score only "
                             "the BED regions. Default: exclude.")
    parser.add_argument("--mask_read_overlap", type=float, default=0.5,
                        help="Drop a read when at least this fraction of its aligned span falls in masked "
                             "space (outside targets in target mode). Kept reads contribute only their "
                             "unmasked bases. 1.0 = drop only reads that are completely masked. Default 0.5.")
    parser.add_argument("--mask_untargeted", choices=["drop", "keep"], default="drop",
                        help="target mode only: what to do with references that have NO target interval. "
                             "drop (default) = not scored (TASS only from targeted areas); keep = scored "
                             "over their whole length as usual.")
    parser.add_argument("--mask_pad", type=int, default=0,
                        help="Extend every BED interval by this many bp on each side before masking.")
    parser.add_argument("--mask_min_region", type=int, default=0,
                        help="Ignore BED intervals shorter than this (bp).")
    parser.add_argument("--mask_penalty_power", type=float, default=0.0,
                        help="Penalise organisms by the fraction of their reads that landed in masked space: "
                             "TASS *= (1 - masked_read_fraction) ^ power. 0 (default) = no penalty, the "
                             "masked reads are simply ignored. In exclude mode with FCS regions this "
                             "down-weights hits driven by contaminant spans; in target mode it rewards "
                             "organisms whose reads concentrate on the targets.")
    parser.add_argument("--fcs_assembly_table", default=None,
                        help="Per-assembly NCBI FCS summary written by build_mask.py --assembly_out. "
                             "Every organism whose reference assembly NCBI flagged as contaminated gets an "
                             "'fcs_assembly' annotation in the JSON / report (no score change). Needs -m with "
                             "a GCF_/GCA_ assembly column.")
    parser.add_argument("--mask_write_bam", default=None, metavar="OUT.bam",
                        help="Also write a physically masked copy of the input BAM: every alignment that "
                             "--mask_read_overlap would remove is dropped (primary, secondary and "
                             "supplementary alike); kept alignments that partly overlap the mask carry a "
                             "ZM:i tag with the number of masked reference bases. Indexed (.bai). Only "
                             "written when a mask is active.")
    parser.add_argument("--mask_compare", action="store_true", default=False,
                        help="Before/after TASS: when a mask is active, also score the same BAM WITHOUT "
                             "the mask (a background match_paths.py run started at once) and add "
                             "'mask_compare' {tass_unmasked, tass_masked, tass_delta, reads / breadth "
                             "before and after} to every organism plus metadata.masking.compare. The "
                             "unmasked JSON is kept (see --mask_compare_out). Roughly doubles the CPU "
                             "time of this step.")
    parser.add_argument("--mask_compare_parallel", action="store_true", default=False,
                        help="Run the --mask_compare unmasked scoring at the same time as the masked one "
                             "(faster wall time, about twice the peak memory). Default: run it first, then "
                             "the masked scoring, so peak memory stays that of one run.")
    parser.add_argument("--mask_compare_out", default=None, metavar="UNMASKED.json",
                        help="Where --mask_compare writes the unmasked JSON "
                             "(default: <dir of -o>/unmasked/<name>.json).")
    parser.add_argument("--mask_baseline_json", default=None, metavar="UNMASKED.json",
                        help="Use this existing unmasked match_paths JSON of the same sample for the "
                             "before/after TASS instead of re-scoring (implies --mask_compare).")
    parser.add_argument("--mask_regions_json_max", type=int, default=2000,
                        help="Max masked/target intervals per accession written to the JSON for plotting.")
    parser.add_argument("--min_threshold", type=float, default=0.2, help="Min Jaccard similarity to report.")
    parser.add_argument("--abu_file", required=False, help="Path to ground truth coverage file (abu.txt).")
    parser.add_argument("--use_variance", required=False, action='store_true', help="Use variance instead of Gini index.")
    parser.add_argument("--apply_ground_truth", required=False, action='store_true', help="Overwrites abu file for F1 score metrics. Parses the read name for the actual reference.")
    parser.add_argument("--sigfile", required=False, type=str, help="Skip signatures comparison if provided ad load it instead")
    parser.add_argument("--config", required=False, type=str, help="Configuration file for generating a minimal output file for LIMS integration or other data import system. ")
    parser.add_argument("--fast", required=False, action='store_true', help="FAST Mode enabled. Uses Sourmash's SBT bloom factory for querying similarity of jaccard scores per signature per region. This is much faster than the original method but requires a pre-built SBT file which takes time and can lead to false positive region matches.")
    parser.add_argument('--gap_allowance', type=float, default=0.1, help="Gap allowance for determining merging of regions")
    parser.add_argument('--jump_threshold', type=float, default=None, help="Gap allowance for determining merging of regions")
    parser.add_argument('--minmapq', required=False, type=int, default=7,
                    help="MAPQ threshold for high-confidence reads. Reads with MAPQ >= this value "
                         "are counted as high-quality. The fraction of such reads scales breadth score.")
    # ── Strong-multimapper rescue ────────────────────────────────────────────
    # --minmapq remains a hard quality filter for uniquely-placed reads.  For a
    # read whose MAPQ is 0 *because two or more references are equally good*
    # (routine at >=97-98%% ANI), MAPQ measures reference ambiguity, not alignment
    # quality, so the alignment is re-scored on the same phred scale --
    # -10*log10(NM / aligned bases) -- and held to the same threshold.  Reads kept
    # this way are evidence for the ANI cluster rather than for one accession, so
    # they are reported separately as numreads_rescued / rescued_fraction /
    # mean_rescued_aln_phred alongside numreads_unique.
    parser.add_argument('--rescue_multimapped', dest='rescue_multimapped',
                    required=False, action='store_true', default=True,
                    help="Score multimapped (MAPQ<=--rescue_max_mapq) alignments on their own "
                         "phred-scaled per-base error rate instead of on MAPQ, and keep them when "
                         "that score clears --rescue_min_aln_phred (default: --minmapq). On by default.")
    parser.add_argument('--no_rescue_multimapped', dest='rescue_multimapped',
                    required=False, action='store_false',
                    help="Disable the rescue; apply --minmapq as a hard cut on every read.")
    parser.add_argument('--rescue_min_aln_phred', required=False, type=float, default=None,
                    help="Phred threshold applied to a multimapped read's own alignment quality, "
                         "-10*log10(NM/aligned_bases), capped at 60. Default: the value of "
                         "--minmapq, so one threshold governs both unique and ambiguous reads. "
                         "Reference: 2%% divergence ~= Q17, 10%% ~= Q10, 30%% ~= Q5.")
    parser.add_argument('--rescue_max_mapq', required=False, type=int, default=0,
                    help="Only alignments at or below this MAPQ are eligible for rescue. Default 0, "
                         "i.e. only the true ties that bwa/bowtie2/minimap2 mark as MAPQ 0.")
    parser.add_argument('--rescue_min_aln_frac', required=False, type=float, default=None,
                    help="Minimum fraction of the read that must be aligned (soft/hard clips "
                         "excluded) for a rescue. Guards against a conserved fragment anchoring a "
                         "mostly-clipped read. Default: 0.95 (illumina), 0.80 (ont), 0.85 (pacbio).")
    parser.add_argument('--rescue_max_nm_rate', required=False, type=float, default=None,
                    help="Optional extra ceiling on NM per aligned base for a rescue (e.g. 0.02). "
                         "Default: unset -- --rescue_min_aln_phred already bounds divergence.")
    parser.add_argument('--rescue_min_aln_len', required=False, type=int, default=50,
                    help="Minimum aligned query length (bp) for a rescue. Default: 50.")
    parser.add_argument('--rescue_require_proper_pair', required=False, action='store_true', default=False,
                    help="For paired-end data, only rescue alignments flagged properly paired "
                         "(SAM flag 0x2). Single-end reads are unaffected.")
    parser.add_argument('--rescue_counts_as_highmapq', required=False, action='store_true', default=False,
                    help="Count rescued multimappers toward highmapq_fraction (which scales "
                         "breadth/Gini via --mapq_breadth_power / --mapq_gini_power). Off by default: "
                         "cluster-level evidence should not be scored as accession-specific evidence.")
    parser.add_argument('--rescue_in_coverage', required=False, action='store_true', default=False,
                    help="Let rescued multimappers build coverage, depth, Gini and mean MAPQ too (the "
                         "v3.3.12-v3.3.13 behaviour). Off by default: rescued reads count as reads "
                         "(read totals, abundance) but coverage-shaped evidence comes from reads the "
                         "aligner placed uniquely, so a congener cannot borrow a relative's breadth.")
    parser.add_argument('--rescue_penalty_strength', required=False, type=float, default=None,
                    help="Mark down organisms whose reads are mostly rescued ties shared with a "
                         "better-supported organism of another species (another genus at genus level): "
                         "TASS *= 1 - strength * ramp(lost_fraction). 0 turns it off. Default: the "
                         "--thresholds_json best_weights value, else 0.5.")
    parser.add_argument('--uniqueness_penalty_strength', required=False, type=float, default=None,
                    help="Mark down calls whose reads are mostly shared with a relative: TASS *= 1 - strength * "
                         "(1 - ramp(minhash_reduction_pre_gate)), the ramp running from 0 at --uniqueness_penalty_low "
                         "to 1 at --uniqueness_penalty_high. minhash_reduction_pre_gate is the MinHash term before "
                         "its coverage gate (mostly the share of reads that survive shared-region removal). "
                         "0 = off. Default: the --thresholds_json best_weights value, else 0 (off).")
    parser.add_argument('--uniqueness_penalty_low', required=False, type=float, default=None,
                    help="Raw MinHash at or below which the full uniqueness penalty applies. Default: thresholds JSON, else 0.5.")
    parser.add_argument('--uniqueness_penalty_high', required=False, type=float, default=None,
                    help="Raw MinHash at or above which no uniqueness penalty applies. Default: thresholds JSON, else 0.8.")
    parser.add_argument('--rescue_penalty_start', required=False, type=float, default=None,
                    help="Lost-tie fraction where --rescue_penalty_strength starts to apply (the "
                         "penalty ramps linearly from here to its full strength at 1.0). Default: the "
                         "--thresholds_json best_weights value, else 0.5.")
    parser.add_argument('--mapq_breadth_power', required=False, type=float, default=0.3,
                    help="Power exponent for MAPQ-adjusted breadth. breadth *= highmapq_fraction^power. "
                         "Higher values penalize low-MAPQ organisms more aggressively. "
                         "Default: 2 (e.g. 10%% high-MAPQ reads → breadth scaled by 0.1).")
    parser.add_argument('--mapq_gini_power', required=False, type=float, default=0.3,
                    help="Power exponent for MAPQ-adjusted Gini. gini *= highmapq_fraction^power. "
                         "Penalizes Gini score for organisms dominated by low-MAPQ reads. "
                         "Default: 0.85. Set to 0 to disable.")
    parser.add_argument('--contig_penalty_power', required=False, type=float, default=0.3,
                    help="Power exponent for contig utilization penalty on Gini. "
                         "gini *= (covered_contigs/total_contigs)^power. "
                         "Penalizes organisms where reads concentrate on few contigs "
                         "(e.g. 2/2000 contigs covered → Gini drops to ~6%% of original). "
                         "Default: 0.3. Set to 0 to disable.")
    parser.add_argument('--rep_breadth_min_frac', required=False, type=float, default=0.01,
                    help="Minimum share of a group's total reference length that a single "
                         "accession must represent before it is allowed to set that group's "
                         "representative breadth (the per-group MAX of "
                         "Covered BP / Reference Length). Guards against scaffold-level "
                         "assemblies (e.g. Plasmodium vivax: thousands of ~1kb scaffolds) "
                         "where one read covering one 900bp scaffold would otherwise set "
                         "species coverage to ~1.0. Default: 0.01 (1%%). Set to 0 to disable.")
    parser.add_argument('--rep_breadth_min_len', required=False, type=int, default=50_000,
                    help="Absolute minimum accession length (bp) required before an accession "
                         "may set its group's representative breadth. Applied together with "
                         "--rep_breadth_min_frac (an accession qualifies if it clears EITHER "
                         "bar). Default: 50000. Set to 0 to disable.")
    parser.add_argument('--ungated_minhash', action='store_true', default=False,
                        help="Score the MinHash/ANI term WITHOUT its coverage gate (depth concentration x "
                             "share of contigs with reads x 1%% breadth sigmoid). For targeted / capture panels, "
                             "where reads cover a few short regions by design and the gate treats that as a "
                             "pile-up artefact. Off by default. The would-be gate is kept in the JSON as "
                             "minhash_coverage_gate_computed.")
    parser.add_argument('--depth_concentration_power', required=False, type=float, default=0.3,
                    help="Power exponent for depth-concentration penalty on Gini. "
                         "Detects the conserved-human-reads pattern: many reads map to a "
                         "tiny region of a large genome (high depth, negligible coverage). "
                         "Measures actual_coverage / expected_coverage from read count. "
                         "e.g. 80K reads on 65Mbp genome with 0.15%% coverage: "
                         "efficiency=0.008, penalty^0.3=0.22 -> Gini crushed to 22%%. "
                         "Default: 0.1. Set to 0 to disable.")
    parser.add_argument('--disable_monotone_rollup', action='store_true',
                    help="Disable the monotone rollup floor. By default a parent rank's "
                         "TASS score is floored at its best child's score "
                         "(species >= max(strain), genus >= max(species)), because "
                         "'this species is present' is a strictly weaker claim than "
                         "'this strain is present' and so can never be less certain. "
                         "Use this flag to reproduce pre-fix scores.")
    # ── Adaptive TASS weighting (opt-in; see bin/adaptive_tass.py, docs/adaptive-tass.md) ──
    parser.add_argument('--adaptive_tass', action='store_true', default=False,
                    help="Opt-in: ALSO compute an adaptive TASS per organism, with the "
                         "weights shifted by its context in the sample (community complexity, "
                         "high-ANI organisms of other species, same-genus species, low "
                         "abundance, roll-ups) and ambiguous calls with weak MinHash support "
                         "marked down. Off by default. The standard TASS is always computed "
                         "and stays 'tass_score' (cutoffs, filtering, report); the adaptive "
                         "score is written beside it as 'tass_score_adaptive' with an "
                         "'adaptive_tass' audit block.")
    parser.add_argument('--adaptive_tass_strength', type=float, default=1.0,
                    help="Scale of every adaptive shift and penalty, 0-1 (default 1). "
                         "0 reproduces the static scores exactly.")
    parser.add_argument('--adaptive_tass_terms', type=str, default=None,
                    help="Comma-separated context terms to use: complexity, ani, sibling, "
                         "low_abundance, rollup; 'all' (default) or 'none'.")
    parser.add_argument('--adaptive_tass_base', type=str, default='sampletype',
                    choices=['sampletype', 'platform', 'global'],
                    help="Starting weights for the ADAPTIVE score, taken from "
                         "--thresholds_json: 'sampletype' = the same sample type|platform "
                         "entry as the standard score (default), 'platform' = all|<platform>, "
                         "'global' = all|all. Explicit weight flags still win. The standard "
                         "score and its cutoffs are never affected.")
    parser.add_argument('--adaptive_tass_high_ani', type=float, default=None,
                    help="ANI fraction at/above which organisms of different species "
                         "compete (default: --ani_threshold). Needs --enable_matrix.")
    parser.add_argument('--adaptive_tass_max_penalty', type=float, default=0.35,
                    help="Largest multiplicative ambiguity mark-down at strength 1 "
                         "(default 0.35, max 0.9).")
    parser.add_argument('--adaptive_tass_minhash_relief', type=float, default=1.0,
                    help="How much an organism's own MinHash support offsets its ambiguity penalty, 0-1 "
                         "(default 1 = the original penalty). Lower it to mark down congeners whose reads "
                         "also carry the relative's k-mers (Shigella beside E. coli) by ambiguity alone.")
    parser.add_argument('--premapq_group_reads', action='store_true', default=False,
                    help="Restore the old species/genus read totals: count every alignment "
                         "that survives species/genus-LCA removal regardless of MAPQ. By "
                         "default species/genus totals use the same read-quality test as "
                         "strains (MAPQ >= --minmapq, or a rescued MAPQ-0 multimapper), so "
                         "all three ranks report comparable read counts.")
    parser.add_argument('--representative_rollup', action='store_true',
                    help="Aggregate species/genus metrics against a REPRESENTATIVE genome "
                         "(the best-supported member) instead of the pooled concatenation "
                         "of all member references. Fixes the two pooled statistics that "
                         "assume member references are disjoint -- contig utilisation "
                         "(sum-covered/sum-total) and the concatenated-genome Gini -- both "
                         "of which mechanically drop as redundant conspecific references "
                         "are added to the database. Off by default; the monotone floor "
                         "already guarantees the invariant. Turn on to fix the metrics "
                         "themselves rather than clamping the result.")
    parser.add_argument(
        '--dominance_protect_ratio',
        type=float,
        default=2.0,
        help="Read-count ratio (dominant / runner-up) within a conflict group above which the "
             "dominant reference is fully exempt from the base (min_cov) removal.  Dominance "
             "is determined by raw read count in the shared region.  Lower values protect more "
             "aggressively (e.g. 2.0 = full protection when winner has ≥2× reads).  Higher "
             "values are more conservative (e.g. 5.0 requires a very lopsided group).  "
             "Default: 3.0.  Set to 0 or a very large number (e.g. 999) to disable protection "
             "and restore the original unconditional base-removal behaviour.",
    )
    parser.add_argument(
        '--skip_read_removal_scoring',
        action='store_true',
        default=False,
        help="When set, conflict detection still runs (and breadth-change stats are computed "
             "and written to the removal_stats report), but the removed read IDs are NOT "
             "applied when counting reads for scoring.  Coverage, Gini, numreads, and all "
             "TASS-score inputs are derived from the full original read set, exactly as if "
             "no reads had been removed.  Useful for comparing Gini/breadth behaviour with "
             "and without removal applied to the scoring pipeline.",
    )
    parser.add_argument(
        '--no_read_removal',
        action='store_true',
        default=False,
        help="Disable conflict read removal ENTIRELY for the scoring pipeline. "
             "Conflict regions / breadth-change stats are still computed and written "
             "to disk (so reference lengths and reports are intact), but NO reads are "
             "removed: strain coverage, Gini, numreads and the full TASS score are all "
             "derived from the complete original alignment set. Equivalent in effect to "
             "--skip_read_removal_scoring; provided as a clearer name for running the "
             "on/off TASS comparison when post-removal coverage is very low.",
    )
    parser.add_argument(
        "--filtered_bam", default=False,  help="Create a filtered bam file of a certain name post sourmash sigfile matching..", type=str
    )
    parser.add_argument(
        "--report_metrics",
        action="store_true",
        help="Compute and output TP/FP metrics per organism using ground-truth read IDs. "
             "Produces a JSON file and stdout table with per-organism TASS scores, TP/FP status, "
             "overall F1/precision/recall, and threshold-based percentile analysis showing "
             "what %% of TPs and FPs pass at each TASS cutoff.",
    )
    parser.add_argument(
        "--thresholds_json",
        type=str,
        default=None,
        help="Path to a JSON file containing per-sample-type best weights and thresholds. "
             "If provided, the weights (breadth_weight, gini_weight, minhash_weight, hmp_weight, "
             "disparity_weight) are automatically set based on the normalized sample type. "
             "Falls back to the 'all' category if the sample type is not found in the JSON.",
    )
    parser.add_argument(
        "--molecule",
        type=str,
        default=None,
        help="Nucleic acid the sample was sequenced from: dna or rna (cdna/mrna count as rna). With "
             "--thresholds_json, a matched entry's 'molecules' block for it (sample type x molecule fit) "
             "replaces the entry's weights and cutoffs, and the same inside its 'adaptive' block. "
             "Unset / unknown / tna = the entry as is.",
    )
    parser.add_argument(
        "--report_confusion_xlsx",
        action="store_true",
        help="Write an XLSX report containing confusion-matrix stats and remaining false-positive reads."
    )
    parser.add_argument(
        "--confusion_xlsx",
        required=False,
        default=None,
        help="Output XLSX path. If not set, will write to <output_dir>/alignment_confusion_report.xlsx"
    )
    parser.add_argument(
        "--taxid_removal_stats",
        action="store_true",
        help="In addition to the standard removal_stats.xlsx, output a taxid-aggregated "
             "removal_stats_by_taxid.xlsx where accessions are grouped by their taxid. "
             "Requires --match to provide accession-to-taxid mappings."
    )

    # ── Description-based exclusion filters ─────────────────────────────────
    parser.add_argument(
        "--exclude_descriptions",
        nargs="*",
        default=None,
        help="One or more regex patterns to match against reference descriptions "
             "from the matchfile.  Any accession whose description matches ANY of "
             "these patterns will be removed from the analysis (reads discarded).  "
             "Useful for removing unplaced genomic scaffolds, mitochondrial sequences, "
             "etc.  Example: --exclude_descriptions 'unplaced genomic scaffold' "
             "'mitochondrion'.  If the flag is provided with no patterns, nothing is "
             "filtered.  If the flag is omitted entirely, nothing is filtered.",
    )

    # ── Control sample arguments ────────────────────────────────────────────
    parser.add_argument(
        "--negative_controls",
        nargs="+",
        default=None,
        help="One or more JSON files (match_paths output format) from negative control "
             "samples.  Organisms whose TASS / reads are within fold-change of these "
             "controls are flagged as 'within_negative' bounds.",
    )
    parser.add_argument(
        "--positive_controls",
        nargs="+",
        default=None,
        help="One or more JSON files (match_paths output format) from positive control "
             "samples.  Used for spark-bar visualisation in the report.",
    )
    parser.add_argument(
        "--control_type",
        type=str,
        default=None,
        choices=["positive", "negative"],
        help="Mark THIS sample as a control.  Stored in output JSON metadata as "
             "'control_type'.  Omit for normal (non-control) samples.",
    )
    parser.add_argument(
        "--control_fold_threshold",
        type=float,
        default=2.0,
        help="Fold-change threshold for negative-control comparison.  If sample "
             "TASS / max(neg TASS) < this value, organism is flagged "
             "'within_negative'.  Default: 2.0.",
    )
    parser.add_argument(
        "--missing_pos_levels",
        nargs="+",
        default=["toplevelkey"],
        choices=["toplevelkey", "key", "subkey"],
        help="Hierarchy level(s) at which to detect missing positive controls. "
             "Default: toplevelkey.  Specify one or more of: toplevelkey, key, subkey.",
    )
    parser.add_argument(
        "--hide_missing_pos_controls",
        action="store_true",
        default=False,
        help="Suppress detection and output of missing positive control organisms.",
    )

    # ── In-silico control arguments ──────────────────────────────────────────
    parser.add_argument(
        "--insilico_controls",
        nargs="+",
        default=None,
        help="One or more JSON files (match_paths output format) from in-silico "
             "simulated control samples.  Used to compare simulated vs real "
             "TASS scores and read counts per organism.",
    )

    global _ARG_PARSER
    _ARG_PARSER = parser
    return parser.parse_args(argv)


_ARG_PARSER = None

def import_pathogens(pathogens_file):
    """Import the pathogens from the input CSV file, correctly handling commas in quoted fields."""
    pathogens_dict = {}
    # Open the file using the `with` statement
    with open(pathogens_file, 'r', newline='', encoding='utf-8') as file:
        # Create a CSV reader object that handles commas inside quotes automatically
        reader = csv.reader(file, delimiter=',', quotechar='"')

        # Iterate over each row in the CSV file
        for row in reader:
            # Assign each part of the row to variables if available
            pathogen_name = row[0] if len(row) > 0 else None
            taxid = row[1] if len(row) > 1 else None
            call_class = row[2] if len(row) > 2 else None

            pathogenic_sites = row[4] if len(row) > 4 else None
            commensal_sites = row[5] if len(row) > 5 else None
            # split and strip commensal sites spaces
            commensal_sites = [x.strip() for x in commensal_sites.split(',')] if commensal_sites else []
            pathogenic_sites = [x.strip() for x in pathogenic_sites.split(',')] if pathogenic_sites else []
            # body_site map to the commensal sites and pathogenic_stites
            commensal_sites = [body_site_map(x.lower()) for x in commensal_sites]
            pathogenic_sites = [body_site_map(x.lower()) for x in pathogenic_sites ]
            status = row[6] if len(row) > 6 else None
            pathology = row[8] if len(row) > 8 else None

            high_cons = row[7] if len(row) > 7 else False
            # denote that if FALSE set to None, else set to True
            if high_cons and high_cons != "'":
                if high_cons.lower() == "false":
                    high_cons = False
                else:
                    high_cons = True
            mol_type = row[16].strip().lower() if len(row) > 16 else ""
            # Store the data in the dictionary, keyed by pathogen name
            pathogens_dict[pathogen_name] = {
                'taxid': taxid,
                'callclass': call_class,
                'pathogenic_sites': pathogenic_sites,
                'name': pathogen_name,
                'commensal_sites': commensal_sites,
                'status': status,
                'pathology': pathology,
                'high_cons': high_cons,
                'mol_type': mol_type,
            }
            pathogens_dict[taxid] = pathogens_dict[pathogen_name]


    # No need to explicitly close the file, `with` statement handles it.
    return pathogens_dict
def normalize_weights(weights):
    total = sum(weights.values())

    if total == 0:
        # Avoid division by zero
        return {k: 0 for k in weights}

    return {k: v / total for k, v in weights.items()}
def import_k2_file(filename):
    """Import the Kraken2 output file with parent-child relationships based on name indentation"""

    # Open the Kraken2 file
    tsv_file = open(filename, newline='')
    read_tsv = csv.reader(tsv_file, delimiter="\t")

    # Regex to capture the indentation in the name
    k2_regex = re.compile(r"^(\s+)(.+)")

    # Initialize variables
    taxids = dict()
    depth = dict()  # To store the depth (level of indentation) of each taxid
    lastparents = dict()  # To track the last parent at each depth level

    # Define header columns
    header = ['abundance', 'clade_fragments_covered', 'number_fragments_assigned', 'rank', 'taxid', 'name', 'parents']

    # Iterate through each row in the Kraken2 file
    for row in read_tsv:
        entry = dict()
        for x in range(0, len(header)):
            if (header[x] != 'name' and header[x] != 'rank' and header[x] != 'taxid' and x < len(row)):
                entry[header[x]] = float(row[x])
            elif x < len(row):
                if header[x] == 'taxid':
                    entry[header[x]] = str(row[x])
                else:
                    entry[header[x]] = row[x]
            else:
                entry[header[x]] = ""

        # Use regex to adjust entry['name'] and determine depth (indentation level)
        match = k2_regex.match(row[5])  # row[5] corresponds to the 'name' field
        if match:
            indent = len(match.group(1)) // 2  # Determine depth based on the number of spaces (2 spaces per level)
            entry['name'] = match.group(2)  # Remove indentation from the name
        else:
            indent = 0  # If no match, it is at the top level

        # Set depth for the current entry
        depth[entry['taxid']] = indent
        entry['depth'] = indent

        # Determine parents for the current entry (2D list of [taxid, rank])
        parents = []
        for i in range(indent - 1, 0, -1):
            parents.append([lastparents[i], taxids.get(lastparents[i], {}).get('rank', '')])

        # Store the parent taxid at the current depth
        lastparents[indent] = entry['taxid']

        # Add parents to the entry
        entry['parents'] = parents

        # Add taxid information to the taxids dictionary
        taxids[str(entry['taxid'])] = dict(
            name=entry['name'],
            abundance=entry['abundance'],
            taxid=str(entry['taxid']),
            number_fragments_assigned=entry['number_fragments_assigned'],
            rank=entry['rank'],
            clades_covered=entry['clade_fragments_covered'],
            depth=entry['depth'],
            parents=entry['parents']
        )

    # Return the mapping with parent-child relationships
    return taxids

# ── Strong-multimapper rescue ────────────────────────────────────────────────
#
# --minmapq stays a real quality filter.  What changes is WHAT gets phred-scored
# for a read whose MAPQ is 0 because the aligner found two or more equally good
# placements (the normal situation at >=97-98% ANI).  For such a read MAPQ says
# nothing about alignment quality -- it only says "I cannot choose a reference".
# So instead of MAPQ we score the alignment itself, on the same phred scale, and
# apply the same threshold:
#
#     aln_phred = -10 * log10(NM / aligned_query_bases)
#
# i.e. the phred-scaled per-base error rate of the alignment (mismatches +
# indel bases over the aligned query length), capped at 60 for a perfect match.
# A read that is ambiguous but aligns at 2% divergence scores ~17 and survives a
# --minmapq 5; a read that is ambiguous AND aligns badly (say 40% divergence)
# scores ~4 and is dropped exactly as before.  Uniquely-mapped reads are never
# rescued: a genuinely low MAPQ on a unique placement is real evidence of a poor
# alignment and still fails the cut.
#
# Per-platform default for the clipping gate only (min aligned fraction of the
# read); the phred threshold defaults to --minmapq itself.
_RESCUE_ALN_FRAC_PRESETS = {
    "illumina": 0.95,
    "ont":      0.80,
    "pacbio":   0.85,
}
_PHRED_CAP = 60.0


def _resolve_rescue_params(args):
    """Return a small params tuple for the rescue gate (resolved once per BAM)."""
    plat = (getattr(args, "platform", None) or "illumina").strip().lower()
    if any(t in plat for t in ("ont", "nano", "oxford")):
        default_frac = _RESCUE_ALN_FRAC_PRESETS["ont"]
    elif "pac" in plat or "hifi" in plat:
        default_frac = _RESCUE_ALN_FRAC_PRESETS["pacbio"]
    else:
        default_frac = _RESCUE_ALN_FRAC_PRESETS["illumina"]
    frac = getattr(args, "rescue_min_aln_frac", None)
    phred = getattr(args, "rescue_min_aln_phred", None)
    nmr = getattr(args, "rescue_max_nm_rate", None)
    return dict(
        enabled=bool(getattr(args, "rescue_multimapped", True)),
        min_aln_frac=default_frac if frac is None else float(frac),
        # Default: the SAME threshold as --minmapq, just measured on the
        # alignment instead of on the aligner's ability to pick a reference.
        min_aln_phred=float(args.minmapq) if phred is None else float(phred),
        max_nm_rate=None if nmr is None else float(nmr),
        min_aln_len=int(getattr(args, "rescue_min_aln_len", 50) or 0),
        max_mapq=int(getattr(args, "rescue_max_mapq", 0) or 0),
        require_pp=bool(getattr(args, "rescue_require_proper_pair", False)),
        as_highmapq=bool(getattr(args, "rescue_counts_as_highmapq", False)),
        in_coverage=bool(getattr(args, "rescue_in_coverage", False)),
    )


# Tie partners of rescued reads, filled by count_reference_hits():
#   {accession: {(partner accession, ...): n_rescued_reads}}
# A partner is another reference the same read aligned to equally well (minimap2 secondary
# records, or bwa's XA tag). Used by the rescue penalty (--rescue_penalty_strength) to tell
# "ties with a weaker relative" from "ties lost to a stronger one".
RESCUE_PARTNERS = {}


def _xa_partners(read):
    """Reference names in a bwa-style XA tag ('chr,pos,CIGAR,NM;...')."""
    try:
        xa = read.get_tag("XA")
    except KeyError:
        return ()
    return tuple(x.split(",", 1)[0] for x in str(xa).split(";") if x)


def _shared_window_index(output_dir):
    """{contig: [(start, end, partner contig), ...]} from determine_conflicts' shared_windows_report.csv.

    Short-read presets (minimap2 -x sr) write no secondary alignments, so a tied read
    usually carries no record of what it tied with. The shared windows say which other
    references share the region a read sits in; start == end == 0 means the whole contig."""
    path = os.path.join(output_dir or ".", "shared_windows_report.csv")
    idx = defaultdict(list)
    if not os.path.exists(path):
        return idx
    try:
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                q, m = (r.get("query_contig") or "").strip(), (r.get("match_contig") or "").strip()
                if not q or not m or q == m:
                    continue
                qs, qe = int(float(r.get("q_start") or 0)), int(float(r.get("q_end") or 0))
                ms, me = int(float(r.get("m_start") or 0)), int(float(r.get("m_end") or 0))
                idx[q].append((qs, qe, m))
                idx[m].append((ms, me, q))
    except Exception as e:  # noqa: BLE001
        print(f"[rescue] could not read {path}: {e}")
    return idx


def _alignment_phred(read, aln_len):
    """Phred-scaled per-base error rate of this alignment (None if unknowable).

    NM = mismatches + inserted + deleted bases, so NM/aln_len is the observed
    divergence between read and reference over the aligned block.  Falls back to
    minimap2's `de` tag (gap-compressed per-base divergence) when NM is absent.
    """
    try:
        err = read.get_tag("NM") / aln_len
    except KeyError:
        try:
            err = float(read.get_tag("de"))
        except KeyError:
            return None
    if err <= 0:
        return _PHRED_CAP
    return min(_PHRED_CAP, -10.0 * math.log10(err))


def _is_ambiguous_alignment(read):
    """True when the low MAPQ is due to competing references, not a bad alignment.

    MAPQ 0 from bwa/bowtie2/minimap2 means ">=2 placements with equal (or nearly
    equal) score" -- the exact situation a 98%-ANI reference cluster creates.
    XA (bwa alternative hits) and SA are also accepted as explicit multimapping
    evidence.  All checks are on the primary record, so no extra BAM pass and no
    per-read bookkeeping is needed.
    """
    if read.mapping_quality == 0:
        return True
    return read.has_tag("XA")


def _rescue_alignment(read, params):
    """Decide whether a sub---minmapq alignment survives, and why.

    Returns the alignment phred when the read is kept, else None.  Only C-level
    pysam attributes plus one or two tag lookups are touched, and the function is
    only reached by reads that already failed the MAPQ cut, so the cost on a
    multi-million-read BAM is negligible.
    """
    # 1. Only ambiguous (multimapped) reads are eligible.  A unique alignment
    #    with a poor MAPQ is genuinely poor evidence and stays filtered.
    if read.mapping_quality > params["max_mapq"]:
        return None
    if not _is_ambiguous_alignment(read):
        return None
    # 2. The alignment must cover essentially the whole read (guards against a
    #    conserved-domain fragment anchoring a mostly-clipped read).
    aln = read.query_alignment_length or 0
    if aln < params["min_aln_len"]:
        return None
    qlen = read.infer_read_length() or read.query_length or 0
    if qlen and aln < params["min_aln_frac"] * qlen:
        return None
    # 3. Paired-end sanity, when requested.
    if params["require_pp"] and read.is_paired and not read.is_proper_pair:
        return None
    # 4. The alignment's own phred must clear the same bar --minmapq sets.
    phred = _alignment_phred(read, aln)
    if phred is None:
        # No NM/de tag: cannot score the alignment, so do not rescue on faith.
        return None
    if phred < params["min_aln_phred"]:
        return None
    if params["max_nm_rate"] is not None and 10.0 ** (-phred / 10.0) > params["max_nm_rate"]:
        return None
    return phred


def _make_group_read_filter(args):
    """The strain-level read-quality test, as a predicate on one alignment.

    Mirrors count_reference_hits exactly: a primary read counts when
    MAPQ >= --minmapq, or when it is a MAPQ-0 multimapper kept by the
    strong-alignment rescue (_rescue_alignment). determine_conflicts applies it
    under species/genus-LCA removal so species/genus read totals use the same
    MAPQ semantics as strains. The rescue itself is not changed.
    """
    _params = _resolve_rescue_params(args)
    _minmapq = int(args.minmapq)
    _on = bool(_params["enabled"])

    def _passes(read):
        if read.mapping_quality >= _minmapq:
            return True
        return _on and _rescue_alignment(read, _params) is not None

    return _passes


def _add_span_events(events, start, end):
    """Record a read span as +1/-1 endpoint counts in an events dict."""
    events[start] += 1
    events[end] -= 1


def _sweep_events(events):
    """Sweep a {pos: net_delta} endpoint dict into (start, end, depth) runs.

    Simultaneous starts and ends have no intervening bases, so the net delta
    per position is sufficient.
    """
    regions = []
    current_depth = 0
    last_pos = 0
    for pos, delta in sorted(events.items()):
        if pos > last_pos and current_depth > 0:
            regions.append((last_pos, pos, current_depth))
        current_depth += delta
        last_pos = pos
    return regions


def _sweep_coverage(positions):
    """Sweep-line (start, end) read spans into non-overlapping (start, end, depth) runs."""
    events = defaultdict(int)
    for start, end in positions:
        _add_span_events(events, start, end)
    return _sweep_events(events)


def count_reference_hits(bam_file_path,alignments_to_remove=None, reference_lengths={}, args={}, mask=None):
    """
    Count the number of reads aligned to each reference in a BAM file.

    Args:
    bam_file_path (str): Path to the BAM file.

    mask (mask_regions.RegionMask, optional): restrict scoring to part of each
        reference. Reads are clipped to the kept intervals and translated into a
        compressed coordinate space whose length is the kept bp, so breadth,
        depth, Gini and every other downstream metric only see kept bases.
        See docs/masking.md.

    Returns:
    dict: A dictionary with reference names as keys and counts of aligned reads as values.
    """
    # Initialize a dictionary to hold the count of reads per reference
    reference_lengths = {}
    unaligned = 0
    aligned_reads = 0
    total_reads = 0
    rescued_total = 0

    # Strong-multimapper rescue parameters.  The previous implementation needed a
    # full extra pass over the BAM just to learn which reads had secondary
    # records; that pass is gone.  MAPQ==0 on a primary record already means the
    # aligner found >1 equally good placement, so ambiguity is readable off the
    # record itself and the file is now streamed exactly once.
    _rescue = _resolve_rescue_params(args)
    _rescue_on = _rescue["enabled"]
    _rescue_as_hiq = _rescue["as_highmapq"]
    # Rescued reads are cluster-level evidence: by default they count as reads but do
    # not build coverage / depth / Gini / mean MAPQ (--rescue_in_coverage restores that).
    _rescue_in_cov = _rescue["in_coverage"]
    _sec_partners = defaultdict(set)   # hash(read name) -> {reference id of its secondary alignments}
    _rescued_reads = []                # (hash(read name), reference, XA partner names)
    RESCUE_PARTNERS.clear()

    with pysam.AlignmentFile(bam_file_path, "rb") as bam_file:
        # get total reads

        reference_stats = defaultdict(dict)
        for ref in bam_file.header.references:
            # get average read length
            reference_lengths[ref] = bam_file.get_reference_length(ref)
            reference_stats[ref] = dict(
                length = reference_lengths.get(ref, 0),
                depths =  defaultdict(int),
                key = ref,
                gini_coefficient = 0,
                mapqs = [],
                baseqs = [],
                meanmapq = 0,
                numreads = 0,
                meanbaseq = 0,
                coverage = 0,
                meandepth = 0,
                name = ref,
                sum_mapq = 0,
                sum_baseq = 0,
                count_baseq = 0,
                count_mapq = 0,
                count_highmapq = 0,  # reads with MAPQ >= threshold
                count_rescued = 0,   # sub-MAPQ reads kept by the strong-alignment rescue
                sum_rescued_phred = 0.0,  # sum of alignment phreds of rescued reads
                sum_mapq_filtered = 0,   # MAPQ sum for reads that pass the filter
                count_mapq_filtered = 0, # count of reads that pass the filter
                sum_mapq_cov = 0,        # MAPQ sum / count of the reads that build coverage
                count_mapq_cov = 0,
                total_reads_rescued_new = 0,  # read ids first seen through a rescued alignment
                total_reads = 0,
                # Aggregate interval endpoints as reads arrive.  Keeping two
                # tuples per alignment can exhaust memory on deep samples.
                depth_events = defaultdict(int),
                total_length = 0,
                unique_read_ids = set(),
                accession = ref,
                covered_regions = [],  # Store regions covered by reads
            )
            if mask is not None:
                _rm = mask.build(ref, reference_lengths[ref])
                _ms = reference_stats[ref]
                _ms["length_full"] = reference_lengths[ref]
                _ms["length"] = _rm.kept_bp if _rm is not None else reference_lengths[ref]
                _ms["masked_bp"] = _rm.masked_bp if _rm is not None else 0
                _ms["mask_reads_total"] = 0
                _ms["mask_reads_masked"] = 0
                # original-coordinate endpoints, kept only for plotting
                _ms["depth_events_orig"] = defaultdict(int)
        # Open BAM file
        total_reads = 0
        # check if the alignment was paired end or single end
        start_time = time.time()
        _ref_names = tuple(bam_file.header.references)   # tie-partner names after the pass

        for read in bam_file.fetch():

            if read.is_unmapped:
                unaligned += 1
                continue
            if read.is_secondary or read.is_supplementary:
                if _rescue_on and read.is_secondary:
                    _sec_partners[hash(read.query_name)].add(read.reference_id)
                continue
            ref = read.reference_name
            total_reads += 1



            # Skip reads that are in alignments_to_remove if provided
            if alignments_to_remove and read.query_name in alignments_to_remove and ref in alignments_to_remove[read.query_name]:
                continue

            # ── Region mask (--mask_bed / FCS) ──────────────────────────────
            # Reads with >= mask.read_overlap of their span in masked space are
            # dropped before ANY metric (MAPQ fraction included) sees them;
            # kept reads contribute only their unmasked pieces.
            _mask_pieces = None
            if mask is not None:
                reference_stats[ref]["mask_reads_total"] += 1
                _rm = mask.build(ref, reference_lengths[ref])
                if _rm is not None:
                    _rs, _re = read.reference_start, read.reference_end
                    _orig, _comp, _kb = _rm.clip(_rs, _re)
                    if mask.read_is_masked(_re - _rs, _kb):
                        reference_stats[ref]["mask_reads_masked"] += 1
                        continue
                    _mask_pieces = (_orig, _comp)

            # Track MAPQ for the high-quality fraction (computed on ALL mapped reads)
            reference_stats[ref]["sum_mapq"] += read.mapping_quality
            reference_stats[ref]["count_mapq"] += 1
            _passes_mapq = read.mapping_quality >= args.minmapq
            if _passes_mapq:
                reference_stats[ref]["count_highmapq"] += 1

            # ── Filter: skip reads below --minmapq for all downstream metrics ──
            # These reads don't count toward read totals, coverage, depth, or
            # base quality.  They ARE still counted for highmapq_fraction above
            # so the fraction reflects the full alignment picture.
            _is_rescued = False
            if not _passes_mapq:
                # Rescue: the MAPQ is low because the reference set is ambiguous,
                # but the alignment itself may still be near-perfect.  Only the
                # PRIMARY record is ever seen here (secondary/supplementary were
                # skipped above), so a read is credited to at most one accession
                # and counts cannot be inflated across the ANI cluster.
                _aln_phred = _rescue_alignment(read, _rescue) if _rescue_on else None
                if _aln_phred is None:
                    continue
                reference_stats[ref]["count_rescued"] += 1
                reference_stats[ref]["sum_rescued_phred"] += _aln_phred
                rescued_total += 1
                _is_rescued = True
                _rescued_reads.append((hash(read.query_name), ref, _xa_partners(read), read.reference_start))
                if _rescue_as_hiq:
                    reference_stats[ref]["count_highmapq"] += 1

            # Accumulate MAPQ only for reads that passed the filter
            # (so meanmapq reflects the actual reads used for coverage/depth)
            reference_stats[ref]["sum_mapq_filtered"] += read.mapping_quality
            reference_stats[ref]["count_mapq_filtered"] += 1
            # Does this read build coverage / depth / Gini / mean MAPQ?
            _cov_read = _rescue_in_cov or not _is_rescued
            if _cov_read:
                reference_stats[ref]["sum_mapq_cov"] += read.mapping_quality
                reference_stats[ref]["count_mapq_cov"] += 1

            # Create a unique key for the read based on its query name and strand
            read_id_key = f"{read.query_name}:{read.is_reverse}"

            # Handle unique reads
            if read_id_key not in reference_stats[ref]["unique_read_ids"]:
                reference_stats[ref]["unique_read_ids"].add(read_id_key)
                reference_stats[ref]["total_reads"] += 1
                reference_stats[ref]["total_length"] += read.query_length
                if not _cov_read:
                    reference_stats[ref]["total_reads_rescued_new"] += 1

            # Process only mapped reads
            if not read.is_unmapped:
                aligned_reads += 1
                if not _cov_read:
                    continue   # counted as a read above; adds no coverage / depth / base quality

                # Accumulate base quality scores
                if read.query_qualities:
                    reference_stats[ref]["sum_baseq"] += sum(read.query_qualities)
                    reference_stats[ref]["count_baseq"] += len(read.query_qualities)

                # Endpoint counts give the same sweep-line coverage as sorting
                # every individual read endpoint, with one entry per position.
                _events = reference_stats[ref]["depth_events"]
                if _mask_pieces is not None:
                    # compressed coords drive scoring; original coords are kept
                    # only for plotting (breadth histogram mask overlay)
                    for _s, _e in _mask_pieces[1]:
                        _add_span_events(_events, _s, _e)
                    _orig_events = reference_stats[ref]["depth_events_orig"]
                    for _s, _e in _mask_pieces[0]:
                        _add_span_events(_orig_events, _s, _e)
                else:
                    _add_span_events(_events, read.reference_start, read.reference_end)
        # Calculate statistics for each reference
        for ref, _ in reference_lengths.items():
            stats = reference_stats.get(ref, None)
            if stats is None:
                reference_stats[ref]["avg_read_length"] = 0
                reference_stats[ref]["meanbaseq"] =0
                reference_stats[ref]["length"] = reference_lengths.get(ref, 0)
                reference_stats[ref]["meanmapq"] = 0
                reference_stats[ref]['meandepth'] = 0
                reference_stats[ref]["coverage"] = 0
                reference_stats[ref]["covered_regions"] = []
                reference_stats[ref]['numreads'] = 0
                reference_stats[ref]['accession'] = ref
                reference_stats[ref]['highmapq_fraction'] = 0.0
                reference_stats[ref]['numreads_rescued'] = 0
                reference_stats[ref]['numreads_unique'] = 0
                reference_stats[ref]['rescued_fraction'] = 0.0
                reference_stats[ref]['mean_rescued_aln_phred'] = 0.0
                reference_stats[ref]['numreads_coverage'] = 0
                reference_stats[ref]['numreads_rescued_xsp'] = 0
                reference_stats[ref]['numreads_rescued_xgen'] = 0
            else:

                # Calculate average read length
                avg_read_length = math.ceil(stats["total_length"] / stats["total_reads"]) if stats["total_reads"] > 0 else 0
                # Calculate average base quality
                avg_baseq = stats["sum_baseq"] / stats["count_baseq"] if stats["count_baseq"] > 0 else 0
                # Calculate average mapping quality from reads that PASSED the
                # minmapq filter (or the allow_low_mapq exception).  Using all
                # reads would drag the mean down with skipped MAPQ=0 alignments.
                _smf = stats.get("sum_mapq_filtered", 0)
                _cmf = stats.get("count_mapq_filtered", 0)
                avg_mapq = _smf / _cmf if _cmf > 0 else 0
                if not _rescue_in_cov:
                    # mean MAPQ of the reads that build coverage (rescued ties are MAPQ 0)
                    _cmc = stats.get("count_mapq_cov", 0)
                    avg_mapq = stats.get("sum_mapq_cov", 0) / _cmc if _cmc > 0 else 0



                # Compute coverage regions from aggregated endpoint counts
                coverage_regions = _sweep_events(stats["depth_events"])

                # Scoring length: the kept (unmasked) bp when a mask applies,
                # otherwise the full reference length.
                _score_len = stats["length"] if mask is not None else reference_lengths.get(ref, 0)

                # Calculate average depth
                sum_depth_bases = sum(depth * (end - start) for start, end, depth in coverage_regions)
                avg_depth = sum_depth_bases / _score_len if _score_len > 0 else 0

                # Calculate coverage breadth
                covered_length = sum(end - start for start, end, depth in coverage_regions)
                coverage_breadth = covered_length / _score_len if _score_len > 0 else 0

                if mask is not None:
                    _orig_ev = stats.get("depth_events_orig")
                    if _orig_ev:
                        reference_stats[ref]["covered_regions_orig"] = _sweep_events(_orig_ev)
                    _mt = stats.get("mask_reads_total", 0)
                    reference_stats[ref]["mask_read_fraction"] = (
                        stats.get("mask_reads_masked", 0) / _mt if _mt > 0 else 0.0)
                    reference_stats[ref].pop("depth_events_orig", None)

                # Assign computed statistics
                reference_stats[ref]["avg_read_length"] = avg_read_length
                reference_stats[ref]["meanbaseq"] = avg_baseq
                reference_stats[ref]["meanmapq"] = avg_mapq
                reference_stats[ref]['meandepth'] = avg_depth
                reference_stats[ref]["coverage"] = coverage_breadth
                reference_stats[ref]["covered_regions"] = coverage_regions
                reference_stats[ref]['numreads'] = stats["total_reads"]
                reference_stats[ref]['accession'] = ref
                # Fraction of reads with MAPQ >= minmapq threshold
                _n_mapped = stats.get("count_mapq", 0)
                _n_hiq = stats.get("count_highmapq", 0)
                reference_stats[ref]['highmapq_fraction'] = (
                    _n_hiq / _n_mapped if _n_mapped > 0 else 0.0)
                # Split the kept reads into accession-specific evidence
                # (MAPQ >= minmapq) and ANI-cluster-level evidence (rescued
                # strong multimappers) so a report can qualify the claim.
                _n_resc = stats.get("count_rescued", 0)
                _kept = stats.get("count_mapq_filtered", 0)
                reference_stats[ref]['numreads_rescued'] = _n_resc
                reference_stats[ref]['numreads_unique'] = max(_kept - _n_resc, 0)
                reference_stats[ref]['rescued_fraction'] = (
                    _n_resc / _kept if _kept > 0 else 0.0)
                reference_stats[ref]['mean_rescued_aln_phred'] = (
                    stats.get("sum_rescued_phred", 0.0) / _n_resc if _n_resc > 0 else 0.0)
                # reads behind coverage / depth / Gini (the coverage-efficiency
                # term compares breadth with what THESE reads should cover)
                reference_stats[ref]['numreads_coverage'] = (
                    stats["total_reads"] if _rescue_in_cov
                    else max(stats["total_reads"] - stats.get("total_reads_rescued_new", 0), 0))
                reference_stats[ref]['numreads_rescued_xsp'] = 0   # filled in main() (rescue penalty)
                reference_stats[ref]['numreads_rescued_xgen'] = 0

                # Clean up intermediate fields
                del reference_stats[ref]["sum_baseq"]
                del reference_stats[ref]["count_baseq"]
                del reference_stats[ref]["sum_mapq"]
                del reference_stats[ref]["count_mapq"]
                del reference_stats[ref]["count_highmapq"]
                del reference_stats[ref]["count_rescued"]
                del reference_stats[ref]["sum_rescued_phred"]
                for _tmpk in ("sum_mapq_cov", "count_mapq_cov", "total_reads_rescued_new"):
                    reference_stats[ref].pop(_tmpk, None)
                del reference_stats[ref]["depth_events"]
                del reference_stats[ref]["unique_read_ids"]
                del reference_stats[ref]["total_reads"]
                del reference_stats[ref]["total_length"]

    if _rescue_on and _rescued_reads:
        _names = _ref_names
        _with = _from_win = 0
        _win = None
        for _qh, _ref, _xa, _pos in _rescued_reads:
            _p = {_names[t] for t in _sec_partners.get(_qh, ()) if 0 <= t < len(_names)}
            _p.update(_xa)
            _p.discard(_ref)
            if not _p:
                # no secondary / XA record (e.g. minimap2 -x sr): the references that share
                # the region this read sits in, from determine_conflicts' shared windows
                if _win is None:
                    _win = _shared_window_index(getattr(args, "output_dir", None))
                for _s, _e, _m in _win.get(_ref, ()):
                    if (_s == 0 and _e == 0) or _s <= _pos < _e:
                        _p.add(_m)
                _p.discard(_ref)
                if _p:
                    _from_win += 1
            if _p:
                _with += 1
            _key = tuple(sorted(_p))
            _slot = RESCUE_PARTNERS.setdefault(_ref, {})
            _slot[_key] = _slot.get(_key, 0) + 1
        print(f"[rescue] {_with}/{len(_rescued_reads)} rescued reads have a tie partner "
              f"({_with - _from_win} from secondary alignments / XA, {_from_win} from shared windows); "
              f"{'they also build coverage (--rescue_in_coverage)' if _rescue_in_cov else 'they count as reads, not coverage'}")
    _sec_partners.clear()
    _rescued_reads.clear()
    if _rescue_on:
        print(f"[rescue] kept {rescued_total} multimapped alignments scored on their own "
              f"alignment phred (>= {_rescue['min_aln_phred']:.1f}, aln_frac >= "
              f"{_rescue['min_aln_frac']}, min_aln_len {_rescue['min_aln_len']}, "
              f"mapq <= {_rescue['max_mapq']})")
    print(f"Processed {total_reads} reads from {len(reference_lengths)} references in {time.time()-start_time} seconds.")
    bam_file.close()
    return reference_stats, aligned_reads, total_reads
def write_masked_bam(in_bam, out_bam, mask):
    """Stream in_bam -> out_bam, dropping alignments the region mask removes.

    Uses the same test as scoring (mask.read_is_masked on the aligned span), so
    the file is what TaxTriage scored: open it in IGV next to the original to
    see exactly which reads were excluded. Unmapped reads and references the
    mask does not touch pass through unchanged. Returns (kept, dropped).
    """
    kept = dropped = 0
    with pysam.AlignmentFile(in_bam, "rb") as src:
        hdr = src.header.to_dict()
        pg = hdr.setdefault("PG", [])
        pg.append({"ID": "taxtriage-mask", "PN": "match_paths.py",
                   "CL": f"mask mode={mask.mode} read_overlap={mask.read_overlap} "
                         f"bed={','.join(os.path.basename(p) for p in mask.bed_paths + mask.exclude_paths)}"})
        lengths = dict(zip(src.references, src.lengths))
        with pysam.AlignmentFile(out_bam, "wb", header=hdr) as dst:
            for read in src.fetch(until_eof=True):
                if not read.is_unmapped and read.reference_name is not None:
                    rm = mask.build(read.reference_name, lengths.get(read.reference_name, 0))
                    if rm is not None:
                        rs, re_ = read.reference_start, read.reference_end
                        _, _, kb = rm.clip(rs, re_)
                        if mask.read_is_masked(re_ - rs, kb):
                            dropped += 1
                            continue
                        if kb < re_ - rs:
                            read.set_tag("ZM", int((re_ - rs) - kb), value_type="i")
                kept += 1
                dst.write(read)
    try:
        pysam.index(out_bam)
    except Exception as _e:  # unsorted input: leave unindexed rather than fail the run
        print(f"[mask] WARNING: could not index {out_bam}: {_e}")
    return kept, dropped


def describe_reference_db(bam_path, fasta_paths=None):
    """Size of the alignment reference: sequence count and total bp from the
    BAM header (exactly what the reads were aligned against), plus the on-disk
    size of the reference FASTA(s) when given. Never raises."""
    out = {"sequences": None, "bp": None, "files": None, "bytes": None}
    try:
        with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
            lengths = bam.lengths
        out["sequences"] = len(lengths)
        out["bp"] = int(sum(lengths))
    except Exception as e:  # pragma: no cover - informational only
        print(f"WARNING: could not read reference sizes from {bam_path}: {e}", file=sys.stderr)
    files = [f for f in (fasta_paths or []) if f and os.path.exists(f)]
    if files:
        out["files"] = [os.path.basename(f) for f in files]
        out["bytes"] = int(sum(os.path.getsize(f) for f in files))
    return out


_HMP_SITES_CACHE = {}


def _hmp_has_site(hmp_path, site):
    """Does the HMP abundance table (--hmp) hold the body site HMP scoring uses for this sample? Without it
    every organism gets the same hmp_percentile (zscore 3), so HMP carries no information."""
    if not hmp_path or not site or str(site).lower() == "unknown" or not os.path.exists(str(hmp_path)):
        return False
    if hmp_path not in _HMP_SITES_CACHE:
        try:
            col = pd.read_csv(hmp_path, sep="\t", usecols=["body_site"])["body_site"].dropna().unique()
            _HMP_SITES_CACHE[hmp_path] = {body_site_map(str(x)) for x in col}
        except Exception as _e:  # can't tell: behave as before (no 'unknown' fallback)
            print(f"WARNING: could not read body sites from --hmp {hmp_path}: {_e}")
            _HMP_SITES_CACHE[hmp_path] = None
    sites = _HMP_SITES_CACHE[hmp_path]
    return True if sites is None else site in sites


def _norm_molecule(value):
    """--molecule -> 'dna' / 'rna' / None."""
    v = str(value or "").strip().lower().replace("_", "").replace("-", "").replace(" ", "")
    if v in ("dna", "gdna", "genomicdna"):
        return "dna"
    if v in ("rna", "cdna", "mrna", "totalrna", "rnaseq"):
        return "rna"
    return None


def _molecule_entry(entry, molecule):
    """A thresholds entry with its molecules[<molecule>] block applied (best_weights, groups,
    adaptive_tass replace the entry's), recursively inside an 'adaptive' block. Entries without a
    'molecules' block, or with no block for this molecule, come back unchanged."""
    if not isinstance(entry, dict):
        return entry
    out = dict(entry)
    mols = entry.get("molecules") or {}
    if molecule and isinstance(mols.get(molecule), dict):
        out.update(mols[molecule])
        out["molecule_applied"] = molecule
    if isinstance(entry.get("adaptive"), dict):
        out["adaptive"] = _molecule_entry(entry["adaptive"], molecule)
    return out


def main():
    args = parse_args()
    # ── --adaptive_tass: validate the configuration before any work is done ──
    # (bad values stop the run here rather than being silently ignored)
    _adaptive_cfg = None
    if args.adaptive_tass:
        from adaptive_tass import AdaptiveConfig
        try:
            _adaptive_cfg = AdaptiveConfig.from_args(args)
        except ValueError as _e:
            _ARG_PARSER.error(str(_e))
        print(f"[adaptive_tass] enabled: strength={_adaptive_cfg.strength} "
              f"terms={','.join(_adaptive_cfg.terms) or 'none'} base={_adaptive_cfg.base} "
              f"high_ani={_adaptive_cfg.high_ani} max_penalty={_adaptive_cfg.max_penalty} "
              f"minhash_relief={_adaptive_cfg.minhash_relief}")
    # ── Before/after TASS for region masking (--mask_compare) ────────────────
    # Start the unmasked re-score now so it runs alongside this (masked) one;
    # it is collected and merged just before the JSON is written.
    _mask_cmp = None
    _mask_on = bool(getattr(args, 'mask_bed', None) or getattr(args, 'mask_exclude_bed', None))
    if _mask_on and args.mask_compare and not args.mask_baseline_json \
            and not os.environ.get("TT_MASK_COMPARE_CHILD"):
        import mask_compare as _mc
        try:
            _mask_cmp = _mc.launch(os.path.abspath(__file__), _ARG_PARSER, sys.argv[1:],
                                   args.mask_compare_out or _mc.default_out(args.output))
            if not args.mask_compare_parallel:
                # serial (default): finish the unmasked run before this one allocates,
                # preserving unmasked FASTA sketch / ANI cache files so the masked parent
                # does not recompute them from scratch (never clobbering explicit user paths).
                _mc_preserve_dir = args.output_dir if args.output_dir else (os.path.dirname(args.output) or ".")
                _mc_preserve_names = []
                if not args.sigfile:
                    _mc_preserve_names.extend(("shared_windows_report.csv", "region_comparisons.csv"))
                if not args.matrix:
                    _mc_preserve_names.append("organism_ani_matrix.csv")
                _mask_cmp = {"done": _mc.wait(
                    _mask_cmp,
                    preserve_dir=_mc_preserve_dir,
                    preserve_names=_mc_preserve_names,
                )}
        except Exception as _e:
            print(f"[mask_compare] WARNING: could not start the unmasked run: {_e}", file=sys.stderr)
    inputfile = args.input
    pathogenfile = args.pathogens
    # Write to file in a newline format
    if args.disparity_weight not in (None, 0.0):
        disparity_w = args.disparity_weight
    else:
        disparity_w = args.disparity_score_weight
    if args.platform:
        args.platform = args.platform.lower()
    # ── Three-layer param priority: defaults < thresholds_json < explicit CLI ─
    # Params that are still None were not passed on the CLI; record which ones
    # the user DID explicitly supply so the JSON block never overwrites them.
    _WEIGHT_DEFAULTS = {
        "breadth_weight":              0.27,
        "minhash_weight":              0.31,
        "gini_weight":                 0.42,
        "disparity_weight":            0.00,
        "hmp_weight":                  0.00,
        "plasmid_bonus_weight":        0.0,
        "abundance_confidence_weight": 0.0,
        "score_power":                 0.7,
        # multimapper-rescue penalty (fitted by optimize_mce.py; read from best_weights too)
        "rescue_penalty_strength":     0.5,
        "rescue_penalty_start":        0.5,
        # shared-read (uniqueness) penalty; off unless a thresholds JSON or the CLI sets it
        "uniqueness_penalty_strength": 0.0,
        "uniqueness_penalty_low":      0.5,
        "uniqueness_penalty_high":     0.8,
    }
    # Which of these did the user pass explicitly on the CLI?
    _cli_provided = {p for p, _ in _WEIGHT_DEFAULTS.items()
                     if getattr(args, p, None) is not None}
    # Fill in defaults for everything not explicitly set
    for _p, _v in _WEIGHT_DEFAULTS.items():
        if getattr(args, _p, None) is None:
            setattr(args, _p, _v)
    # --adaptive_tass_base platform|global starts the adaptive score from another
    # thresholds entry: snapshot the values before the sample-type entry is applied.
    _pre_json_weight_vals = {_p: getattr(args, _p) for _p in _WEIGHT_DEFAULTS}
    _pre_json_disparity_w = disparity_w
    _adaptive_base_bw = None   # best_weights of the adaptive base entry (None = standard weights)

    # ── Load per-sample-type thresholds JSON if provided ─────────────────────
    # Two key formats are supported, auto-detected from the JSON content:
    #
    #   2-key format:  "{sampletype}|{platform}"          e.g. "blood|illumina"
    #   3-key format:  "{sampletype}|{platform}|{domain}" e.g. "blood|illumina|viruses"
    #
    # For the 2-key format, a single entry is selected and its best_weights are
    # applied globally.  For the 3-key format the domain=all entry is used for
    # global weights, and a per-domain threshold map is built so that downstream
    # code can apply domain-specific TASS cutoffs to individual organisms.
    #
    # Lookup order (first match wins):
    #   1. {sampletype}|{platform}[|{domain}]
    #   2. {sampletype}|all[|{domain}]
    #   3. all|{platform}[|{domain}]
    #   4. all|all[|{domain}]
    # Platform normalisation: pacbio → ont; default platform is "illumina".

    thresholds_config = None
    _st_entry = None                     # matched entry, with its --molecule block applied
    _molecule = _norm_molecule(args.molecule)
    if args.molecule and _molecule is None and str(args.molecule).strip().lower() not in ("unknown", "none", "tna", "both", ""):
        print(f"WARNING: --molecule '{args.molecule}' is not dna or rna; thresholds entries are used without a molecule block")
    _is_3key_thresholds = False          # True when JSON uses sampletype|platform|domain keys
    _domain_thresholds_map = {}          # norm_domain → matching config entry  (3-key only)
    if args.thresholds_json:
        with open(args.thresholds_json, 'r') as _tf:
            thresholds_config = _json.load(_tf)

        # Keys starting with '_' are notes (e.g. '_note'), not entries.
        thresholds_config = {k: v for k, v in thresholds_config.items()
                             if not str(k).startswith("_") and isinstance(v, dict)}
        if not thresholds_config:
            _ARG_PARSER.error(f"--thresholds_json {args.thresholds_json} has no sampletype|platform entries")
        # Detect key format from the first key
        _is_3key_thresholds = any(k.count('|') == 2 for k in thresholds_config)

        # ─ normalise sample type ─
        _norm_st = normalize_body_site(args.sampletype.lower()) if args.sampletype else "unknown"
        if _norm_st == "sterile":
            _norm_st = "blood"

        # ─ normalise platform ─
        _raw_plat = (args.platform or "unknown").strip().lower()
        _raw_plat = _raw_plat.replace("_", " ").replace("-", " ")
        if _raw_plat in ("pacbio", "pac bio", "pb"):
            _norm_plat = "ont"
        elif _raw_plat in (
            "illumina", "ilumina", "ill", "illum", "miseq", "hi seq", "hiseq",
            "nextseq", "nova seq", "novaseq"
        ):
            _norm_plat = "illumina"
        elif _raw_plat in (
            "ont", "nano", "nanopore", "oxford", "oxford nanopore",
            "oxford nan", "minion", "promethion", "gridion"
        ):
            _norm_plat = "ont"
        elif _raw_plat in ("unknown", ""):
            _norm_plat = "illumina"          # default platform
        else:
            _norm_plat = _raw_plat            # pass through as-is

        # A sample type without HMP data (not in --hmp, or no --hmp) and without an entry of its own falls back
        # to the 'unknown' entry (fitted with hmp_weight 0) before the all|... entries, whose weights lean on HMP.
        _hmp_site = body_site_map(args.sampletype.lower()) if args.sampletype else None
        _hmp_ok = _hmp_has_site(args.hmp, _hmp_site)

        def _find_threshold_key(norm_st, norm_plat, domain_suffix=""):
            """Return the first matching key in thresholds_config for the given
            sampletype/platform combination.  domain_suffix is either '' (2-key
            format) or '|{domain}' (3-key format, e.g. '|viruses')."""
            candidates = [
                f"{norm_st}|{norm_plat}{domain_suffix}",
                f"{norm_st}|all{domain_suffix}",
            ] + ([] if _hmp_ok else [
                f"unknown|{norm_plat}{domain_suffix}",
                f"unknown|all{domain_suffix}",
            ]) + [
                f"all|{norm_plat}{domain_suffix}",
                f"all|all{domain_suffix}",
            ]
            for _c in candidates:
                if _c in thresholds_config:
                    return _c
            return None

        if _is_3key_thresholds:
            # ── 3-key mode ──────────────────────────────────────────────────
            # Global weights: use the domain=all entry for the resolved st/plat.
            _st_key = _find_threshold_key(_norm_st, _norm_plat, "|all")
            if _st_key is None:
                _st_key = next(k for k in thresholds_config if not str(k).startswith("_"))
                print(f"WARNING: No matching thresholds key found; falling back to '{_st_key}'")

            # Build per-domain map: norm_domain → config entry
            # Known taxonomy domains (case-insensitive match against taxdump names)
            _known_domains = ["viruses", "bacteria", "eukaryota", "archaea"]
            for _dom in _known_domains:
                _dom_key = _find_threshold_key(_norm_st, _norm_plat, f"|{_dom}")
                if _dom_key:
                    _domain_thresholds_map[_dom] = _molecule_entry(thresholds_config[_dom_key], _molecule)
            print(f"Thresholds JSON (3-key) loaded. Sample type '{args.sampletype}' → '{_norm_st}', "
                  f"platform '{args.platform}' → '{_norm_plat}', "
                  f"global weights key: '{_st_key}', "
                  f"per-domain keys resolved for: {sorted(_domain_thresholds_map.keys())}")
        else:
            # ── 2-key mode (original behaviour) ────────────────────────────
            _st_key = _find_threshold_key(_norm_st, _norm_plat)
            if _st_key is None:
                _st_key = next(k for k in thresholds_config if not str(k).startswith("_"))
                print(f"WARNING: No matching thresholds key found; falling back to '{_st_key}'")
            print(f"Thresholds JSON (2-key) loaded. Sample type '{args.sampletype}' → '{_norm_st}', "
                  f"platform '{args.platform}' → '{_norm_plat}', "
                  f"using thresholds key: '{_st_key}'")
        if _st_key and _st_key.startswith("unknown|") and _norm_st != "unknown":
            print(f"  Sample type '{args.sampletype}' has no HMP data and no entry of its own: using '{_st_key}' "
                  f"(fitted for sample types without HMP, hmp_weight 0)")

        # --adaptive_tass_base platform|global: the ADAPTIVE score starts from the
        # all|<platform> or all|all entry; the standard score keeps _st_key.
        if _adaptive_cfg is not None and _adaptive_cfg.base != "sampletype":
            _ad_plat = "all" if _adaptive_cfg.base == "global" else _norm_plat
            _ad_key = _find_threshold_key("all", _ad_plat, "|all" if _is_3key_thresholds else "")
            if _ad_key is None:
                print(f"[adaptive_tass] base={_adaptive_cfg.base}: no 'all|{_ad_plat}' entry in "
                      f"the thresholds JSON; adaptive starts from the standard weights")
            else:
                _adaptive_base_bw = dict(thresholds_config[_ad_key].get("best_weights", {}) or {})
                print(f"[adaptive_tass] base={_adaptive_cfg.base}: adaptive weights start from "
                      f"'{_ad_key}' (standard score keeps '{_st_key}')")

        _st_entry = _molecule_entry(thresholds_config[_st_key], _molecule)
        if _molecule:
            if _st_entry.get("molecule_applied"):
                _src = (_st_entry.get("source") or {}).get("fit_scope")
                print(f"  --molecule {_molecule}: using the '{_st_key}' entry's {_molecule} weights/cutoffs"
                      + (f" (fit scope {_src})" if _src else ""))
            else:
                print(f"  --molecule {_molecule}: '{_st_key}' has no {_molecule} block; using the entry as is")
        # --adaptive_tass with base=sampletype: the entry's 'adaptive' block (an adaptive-specific fit)
        # gives the adaptive base weights, and its strength / max_penalty / terms unless set on the CLI.
        _ad_block = _st_entry.get("adaptive") if isinstance(_st_entry.get("adaptive"), dict) else None
        if _adaptive_cfg is not None and _adaptive_cfg.base == "sampletype" and _ad_block:
            _adaptive_base_bw = dict(_ad_block.get("best_weights", {}) or {})
            _ad_set = _ad_block.get("adaptive_tass") or {}
            _argv_flags = {a.split("=", 1)[0] for a in sys.argv[1:] if a.startswith("--")}
            _upd = {}
            if "strength" in _ad_set and "--adaptive_tass_strength" not in _argv_flags:
                _upd["strength"] = float(_ad_set["strength"])
            if "max_penalty" in _ad_set and "--adaptive_tass_max_penalty" not in _argv_flags:
                _upd["max_penalty"] = float(_ad_set["max_penalty"])
            if "minhash_relief" in _ad_set and "--adaptive_tass_minhash_relief" not in _argv_flags:
                _upd["minhash_relief"] = float(_ad_set["minhash_relief"])
            if _ad_set.get("terms") and "--adaptive_tass_terms" not in _argv_flags:
                from adaptive_tass import parse_terms
                _upd["terms"] = parse_terms(_ad_set["terms"])
            if _upd:
                import dataclasses as _dc
                try:
                    _adaptive_cfg = _dc.replace(_adaptive_cfg, **_upd).validate()
                except ValueError as _e:
                    _ARG_PARSER.error(f"{_e} (from the 'adaptive' block of '{_st_key}' in --thresholds_json)")
            print(f"[adaptive_tass] '{_st_key}' has an adaptive fit"
                  + (f" ({_molecule})" if _ad_block.get("molecule_applied") else "")
                  + f": adaptive base weights from it; strength={_adaptive_cfg.strength} "
                  f"max_penalty={_adaptive_cfg.max_penalty} minhash_relief={_adaptive_cfg.minhash_relief} terms={','.join(_adaptive_cfg.terms) or 'none'}")
            if bool((_ad_block.get("best_weights") or {}).get("ungated_minhash", False)) != bool(args.ungated_minhash):
                print("[adaptive_tass] note: the adaptive fit used "
                      f"{'ungated' if (_ad_block.get('best_weights') or {}).get('ungated_minhash') else 'gated'} MinHash; "
                      f"this run uses {'ungated' if args.ungated_minhash else 'gated'} (--ungated_minhash)")
        _best_w = _st_entry.get("best_weights", {})
        # Override defaults with JSON best weights — but never overwrite a param
        # the user explicitly passed on the CLI (tracked in _cli_provided).
        if "breadth_weight" in _best_w and "breadth_weight" not in _cli_provided:
            args.breadth_weight = _best_w["breadth_weight"]
        if "gini_weight" in _best_w and "gini_weight" not in _cli_provided:
            args.gini_weight = _best_w["gini_weight"]
        if "minhash_weight" in _best_w and "minhash_weight" not in _cli_provided:
            args.minhash_weight = _best_w["minhash_weight"]
        if "hmp_weight" in _best_w and "hmp_weight" not in _cli_provided:
            args.hmp_weight = _best_w["hmp_weight"]
        if "disparity_weight" in _best_w and "disparity_weight" not in _cli_provided:
            disparity_w = _best_w["disparity_weight"]
            args.disparity_weight = disparity_w
        if "plasmid_bonus_weight" in _best_w and "plasmid_bonus_weight" not in _cli_provided:
            args.plasmid_bonus_weight = _best_w["plasmid_bonus_weight"]
        if "abundance_confidence_weight" in _best_w and "abundance_confidence_weight" not in _cli_provided:
            args.abundance_confidence_weight = _best_w["abundance_confidence_weight"]
        if "score_power" in _best_w and "score_power" not in _cli_provided:
            args.score_power = _best_w["score_power"]
        for _rk in ("rescue_penalty_strength", "rescue_penalty_start", "uniqueness_penalty_strength",
                    "uniqueness_penalty_low", "uniqueness_penalty_high"):
            if _rk in _best_w and _rk not in _cli_provided and _best_w[_rk] is not None:
                setattr(args, _rk, float(_best_w[_rk]))
        print(f"  Applied weights from JSON: breadth={args.breadth_weight:.6g}, "
              f"gini={args.gini_weight:.6g}, minhash={args.minhash_weight:.6g}, "
              f"hmp={args.hmp_weight:.6g}, disparity={disparity_w:.6g}, "
              f"plasmid_bonus={args.plasmid_bonus_weight:.6g}, "
              f"abundance_conf={args.abundance_confidence_weight:.6g}, "
              f"score_power={args.score_power:.6g}, "
              f"rescue_penalty strength={args.rescue_penalty_strength:.6g} start={args.rescue_penalty_start:.6g}, "
              f"uniqueness_penalty strength={args.uniqueness_penalty_strength:.6g} "
              f"low={args.uniqueness_penalty_low:.6g} high={args.uniqueness_penalty_high:.6g}")

    weights = {
        'mapq_score': args.mapq_weight,
        'disparity_weight': disparity_w,
        'hmp_weight': args.hmp_weight,
        'gini_weight': args.gini_weight,
        "breadth_weight": args.breadth_weight,
        "minhash_weight": args.minhash_weight,
        'siblings_score': 0,
        'diamond_identity': args.diamond_identity_weight,
        "k2_disparity_score_weight": args.k2_disparity_weight,
    }
    # total_weight = sum(weights.values())
    weights = normalize_weights(weights)
    # Plasmid bonus is additive — added AFTER normalization so it doesn't
    # dilute the core weights.  Set to 0 to disable.
    weights['plasmid_bonus_weight'] = args.plasmid_bonus_weight
    # Abundance confidence is also additive (outside normalized pool).
    # It boosts organisms meaningful at low read counts (sterile/blood).
    weights['abundance_confidence_weight'] = args.abundance_confidence_weight
    # Multiplicative abundance gate: when enabled, the abundance_confidence
    # sigmoid is used as a multiplier on the entire TASS score, crushing
    # noise organisms with trivially low RPM.
    weights['abundance_gate'] = args.abundance_gate
    # Score power transform: applied to TASS scores to lift compressed values.
    # score_power < 1 expands the low-score range (0.09^0.5 = 0.30).
    weights['score_power'] = args.score_power

    # Starting weights for the adaptive score: the standard weights, or (with
    # --adaptive_tass_base platform|global) the same construction from that
    # thresholds entry. Explicit CLI weight flags win either way.
    _adaptive_weights = None
    if _adaptive_base_bw is not None:
        _av = dict(_pre_json_weight_vals)
        _adisp = _pre_json_disparity_w
        for _k, _v in _adaptive_base_bw.items():
            if _k in _av and _k not in _cli_provided:
                _av[_k] = _v
        if "disparity_weight" in _adaptive_base_bw and "disparity_weight" not in _cli_provided:
            _adisp = _adaptive_base_bw["disparity_weight"]
        _adaptive_weights = normalize_weights({
            'mapq_score': args.mapq_weight,
            'disparity_weight': _adisp,
            'hmp_weight': _av['hmp_weight'],
            'gini_weight': _av['gini_weight'],
            "breadth_weight": _av['breadth_weight'],
            "minhash_weight": _av['minhash_weight'],
            'siblings_score': 0,
            'diamond_identity': args.diamond_identity_weight,
            "k2_disparity_score_weight": args.k2_disparity_weight,
        })
        _adaptive_weights['plasmid_bonus_weight'] = _av['plasmid_bonus_weight']
        _adaptive_weights['abundance_confidence_weight'] = _av['abundance_confidence_weight']
        _adaptive_weights['abundance_gate'] = args.abundance_gate
        _adaptive_weights['score_power'] = _av['score_power']
    """
    # Final Score Calculation

    The final score is calculated as the average of four tests, each contributing 25% (or 0.25 proportion) to the overall score. The four tests are based on the following criteria:

    1. **Gini Coefficient (25% of final score)**:
        - The Gini coefficient is a measure of inequality and is expected to be between 0 and 1. It directly contributes to 25% of the final score.
        - Expected Range: [0, 1]

    2. **MAPQ Score (25% of final score)**:
        - The MAPQ (Mapping Quality) score is derived from the Phred score using the formula:
            [
            text{MAPQ} = 10 times log_{10}(text{Phred score})
            ]
        - This score represents the average quality of the alignment and contributes 25% to the final score.
        - Handle cases where the Phred score is 0 to avoid logarithmic errors.
        - Expected Range: [0, ~60] depending on the Phred score.

    3. **Disparity between k2 reads (25% of final score)**:
        - The disparity represents the difference between two sets of reads. This value is provided or calculated externally.
        - Expected Range: [0, 1] (assuming the disparity is normalized for the calculation).

    4. **CD Limit (25% of final score)**:
        - The CD (Cutoff Determination) limit is a binary value (0 or 1) indicating whether a certain threshold or limit has been reached.
        - It directly contributes to 25% of the final score.
        - Expected Range: {0, 1} (binary)

    # Formula to Calculate Final Score:

        final_score = gini_coeff * gini_coeff_weight \
            + mapq_score * mapq_score_weight \
            + breadth * breadth_weight \
            + disparity * disparity_weight \
            + CD_limit * CD_limit_weight

    Each component contributes equally (25%) to the final score.
    """

    matcher = args.match
    k2_mapping = dict()
    i =0
    if args.k2:
        print("Importing k2 file")
        k2_mapping = import_k2_file(args.k2)
        print("K2 mapping imported")
    comparison_df =  pd.DataFrame()
    alignments_to_remove = defaultdict(set)
    if args.fasta:
        # Fail fast on anything that is not a FASTA (.fa/.fasta/.fna/... with
        # optional .gz/.bgz). Plain-gzip references are fine: everything that
        # opens them goes through fasta_utils, which decompresses once for
        # pysam/htslib (they only read plain or bgzip FASTA).
        from fasta_utils import check_fasta_path
        for _fp in args.fasta:
            check_fasta_path(_fp, "-f/--fasta reference")
        fastas = list(dict.fromkeys(args.fasta))
    # ani_df holds the taxid-level ANI DataFrame (index & cols are taxid strings).
    # It is populated either by generating the matrix from FASTA signatures or by
    # loading a pre-existing CSV.  ani_data is the nested dict form used for lookup.
    ani_df = None
    ani_data = {}  # ani_data[taxid1][taxid2] = float ANI value (0..1)

    if args.match and os.path.exists(matcher) and args.enable_matrix:
        # Determine where the default auto-generated matrix would be saved
        default_matrix_path = os.path.join(
            args.output_dir if args.output_dir else os.path.dirname(args.output),
            "organism_ani_matrix.csv",
        )
        matrix_path = args.matrix or default_matrix_path

        if args.matrix and os.path.exists(args.matrix):
            # Use the explicitly-provided pre-computed matrix CSV
            print(f"Loading pre-computed ANI matrix from {args.matrix}")
            ani_df = pd.read_csv(args.matrix, index_col=0)
        elif os.path.exists(default_matrix_path):
            # Auto-generated matrix from a previous run
            print(f"Loading cached ANI matrix from {default_matrix_path}")
            ani_df = pd.read_csv(default_matrix_path, index_col=0)
        else:
            print("Generating ANI matrix from FASTA signatures…")
            ani_df = generate_ani_matrix(
                fasta_files=fastas if args.fasta else [],
                matchfile=args.match,
                matchfile_accession_col=args.accessioncol,
                matchfile_taxid_col=args.taxcol,
                matchfile_desc_col=args.namecol,
                output_dir=args.output_dir if args.output_dir else os.path.dirname(args.output),
            )

        # Convert DataFrame to nested dict for O(1) lookup
        if ani_df is not None:
            for taxid1 in ani_df.index:
                t1 = str(taxid1)
                if t1 not in ani_data:
                    ani_data[t1] = {}
                for taxid2 in ani_df.columns:
                    val = ani_df.loc[taxid1, taxid2]
                    if pd.notna(val):
                        ani_data[t1][str(taxid2)] = float(val)
            print(f"ANI data loaded for {len(ani_data)} taxa (threshold {args.ani_threshold})")

    # Build an early accession→taxid map from the matchfile for use by
    # determine_conflicts (the full acc_to_key map is built later after
    # reference_hits are populated and taxdump is loaded).
    early_acc_to_taxid = {}
    early_taxid_to_desc = {}
    if args.match and os.path.exists(args.match):
        early_acc_to_taxid, early_taxid_to_desc, _ = load_matchfile(
            args.match,
            accession_col=args.accessioncol,
            taxid_col=args.taxcol,
            desc_col=args.namecol,
        )

    # ── Early taxdump load + species/genus rollup maps ────────────────────
    # determine_conflicts needs accession→species (subkey) and accession→genus
    # (toplevelkey) maps so it can apply LCA-aware read removal: reads ambiguous
    # only among members of the same species/genus are NOT removed at that level.
    # The full reference_hits-based maps are built later (after taxdump load at
    # the original site); we replicate the SAME rollup here from the matchfile
    # taxids so the grouping is identical. taxdump is loaded once and reused.
    taxdump, taxdump_names = {}, {}
    _taxdump_loaded = False
    if args.taxdump and os.path.exists(os.path.join(args.taxdump, "nodes.dmp")):
        print("Loading taxdump from", args.taxdump)
        taxdump = load_taxdump(os.path.join(args.taxdump, "nodes.dmp"))
        _taxdump_loaded = True
    if args.taxdump and os.path.exists(os.path.join(args.taxdump, "names.dmp")):
        print("Loading taxdump names from", args.taxdump)
        taxdump_names = load_names(os.path.join(args.taxdump, "names.dmp"))

    _early_subrank = args.subrank
    if not _early_subrank or _early_subrank.lower() in ("none", "strain"):
        _early_subrank = None
    early_acc_to_subkey = {}
    early_acc_to_toplevelkey = {}
    if early_acc_to_taxid and args.rank and taxdump:
        for _acc, _tid in early_acc_to_taxid.items():
            if not _tid:
                continue
            _top = taxid_to_rank(_tid, taxdump, args.rank)
            _sub = taxid_to_rank(_tid, taxdump, _early_subrank) if _early_subrank else _tid
            _sub_s = str(_sub if _sub else _tid)
            _top_s = str(_top if _top else _tid)
            early_acc_to_subkey[_acc] = _sub_s
            early_acc_to_toplevelkey[_acc] = _top_s
            _acc_nov = re.sub(r"\.\d+$", "", _acc)
            early_acc_to_subkey[_acc_nov] = _sub_s
            early_acc_to_toplevelkey[_acc_nov] = _top_s
        print(f"[LCA] built early rollup maps: {len(early_acc_to_subkey)} subkey, "
              f"{len(early_acc_to_toplevelkey)} toplevelkey entries "
              f"(rank='{args.rank}', subrank='{_early_subrank}')")

    if args.minhash_weight > 0:
        if args.comparisons and os.path.exists(args.comparisons):
            # if ends with csv
            if args.comparisons.endswith('.csv'):
                comparison_df = pd.read_csv(args.comparisons, sep=',')
            elif args.comparisons.endswith('.tsv'):
                comparison_df = pd.read_csv(args.comparisons, sep='\t')
            else:
                comparison_df = pd.read_excel(args.comparisons)
            # remove the "Total" row if it exists
            comparison_df = comparison_df[comparison_df['Reference'] != 'Total']
        else:
            print("Generating conflict regions info")
            if not args.output_dir:
                args.output_dir = os.path.dirname(args.output)
            alignments_to_remove, comparison_df = determine_conflicts(
                output_dir = args.output_dir,
                input_bam = args.input,
                min_threshold = args.min_threshold,
                fasta_files = fastas if args.fasta else [],
                use_variance = args.use_variance,
                sigfile = args.sigfile,
                bedfile = args.bedgraph,
                scaled = args.scaled,
                kmer_size = args.kmer_size,
                FAST_MODE=args.fast,
                filtered_bam_create=args.filtered_bam,
                sensitive=args.sensitive,
                cpu_count=args.cpu_count,
                jump_threshold = args.jump_threshold,
                gap_allowance=args.gap_allowance,
                compare_to_reference_windows=args.compare_references,
                window_size=args.window_size,
                step_size=args.step_size,
                accession_to_taxid=early_acc_to_taxid if early_acc_to_taxid else None,
                taxid_to_name=early_taxid_to_desc if early_taxid_to_desc else None,
                accession_to_subkey=early_acc_to_subkey if early_acc_to_subkey else None,
                accession_to_toplevelkey=early_acc_to_toplevelkey if early_acc_to_toplevelkey else None,
                taxid_removal_stats=args.taxid_removal_stats,
                dominance_protect_ratio=args.dominance_protect_ratio,
                read_quality_filter=(None if getattr(args, 'premapq_group_reads', False)
                                     else _make_group_read_filter(args)),
            )
            # ── Skip-removal-for-scoring mode ────────────────────────────────
            # conflict detection + breadth-change stats are always computed and
            # written to disk (removal_stats.xlsx, cluster_dominance.json, etc.).
            # When --skip_read_removal_scoring is set we simply discard the
            # removal dict so that count_reference_hits uses every read for
            # numreads / coverage / gini, giving a clean baseline for comparison.
            if getattr(args, 'skip_read_removal_scoring', False) or getattr(args, 'no_read_removal', False):
                _flag = 'no_read_removal' if getattr(args, 'no_read_removal', False) else 'skip_read_removal_scoring'
                print(
                    f"[{_flag}] Conflict removal computed but NOT applied "
                    "to scoring reads.  All original reads will be used for coverage, "
                    "Gini, numreads, and TASS-score inputs."
                )
                alignments_to_remove = defaultdict(set)
            # import the file args.output_dir/region_comparisons.csv
        if args.failed_reads:
            alignments_to_remove = defaultdict(set)
            with open(args.failed_reads, 'r') as f:
                for line in f:
                    lines = line.strip().split("\t")
                    ref, read_id = lines
                    alignments_to_remove[ref].add((read_id))
                f.close()
    if args.only_filter:
        print(f"Only filtering, exiting...")
        return

    if args.config:
        import yaml
        with open(args.config, "r") as file:
            cfig = yaml.safe_load(file)
        file.close()
    # Index comparison_df by Reference (required downstream) and read lengths from
    # comparison_df or BAM header (never re-decompress/parse FASTAs with SeqIO).
    orgn_lengths = dict()
    if comparison_df is not None and not comparison_df.empty and "Reference Length" in comparison_df.columns:
        print("Using comparison file to get reference lengths")
        comparison_df.set_index('Reference', inplace=True)
        orgn_lengths = comparison_df['Reference Length'].to_dict()
    else:
        print("Getting reference lengths from BAM header")
        with pysam.AlignmentFile(inputfile, "rb") as bam_file:
            orgn_lengths = dict(zip(bam_file.header.references, bam_file.lengths))
    print(len(orgn_lengths), ": total references found")
    dmnd = defaultdict()
    if args.diamond:
        # read in diamond file as dataframe
        with open(args.diamond, 'r') as f:
            # use csv reader
            reader = csv.reader(f, delimiter="\t")
            next(reader)
            for line in reader:
                if len(line) > 0:
                    try:
                        dmnd[line[0]] = dict(
                            contigs= line[1],
                            cds = int(line[2]),
                            identity= float(line[3])/100,
                            lengthmedian = line[4],
                            mismatchedmedian= line[5],
                            medianevalue= line[6],
                        )
                    except Exception as e:
                        print(f"Error in: {e}")
                i+=1
    _region_mask = None
    if getattr(args, 'mask_bed', None) or getattr(args, 'mask_exclude_bed', None):
        from mask_regions import RegionMask
        if not getattr(args, 'mask_bed', None) and args.mask_mode == 'target':
            print("[mask] WARNING: --mask_mode target without --mask_bed targets; "
                  "falling back to exclude mode with --mask_exclude_bed", file=sys.stderr)
            args.mask_mode = 'exclude'
        _region_mask = RegionMask(
            args.mask_bed or [],
            exclude_paths=args.mask_exclude_bed or [],
            mode=args.mask_mode,
            read_overlap=args.mask_read_overlap,
            untargeted=args.mask_untargeted,
            pad=args.mask_pad,
            min_region=args.mask_min_region,
        )
        _d = _region_mask.describe()
        print(f"[mask] mode={_d['mode']} intervals={_d['bed_intervals']} on {_d['bed_sequences']} "
              f"sequences ({_d['bed_bp']:,} bp); read_overlap={_d['read_overlap']}"
              + (f"; untargeted={_d['untargeted']}" if _d['untargeted'] else ""))
    print("Counting reference hits from BAM file…")
    reference_hits, _, total_reads = count_reference_hits(
        inputfile,
        alignments_to_remove=alignments_to_remove,
        args=args,
        mask=_region_mask,
    )
    _reference_db = describe_reference_db(inputfile, args.fasta)
    _mask_summary = None
    if _region_mask is not None:
        _mask_summary = _region_mask.describe()
        _m_refs = [r for r in reference_hits if _region_mask.build(r, int(reference_hits[r].get('length_full', 0) or 0)) is not None]
        _mask_summary.update({
            "references_in_bam": len(reference_hits),
            "references_masked": len(_m_refs),
            "masked_bp": int(sum(int(reference_hits[r].get('masked_bp', 0) or 0) for r in _m_refs)),
            "kept_bp": int(sum(int(reference_hits[r].get('length', 0) or 0) for r in reference_hits)),
            "reads_considered": int(sum(int(h.get('mask_reads_total', 0) or 0) for h in reference_hits.values())),
            "reads_masked": int(sum(int(h.get('mask_reads_masked', 0) or 0) for h in reference_hits.values())),
            "penalty_power": float(args.mask_penalty_power or 0.0),
        })
        if _region_mask.mode == "exclude" and not _m_refs:
            print("[mask] WARNING: no BAM reference matched any BED sequence name — scoring is unmasked. "
                  "Check that BED column 1 uses the same accessions as the BAM header.")
        print(f"[mask] {len(_m_refs)}/{len(reference_hits)} references affected; "
              f"{_mask_summary['masked_bp']:,} bp masked; "
              f"{_mask_summary['reads_masked']:,}/{_mask_summary['reads_considered']:,} reads removed")
        # "applied" = the mask actually changed what was scored for this sample;
        # the report keys its notices off this rather than off "enabled".
        _mask_summary["applied"] = bool(_m_refs) and (
            _mask_summary["masked_bp"] > 0 or _mask_summary["reads_masked"] > 0)
        if getattr(args, 'mask_write_bam', None):
            _k, _d = write_masked_bam(inputfile, args.mask_write_bam, _region_mask)
            _mask_summary["masked_bam"] = os.path.basename(args.mask_write_bam)
            _mask_summary["masked_bam_alignments_kept"] = _k
            _mask_summary["masked_bam_alignments_dropped"] = _d
            print(f"[mask] wrote {args.mask_write_bam}: {_k:,} alignments kept, {_d:,} dropped")
    # exit()

    mmbert_dict = dict()
    if args.microbert:
        print("Loading MicroBERT data from", args.microbert)
        # import the tsv as a dictionary
        mmbert = pd.read_csv(args.microbert, sep='\t', header=0)
        cols = set(mmbert.columns)
        if 'accession' in cols:
            # Per-accession profile (preferred): keyed by reference accession so the
            # probability attaches to the DETECTED organism via its accession(s),
            # rather than the model's predicted-taxid namespace.
            mmbert['accession'] = mmbert['accession'].astype(str)
            mmbert_dict = mmbert.set_index('accession').to_dict('index')
        elif 'taxid' in cols:
            # Legacy rank×taxid profile: keyed by the model's predicted taxid.
            mmbert['taxid'] = mmbert['taxid'].astype(str)
            mmbert_dict = mmbert.set_index('taxid').T.to_dict()
        else:
            print("WARNING: MicroBERT file has neither 'accession' nor 'taxid' column; "
                  "skipping MicroBERT annotation.", file=sys.stderr)

    # taxdump/taxdump_names were already loaded early (before determine_conflicts)
    # for the LCA rollup maps; only load here if that early load was skipped.
    if not taxdump and args.taxdump and os.path.exists(os.path.join(args.taxdump, "nodes.dmp")):
        print("Loading taxdump from", args.taxdump)
        taxdump = load_taxdump(os.path.join(args.taxdump, "nodes.dmp"))
    if not taxdump_names and args.taxdump and os.path.exists(os.path.join(args.taxdump, "names.dmp")):
        print("Loading taxdump names from", args.taxdump)
        taxdump_names = load_names(os.path.join(args.taxdump, "names.dmp"))

    # When the matchfile lacks a name/description column (e.g. only
    # accession + taxid), taxid_to_desc entries will be empty strings.
    # Back-fill from taxdump/names.dmp so downstream code has real
    # organism names even for minimal 2-column matchfiles.
    if taxdump_names and early_taxid_to_desc:
        print("Backfilling taxid→description from taxdump names.dmp for taxa missing descriptions in the matchfile…")
        for _tid, _desc in early_taxid_to_desc.items():
            if not _desc and _tid in taxdump_names:
                early_taxid_to_desc[_tid] = taxdump_names[_tid]
    # Also fill in any taxids from early_acc_to_taxid that aren't in
    # early_taxid_to_desc at all (shouldn't happen, but defensive).
    if taxdump_names and early_acc_to_taxid:
        print("Backfilling taxid→description for taxids from early accession→taxid map that are missing from the early taxid→desc map…")
        for _acc, _tid in early_acc_to_taxid.items():
            if _tid not in early_taxid_to_desc and _tid in taxdump_names:
                early_taxid_to_desc[_tid] = taxdump_names[_tid]

    pathogens = import_pathogens(pathogenfile)

    # Build taxid→preferred-name lookup from the pathogen annotation sheet.
    # This supersedes matchfile and taxdump names everywhere they are set,
    # so curated labels (e.g. "SARS-CoV-2", "RSV-B") take precedence over
    # generic NCBI assembly names.  Entries are keyed by string taxid.
    _pathogen_name_by_taxid = {}
    for _pk, _pe in (pathogens or {}).items():
        _pt = str(_pe.get('taxid', '') or '').strip()
        _pn = (_pe.get('name', '') or '').strip()
        if _pt and _pn:
            _pathogen_name_by_taxid[_pt] = _pn
    if _pathogen_name_by_taxid:
        print(f"Pathogen-sheet preferred names loaded for {len(_pathogen_name_by_taxid)} taxid(s)")

    # taxid -> name from --custom_accession_map (the matchfile's Custom_Name
    # column, written by append_taxid.py). These are user-authoritative: they
    # replace the taxdump / pathogen-sheet name for that taxid everywhere in the
    # report, and they let made-up taxids that are absent from names.dmp be named.
    _custom_name_by_taxid = {}
    if args.match and os.path.exists(matcher):
        print("Processing matchfile to enrich reference hits with taxid and description information…")
        accindex = args.accessioncol
        nameindex = args.namecol
        taxcol = args.taxcol
        orgindex = args.orgcol

        # Map unversioned accession -> canonical BAM reference accession so
        # mapfiles that omit version suffixes (e.g., .1) still match.
        _ref_by_unversioned = {}
        for _ref_acc in reference_hits.keys():
            _ref_unv = re.sub(r"\.\d+$", "", str(_ref_acc))
            _ref_by_unversioned[_ref_unv] = _ref_acc

        with open(matcher, "r") as f:
            _sample = f.read(8192)
            f.seek(0)
            _delim = '\t' if _sample.count('\t') >= _sample.count(',') else ','
            _reader = csv.reader(f, delimiter=_delim)

            # ── Header auto-detection ────────────────────────────────
            # Recognised header synonyms (all lowercased).
            _ACC_HDRS = {"acc", "accession", "accession_version", "refseq",
                         "accession.version", "ref"}
            _TAX_HDRS = {"taxid", "tax_id", "mapped_value", "staxids",
                         "taxon_id", "ncbi_taxid", "species_taxid"}
            _NAME_HDRS = {"name", "description", "desc", "seqname",
                          "sequence_name", "refseq_name"}
            _ORG_HDRS  = {"organism", "org", "species", "scientific_name",
                          "organism_name"}
            _CUSTOM_HDRS = {"custom_name"}
            customindex = None

            _skip_header = False
            _ncols = None

            for i, splitline in enumerate(_reader):
                # First row: try to auto-detect columns from header
                if i == 0 and splitline:
                    _ncols = len(splitline)
                    _hdr_lower = [c.strip().lower() for c in splitline]

                    # Check if this looks like a header row
                    _is_header = any(
                        h in (_ACC_HDRS | _TAX_HDRS | _NAME_HDRS | _ORG_HDRS)
                        for h in _hdr_lower
                    )

                    if _is_header:
                        _skip_header = True
                        # Auto-detect column indices from header names
                        for _ci, _h in enumerate(_hdr_lower):
                            if _h in _ACC_HDRS:
                                accindex = _ci
                            elif _h in _TAX_HDRS:
                                taxcol = _ci
                            elif _h in _NAME_HDRS:
                                nameindex = _ci
                            elif _h in _ORG_HDRS:
                                orgindex = _ci
                            elif _h in _CUSTOM_HDRS:
                                customindex = _ci
                        print(f"Matchfile header detected ({_ncols} columns): "
                              f"acc={accindex}, taxid={taxcol}, "
                              f"name={nameindex}, org={orgindex}")
                        continue

                if not splitline or len(splitline) <= accindex or accindex < 0:
                    continue
                # Track column count from first data row if header wasn't present
                if _ncols is None:
                    _ncols = len(splitline)

                accession = splitline[accindex].strip() or None
                taxid     = splitline[taxcol].strip() if len(splitline) > taxcol else None
                name      = splitline[nameindex].strip() if len(splitline) > nameindex else None
                organism = splitline[orgindex].strip() if len(splitline) > orgindex else None
                custom_name = (
                    splitline[customindex].strip()
                    if customindex is not None and len(splitline) > customindex
                    else None
                )
                if not accession:
                    continue
                if custom_name and taxid:
                    _custom_name_by_taxid[str(taxid)] = custom_name

                accession = str(accession)
                accession_unv = re.sub(r"\.\d+$", "", accession)
                target_accession = accession
                if target_accession not in reference_hits:
                    target_accession = _ref_by_unversioned.get(accession_unv)
                if not target_accession:
                    continue

                # Optional: only fill taxid if it exists and if this accession is already in reference_hits
                if target_accession in reference_hits:
                    if taxid and not reference_hits[target_accession].get("taxid"):
                        reference_hits[target_accession]["taxid"] = taxid

                    # If org/name columns are empty or missing, prefer a taxdump
                    # scientific name over accession fallback when taxid is known.
                    _resolved_taxid = taxid or reference_hits[target_accession].get("taxid")
                    _taxdump_name = (
                        taxdump_names.get(str(_resolved_taxid))
                        if _resolved_taxid and taxdump_names
                        else None
                    )

                    # Store the raw description from the mapfile BEFORE
                    # overwriting 'name' with the cleaner organism column.
                    # The description often contains "plasmid pXXX" which
                    # we need for plasmid tagging downstream.
                    if name:
                        reference_hits[target_accession]["description"] = name
                    if organism:
                        reference_hits[target_accession]["name"] = organism
                    elif name:
                        reference_hits[target_accession]["name"] = name
                    elif _taxdump_name:
                        reference_hits[target_accession]["name"] = _taxdump_name
                    if custom_name:
                        reference_hits[target_accession]["name"] = custom_name
        f.close()

    # ── --custom_accession_map names win over taxdump + pathogen sheet ───
    # Injecting them into both lookups means every later name resolution
    # (name, toplevelname, subkeyname, organism, lineage leaf) uses them, and
    # a made-up taxid no longer raises KeyError on taxdump_names[taxid].
    if _custom_name_by_taxid:
        for _ctid, _cname in _custom_name_by_taxid.items():
            if taxdump_names is not None:
                taxdump_names[_ctid] = _cname
            _pathogen_name_by_taxid[_ctid] = _cname
            early_taxid_to_desc[_ctid] = _cname
            if taxdump and _ctid not in taxdump:
                print(f"[custom_map] taxid {_ctid} ('{_cname}') is not in nodes.dmp; "
                      f"it will be reported on its own with no lineage.")
        print(f"[custom_map] custom names applied for {len(_custom_name_by_taxid)} taxid(s): "
              + ", ".join(f"{k}={v}" for k, v in _custom_name_by_taxid.items()))

    # ── Resolve missing names from taxdump/names.dmp ─────────────────────
    # When the matchfile has only accession + taxid (no name/org columns),
    # entries may still have name == accession.  Resolve them from
    # taxdump_names so downstream JSON has real organism names.
    if taxdump_names:
        print("Resolving missing organism names from taxdump names.dmp for entries with taxids but no names in the matchfile…")
        _resolved_count = 0
        for _acc, _hit in reference_hits.items():
            _cur_name = _hit.get('name', _acc)
            _tid = _hit.get('taxid')
            # If the name is still just the accession (never overwritten),
            # look it up from names.dmp via the taxid.
            if _tid and (_cur_name == _acc or not _cur_name):
                _sci_name = taxdump_names.get(str(_tid))
                if _sci_name:
                    _hit['name'] = _sci_name
                    _resolved_count += 1
        if _resolved_count:
            print(f"Resolved {_resolved_count} organism names from names.dmp (matchfile had no name/org columns)")

    # ── Pathogen-sheet name supersedes matchfile/taxdump name when taxid matches ──
    # The pathogens annotation sheet often carries more specific names
    # (e.g. "human respiratory syncytial virus (B)" vs the NCBI assembly-level
    # name "human respiratory syncytial virus").  When a reference_hit's taxid
    # is present in the pathogen sheet, use that name instead so the report
    # reflects the curated pathogen label rather than the generic mapping name.
    # Fallback order is unchanged for taxids NOT in the pathogen sheet.
    if pathogens:
        _pathogen_name_count = 0
        for _acc, _hit in reference_hits.items():
            _tid = str(_hit.get('taxid', '') or '')
            if not _tid:
                continue
            if _tid in _custom_name_by_taxid:
                continue
            _pentry = pathogens.get(_tid)
            if _pentry and _pentry.get('name'):
                _old = _hit.get('name', '')
                _new = _pentry['name']
                if _old != _new:
                    _hit['name'] = _new
                    _pathogen_name_count += 1
        if _pathogen_name_count:
            print(f"Pathogen-sheet name superseded matchfile/taxdump name for "
                  f"{_pathogen_name_count} accession(s)")

    # ── Exclude accessions whose description matches --exclude_descriptions ──
    # Patterns are compiled as regex and matched case-insensitively against
    # the 'description' (or fallback 'name') field populated from the matchfile.
    if args.exclude_descriptions:
        _exclude_patterns = [re.compile(p, re.IGNORECASE) for p in args.exclude_descriptions]
        _excluded_accs = []
        _excluded_reads = 0
        for acc, hit in list(reference_hits.items()):
            _desc = hit.get('description', '') or hit.get('name', '') or ''
            for _pat in _exclude_patterns:
                if _pat.search(_desc):
                    _excluded_accs.append(acc)
                    _excluded_reads += hit.get('numreads', 0)
                    break
        for acc in _excluded_accs:
            del reference_hits[acc]
        if _excluded_accs:
            print(f"--exclude_descriptions: removed {len(_excluded_accs)} accessions "
                  f"({_excluded_reads} reads) matching {len(_exclude_patterns)} pattern(s)")

    # ── Tag plasmid accessions from the description field ──────────────────
    # Use 'description' (raw mapfile name column) which preserves strings
    # like "E. coli ETEC H10407 plasmid p666, complete sequence".
    # Fall back to 'name' if description wasn't populated.
    _plasmid_count = 0
    for acc, hit in reference_hits.items():
        _desc = (hit.get('description', '') or hit.get('name', '') or '').lower()
        hit['is_plasmid'] = 'plasmid' in _desc
        if hit['is_plasmid']:
            _plasmid_count += 1
    if _plasmid_count:
        print(f"Tagged {_plasmid_count} accessions as plasmid")

    subrank = args.subrank

    if not subrank or subrank.lower() == "none" or subrank.lower() == "strain":
        subrank = None

    # get the ranks for taxid: 198214
    acc_to_parent = dict()
    if args.rank:
        print(f"Resolving taxonomic ranks from taxdump for rank '{args.rank}' (subrank '{subrank}')…")
        wanted_rank = args.rank  # for example:  species
        for acc, hit in reference_hits.items():
            taxid = hit.get("taxid")
            if not taxid:
                hit['key'] = acc
                hit["toplevelkey"] = acc
                hit["toplevelname"] = hit.get('name', acc)
                hit['strainname'] = hit.get('name', acc)
                continue
            top = taxid_to_rank(taxid, taxdump, wanted_rank )
            subrank_value = taxid_to_rank(taxid, taxdump, subrank) if subrank else taxid
            acc_to_parent[acc] = taxid
            hit['subkey'] = subrank_value
            hit['subkeyname'] =taxdump_names.get(subrank_value, hit.get('name', ''))
            hit['key'] = taxid
            hit["toplevelkey"] = top if top else taxid  # fallback to itself if rank not found
            hit["rank"] = wanted_rank  # optional: record what you tried
            hit['strainname'] = hit.get('name', '')
            hit['name'] = _pathogen_name_by_taxid.get(str(taxid), taxdump_names.get(taxid, hit.get('name', '')))
            hit["toplevelname"] = _pathogen_name_by_taxid.get(str(top), taxdump_names.get(top, hit.get("name", "")))
    else:
        for acc, hit in reference_hits.items():
            taxid = hit.get("taxid")
            if taxid:
                hit["toplevelkey"] = taxid
                acc_to_parent[acc] = taxid
                hit['key'] = taxid
                hit['subkey'] = taxid
                hit['subkeyname'] = hit.get('name', '')
            else:
                hit["toplevelkey"] = acc
                acc_to_parent[acc] = acc
                hit['key'] = acc
                hit['subkey'] = acc
                hit['subkeyname'] = hit.get('name', '')
            hit['strainname'] = hit.get('name', '')
            _top_key_str = str(hit['key']) if hit.get('key') else ''
            hit["toplevelname"] = _pathogen_name_by_taxid.get(_top_key_str, taxdump_names.get(hit['key'], hit.get("name", "")))

    # Build per-accession mappings for optimization and metrics at different granularities.
    acc_to_key = {}
    acc_to_subkey = {}
    acc_to_toplevelkey = {}
    for acc, hit in reference_hits.items():
        acc_to_key[acc] = str(hit.get("key", acc))
        acc_to_subkey[acc] = str(hit.get("subkey", acc))
        acc_to_toplevelkey[acc] = str(hit.get("toplevelkey", acc))
        acc_sub = re.sub(r"\.\d+$", "", acc)
        acc_to_key[acc_sub] = str(hit.get("key", acc))
        acc_to_subkey[acc_sub] = str(hit.get("subkey", acc))
        acc_to_toplevelkey[acc_sub] = str(hit.get("toplevelkey", acc))
    # ── Rescue penalty inputs (--rescue_penalty_strength) ────────────────────
    # A rescued read is a tie between references. When the tie is with an organism
    # of ANOTHER species that has more uniquely placed reads than this one, the read
    # is evidence for that relative's cluster rather than for this organism: count it
    # as "lost" (numreads_rescued_xsp; numreads_rescued_xgen for another genus).
    # Ties inside a species never count, so near-identical strains are not penalised.
    if RESCUE_PARTNERS:
        _uniq_sp, _uniq_gen = defaultdict(float), defaultdict(float)
        for _acc, _hit in reference_hits.items():
            _u = float(_hit.get('numreads_unique', 0) or 0)
            _uniq_sp[acc_to_subkey.get(_acc, _acc)] += _u
            _uniq_gen[acc_to_toplevelkey.get(_acc, _acc)] += _u
        _n_xsp = _n_xgen = 0
        for _acc, _sets in RESCUE_PARTNERS.items():
            if _acc not in reference_hits:
                continue
            _sk, _tk = acc_to_subkey.get(_acc, _acc), acc_to_toplevelkey.get(_acc, _acc)
            _xsp = _xgen = 0
            for _partners, _n in _sets.items():
                _psk = {acc_to_subkey.get(_p, _p) for _p in _partners} - {_sk}
                _ptk = {acc_to_toplevelkey.get(_p, _p) for _p in _partners} - {_tk}
                if any(_uniq_sp.get(_o, 0.0) > _uniq_sp.get(_sk, 0.0) for _o in _psk):
                    _xsp += _n
                if any(_uniq_gen.get(_o, 0.0) > _uniq_gen.get(_tk, 0.0) for _o in _ptk):
                    _xgen += _n
            reference_hits[_acc]['numreads_rescued_xsp'] = _xsp
            reference_hits[_acc]['numreads_rescued_xgen'] = _xgen
            _n_xsp += _xsp
            _n_xgen += _xgen
        print(f"[rescue] reads tied with a better-supported organism: {_n_xsp} of another species, "
              f"{_n_xgen} of another genus (penalty strength {args.rescue_penalty_strength}, "
              f"from {args.rescue_penalty_start:.0%} of an organism's reads)")
    species_to_all_accs = defaultdict(set)
    all_readscounts = [x['numreads'] for x in reference_hits.values()]
    aligned_reads_total = sum(all_readscounts)
    total_reads = aligned_reads_total
    print(f"Total aligned reads: {aligned_reads_total}")
    # variance_reads = calculate_var(all_readscounts)
    # print(f"\n\tVariance of reads: {variance_reads}")
    if args.sampletype:
        sampletype = body_site_map(args.sampletype.lower())
        # Also check via body_site_normalization for richer sterile detection
        normalized_sampletype = normalize_body_site(args.sampletype.lower())
        if normalized_sampletype == "sterile" and sampletype != "sterile":
            sampletype = "sterile"
            print(f"  Body site normalization detected sterile site from '{args.sampletype}'")
    else:
        sampletype = "Unknown"
    if sampletype == "sterile":
        # set ALL pathogens in pathogens dict to pathogenic
        for k, v in pathogens.items():
            # if v['callclass'] == "commensal":
            v['callclass'] = "primary (sterile)"

    if args.hmp:
        if sampletype == "Unknown":
            body_sites = []
        else:
            body_sites = [sampletype]
        dists, _ = import_distributions(
            args.hmp,
            "tax_id",
            body_sites
        )
    else:
        dists = {}

    # ── Aggregate comparison_df to subkey (species) level for minhash scoring ──
    # The raw comparison_df is per-accession (contig), but minhash reduction
    # should reflect the species-level conflict picture: sum reads, weighted-avg
    # breadth ratios, so that a species with many contigs gets one composite score.
    subkey_comparison_df = pd.DataFrame()
    if comparison_df is not None and not comparison_df.empty:
        print("Aggregating comparison_df to subkey level for minhash scoring…")
        _cdf = comparison_df.copy()
        _cdf['subkey'] = _cdf.index.map(lambda a: acc_to_subkey.get(a, a))
        # Weighted aggregation: weight by Total Reads per accession
        _numeric_cols = [c for c in ['Total Reads', 'Pass Filtered Reads', 'Δ All',
                         'Reference Length',
                         # LCA-aware (species) columns from determine_conflicts:
                         'Covered BP Original', 'Covered BP Subkey',
                         'Pass Filtered Reads Subkey'] if c in _cdf.columns]
        _wavg_cols = ['Δ All%', 'Δ^-1 Breadth', 'Breadth Original', 'Breadth New']
        # Force all numeric columns to numeric dtype (some may arrive as strings)
        for _nc in _numeric_cols + _wavg_cols:
            if _nc in _cdf.columns:
                _cdf[_nc] = pd.to_numeric(_cdf[_nc], errors='coerce').fillna(0)
        _grouped = _cdf.groupby('subkey')
        _sums = _grouped[_numeric_cols].sum()
        # Read-weighted averages for ratio/percentage columns
        _wavg_parts = {}
        for col in _wavg_cols:
            if col in _cdf.columns:
                _cdf[f'_w_{col}'] = _cdf[col] * _cdf['Total Reads']
                _wavg_parts[col] = _grouped[f'_w_{col}'].sum() / _sums['Total Reads'].replace(0, 1)
        _wavg_df = pd.DataFrame(_wavg_parts)
        subkey_comparison_df = pd.concat([_sums, _wavg_df], axis=1)

        # ── LCA-aware (species) breadth + retention via UNION across members ──
        # The user's scenario: 3 near-identical Salmonella strains share reads;
        # strain-level removal cannibalises each strain's coverage. At the SPECIES
        # level those intra-species reads are NOT conflicts, so we measure species
        # breadth as the UNION of member coverage (Σ covered_bp ÷ Σ length) under
        # species-LCA removal, and read_retention as Σ pass_filtered_subkey ÷ Σ total.
        # These OVERRIDE the strain-derived Δ^-1 Breadth / Breadth New so the
        # species minhash reflects cross-species separability, not intra-strain
        # competition.
        if 'Covered BP Subkey' in _sums.columns and 'Reference Length' in _sums.columns:
            _len = _sums['Reference Length'].replace(0, 1)
            _union_breadth_new = 100.0 * _sums['Covered BP Subkey'] / _len
            _union_breadth_old = 100.0 * _sums['Covered BP Original'] / _len
            subkey_comparison_df['Breadth Original'] = _union_breadth_old
            subkey_comparison_df['Breadth New'] = _union_breadth_new
            subkey_comparison_df['Δ^-1 Breadth'] = (
                _sums['Covered BP Subkey'] /
                _sums['Covered BP Original'].replace(0, 1)
            ).clip(upper=1.0)
        if 'Pass Filtered Reads Subkey' in _sums.columns:
            # Species read_retention = reads surviving species-LCA removal ÷ total.
            subkey_comparison_df['Pass Filtered Reads'] = _sums['Pass Filtered Reads Subkey']
            subkey_comparison_df['Δ All'] = (
                _sums['Total Reads'] - _sums['Pass Filtered Reads Subkey']
            )
        print(f"Aggregated comparison_df: {len(comparison_df)} accessions → {len(subkey_comparison_df)} subkeys")

    # ── Build cross-genus conflict clusters from shared_windows_report.csv ──
    # The standard minhash winner/loser logic groups organisms by toplevelkey
    # (genus).  Highly similar organisms from different genera — e.g. E. coli
    # (Escherichia) and Shigella — compete for the same reads but land in
    # separate genus buckets and are scored as independent solos.  This causes
    # the true winner to receive less boost than it deserves and the true loser
    # to go unpenalised at the cross-genus level.
    #
    # If shared_windows_report.csv exists in the output dir, we use its pairwise
    # window-match data to build a union-find conflict graph.  Every accession
    # that shares ≥1 window with another (across any genus) is assigned a shared
    # conflict_cluster_id.  This ID supersedes toplevelkey in the parent_buckets
    # computation inside calculate_normalized_groups, so cross-genus competitors
    # are grouped together for the winner/loser minhash adjustment.
    #
    # When FASTA files are not provided the shared_windows_report.csv will be
    # absent or empty; in that case the fallback toplevelkey grouping applies.
    _acc_to_conflict_cluster: dict = {}
    _sw_cluster_dominance: dict = {}
    _output_dir_for_sw = args.output_dir if args.output_dir else os.path.dirname(args.output)
    _sw_report_path = os.path.join(_output_dir_for_sw, "shared_windows_report.csv")
    if (
        not (os.path.exists(_sw_report_path) and os.path.getsize(_sw_report_path) > 0)
        and getattr(args, "sigfile", None)
        and os.path.basename(args.sigfile) == "shared_windows_report.csv"
        and os.path.exists(args.sigfile)
    ):
        _sw_report_path = args.sigfile
    if os.path.exists(_sw_report_path) and os.path.getsize(_sw_report_path) > 0:
        try:
            with open(_sw_report_path, newline="") as _sw_fh:
                _sw_reader = csv.DictReader(_sw_fh)
                _sw_cols = set(_sw_reader.fieldnames or [])
                if "query_contig" in _sw_cols and "match_contig" in _sw_cols:
                    # Build union-find across (query_contig, match_contig) pairs
                    # and per-accession dominance counts in a single streaming pass.
                    _uf_parent: dict = {}

                    def _uf_find(x):
                        while _uf_parent.get(x, x) != x:
                            _uf_parent[x] = _uf_parent.get(_uf_parent[x], _uf_parent[x])
                            x = _uf_parent[x]
                        return x

                    def _uf_union(a, b):
                        ra, rb = _uf_find(a), _uf_find(b)
                        if ra != rb:
                            _uf_parent[ra] = rb

                    _all_accs_in_sw = set()
                    _sw_partner_count: dict = defaultdict(set)
                    _sw_region_count: dict = defaultdict(int)
                    _has_sw_rows = False
                    for _swr in _sw_reader:
                        _has_sw_rows = True
                        _qa_raw = _swr.get("query_contig")
                        _mb_raw = _swr.get("match_contig")
                        if _qa_raw is not None:
                            _all_accs_in_sw.add(str(_qa_raw))
                        if _mb_raw is not None:
                            _all_accs_in_sw.add(str(_mb_raw))
                        _qa = (_qa_raw or "").strip()
                        _mb = (_mb_raw or "").strip()
                        if _qa and _mb and _qa != _mb:
                            _uf_union(_qa, _mb)
                            _sw_partner_count[_qa].add(_mb)
                            _sw_partner_count[_mb].add(_qa)
                            _sw_region_count[_qa] += 1
                            _sw_region_count[_mb] += 1

                    if _has_sw_rows:
                        for _acc in _all_accs_in_sw:
                            _acc_to_conflict_cluster[_acc] = f"conflict_cluster_{_uf_find(_acc)}"

                        _n_clusters = len(set(_acc_to_conflict_cluster.values()))
                        print(f"Loaded shared_windows_report.csv: {len(_all_accs_in_sw)} accessions "
                              f"→ {_n_clusters} cross-genus conflict clusters")

                        _sw_cluster_dominance = {
                            _acc: {
                                "n_shared_regions": _sw_region_count.get(_acc, 0),
                                "n_cluster_partners": len(_sw_partner_count.get(_acc, set())),
                                "cluster_removal_frac": 0.0,
                            }
                            for _acc in _all_accs_in_sw
                        }
        except Exception as _sw_err:
            print(f"Warning: could not load shared_windows_report.csv for conflict clustering: {_sw_err}")

    # Annotate each reference_hit with its conflict_cluster_id (if any)
    _clustered_count = 0
    for _acc, _data in reference_hits.items():
        _cid = _acc_to_conflict_cluster.get(_acc)
        if _cid:
            _data["conflict_cluster_id"] = _cid
            _clustered_count += 1
    if _clustered_count:
        print(f"Annotated {_clustered_count} accessions with cross-genus conflict_cluster_id")

    # ── Load cluster_dominance.json for minhash penalty scaling ────────────
    # Written by finalize_proportional_removal when compare_to_reference_windows
    # is False.  Contains per-accession stats: n_shared_regions,
    # n_cluster_partners, cluster_removal_frac.
    _cluster_dominance: dict = {}
    _cd_path = os.path.join(_output_dir_for_sw, "cluster_dominance.json")
    if os.path.exists(_cd_path):
        try:
            import json as _json_cd
            with open(_cd_path) as _cd_fh:
                _cluster_dominance = _json_cd.load(_cd_fh)
            print(f"Loaded cluster_dominance.json: {len(_cluster_dominance)} accessions")
        except Exception as _cd_err:
            print(f"Warning: could not load cluster_dominance.json: {_cd_err}")

    for acc, data in reference_hits.items():
        if not data.get('organism'):
            # try to get organism from taxdump names
            taxid = data.get('taxid')
            if taxid and taxid in taxdump_names:
                data['organism'] = _pathogen_name_by_taxid.get(str(taxid), taxdump_names[taxid])
            else:
                taxid_str = str(taxid) if taxid else ''
                data['organism'] = _pathogen_name_by_taxid.get(taxid_str, data.get('name', acc))
        # Annotate with cluster dominance stats.
        # Prefer cluster_dominance.json (from False path — has removal_frac),
        # fall back to shared_windows-derived counts (from True path).
        if acc in _cluster_dominance:
            data["cluster_dominance"] = _cluster_dominance[acc]
        elif acc in _sw_cluster_dominance:
            # The shared-windows-derived dominance dict omits mean_conflict_mapq
            # and hardcodes cluster_removal_frac=0.0.  Downstream in
            # optimize_weights the dominant-organism gate floor is
            #   gate_floor = (1 - removal_frac) * (mean_conflict_mapq/60) * 0.70
            # so a missing mean_conflict_mapq silently forces gate_floor=0 and
            # the floor that protects a clear cluster winner never activates.
            # Inject this reference's mean MAPQ (already computed in
            # count_reference_hits) so the floor works on the True path too.
            _sw_cd = dict(_sw_cluster_dominance[acc])
            try:
                _sw_mapq = float(data.get("meanmapq", 0.0) or 0.0)
            except (TypeError, ValueError):
                _sw_mapq = 0.0
            _sw_cd.setdefault("mean_conflict_mapq", _sw_mapq)
            data["cluster_dominance"] = _sw_cd
        top = data.get('key')
        species_to_all_accs[top].add(acc)
        data = compute_scores_per(
            data = data,
            reward_factor = args.reward_factor,
            dispersion_factor = args.dispersion_factor,
            alpha = args.alpha,
            comparison_df = subkey_comparison_df,
            fallback_top = top,
            total_reads = total_reads,
            mapq_breadth_power = args.mapq_breadth_power,
            breadth_midpoint = args.breadth_midpoint,
            breadth_steepness = args.breadth_steepness,
            abundance_rpm_midpoint = args.abundance_rpm_midpoint,
            abundance_rpm_steepness = args.abundance_rpm_steepness,
        )
    strain_summary = calculate_normalized_groups(
        hits=reference_hits,
        group_field="key",
        reads_key="numreads",
        mapq_breadth_power=args.mapq_breadth_power,
        mapq_gini_power=args.mapq_gini_power,
        contig_penalty_power=args.contig_penalty_power,
        depth_concentration_power=args.depth_concentration_power,
        minhash_gate=not args.ungated_minhash,
    )
    # for k, v in strain_summary.items():
    #     if v.get('toplevelname') == "Toxoplasma":
    #         print(v.get('toplevelname'), v.get('name'), v.get('minhash_reduction_raw'), v.get('minhash_reduction'), v.get('minhash_score'))
    # exit()

    # ── Plasmid disparity: score strains by relative plasmid presence ────────
    # Within each subkey (species), compare plasmid coverage across strains.
    # A strain whose plasmid(s) have notably better coverage/reads than
    # sibling strains' plasmids gets a higher plasmid_score (0–1).
    # The score also factors in the plasmid's own alignment quality
    # (breadth_log_score and gini_coefficient) so that a plasmid with
    # garbage coverage doesn't inflate the bonus.
    # Strains with no plasmid accessions get plasmid_score = 0 (neutral).
    #
    # 1) Collect plasmid stats per strain, grouped by subkey
    _subkey_plasmid_stats = defaultdict(dict)  # subkey → {strain_key → {reads, covered_bases, length, covered_regions}}
    for acc, hit in reference_hits.items():
        if not hit.get('is_plasmid', False):
            continue
        _sk = str(hit.get('subkey', ''))
        _strain = str(hit.get('key', acc))
        if _strain not in _subkey_plasmid_stats[_sk]:
            _subkey_plasmid_stats[_sk][_strain] = {
                'reads': 0, 'covered_bases': 0, 'length': 0, 'coverage': 0.0,
                'covered_regions': [], '_region_offset': 0,
            }
        _ps = _subkey_plasmid_stats[_sk][_strain]
        _ps['reads'] += hit.get('numreads', 0)
        _ps['covered_bases'] += hit.get('covered_bases', 0)
        # Accumulate covered_regions with offset for multi-plasmid strains
        for _start, _end, _depth in hit.get('covered_regions', []):
            _ps['covered_regions'].append((_start + _ps['_region_offset'], _end + _ps['_region_offset'], _depth))
        _ps['_region_offset'] += int(hit.get('length', 0) or 0)
        _ps['length'] += int(hit.get('length', 0) or 0)

    # 2) Compute coverage, breadth, gini, and rank within each subkey
    _strain_plasmid_score = {}  # strain_key → plasmid_score (0–1)
    for _sk, strains_map in _subkey_plasmid_stats.items():
        # Per-strain plasmid quality metrics
        for _strain, _ps in strains_map.items():
            _plen = max(1, _ps['length'])
            _ps['coverage'] = _ps['covered_bases'] / _plen
            # Compute breadth_log_score for this strain's plasmid(s)
            _ps['breadth'] = breadth_score_sigmoid(_ps['coverage'])
            # Compute gini from combined covered_regions
            if _ps['covered_regions']:
                _ps['gini'] = getGiniCoeff(
                    _ps['covered_regions'], _plen,
                    alpha=1.8, reward_factor=2, beta=0.5)
            else:
                _ps['gini'] = 0.0

        # Max values across siblings for relative comparison
        _max_cov = max((_ps['coverage'] for _ps in strains_map.values()), default=0.0)
        _max_reads = max((_ps['reads'] for _ps in strains_map.values()), default=0)
        _n_strains_with_plasmid = len(strains_map)
        if _max_cov <= 0 and _max_reads <= 0:
            for _strain in strains_map:
                _strain_plasmid_score[_strain] = 0.0
            continue

        for _strain, _ps in strains_map.items():
            # ── Absolute quality: does this plasmid have real coverage? ──
            # breadth (0–1): sigmoid of coverage fraction
            # gini (0–1): evenness of that coverage
            # Both must be decent — geometric mean ensures this.
            _breadth = float(_ps.get('breadth', 0.0))
            _gini = float(_ps.get('gini', 0.0))
            _quality = (_breadth * _gini) ** 0.5  # 0–1

            # ── Relative disparity: how does this strain compare to siblings? ──
            # Only meaningful when multiple strains have plasmids.
            if _n_strains_with_plasmid > 1:
                _cov_ratio = (_ps['coverage'] / _max_cov) if _max_cov > 0 else 0.0
                _read_ratio = (_ps['reads'] / _max_reads) if _max_reads > 0 else 0.0
                _disparity = min(1.0, 0.7 * _cov_ratio + 0.3 * _read_ratio)
            else:
                # Single strain with plasmid: disparity is neutral (1.0).
                # Score is driven entirely by absolute quality — a garbage
                # plasmid with poor breadth/gini will still score low.
                _disparity = 1.0

            # ── Final plasmid score = quality * disparity ──
            # quality gates the score: poor breadth or gini crushes it
            # disparity separates strains when multiple have plasmids
            _strain_plasmid_score[_strain] = min(1.0, _quality * _disparity)

    # 3) Apply plasmid_score to strain_summary
    _plasmid_scored = 0
    for k, data in strain_summary.items():
        _skey = str(data.get('key', k))
        if _skey in _strain_plasmid_score:
            data['plasmid_score'] = _strain_plasmid_score[_skey]
            data['has_plasmid'] = True
            _plasmid_scored += 1
        else:
            data['plasmid_score'] = 0.0
            data['has_plasmid'] = False
    if _plasmid_scored:
        print(f"Plasmid disparity scored for {_plasmid_scored} strains across {len(_subkey_plasmid_stats)} subkeys")

    # ── Pre-annotate strain_summary with microbial_category BEFORE optimization ──
    # This ensures optimize_weights() / build_metrics_df_from_final_json() can
    # read microbial_category for the debug JSON output.
    _TAX_RANKS_OPT = ['domain', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus']

    def _build_lineage_opt(taxid_str):
        """Return {rank: name} for the major taxonomy ranks using taxdump."""
        if not taxdump or not taxdump_names:
            return {}
        lineage = {}
        for _rank in _TAX_RANKS_OPT:
            if _rank == 'domain':
                _rid = (
                    get_root(taxid_str, 'domain', taxdump)
                    or get_root(taxid_str, 'superkingdom', taxdump)
                    or get_root(taxid_str, 'acellular root', taxdump)
                )
            else:
                _rid = get_root(taxid_str, _rank, taxdump)
            if _rid:
                _name = taxdump_names.get(str(_rid), '')
                if _name:
                    lineage[_rank] = _name
        return lineage

    for k, data in strain_summary.items():
        taxid = data.get('key') or data.get('taxid') or k
        pre_ann = calculate_classes(
            rec=data,
            ref=taxid,
            pathogens=pathogens,
            sample_type=sampletype,
            taxdump=taxdump,
        )
        data.update(pre_ann)
        # Stamp taxonomy lineage so optimize_weights report has full taxonomy
        if taxdump and taxdump_names:
            data['taxonomy'] = _build_lineage_opt(str(taxid))

    if args.optimize:
        # Parse weight prior: accepts JSON string or file path
        _weight_prior = None
        if args.optimize_weight_prior:
            _wp_raw = args.optimize_weight_prior.strip()
            if _wp_raw.startswith('{'):
                _weight_prior = _json.loads(_wp_raw)
            else:
                with open(_wp_raw, 'r') as _wpf:
                    _weight_prior = _json.load(_wpf)
            print(f"Weight prior targets: {_weight_prior} "
                  f"(lambda={args.optimize_weight_prior_lambda})")

        report_weights = optimize_weights(
            input_bam = args.input,
            final_json = strain_summary,
            accession_to_taxid = acc_to_key,
            accession_to_subkey = acc_to_subkey,
            accession_to_toplevelkey = acc_to_toplevelkey,
            breadth_weight = args.breadth_weight,
            minhash_weight = args.minhash_weight,
            gini_weight = args.gini_weight,
            disparity_weight = disparity_w,
            hmp_weight = args.hmp_weight,
            alpha = args.alpha,
            sampletype = sampletype,
            optimize_pos_weight = args.optimize_pos_weight,
            optimize_neg_weight = args.optimize_neg_weight,
            optimize_reg = args.optimize_reg,
            optimize_seed = args.optimize_seed,
            optimize_maxiter = args.optimize_maxiter,
            optimize_local_maxiter = args.optimize_local_maxiter,
            optimize_report = args.optimize_report,
            entropy_lambda = args.optimize_entropy,
            min_weight = args.optimize_min_weight,
            optimize_tp_target = args.optimize_tp_target,
            optimize_tp_target_weight = args.optimize_tp_target_weight,
            optimize_tp_target_scope = args.optimize_tp_target_scope,
            optimize_youden_weight = args.optimize_youden_weight,
            optimize_fp_cutoff = args.optimize_fp_cutoff,
            optimize_fp_cutoff_weight = args.optimize_fp_cutoff_weight,
            optimize_curve_scope = args.optimize_curve_scope,
            tp_score_floor = args.optimize_tp_floor,
            tp_floor_weight = args.optimize_tp_floor_weight,
            fp_score_ceiling = args.optimize_fp_ceiling,
            fp_ceiling_weight = args.optimize_fp_ceiling_weight,
            separation_weight = args.optimize_separation_weight,
            weight_prior = _weight_prior,
            weight_prior_lambda = args.optimize_weight_prior_lambda,
            plasmid_bonus_weight = args.plasmid_bonus_weight,
            abundance_confidence_weight = args.abundance_confidence_weight,
            youden_min_threshold = args.youden_min_threshold,
            prefer_granularity = args.optimize_granularity,
            platform=args.platform,
            abundance_gate = args.abundance_gate,
            optimize_mode = args.optimize_mode,
            hybrid_lambda = args.optimize_hybrid_lambda,
            optimize_categories = args.optimize_categories,
            score_power = args.score_power,
            auto_score_power = args.auto_score_power,
        )
        best_weights = report_weights.get("best_weights") or {}
        weights.update(best_weights)
        print("Optimized weights changed: ")
        for k, v in weights.items():
            print(f"\t{k}: {v}")
    # ── Pre-compute score_power_scale for each strain ────────────────────
    # score_power_scale ∈ [0, 1] controls how much the power transform
    # applies to each organism.  Dominant organisms in their group get the
    # full boost (scale≈1); minor siblings sharing reads with many close
    # relatives get almost none (scale→0).
    #
    # Grouping strategy:
    #   1. If ani_data is available, group organisms that share ANI ≥
    #      ani_threshold (transitive closure of pairwise edges).
    #   2. Otherwise fall back to toplevelkey grouping.
    #
    # Within each group, score_power_scale = reads / group_total_reads,
    # so the effective exponent becomes:
    #   effective_power = 1.0 - (1.0 - score_power) * score_power_scale
    # A sole organism (proportion=1) gets full score_power; one of five
    # equal Shigella (proportion≈0.2) gets almost no boost.

    def _build_ani_groups(strain_dict, ani_data, threshold):
        """Build groups of taxa connected by ANI ≥ threshold (union-find)."""
        parent = {}

        def find(x):
            while parent.get(x, x) != x:
                parent[x] = parent.get(parent[x], parent[x])
                x = parent[x]
            return x

        def union(a, b):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb

        taxids = set()
        for _k, _d in strain_dict.items():
            t = str(_d.get('key', _k))
            taxids.add(t)

        for t1 in taxids:
            if t1 not in ani_data:
                continue
            for t2, ani_val in ani_data[t1].items():
                if t2 in taxids and ani_val >= threshold:
                    union(t1, t2)

        # Collect groups: root -> list of taxids
        groups = defaultdict(list)
        for t in taxids:
            groups[find(t)].append(t)
        return groups

    if ani_data:
        _ani_groups = _build_ani_groups(strain_summary, ani_data, args.ani_threshold)
        # Invert: taxid -> group root
        _taxid_to_ani_group = {}
        for root, members in _ani_groups.items():
            for m in members:
                _taxid_to_ani_group[m] = root

    for _k, _d in strain_summary.items():
        _taxid = str(_d.get('key', _k))
        _reads = float(_d.get('numreads', 0))

        if ani_data and _taxid in _taxid_to_ani_group:
            # ANI-based grouping
            _group_root = _taxid_to_ani_group[_taxid]
            _group_total = sum(
                float(_d2.get('numreads', 0))
                for _d2 in strain_summary.values()
                if _taxid_to_ani_group.get(str(_d2.get('key', ''))) == _group_root
            )
        else:
            # Fallback: toplevelkey grouping
            _tlk = _d.get('toplevelkey', '')
            _group_total = sum(
                float(_d2.get('numreads', 0))
                for _d2 in strain_summary.values()
                if _d2.get('toplevelkey', '') == _tlk
            )

        _d['score_power_scale'] = (_reads / _group_total) if _group_total > 0 else 1.0

    # ── Adaptive TASS (--adaptive_tass; off by default) ────────────────────
    # None unless the flag is given: every _tass_raw() call below is then the
    # exact compute_tass_score(data, weights) call it replaced.
    _adaptive = None
    if _adaptive_cfg is not None:
        from adaptive_tass import AdaptiveTass
        if args.optimize:
            print("[adaptive_tass] WARNING: --optimize fitted the global weights on STATIC "
                  "scores; the adaptive layer is applied on top of them")
        if _adaptive_cfg.base != "sampletype" and not args.thresholds_json:
            print(f"[adaptive_tass] base={_adaptive_cfg.base} has no effect without --thresholds_json")
        if _adaptive_cfg.on("ani") and not ani_data:
            print("[adaptive_tass] no ANI matrix (--enable_matrix off or empty): "
                  "the 'ani' term is inactive")
        from adaptive_tass import species_fields_for_rank
        _sp_field, _g_field, _note = species_fields_for_rank(args.rank, getattr(args, 'subrank', 'species'))
        if _note:
            print(f"[adaptive_tass] {_note}")
        _adaptive = AdaptiveTass(_adaptive_cfg, ani_data=ani_data,
                                 species_field=_sp_field, genus_field=_g_field)

    def _tass_raw(data, level):
        """Raw (0-1) STANDARD TASS -- always the score the run reports.

        With --adaptive_tass the adaptive score is computed as well and stored
        beside it (tass_score_adaptive, same masking / 0-100 scaling); it never
        replaces the standard score."""
        raw = compute_tass_score(data=data, weights=weights)
        if _adaptive is not None:
            _a = _adaptive.score(data, level, _adaptive_weights or weights,
                                 compute_tass_score, standard=raw)
            data['tass_score_adaptive'] = _scale_tass_value(_post_adjust(data, _mask_adjust(data, _a), level))
        return raw

    def _mask_adjust(data, val):
        """--mask_penalty_power: TASS *= (1 - masked_read_fraction) ^ power.

        Applied to the raw (0-1) score at every level. Records the factor on
        the organism so the report can show why a score moved."""
        if _region_mask is None or val is None:
            return val
        _tot = float(data.get('mask_reads_total', 0) or 0)
        _msk = float(data.get('mask_reads_masked', 0) or 0)
        _pw = float(getattr(args, 'mask_penalty_power', 0) or 0)
        _frac = (_msk / _tot) if _tot > 0 else 0.0
        data['mask_read_fraction'] = _frac
        _fac = (1.0 - _frac) ** _pw if _pw > 0 else 1.0
        data['mask_penalty'] = _fac
        try:
            return float(val) * _fac
        except (TypeError, ValueError):
            return val

    def _rescue_adjust(data, val, level):
        """--rescue_penalty_strength: TASS *= 1 - strength * ramp(lost_fraction).

        lost_fraction = rescued reads tied with a better-supported organism of another
        species (another genus at genus level) / the organism's reads. The ramp is 0 up to
        --rescue_penalty_start and 1 at a lost fraction of 1. Recorded on the organism."""
        if val is None:
            return val
        _st = float(getattr(args, 'rescue_penalty_strength', 0) or 0)
        _field = 'numreads_rescued_xgen' if level == 'genus' else 'numreads_rescued_xsp'
        _lost = float(data.get(_field, 0) or 0)
        _den = float(data.get('numreads_strain_sum') or data.get('numreads') or 0)
        _frac = min(1.0, _lost / _den) if _den > 0 else 0.0
        _start = min(max(float(getattr(args, 'rescue_penalty_start', 0.5) or 0.0), 0.0), 0.999)
        _ramp = min(1.0, max(0.0, (_frac - _start) / (1.0 - _start)))
        _fac = 1.0 - min(max(_st, 0.0), 1.0) * _ramp
        data['rescued_lost_fraction'] = round(_frac, 6)
        data['rescue_penalty'] = round(_fac, 6)
        try:
            return float(val) * _fac
        except (TypeError, ValueError):
            return val

    def _uniq_adjust(data, val):
        """--uniqueness_penalty_strength: TASS *= 1 - strength * (1 - ramp(raw MinHash; low, high)).

        Raw MinHash = minhash_reduction_pre_gate, the MinHash term before its coverage gate: mostly the
        share of the call's reads that survive shared-region removal. Recorded on the organism."""
        if val is None:
            return val
        _st = min(max(float(getattr(args, 'uniqueness_penalty_strength', 0) or 0), 0.0), 1.0)
        if _st <= 0:
            return val
        _lo = float(getattr(args, 'uniqueness_penalty_low', 0.5))
        _hi = max(float(getattr(args, 'uniqueness_penalty_high', 0.8)), _lo + 1e-6)
        _pg = data.get('minhash_reduction_pre_gate')
        if _pg is None:
            return val
        _ramp = min(1.0, max(0.0, (float(_pg) - _lo) / (_hi - _lo)))
        _fac = 1.0 - _st * (1.0 - _ramp)
        data['uniqueness_penalty'] = round(_fac, 6)
        try:
            return float(val) * _fac
        except (TypeError, ValueError):
            return val

    def _post_adjust(data, val, level):
        """Score-level penalties applied after TASS, before the roll-up floor: rescue, then uniqueness."""
        return _uniq_adjust(data, _rescue_adjust(data, val, level))

    def _scale_tass_value(val):
        if val is None:
            return None
        try:
            fv = float(val)
        except (TypeError, ValueError):
            return val
        return round(fv * 100, 4) if fv <= 1.0 else fv

    if _adaptive is not None:
        # the MinHash comparison marker lives on the per-accession hits
        _adaptive.prepare('strain', strain_summary, strain_summary,
                          minhash_available=any('minhash_read_retention' in _h
                                                for _h in reference_hits.values()))
    # Add sample_name and pathogen annotations to each strain
    for k, data in strain_summary.items():
        data['sample_name'] = args.samplename

        # Annotate strain with pathogen info
        taxid = data.get('key') or data.get('taxid') or k
        rest = calculate_classes(
            rec = data,
            ref = taxid,
            pathogens =pathogens,
            sample_type = sampletype,
            taxdump = taxdump,
        )
        data.update(rest)
        # try to match taxid to names_dict else name is k
        group_reads = [
            dict(reads=x['numreads'], key=x.get('key'))
            for _, x in strain_summary.items()
            if x.get('toplevelkey') == data.get('toplevelkey')
        ]
        calculate_aggregate_scores(
            data = data,
            hmp_dists = dists,
            body_sites = [sampletype],
            k2_mapping = k2_mapping,
            sampletype = sampletype,
            mmbert_dict = mmbert_dict,
            group_reads = group_reads,
            dmnd = dmnd,
            total_reads = total_reads,
        )
        data['tass_score'] = _scale_tass_value(_post_adjust(data, _mask_adjust(data, _tass_raw(data, 'strain')), 'strain'))
    # : Define a function to calculate disparity for each organism
    i=0

    # ── Filter strains by min_reads_align BEFORE species-level aggregation ──
    # This ensures low-read strains don't inflate species aggregate stats
    # (coverage, breadth, Gini, etc.) and are excluded from members.
    _min_ra = int(args.min_reads_align) if args.min_reads_align else 0
    if _min_ra > 0:
        _before = len(strain_summary)
        strain_summary = {
            k: v for k, v in strain_summary.items()
            if v.get('numreads', 0) >= _min_ra
        }
        print(f"Filtered strains by min_reads_align={_min_ra}: {_before} → {len(strain_summary)}")

    # ── Union (LCA-aware) covered-bp per species / genus ───────────────────
    # determine_conflicts emitted per-accession covered bases under species-LCA
    # and genus-LCA removal (intra-group shared reads kept). Summing these across
    # a group's accessions gives the UNION breadth numerator for that group, used
    # to override the (collapsed) strain-removal coverage at species/genus level.
    _subkey_union_cb = {}
    _toplevelkey_union_cb = {}
    _subkey_cov_frac = {}
    _toplevelkey_cov_frac = {}
    _subkey_numreads_override = {}
    _toplevelkey_numreads_override = {}
    if _region_mask is not None and comparison_df is not None and not comparison_df.empty \
            and 'Covered BP Subkey' in comparison_df.columns:
        # The union-breadth / LCA read-count overrides come from
        # determine_conflicts, which runs on the UNMASKED alignment. Mixing them
        # with masked strain metrics would leak masked bases back into species
        # and genus breadth, so masked runs aggregate strictly from the masked
        # per-strain values.
        print("[mask] species/genus union-breadth & LCA read-count overrides disabled "
              "(they are computed on the unmasked alignment)")
    elif comparison_df is not None and not comparison_df.empty and 'Covered BP Subkey' in comparison_df.columns:
        _ucb = comparison_df.copy()
        _ucb['_sk'] = _ucb.index.map(lambda a: str(acc_to_subkey.get(a, a)))
        _ucb['_tlk'] = _ucb.index.map(lambda a: str(acc_to_toplevelkey.get(a, a)))
        for _c in ('Covered BP Subkey', 'Covered BP Toplevelkey',
                   'Pass Filtered Reads Subkey', 'Pass Filtered Reads Toplevelkey'):
            if _c in _ucb.columns:
                _ucb[_c] = pd.to_numeric(_ucb[_c], errors='coerce').fillna(0)
        _subkey_union_cb = {str(k): float(v) for k, v in
                            _ucb.groupby('_sk')['Covered BP Subkey'].sum().items()}
        _toplevelkey_union_cb = {str(k): float(v) for k, v in
                                 _ucb.groupby('_tlk')['Covered BP Toplevelkey'].sum().items()}

        # ── Representative breadth fraction per group ─────────────────────
        # Σcovered/Σlength dilutes a species when a divergent/poorly-covered
        # member reference is summed in (e.g. 2 strains at ~100% but species
        # shown at 71%). Conspecific strains are near-identical genomes, so the
        # species/genus breadth is best represented by the MAXIMUM per-member
        # breadth fraction (Covered BP Subkey / Reference Length), not the
        # length-weighted pool. Pass this as a coverage override.
        #
        # ⚠ SIZE ELIGIBILITY (see --rep_breadth_min_frac / --rep_breadth_min_len)
        # comparison_df is indexed per ACCESSION (= per BAM reference = per
        # contig), not per member genome. For chromosome-level assemblies one
        # accession IS the genome and the MAX is exactly what we want. But for
        # scaffold-level draft assemblies the "members" are thousands of ~1 kb
        # scaffolds, and a SINGLE ~850 bp read landing on a 906 bp scaffold
        # yields Covered BP / Reference Length ≈ 0.94 — which the MAX then
        # promotes to the coverage of the entire 27 Mb species.
        #
        # Observed false positive (Plasmodium vivax, ONT):
        #   NW_001850404.1  len=906   reads=1  covered=848  → frac 0.936  ← max
        #   true species breadth = 5,060 / 27,013,691       = 0.000187
        # That single value then drives breadth_log_score (→1.0), the minhash
        # coverage gate (→ opens, minhash 0→0.958) and the depth-concentration
        # efficiency, inflating species TASS from ~8 to ~89.
        #
        # Fix: only accessions that are a meaningful fraction of the group's
        # total reference length (or clear an absolute bp floor) may set the
        # group MAX. Chromosome-level refs always qualify; stray scaffolds
        # never do. If NO accession in a group qualifies, the group gets no
        # representative override at all and falls back to Σcovered/Σlength.
        # ⚠ MEMBER = GENOME, NOT CONTIG (fix for scaffold-level assemblies)
        # The MAX is now taken over per-MEMBER (strain key) breadth, where each
        # member's breadth is Σcovered/Σlength over ALL of its accessions. For a
        # chromosome-level genome that equals the old per-accession value; for a
        # draft assembly of thousands of scaffolds it is the true genome breadth.
        # Previously one 70 kb scaffold of the 293 Mb Angiostrongylus draft
        # (MQTX01000435.1, 2.56% covered) set the whole species' breadth while
        # the genome was 0.79% covered, lifting species TASS 43.8 -> 74.8 for a
        # single-strain species. Plasmids are likewise folded into their strain
        # instead of being able to set the MAX on their own.
        if 'Reference Length' in _ucb.columns:
            _len = pd.to_numeric(_ucb['Reference Length'], errors='coerce').fillna(0)
            _ucb['_reflen'] = _len
            _ucb['_key'] = _ucb.index.map(lambda a: str(acc_to_key.get(a, a)))

            _min_frac = float(getattr(args, 'rep_breadth_min_frac', 0.01) or 0.0)
            _min_len = float(getattr(args, 'rep_breadth_min_len', 0) or 0.0)

            def _member_max_frac(group_col, cov_col):
                """{group -> max member breadth}, plus exclusion counts.

                A member (strain key) may set its group's MAX if its genome is
                >= rep_breadth_min_frac of the group's total reference length,
                OR >= rep_breadth_min_len bp. Both 0 -> every member qualifies.
                """
                m = (_ucb.groupby([group_col, '_key'])
                         .agg(_cov=(cov_col, 'sum'), _L=('_reflen', 'sum'))
                         .reset_index())
                m['_frac'] = [min(1.0, c / l) if l > 0 else 0.0 for c, l in zip(m['_cov'], m['_L'])]
                if _min_frac <= 0 and _min_len <= 0:
                    ok = pd.Series(True, index=m.index)
                else:
                    _tot = m.groupby(group_col)['_L'].transform('sum')
                    _share = [l / t if t > 0 else 0.0 for l, t in zip(m['_L'], _tot)]
                    ok = pd.Series(False, index=m.index)
                    if _min_frac > 0:
                        ok |= pd.Series([x >= _min_frac for x in _share], index=m.index)
                    if _min_len > 0:
                        ok |= (m['_L'] >= _min_len)
                best = m[ok].groupby(group_col)['_frac'].max()
                return {str(k): float(v) for k, v in best.items()}, int((~ok).sum()), len(m)

            _subkey_cov_frac, _n_sk_excl, _n_sk_mem = _member_max_frac('_sk', 'Covered BP Subkey')
            _toplevelkey_cov_frac, _, _ = _member_max_frac('_tlk', 'Covered BP Toplevelkey')
            if _n_sk_excl:
                print(f"[LCA] representative-breadth eligibility: {_n_sk_excl}/{_n_sk_mem} "
                      f"members too small to set their species MAX "
                      f"(min_frac={_min_frac}, min_len={int(_min_len)}bp)")

        # ── Best-strain breadth override ──────────────────────────────────────
        # covered_bp_subkey can undercount when conserved cross-species regions
        # (rRNA, housekeeping genes) are stripped by species-LCA removal, making
        # the representative fraction artificially low (e.g. 72% even when every
        # strain's actual post-removal breadth is ~100%).  Take the max against
        # each strain's actual post-strain-removal coverage so that species/genus
        # coverage and the TASS breadth score reflect the best available alignment
        # quality rather than cross-species-unique coverage only.
        for _acc, _hit in strain_summary.items():
            _sk = str(_hit.get('subkey', _hit.get('key', _acc)))
            _tlk = str(_hit.get('toplevelkey', _acc))
            _cov = float(_hit.get('coverage', 0) or 0)
            if _cov > _subkey_cov_frac.get(_sk, 0.0):
                _subkey_cov_frac[_sk] = _cov
            if _cov > _toplevelkey_cov_frac.get(_tlk, 0.0):
                _toplevelkey_cov_frac[_tlk] = _cov

        # ── Species/genus numreads override ──────────────────────────────────
        # Default: the "... HQ" columns — primary reads surviving species/genus-
        # LCA removal that ALSO pass the strain-level read-quality test (MAPQ >=
        # minmapq, or a rescued MAPQ-0 multimapper). This keeps intra-species
        # reads that strain-level removal took away (the reason for the override)
        # while applying the same MAPQ semantics at every rank, so strain,
        # species and genus read counts are directly comparable. The MAPQ-0
        # rescue is applied unchanged, so near-identical-strain cases (e.g.
        # Salmonella) keep their rescued reads at every rank.
        # --premapq_group_reads restores the historical behaviour below.
        #
        # Historical note: the per-strain numreads only counts MAPQ≥minmapq reads (default 7).
        # For near-identical strains (Salmonella), most reads have MAPQ=0 and
        # are filtered, leaving ~5% of actual reads at species level. But MAPQ=0
        # is not ambiguous about the species — only about which strain — so
        # species/genus RPM/abundance should use the pre-minmapq count from
        # comparison_df (Pass Filtered Reads Subkey = reads surviving species-LCA
        # removal regardless of MAPQ). Sum per species gives the true species read
        # total without double-counting (each read has one primary alignment).
        _subkey_numreads_override = {}
        _toplevelkey_numreads_override = {}
        _premapq = bool(getattr(args, 'premapq_group_reads', False))
        _hq_ok = ('Pass Filtered Reads Subkey HQ' in _ucb.columns
                  and _ucb['Pass Filtered Reads Subkey HQ'].notna().any())
        if _premapq:
            _sk_col, _tlk_col = 'Pass Filtered Reads Subkey', 'Pass Filtered Reads Toplevelkey'
        elif _hq_ok:
            _sk_col, _tlk_col = 'Pass Filtered Reads Subkey HQ', 'Pass Filtered Reads Toplevelkey HQ'
        else:
            # e.g. an older --comparisons file without HQ columns: do not fall
            # back to pre-MAPQ totals; species/genus keep the summed strain counts.
            _sk_col = _tlk_col = None
            print("[LCA] no MAPQ-filtered species/genus read counts in comparison table; "
                  "species/genus numreads = sum of strain numreads")
        if _sk_col is not None and _sk_col in _ucb.columns:
            _nr = pd.to_numeric(_ucb.get(_sk_col, 0), errors='coerce').fillna(0)
            _nr_tlk = pd.to_numeric(_ucb.get(_tlk_col, _ucb.get(_sk_col, 0)),
                                    errors='coerce').fillna(0)
            _subkey_numreads_override = {str(k): float(v) for k, v in
                                         _nr.groupby(_ucb['_sk']).sum().items()}
            _toplevelkey_numreads_override = {str(k): float(v) for k, v in
                                              _nr_tlk.groupby(_ucb['_tlk']).sum().items()}
            print(f"[LCA] {'pre-minmapq' if _premapq else 'MAPQ-filtered'} species/genus numreads "
                  f"from '{_sk_col}': {len(_subkey_numreads_override)} species groups")

        # ── Rescued ties lost to a stronger relative do not build group breadth ──
        # The union breadth above comes from determine_conflicts, which counts every
        # alignment (secondary and MAPQ-0 ties included). A tie with a better-supported
        # organism of another species is that relative's evidence, so with the rescue
        # on (and --rescue_in_coverage off) a group's union breadth is scaled by the
        # share of its reads that are NOT such ties. Ties within the group (near-
        # identical strains of one species) are untouched.
        if getattr(args, 'rescue_multimapped', True) and not getattr(args, 'rescue_in_coverage', False):
            def _keep_share(level_map, lost_field):
                _reads, _lost = defaultdict(float), defaultdict(float)
                for _acc, _hit in reference_hits.items():
                    _g = str(level_map.get(_acc, _acc))
                    _reads[_g] += float(_hit.get('numreads', 0) or 0)
                    _lost[_g] += float(_hit.get(lost_field, 0) or 0)
                return {g: max(0.0, 1.0 - _lost[g] / _reads[g]) for g in _reads if _reads[g] > 0 and _lost[g] > 0}
            _sk_keep = _keep_share(acc_to_subkey, 'numreads_rescued_xsp')
            _tk_keep = _keep_share(acc_to_toplevelkey, 'numreads_rescued_xgen')
            # best per-strain breadth (built from coverage reads only) is kept as a floor
            _sk_strain, _tk_strain = defaultdict(float), defaultdict(float)
            for _acc, _hit in strain_summary.items():
                _c = float(_hit.get('coverage', 0) or 0)
                _a = str(_hit.get('subkey', _hit.get('key', _acc)))
                _t = str(_hit.get('toplevelkey', _acc))
                _sk_strain[_a] = max(_sk_strain[_a], _c)
                _tk_strain[_t] = max(_tk_strain[_t], _c)
            for _g, _k in _sk_keep.items():
                if _g in _subkey_union_cb:
                    _subkey_union_cb[_g] *= _k
                if _g in _subkey_cov_frac:
                    _subkey_cov_frac[_g] = max(_subkey_cov_frac[_g] * _k, _sk_strain.get(_g, 0.0))
            for _g, _k in _tk_keep.items():
                if _g in _toplevelkey_union_cb:
                    _toplevelkey_union_cb[_g] *= _k
                if _g in _toplevelkey_cov_frac:
                    _toplevelkey_cov_frac[_g] = max(_toplevelkey_cov_frac[_g] * _k, _tk_strain.get(_g, 0.0))
            if _sk_keep or _tk_keep:
                print(f"[rescue] union breadth scaled for {len(_sk_keep)} species / {len(_tk_keep)} genera "
                      f"whose reads include ties lost to a better-supported relative")

        print(f"[LCA] union covered-bp: {len(_subkey_union_cb)} species, "
              f"{len(_toplevelkey_union_cb)} genera; "
              f"representative-breadth override: {len(_subkey_cov_frac)} species")

    # ── Subkey (species) level aggregation ─────────────────────────────────
    # Intermediate aggregation: strain → subkey (species).  Each subkey group
    # aggregates all strains sharing the same species-level taxid and will
    # later be nested *inside* the toplevelkey (genus) group.
    subkey_summary = calculate_normalized_groups(
        hits=strain_summary,
        group_field="subkey",
        reads_key="numreads",
        mapq_breadth_power=args.mapq_breadth_power,
        mapq_gini_power=args.mapq_gini_power,
        contig_penalty_power=args.contig_penalty_power,
        depth_concentration_power=args.depth_concentration_power,
        minhash_gate=not args.ungated_minhash,
        group_covered_bp_override=_subkey_union_cb if _subkey_union_cb else None,
        group_coverage_override=_subkey_cov_frac if _subkey_cov_frac else None,
        group_numreads_override=_subkey_numreads_override if _subkey_numreads_override else None,
        representative_rollup=bool(args.representative_rollup),
    )
    # Attach strain-level members to each subkey group
    for _, sk_data in subkey_summary.items():
        sk_data['members'] = [
            x for _, x in strain_summary.items()
            if str(x.get('subkey', x.get('key', ''))) == str(sk_data.get('subkey', sk_data.get('key', '')))
        ]
        # Ensure subkey groups carry correct identity fields
        sk_data['name'] = sk_data.get('subkeyname', sk_data.get('name', None))
        sk_data['key'] = sk_data.get('subkey', sk_data.get('key', None))
    print(f"Subkey (species) aggregation: {len(strain_summary)} strains → {len(subkey_summary)} subkeys")

    aggregate_dict = calculate_normalized_groups(
        hits=strain_summary,
        group_field="toplevelkey",
        reads_key="numreads",
        mapq_breadth_power=args.mapq_breadth_power,
        mapq_gini_power=args.mapq_gini_power,
        contig_penalty_power=args.contig_penalty_power,
        depth_concentration_power=args.depth_concentration_power,
        minhash_gate=not args.ungated_minhash,
        group_covered_bp_override=_toplevelkey_union_cb if _toplevelkey_union_cb else None,
        group_coverage_override=_toplevelkey_cov_frac if _toplevelkey_cov_frac else None,
        group_numreads_override=_toplevelkey_numreads_override if _toplevelkey_numreads_override else None,
        representative_rollup=bool(args.representative_rollup),
    )
    # iterate through aggregate_dict, make the accession_to_key dict
    for k, v in aggregate_dict.items():
        for acc in species_to_all_accs.get(k, []):
            acc_to_parent[acc] = k

    # Pre-compute score_power_scale for aggregate (species-level) entries.
    # At this level each entry IS a toplevelkey group, so default scale=1.0.
    # But if ANI data links multiple toplevelkeys, compute proportion within
    # the ANI super-group.
    if ani_data:
        _agg_ani_groups = _build_ani_groups(aggregate_dict, ani_data, args.ani_threshold)
        _agg_taxid_to_ani_group = {}
        for root, members in _agg_ani_groups.items():
            for m in members:
                _agg_taxid_to_ani_group[m] = root

        for _k, _d in aggregate_dict.items():
            _taxid = str(_d.get('toplevelkey', _k))
            _reads = float(_d.get('numreads', 0))
            if _taxid in _agg_taxid_to_ani_group:
                _group_root = _agg_taxid_to_ani_group[_taxid]
                _group_total = sum(
                    float(_d2.get('numreads', 0))
                    for _d2 in aggregate_dict.values()
                    if _agg_taxid_to_ani_group.get(str(_d2.get('toplevelkey', ''))) == _group_root
                )
                _d['score_power_scale'] = (_reads / _group_total) if _group_total > 0 else 1.0
            else:
                _d['score_power_scale'] = 1.0
    else:
        for _k, _d in aggregate_dict.items():
            _d['score_power_scale'] = 1.0  # no ANI info at species level, no penalty

    # ── Compute TASS scores for subkey (species) groups ────────────────────
    if _adaptive is not None:
        _adaptive.prepare('species', subkey_summary, strain_summary)
    for _, sk_data in subkey_summary.items():
        sk_data['sample_name'] = args.samplename
        sk_group_reads = [
            dict(reads=x['numreads'], key=x.get('key'))
            for x in sk_data.get('members', [])
        ]
        calculate_aggregate_scores(
            data=sk_data,
            hmp_dists=dists,
            body_sites=[sampletype],
            k2_mapping=k2_mapping,
            sampletype=sampletype,
            mmbert_dict=mmbert_dict,
            group_reads=sk_group_reads,
            total_reads=total_reads,
        )
        sk_data['tass_score'] = _scale_tass_value(_post_adjust(sk_data, _mask_adjust(sk_data, _tass_raw(sk_data, 'species')), 'species'))

    # ── Monotone rollup floor ──────────────────────────────────────────────
    # A parent rank is a strictly WEAKER claim than any of its children:
    # "some strain of B. anthracis is present" is implied by "B. anthracis
    # str. Ames is present", so the parent can never be less certain than its
    # best-supported child.  The aggregation re-derives parent metrics from a
    # pooled pseudo-organism (Sigma lengths, Sigma contigs, read-weighted means),
    # every one of which is <= the best child's value, so without a floor the
    # rollup routinely inverts.  Downstream reporting already assumes this
    # invariant holds (create_report.get_qualifying_strains subkey promotion;
    # make_report._organism_row parent-TASS fallback).
    def _apply_monotone_floor(parent, level):
        _children = parent.get('members', []) or []
        _child_max = max(
            (float(c.get('tass_score', 0) or 0) for c in _children),
            default=0.0,
        )
        _own = float(parent.get('tass_score', 0) or 0)
        if _child_max > _own:
            parent['tass_score_computed'] = _own
            parent['tass_score'] = _child_max
            parent['tass_rollup_floored'] = True
            parent['tass_rollup_floor_delta'] = round(_child_max - _own, 4)
            parent['tass_rollup_floor_level'] = level
        return parent

    if not args.disable_monotone_rollup:
        _n_floored = 0
        for _, sk_data in subkey_summary.items():
            _before = float(sk_data.get('tass_score', 0) or 0)
            _apply_monotone_floor(sk_data, 'subkey')
            if sk_data.get('tass_rollup_floored'):
                _n_floored += 1
                print(f"[rollup] species floored: {sk_data.get('name')} "
                      f"{_before:.2f} -> {sk_data['tass_score']:.2f}")
        print(f"[rollup] monotone floor applied to {_n_floored}/{len(subkey_summary)} species")
        if _adaptive is not None:
            for _, sk_data in subkey_summary.items():
                _adaptive.floor_adaptive(sk_data)

    # ── Presence vs assignment ─────────────────────────────────────────────
    # Scoring N conspecific assemblies independently yields N high scores, and
    # the N-1 that are not the real strain read as false positives. They are
    # not false PRESENCE calls -- the species really is there -- they are
    # unsupported ASSIGNMENT calls. Split the species' presence score into a
    # partition over its strains, weighted by each strain's discriminating (not
    # total) read evidence, and record whether a strain-level call is
    # supportable at all. Additive: tass_score is not modified.
    _status_counts = {}
    for _, sk_data in subkey_summary.items():
        compute_assignment_confidence(sk_data, level='subkey')
        _st = sk_data.get('child_assignment_status')
        _status_counts[_st] = _status_counts.get(_st, 0) + 1
    print(f"[rollup] strain assignment status across {len(subkey_summary)} species: "
          + ", ".join(f"{k}={v}" for k, v in sorted(_status_counts.items()) if k))

    if _adaptive is not None:
        _adaptive.prepare('genus', aggregate_dict, strain_summary)
    for _, data in aggregate_dict.items():
        # Nest subkey groups as members of the toplevelkey group.
        # Each subkey group already contains its own 'members' list of strains.
        tlk = str(data.get('toplevelkey', ''))
        data['members'] = [
            sk_data for _, sk_data in subkey_summary.items()
            if str(sk_data.get('toplevelkey', '')) == tlk
        ]

        data['name'] = data.get('toplevelname', None)
        data['key'] = data.get('toplevelkey', None)
        data['sample_name'] = args.samplename

        group_reads = [
            dict(reads=x['numreads'], key=x.get('key'))
            for _, x in strain_summary.items()
            if x.get('toplevelkey') == data.get('toplevelkey')
        ]
        calculate_aggregate_scores(
            data = data,
            hmp_dists = dists,
            body_sites = [sampletype],
            k2_mapping = k2_mapping,
            sampletype = sampletype,
            mmbert_dict = mmbert_dict,
            group_reads = group_reads,
            total_reads = total_reads,
        )
        data['tass_score'] = _scale_tass_value(_post_adjust(data, _mask_adjust(data, _tass_raw(data, 'genus')), 'genus'))

    # Species-taxid references: name the strain (display only, see reference_strain.py).
    # Set after both roll-ups so the field never propagates to species/genus nodes.
    _n_ref_named = annotate_reference_strains(strain_summary.values(), reference_hits)
    if _n_ref_named:
        print(f"[reference strain] labelled {_n_ref_named} species-taxid reference(s)")

    # Genus-level floor.  Runs after the species floor above so the invariant
    # propagates transitively: genus >= max(species) >= max(strain).
    if not args.disable_monotone_rollup:
        _n_floored = 0
        for _, data in aggregate_dict.items():
            _before = float(data.get('tass_score', 0) or 0)
            _apply_monotone_floor(data, 'toplevelkey')
            if data.get('tass_rollup_floored'):
                _n_floored += 1
                print(f"[rollup] genus floored: {data.get('name')} "
                      f"{_before:.2f} -> {data['tass_score']:.2f}")
        print(f"[rollup] monotone floor applied to {_n_floored}/{len(aggregate_dict)} genera")
        if _adaptive is not None:
            for _, data in aggregate_dict.items():
                _adaptive.floor_adaptive(data)

    # Species-within-genus assignment, same partition one rank up.
    for _, data in aggregate_dict.items():
        compute_assignment_confidence(data, level='toplevelkey')
    # for values of pathogens, klust the ones with high_cons != ''
    # Next go through the BAM file (inputfile) and see what pathogens match to the reference, use biopython
    # to do this
    if args.min_reads_align:
        # filter the reference_hits based on the minimum number of reads aligned
        print(f"Filtering for minimum reads aligned: {args.min_reads_align}")
        aggregate_dict = {k: v for k, v in aggregate_dict.items() if (v['numreads']) >= int(args.min_reads_align)}
    # if sum of vals in weights isnt 1 then normalize to 1
    if args.readcount:
        total_reads = float(args.readcount)

    print(f"Total Read Count in Entire Sample pre-filter: {total_reads}")

    import json
    def write_to_json(output_path, obj):
        # Every category in the written JSON is one of the five standard labels;
        # blank / unrecognised values are written as "Uncategorized".
        canonicalize_categories(obj)
        with open(output_path, "w") as f:
            json.dump(obj, f, separators=(',', ':'), indent=4)
    final_json = annotate_aggregate_dict(
        aggregate_dict=aggregate_dict,
        pathogens=pathogens,
        sample_type=sampletype,
        taxdump = taxdump,
    )
    for v in final_json:
        v['sampletype'] = sampletype
        v['total_reads'] = total_reads
    # Names, potential hosts and pictures of every taxid (display only, see
    # organism_names.py and taxon_info.py).
    _n_named = annotate_names(final_json, args.taxdump, _pathogen_name_by_taxid)
    print(f"[names] scientific / common / equivalent names from names.dmp for {_n_named} node(s)")
    _n_host, _n_img = annotate_taxon_info(final_json, args.taxdump)
    print(f"[taxon_info] {_n_host} node(s) with hosts (host.dmp), {_n_img} with pictures (images.dmp)")
    # print final weights used:
    print("Final weights used for scoring: ")
    for k, v in weights.items():
        print(f"\t{k}: {v}")
    if _adaptive is not None:
        _as = _adaptive.summary()
        print(f"[adaptive_tass] applied={_as['applied']} complexity="
              f"{(_as['sample'] or {}).get('complexity')} ani={_as['ani_available']} "
              f"errors={_as['errors']}")
        for _lvl, _st in _as['levels'].items():
            print(f"[adaptive_tass]   {_lvl}: {_st['changed']}/{_st['organisms']} changed "
                  f"(raised {_st['raised']}, lowered {_st['lowered']}), mean "
                  f"{_st['mean_delta']:+.2f}, max |change| {_st['max_abs_delta']:.2f} TASS points")
    # ── ANI annotation ────────────────────────────────────────────────────────
    # For each member in every species group, attach a 'high_ani_matches' list
    # containing dicts {key, name, ani_pct} for all other taxa whose ANI with
    # this member exceeds args.ani_threshold.  create_report.py reads this list
    # directly so it does not need to load or parse the ANI matrix itself.
    if ani_data:
        for group in final_json:
            for subkey_member in group.get('members', []):
                # ANI at the subkey (species) level
                sk_key = str(subkey_member.get('key', subkey_member.get('subkey', '')))
                sk_matches = []
                if sk_key in ani_data:
                    for other_key, ani_val in ani_data[sk_key].items():
                        if other_key == sk_key:
                            continue
                        if ani_val >= args.ani_threshold:
                            sk_matches.append({
                                'key': other_key,
                                'ani_pct': round(float(ani_val) * 100, 2),
                            })
                    sk_matches.sort(key=lambda x: x['ani_pct'], reverse=True)
                subkey_member['high_ani_matches'] = sk_matches
                # ANI at the strain level (nested members)
                for strain in subkey_member.get('members', []):
                    strain_key = str(strain.get('key', ''))
                    strain_matches = []
                    if strain_key in ani_data:
                        for other_key, ani_val in ani_data[strain_key].items():
                            if other_key == strain_key:
                                continue
                            if ani_val >= args.ani_threshold:
                                strain_matches.append({
                                    'key': other_key,
                                    'ani_pct': round(float(ani_val) * 100, 2),
                                })
                        strain_matches.sort(key=lambda x: x['ani_pct'], reverse=True)
                    strain['high_ani_matches'] = strain_matches

    # for data in final_json:
    #     print(f"{data.get('name', 'N/A')} ({data.get('key', 'N/A')}):")
    #     print(f"\tGini Coefficient: {data.get('gini_coefficient', 'N/A')},"
    #         f"\n\tMAPQ Score: {data.get('meanmapq', 'N/A')},",
    #         f"\n\t# Reads: {data.get('numreads', 'N/A')},",
    #         f"\n\tBreadth: {data.get('coverage', 'N/A')},",
    #         f"\n\tMinHash Reduction: {data.get('minhash_reduction', 'N/A')},",
    #         f"\n\tBreadth Score: {data.get('breadth_log_score', 'N/A')},",
    #         f"\n\tReads K2: {data.get('k2_reads', 'N/A')},",
    #         f"\n\tK2 Disparity Score: {data.get('k2_disparity_score', 'N/A')},"
    #         f"\n\tDiamond Identity: {data.get('diamond_identity', 'N/A')},"
    #         f"\n\tDisparity Score: {data.get('disparity', 'N/A')},"
    #         f"\n\tHMP Percentile: {data.get('hmp_percentile', 'N/A')},"
    #         f"\n\tAccessions: {data.get('accessions', 0)},"
    #         f"\n\tMicrobert Prob: {data.get('mmbert', 'N/A')},"
    #         f"\n\tMembers : {len(data.get('members', []))},"
    #         f"\n\tHigh Cons: {data.get('high_cons', False)},"
    #         f"\n\tPathogenic Strains: {[x.get('name') for x in data.get('members', []) if x.get('is_pathogen') in ['Primary', 'Potential', 'Opportunistic']]},"
    #         f"\n\tIs Pathogen: {data.get('is_pathogen', 'N/A')},"
    #         f"\n\tAnnotation Class: {data.get('annClass', 'N/A')},"
    #         f"\n\tMicrobial Category: {data.get('microbial_category', 'N/A')},"
    #         f"\n\tFinal Score: {data.get('tass_score', 'N/A')}\n\n+________________________________\n"
    #     )
    # ── Control comparison annotation ────────────────────────────────────────
    # If negative and/or positive control JSONs were provided, load them and
    # annotate each group + member with fold-change metrics.  These are purely
    # informational annotations — the TASS score is NOT modified.
    _neg_index = load_control_data(args.negative_controls) if args.negative_controls else None
    _pos_index = load_control_data(args.positive_controls) if args.positive_controls else None

    if _neg_index or _pos_index:
        _neg = _neg_index or {"by_toplevelkey": {}, "by_key": {}, "by_subkey": {}}
        _pos = _pos_index or {"by_toplevelkey": {}, "by_key": {}, "by_subkey": {}}
        _ctrl_threshold = args.control_fold_threshold
        _ctrl_annotated = 0

        for group in final_json:
            # Group-level comparison (toplevelkey)
            grp_ctrl = compute_control_comparison(
                data=group, neg_index=_neg, pos_index=_pos,
                fold_threshold=_ctrl_threshold, level="toplevelkey",
            )
            if grp_ctrl:
                group['control_comparison'] = grp_ctrl
                _ctrl_annotated += 1

            # Subkey-level comparison (species) and strain-level (nested)
            for subkey_member in group.get('members', []):
                # Compare at subkey level (species)
                sk_ctrl_subkey = compute_control_comparison(
                    data=subkey_member, neg_index=_neg, pos_index=_pos,
                    fold_threshold=_ctrl_threshold, level="subkey",
                )
                subkey_member['control_comparison'] = {}
                if sk_ctrl_subkey:
                    subkey_member['control_comparison']['by_subkey'] = sk_ctrl_subkey
                    for _f in ('neg_max_tass', 'neg_max_reads', 'tass_fold_over_neg',
                               'reads_fold_over_neg', 'tass_fold_over_pos',
                               'reads_fold_over_pos', 'control_flag',
                               'neg_control_values', 'pos_control_values',
                               'pos_min_tass', 'pos_min_reads'):
                        subkey_member['control_comparison'][_f] = sk_ctrl_subkey.get(_f)

                # Strain-level comparison (nested members of the subkey)
                for strain in subkey_member.get('members', []):
                    s_ctrl_key = compute_control_comparison(
                        data=strain, neg_index=_neg, pos_index=_pos,
                        fold_threshold=_ctrl_threshold, level="key",
                    )
                    s_ctrl_subkey = compute_control_comparison(
                        data=strain, neg_index=_neg, pos_index=_pos,
                        fold_threshold=_ctrl_threshold, level="subkey",
                    )
                    strain['control_comparison'] = {}
                    if s_ctrl_key:
                        strain['control_comparison']['by_key'] = s_ctrl_key
                    if s_ctrl_subkey:
                        strain['control_comparison']['by_subkey'] = s_ctrl_subkey
                    _best_ctrl = s_ctrl_key or s_ctrl_subkey
                    if _best_ctrl:
                        for _f in ('neg_max_tass', 'neg_max_reads', 'tass_fold_over_neg',
                                   'reads_fold_over_neg', 'tass_fold_over_pos',
                                   'reads_fold_over_pos', 'control_flag',
                                   'neg_control_values', 'pos_control_values',
                                   'pos_min_tass', 'pos_min_reads'):
                            strain['control_comparison'][_f] = _best_ctrl.get(_f)

        if _ctrl_annotated:
            print(f"Control comparison: annotated {_ctrl_annotated} species groups "
                  f"(neg={len(args.negative_controls or [])} files, "
                  f"pos={len(args.positive_controls or [])} files, "
                  f"fold_threshold={_ctrl_threshold})")

        # Detect positive control organisms missing from the sample
        if _pos and not args.hide_missing_pos_controls:
            _missing_pos = find_missing_positive_controls(
                final_json, _pos, levels=args.missing_pos_levels)
            if _missing_pos:
                print(f"Missing positive controls: {len(_missing_pos)} organism(s) "
                      f"in positive control not found in sample "
                      f"(levels={args.missing_pos_levels})")
        else:
            _missing_pos = []
    else:
        _missing_pos = []

    # ── In-silico control comparison annotation ──────────────────────────────
    # Same pattern as lab controls: load the insilico JSON(s), index by key
    # levels, compute fold-change metrics, and annotate each organism.
    # We split by simulator type (ISS vs NanoSim) for per-type metrics tables.
    _missing_insilico = []

    def _classify_insilico_files(file_list):
        """Split insilico control files into simulator-type buckets."""
        buckets = {}
        for fpath in (file_list or []):
            bname = os.path.basename(fpath).lower()
            if '_insilico_iss' in bname or '_iss.' in bname:
                buckets.setdefault('iss', []).append(fpath)
            elif '_insilico_nanosim' in bname or '_nanosim.' in bname:
                buckets.setdefault('nanosim', []).append(fpath)
            else:
                buckets.setdefault('unknown', []).append(fpath)
        return buckets

    _isil_buckets = _classify_insilico_files(args.insilico_controls)
    # Also build a combined index for the merged Ctrl spark bar annotation
    _insilico_index = load_control_data(args.insilico_controls) if args.insilico_controls else None
    _per_type_missing = {}  # sim_type -> list of missing entries

    if _insilico_index:
        # Treat insilico as a positive-like control: we compare sample vs
        # what the simulation produced.  Use positive-control slots in the
        # metrics so fold-over-pos semantics apply (sample / insilico).
        _empty_neg = {"by_toplevelkey": {}, "by_key": {}, "by_subkey": {}}
        _insilico_annotated = 0

        for group in final_json:
            grp_isil = compute_control_comparison(
                data=group, neg_index=_empty_neg, pos_index=_insilico_index,
                fold_threshold=args.control_fold_threshold, level="toplevelkey",
            )
            if grp_isil:
                group['insilico_comparison'] = grp_isil
                _insilico_annotated += 1

            for subkey_member in group.get('members', []):
                # Subkey-level insilico comparison
                sk_isil = compute_control_comparison(
                    data=subkey_member, neg_index=_empty_neg, pos_index=_insilico_index,
                    fold_threshold=args.control_fold_threshold, level="subkey",
                )
                subkey_member['insilico_comparison'] = {}
                if sk_isil:
                    subkey_member['insilico_comparison']['by_subkey'] = sk_isil
                    for _f in ('pos_min_tass', 'pos_min_reads',
                               'tass_fold_over_pos', 'reads_fold_over_pos',
                               'pos_control_values'):
                        subkey_member['insilico_comparison'][_f] = sk_isil.get(_f)
                    subkey_member['insilico_comparison']['insilico_tass'] = sk_isil.get('pos_min_tass')
                    subkey_member['insilico_comparison']['insilico_reads'] = sk_isil.get('pos_min_reads')
                    subkey_member['insilico_comparison']['tass_fold_over_insilico'] = sk_isil.get('tass_fold_over_pos')
                    subkey_member['insilico_comparison']['reads_fold_over_insilico'] = sk_isil.get('reads_fold_over_pos')

                # Strain-level insilico comparison (nested members)
                for strain in subkey_member.get('members', []):
                    s_isil_key = compute_control_comparison(
                        data=strain, neg_index=_empty_neg, pos_index=_insilico_index,
                        fold_threshold=args.control_fold_threshold, level="key",
                    )
                    s_isil_subkey = compute_control_comparison(
                        data=strain, neg_index=_empty_neg, pos_index=_insilico_index,
                        fold_threshold=args.control_fold_threshold, level="subkey",
                    )
                    strain['insilico_comparison'] = {}
                    if s_isil_key:
                        strain['insilico_comparison']['by_key'] = s_isil_key
                    if s_isil_subkey:
                        strain['insilico_comparison']['by_subkey'] = s_isil_subkey
                    _best_isil = s_isil_key or s_isil_subkey
                    if _best_isil:
                        for _f in ('pos_min_tass', 'pos_min_reads',
                                   'tass_fold_over_pos', 'reads_fold_over_pos',
                                   'pos_control_values'):
                            strain['insilico_comparison'][_f] = _best_isil.get(_f)
                        strain['insilico_comparison']['insilico_tass'] = _best_isil.get('pos_min_tass')
                        strain['insilico_comparison']['insilico_reads'] = _best_isil.get('pos_min_reads')
                        strain['insilico_comparison']['tass_fold_over_insilico'] = _best_isil.get('tass_fold_over_pos')
                        strain['insilico_comparison']['reads_fold_over_insilico'] = _best_isil.get('reads_fold_over_pos')

        if _insilico_annotated:
            print(f"In-silico comparison: annotated {_insilico_annotated} species groups "
                  f"(insilico={len(args.insilico_controls or [])} files, "
                  f"fold_threshold={args.control_fold_threshold})")

        # ── Per-simulator-type annotation (for separate metrics tables) ────
        # Load each simulator type's files separately and compute per-type
        # comparison data stored under insilico_comparison_<type>
        for _sim_type, _sim_files in _isil_buckets.items():
            _type_index = load_control_data(_sim_files)
            if not _type_index:
                continue
            _type_key = f"insilico_comparison_{_sim_type}"
            for group in final_json:
                grp_isil_t = compute_control_comparison(
                    data=group, neg_index=_empty_neg, pos_index=_type_index,
                    fold_threshold=args.control_fold_threshold, level="toplevelkey",
                )
                if grp_isil_t:
                    group[_type_key] = grp_isil_t
                for subkey_member in group.get('members', []):
                    sk_isil_t = compute_control_comparison(
                        data=subkey_member, neg_index=_empty_neg, pos_index=_type_index,
                        fold_threshold=args.control_fold_threshold, level="subkey",
                    )
                    if sk_isil_t:
                        subkey_member[_type_key] = {
                            'insilico_tass': sk_isil_t.get('pos_min_tass'),
                            'insilico_reads': sk_isil_t.get('pos_min_reads'),
                            'tass_fold_over_insilico': sk_isil_t.get('tass_fold_over_pos'),
                            'reads_fold_over_insilico': sk_isil_t.get('reads_fold_over_pos'),
                            'pos_control_values': sk_isil_t.get('pos_control_values'),
                        }
                    for strain in subkey_member.get('members', []):
                        s_isil_t = compute_control_comparison(
                            data=strain, neg_index=_empty_neg, pos_index=_type_index,
                            fold_threshold=args.control_fold_threshold, level="key",
                        ) or compute_control_comparison(
                            data=strain, neg_index=_empty_neg, pos_index=_type_index,
                            fold_threshold=args.control_fold_threshold, level="subkey",
                        )
                        if s_isil_t:
                            strain[_type_key] = {
                                'insilico_tass': s_isil_t.get('pos_min_tass'),
                                'insilico_reads': s_isil_t.get('pos_min_reads'),
                                'tass_fold_over_insilico': s_isil_t.get('tass_fold_over_pos'),
                                'reads_fold_over_insilico': s_isil_t.get('reads_fold_over_pos'),
                                'pos_control_values': s_isil_t.get('pos_control_values'),
                            }

            # Per-type missing organisms
            _type_missing = find_missing_positive_controls(
                final_json, _type_index, levels=["key", "subkey"])
            if _type_missing:
                for entry in _type_missing:
                    entry['control_source'] = f'insilico_{_sim_type}'
                    entry['simulator_type'] = _sim_type
                    _cat = 'Uncategorized'
                    _entry_id = str(entry.get('id', ''))
                    _entry_name = entry.get('name', '')
                    _pinfo = pathogens.get(_entry_id) or pathogens.get(_entry_name)
                    if _pinfo:
                        _raw_cat = _pinfo.get('callclass', 'Uncategorized')
                        if _raw_cat:
                            _raw_lower = str(_raw_cat).strip().lower()
                            if 'primary' in _raw_lower:
                                _cat = 'Primary'
                            elif 'opportunistic' in _raw_lower:
                                _cat = 'Opportunistic'
                            elif 'potential' in _raw_lower:
                                _cat = 'Potential'
                            elif 'commensal' in _raw_lower:
                                _cat = 'Commensal'
                    entry['microbial_category'] = _cat
                _per_type_missing[_sim_type] = _type_missing

            # Per-type sample-only organisms
            _type_sample_only = _find_sample_only_organisms(final_json, _type_index)
            if _type_sample_only:
                for group in final_json:
                    tlk = str(group.get('toplevelkey', group.get('key', '')))
                    if tlk and tlk in _type_sample_only:
                        if _type_key not in group:
                            group[_type_key] = {}
                        if isinstance(group[_type_key], dict):
                            group[_type_key]['missing_from_insilico'] = True

        # Detect organisms present in insilico but missing from sample (combined)
        # Use key/subkey levels for species-level resolution (not toplevelkey/genus)
        _missing_insilico = find_missing_positive_controls(
            final_json, _insilico_index, levels=["key", "subkey"])
        if _missing_insilico:
            # Tag as insilico-origin and enrich with microbial category from pathogens dict
            for entry in _missing_insilico:
                entry['control_source'] = 'insilico'
                # Look up microbial category using taxid or name from pathogens dict
                _cat = 'Uncategorized'
                _entry_id = str(entry.get('id', ''))
                _entry_name = entry.get('name', '')
                _pinfo = pathogens.get(_entry_id) or pathogens.get(_entry_name)
                if _pinfo:
                    _raw_cat = _pinfo.get('callclass', 'Uncategorized')
                    # Normalize to standard category names
                    if _raw_cat:
                        _raw_lower = str(_raw_cat).strip().lower()
                        if 'primary' in _raw_lower:
                            _cat = 'Primary'
                        elif 'opportunistic' in _raw_lower:
                            _cat = 'Opportunistic'
                        elif 'potential' in _raw_lower:
                            _cat = 'Potential'
                        elif 'commensal' in _raw_lower:
                            _cat = 'Commensal'
                entry['microbial_category'] = _cat
            print(f"Missing in-silico controls: {len(_missing_insilico)} organism(s) "
                  f"in in-silico control not found in sample")

        # Also detect organisms in sample but missing from insilico (combined)
        _sample_only = _find_sample_only_organisms(final_json, _insilico_index)
        if _sample_only:
            print(f"Sample-only organisms: {len(_sample_only)} organism(s) "
                  f"in sample not found in in-silico control")
            # Store on each relevant group/member
            for group in final_json:
                tlk = str(group.get('toplevelkey', group.get('key', '')))
                if tlk and tlk in _sample_only:
                    if 'insilico_comparison' not in group:
                        group['insilico_comparison'] = {}
                    group['insilico_comparison']['missing_from_insilico'] = True

    # ── Protein annotation enrichment ─────────────────────────────────────────
    # If an annotate_report TSV is provided (from annotate_report.py), load it
    # and attach matching annotations to each organism group/member by
    # species_taxid ↔ subkey.  Also try genus_taxid ↔ toplevelkey fallback.
    if args.annotate_report and os.path.exists(args.annotate_report):
        print(f"Loading protein annotation report from {args.annotate_report}")
        if args.annotate_report.endswith('.xlsx') or args.annotate_report.endswith('.xls'):
            _annot_df = pd.read_excel(args.annotate_report, dtype=str)
        elif args.annotate_report.endswith('.csv'):
            _annot_df = pd.read_csv(args.annotate_report, dtype=str)
        else:
            _annot_df = pd.read_csv(args.annotate_report, sep='\t', dtype=str)
        _annot_df.columns = _annot_df.columns.str.strip()
        # Build lookup: species_taxid → list of annotation dicts
        _annot_by_species = defaultdict(list)
        _annot_by_genus = defaultdict(list)
        _annot_cols = [
            'sseqid', 'pident', 'evalue', 'bitscore', 'source_id',
            'gene_name', 'product', 'classification', 'antibiotics_class',
            'antibiotics', 'organism', 'genus', 'species', 'property',
            'source', 'level', 'host_name',
        ]
        _annot_numeric_cols = {'pident', 'evalue', 'bitscore'}
        def _coerce(col, val):
            if pd.isna(val):
                return None
            if col in _annot_numeric_cols:
                try:
                    return float(val)
                except (ValueError, TypeError):
                    return val
            return val
        _available_cols = [c for c in _annot_cols if c in _annot_df.columns]
        for _, row in _annot_df.iterrows():
            entry = {c: _coerce(c, row.get(c)) for c in _available_cols}
            sp_taxid = str(row.get('species_taxid', '')).strip()
            gn_taxid = str(row.get('genus_taxid', '')).strip()
            try:
                pident = float(row.get('pident'))
            except (ValueError, TypeError):
                pident = None
            if pident is not None and pident < args.pident:
                continue  # skip annotations below identity threshold
            if sp_taxid and sp_taxid != 'nan':
                _annot_by_species[sp_taxid].append(entry)
            if gn_taxid and gn_taxid != 'nan':
                _annot_by_genus[gn_taxid].append(entry)

        _annot_matched = 0
        for group in final_json:
            tlk = str(group.get('toplevelkey', group.get('key', '')))
            # Attach at genus (toplevel) level
            if tlk in _annot_by_genus:
                # Deduplicate by gene_name
                _seen_genes = set()
                _unique = []
                for a in _annot_by_genus[tlk]:
                    gn = a.get('gene_name', '')
                    if gn not in _seen_genes:
                        _seen_genes.add(gn)
                        _unique.append(a)
                group['protein_annotations_genus'] = _unique

            for subkey_member in group.get('members', []):
                sk = str(subkey_member.get('subkey', subkey_member.get('key', '')))
                if sk in _annot_by_species:
                    _seen_genes = set()
                    _unique = []
                    for a in _annot_by_species[sk]:
                        gn = a.get('gene_name', '')
                        if gn not in _seen_genes:
                            _seen_genes.add(gn)
                            _unique.append(a)
                    subkey_member['protein_annotations'] = _unique
                    _annot_matched += 1

                # Also propagate to individual strains via taxdump hierarchy
                for strain in subkey_member.get('members', []):
                    strain_key = str(strain.get('key', ''))
                    # Try direct match first, then walk up to species via taxdump
                    matched_annots = []
                    if strain_key in _annot_by_species:
                        matched_annots = _annot_by_species[strain_key]
                    elif taxdump and strain_key in taxdump:
                        # Walk up the taxonomy to find species-level match
                        _current = strain_key
                        _visited = set()
                        while _current and _current not in _visited:
                            _visited.add(_current)
                            if _current in _annot_by_species:
                                matched_annots = _annot_by_species[_current]
                                break
                            _parent = taxdump.get(_current, {}).get('parent', '')
                            if _parent == _current:
                                break
                            _current = _parent
                    if matched_annots:
                        _seen_genes = set()
                        _unique = []
                        for a in matched_annots:
                            gn = a.get('gene_name', '')
                            if gn not in _seen_genes:
                                _seen_genes.add(gn)
                                _unique.append(a)
                        strain['protein_annotations'] = _unique

        print(f"Protein annotations: matched {_annot_matched} species/subkey groups, "
              f"{len(_annot_by_species)} species taxids in annotation file, "
              f"{len(_annot_by_genus)} genus taxids")
    elif args.annotate_report:
        print(f"WARNING: annotate_report file not found: {args.annotate_report}")

    # ── Build structured output with metadata ────────────────────────────────
    _all_keys = set()
    _all_subkeys = set()
    _all_toplevelkeys = set()
    _total_organism_reads = 0
    for grp in final_json:
        _all_toplevelkeys.add(grp.get('toplevelkey', grp.get('key', '')))
        for sk_m in grp.get('members', []):
            _all_subkeys.add(sk_m.get('subkey', sk_m.get('key', '')))
            for strain in sk_m.get('members', []):
                _all_keys.add(strain.get('key', ''))
                _total_organism_reads += float(strain.get('numreads', 0))
    # ── Build per-contig histogram data BEFORE stripping covered_regions ────────
    # Collect per-accession (contig) stats grouped by strain key so the HTML
    # report can render a per-contig reads/depth bar chart for each organism.
    _contig_by_key   = defaultdict(list)
    _depth_hist_by_key = defaultdict(lambda: {'0x': 0, '1-5x': 0, '5-10x': 0, '10-50x': 0, '>50x': 0})

    def _build_depth_hist(covered_regions, genome_len):
        """Return {bucket: base_count} from a list of (start, end, depth) tuples."""
        _hist = {'0x': max(0, int(genome_len)), '1-5x': 0, '5-10x': 0, '10-50x': 0, '>50x': 0}
        for _s, _e, _d in (covered_regions or []):
            _b = max(0, _e - _s)
            _hist['0x'] = max(0, _hist['0x'] - _b)
            if _d <= 5:
                _hist['1-5x'] += _b
            elif _d <= 10:
                _hist['5-10x'] += _b
            elif _d <= 50:
                _hist['10-50x'] += _b
            else:
                _hist['>50x'] += _b
        return _hist

    _breadth_bin_size = getattr(args, 'breadth_bin_size', 2000) or 0

    def _build_positional_bins(covered_regions, genome_len, bin_size):
        """Return a compact list of % covered values (0–100), one per genome bin.

        Each bin covers ``bin_size`` bp.  The value for each bin is the
        fraction of base-pairs in that bin that are covered by at least one
        read, expressed as a percentage (0.0–100.0) and rounded to 1 decimal
        place — matching the samtools coverage histogram convention.

        ``covered_regions`` is a list of non-overlapping (start, end, depth)
        tuples produced by the sweep-line in count_reference_hits(); because
        they are non-overlapping we can sum the raw overlap lengths without
        risk of double-counting.
        """
        _glen = int(genome_len)
        if not _glen or not covered_regions or not bin_size:
            return None
        _n = (_glen + bin_size - 1) // bin_size
        _covered_bp = [0.0] * _n       # total covered bp in each bin
        for _s, _e, _d in covered_regions:
            # _d > 0 guaranteed for all covered_regions entries
            _bi0 = int(_s) // bin_size
            _bi1 = min(_n - 1, (max(int(_s), int(_e) - 1)) // bin_size)
            for _b in range(_bi0, _bi1 + 1):
                _blo = _b * bin_size
                _bhi = min((_b + 1) * bin_size, _glen)
                _ov  = max(0, min(int(_e), _bhi) - max(int(_s), _blo))
                _covered_bp[_b] += _ov
        _pcts = []
        for _b in range(_n):
            _blo = _b * bin_size
            _bhi = min((_b + 1) * bin_size, _glen)
            _blen = _bhi - _blo
            _pct = min(100.0, _covered_bp[_b] / _blen * 100) if _blen > 0 else 0.0
            _pcts.append(round(_pct, 1))
        return _pcts

    def _merge_covered_intervals(regs):
        """Merge a strain's covered_regions into a compact, non-overlapping list
        of [start, end) runs in the concatenated per-strain coordinate space,
        returned flat as [s0, e0, s1, e1, ...].

        This is the minimal positional information the report needs to compute an
        EXACT breadth union across the samples of a merged specimen: two samples'
        runs can be OR-ed together and re-binned, so coverage that lands in the
        gaps of another sample is counted (per-bin max would drop it). Flat form
        keeps the JSON small; runs are already sparse for real genomes.
        """
        _iv = sorted((int(_s), int(_e)) for (_s, _e, _d) in regs if int(_e) > int(_s))
        if not _iv:
            return []
        _merged = []
        _cs, _ce = _iv[0]
        for _s, _e in _iv[1:]:
            if _s <= _ce:
                if _e > _ce:
                    _ce = _e
            else:
                _merged.append(_cs); _merged.append(_ce)
                _cs, _ce = _s, _e
        _merged.append(_cs); _merged.append(_ce)
        return _merged

    # Cap on flattened interval count per strain (2 numbers per run). Beyond this
    # the run list would bloat the JSON; such strains simply omit covered_intervals
    # and the report falls back to the per-bin-max union for them. Sized to
    # comfortably hold even a large, fragmented bacterial genome (e.g. a ~7 Mbp
    # reference with tens of thousands of covered runs); pathological cases fall
    # back rather than bloat the report.
    _MAX_COVERED_INTERVAL_NUMS = 300000

    # ── Breadth histogram: always exactly 100 bins per strain ─────────────────
    # Pass 1 (inline, during the existing contig loop below): collect each
    # accession's covered_regions offset into a per-strain coordinate space so
    # that multi-contig organisms are treated as one continuous sequence.
    # Pass 2 (after the loop): compute bin_size = total_len // 100 and build.
    _N_BREADTH_BINS = 100
    _breadth_regs_by_key   = {}   # skey -> list of (start, end, depth) in genome coords
    _breadth_len_by_key    = {}   # skey -> total concatenated length
    _breadth_breaks_by_key = {}   # skey -> list of base-coord offsets (one per contig)
    _breadth_names_by_key  = {}   # skey -> list of accession names in break order
    _breadth_bins_by_key   = {}   # filled in pass 2

    # With a region mask the breadth histogram is drawn in ORIGINAL reference
    # coordinates (so positions stay meaningful) with a per-bin masked-% overlay;
    # every scored metric above used the compressed, mask-free coordinates.
    _breadth_mask_by_key = defaultdict(list)   # skey -> [(RefMask, offset)]
    # ... and a second, SCORED-ONLY histogram over the compressed coordinates
    # (just the kept / targeted bases, concatenated), so a genome that is 99 %
    # masked still gets a readable track. Built only for masked strains.
    _scored_regs_by_key = defaultdict(list)    # skey -> [(s, e, d)] scored coords
    _scored_len_by_key = {}                    # skey -> total scored bp
    _scored_segs_by_key = defaultdict(list)    # skey -> [(scored_offset, RefMask|None, kept_len, acc)]
    _mask_regions_by_key = defaultdict(list)   # skey -> [{accession, intervals}]
    for _acc, _hit in reference_hits.items():
        _skey = str(_hit.get('key', _acc))
        _numreads  = int(_hit.get('numreads', 0) or 0)
        _length    = int(_hit.get('length', 0) or 0)
        _covered   = int(_hit.get('covered_bases', 0) or 0)
        _depth     = float(_hit.get('meandepth', 0) or 0)
        _cov       = round(_covered / max(1, _length), 5)
        # Compute per-contig depth histogram so the heatmap can filter by accession
        _cov_regs = _hit.get('covered_regions', [])
        _acc_rm = None
        _plot_regs, _plot_len = _cov_regs, _length
        if _region_mask is not None:
            _len_full = int(_hit.get('length_full', _length) or 0)
            _acc_rm = _region_mask.build(_acc, _len_full)
            if _acc_rm is not None:
                _plot_regs = _hit.get('covered_regions_orig') or []
                _plot_len = _len_full
                if _numreads > 0 or _hit.get('mask_reads_masked', 0):
                    _ivs = _acc_rm.kept if _region_mask.mode == 'target' else _acc_rm.masked
                    _mask_regions_by_key[_skey].append({
                        'accession': _acc,
                        'length': _len_full,
                        'kind': 'target' if _region_mask.mode == 'target' else 'masked',
                        'intervals': [[int(a), int(b)] for a, b in _ivs[:int(args.mask_regions_json_max)]],
                        'truncated': len(_ivs) > int(args.mask_regions_json_max),
                    })
        _acc_hist = {}
        if _cov_regs and _length > 0:
            _acc_hist = _build_depth_hist(_cov_regs, _length)
            for _bkt, _cnt in _acc_hist.items():
                _depth_hist_by_key[_skey][_bkt] += _cnt
            # Pass 1: offset this accession's regions into genome coordinates
            if _breadth_bin_size >= 0:   # 0 still triggers 100-bin mode
                _offset = _breadth_len_by_key.get(_skey, 0)
                if _skey not in _breadth_regs_by_key:
                    _breadth_regs_by_key[_skey]  = []
                    _breadth_breaks_by_key[_skey] = []
                    _breadth_names_by_key[_skey]  = []
                _breadth_breaks_by_key[_skey].append(_offset)
                _breadth_names_by_key[_skey].append(_acc)
                for (_s, _e, _d) in _plot_regs:
                    _breadth_regs_by_key[_skey].append((_s + _offset, _e + _offset, _d))
                if _acc_rm is not None:
                    _breadth_mask_by_key[_skey].append((_acc_rm, _offset))
                _breadth_len_by_key[_skey] = _offset + _plot_len
                if _region_mask is not None and _length > 0:
                    _soff = _scored_len_by_key.get(_skey, 0)
                    _scored_segs_by_key[_skey].append((_soff, _acc_rm, _length, _acc))
                    for (_s, _e, _d) in _cov_regs:      # already in compressed coords
                        _scored_regs_by_key[_skey].append((_s + _soff, _e + _soff, _d))
                    _scored_len_by_key[_skey] = _soff + _length
        _contig_entry = {
            'name':          _acc,
            'length':        _length,
            'reads':         _numreads,
            'mean_depth':    round(_depth, 3),
            'covered_bases': _covered,
            'coverage':      _cov,
        }
        if _region_mask is not None:
            _contig_entry['length_full'] = int(_hit.get('length_full', _length) or 0)
            _contig_entry['masked_bp'] = int(_hit.get('masked_bp', 0) or 0)
            _contig_entry['reads_masked'] = int(_hit.get('mask_reads_masked', 0) or 0)
        if _acc_hist and any(_acc_hist.values()):
            _contig_entry['depth_histogram'] = _acc_hist
        _contig_by_key[_skey].append(_contig_entry)

    def _build_scored_hist(skey):
        """Breadth bins over the scored (compressed) coordinates of one strain,
        with each bin's start mapped back to its original contig position and
        the bins where one kept region ends and the next begins (a jump in
        original coordinates) so the report can mark them."""
        import bisect as _bis
        _segs = _scored_segs_by_key.get(skey) or []
        _tot = int(_scored_len_by_key.get(skey) or 0)
        if not _segs or _tot <= 0:
            return None
        _nt = max(_N_BREADTH_BINS, len(_segs) * 5)
        _bs = max(1, (_tot + _nt - 1) // _nt)
        _bins = _build_positional_bins(_scored_regs_by_key.get(skey) or [], _tot, _bs)
        if not _bins:
            return None
        _offs = [o for o, _, _, _ in _segs]
        _orig = []
        for _b in range(len(_bins)):
            _p = _b * _bs
            _si = max(0, _bis.bisect_right(_offs, _p) - 1)
            _o, _rm, _kl, _a = _segs[_si]
            _q = min(_p - _o, max(0, _kl - 1))
            _orig.append(int(_rm.to_original(_q)) if _rm is not None else int(_q))
        _gaps, _GAP_CAP = set(), 5000
        for _o, _rm, _kl, _a in _segs:
            if _rm is None:
                continue
            for _i in range(1, len(_rm.kept)):
                _gaps.add((_o + _rm._cum[_i]) // _bs)
                if len(_gaps) > _GAP_CAP:
                    break
        import base64 as _b64s
        return {
            'bin_size': _bs,
            'total_len': _tot,
            'b64': _b64s.b64encode(bytes([min(255, round(v)) for v in _bins])).decode(),
            'breaks': [max(0, o // _bs) for o in _offs],
            'contig_names': [a for _, _, _, a in _segs],
            'orig_start': _orig,
            'gap_bins': sorted(_gaps)[:_GAP_CAP],
            'gaps_truncated': len(_gaps) > _GAP_CAP,
        }

    # Pass 2: one call to _build_positional_bins per strain with adaptive bin size.
    # Target bins = max(100, n_contigs * 5) so every contig gets at least 5 bins.
    if _breadth_bin_size >= 0:
        for _skey, _total_len in _breadth_len_by_key.items():
            if not _total_len:
                continue
            _n_contigs = len(_breadth_breaks_by_key.get(_skey, []))
            _n_target  = max(_N_BREADTH_BINS, _n_contigs * 5)
            _bsz       = max(1, (_total_len + _n_target - 1) // _n_target)
            _bins = _build_positional_bins(_breadth_regs_by_key[_skey], _total_len, _bsz)
            if _bins:
                # Convert base-coord offsets to bin indices for the contig dividers
                _brk_bins = [max(0, b // _bsz) for b in _breadth_breaks_by_key[_skey]]
                _breadth_bins_by_key[_skey] = {
                    'bin_size':     _bsz,
                    'total_len':    _total_len,
                    'bins':         _bins,
                    'breaks':       _brk_bins,
                    'contig_names': _breadth_names_by_key.get(_skey, []),
                }
                if _breadth_mask_by_key.get(_skey):
                    from mask_regions import mask_fraction_bins as _mfb
                    _mbins = [0.0] * len(_bins)
                    for _rm_i, _off_i in _breadth_mask_by_key[_skey]:
                        _mfb(_rm_i, _rm_i.length, _off_i, _bsz, len(_bins), _mbins)
                    _breadth_bins_by_key[_skey]['mask_bins'] = [
                        min(100.0, 100.0 * _v / _bsz) for _v in _mbins]
                if _breadth_mask_by_key.get(_skey) and _scored_len_by_key.get(_skey):
                    _sc = _build_scored_hist(_skey)
                    if _sc:
                        _breadth_bins_by_key[_skey]['scored'] = _sc
                # Compact covered runs (concatenated coords) so the report can
                # compute an exact breadth union across a specimen's samples.
                _ivals = _merge_covered_intervals(_breadth_regs_by_key[_skey])
                if _ivals and len(_ivals) <= _MAX_COVERED_INTERVAL_NUMS:
                    _breadth_bins_by_key[_skey]['covered_intervals'] = _ivals

    # ── Cross-sample depth profile (Alignment Trends) ────────────────────────
    # Per-accession windowed mean depth + breadth for EVERY accession of the
    # strain (zero-read ones included), each in its own coordinates and on a
    # fixed window ladder so samples line up. See bin/depth_profile.py.
    _depth_profile_by_key = {}
    _dp_target = int(getattr(args, 'depth_profile_windows', 400) or 0)
    if _dp_target > 0:
        try:
            from depth_profile import build_profile as _build_depth_profile
            _dp_accs = defaultdict(list)
            for _acc, _hit in reference_hits.items():
                _dp_accs[str(_hit.get('key', _acc))].append(
                    (_acc, int(_hit.get('length', 0) or 0), _hit.get('covered_regions') or []))
            for _skey, _accs in _dp_accs.items():
                if not any(_r for _, _, _r in _accs):
                    continue
                _rl_n = sum(float(reference_hits[_a].get('numreads', 0) or 0) for _a, _, _ in _accs)
                _rl = (sum(float(reference_hits[_a].get('avg_read_length', 0) or 0) *
                           float(reference_hits[_a].get('numreads', 0) or 0) for _a, _, _ in _accs) / _rl_n
                       if _rl_n else None)
                _prof = _build_depth_profile(_accs, _dp_target, read_len=_rl, reads=_rl_n)
                if _prof:
                    _depth_profile_by_key[_skey] = _prof
        except Exception as _dp_err:
            print(f"WARNING: depth_profile skipped: {_dp_err}")

    # Sort contigs by reads desc, cap at 100 per strain (prevent JSON bloat)
    for _skey in _contig_by_key:
        _contig_by_key[_skey].sort(key=lambda x: x['reads'], reverse=True)
        _contig_by_key[_skey] = _contig_by_key[_skey][:100]

    # Strip covered_regions from JSON output — large and only needed internally
    import copy as _copy
    _json_out = _copy.deepcopy(final_json)
    for _grp in _json_out:
        _grp.pop('covered_regions', None)
        _grp.pop('covered_regions_orig', None)
        for _sk_m in _grp.get('members', []):
            _sk_m.pop('covered_regions', None)
            _sk_m.pop('covered_regions_orig', None)
            for _strain in _sk_m.get('members', []):
                _strain.pop('covered_regions', None)
                _strain.pop('covered_regions_orig', None)

    # ── Annotate taxonomy lineage into JSON output ────────────────────────────
    # Store superkingdom/kingdom, phylum, class, order, family, genus names on
    # every organism entry so downstream tools (make_report.py, heatmap.html)
    # can group / colour by taxonomy without reloading the taxdump.
    _TAX_RANKS = ['domain', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus']

    def _build_lineage(taxid_str):
        """Return {rank: name} dict for the six major ranks above.

        'domain' is resolved with a three-way fallback:
          1. rank == 'domain'
          2. rank == 'superkingdom'  (NCBI uses this instead of domain)
          3. rank == 'acellular root' (viruses / other rootless clades)
        All three are stored under the 'domain' key so downstream code
        has a consistent field regardless of which rank actually existed.
        """
        if not taxdump or not taxdump_names:
            return {}
        lineage = {}
        for _rank in _TAX_RANKS:
            if _rank == 'domain':
                _rid = (
                    get_root(taxid_str, 'domain', taxdump)
                    or get_root(taxid_str, 'superkingdom', taxdump)
                    or get_root(taxid_str, 'acellular root', taxdump)
                )
            else:
                _rid = get_root(taxid_str, _rank, taxdump)
            if _rid:
                _name = taxdump_names.get(str(_rid), '')
                if _name:
                    lineage[_rank] = _name
        return lineage

    if taxdump and taxdump_names:
        for _grp in _json_out:
            # Use species-level subkey for best lineage resolution when available
            _rep_taxid = None
            for _sk_m in _grp.get('members', []):
                _sk_id = str(_sk_m.get('subkey', _sk_m.get('key', '')))
                if _sk_id:
                    _rep_taxid = _sk_id
                    break
            if _rep_taxid is None:
                _rep_taxid = str(_grp.get('toplevelkey', _grp.get('key', '')))
            _grp_lineage = _build_lineage(_rep_taxid)
            _grp['taxonomy'] = _grp_lineage

            for _sk_m in _grp.get('members', []):
                _sk_taxid = str(_sk_m.get('subkey', _sk_m.get('key', '')))
                _sk_lineage = _build_lineage(_sk_taxid) if _sk_taxid else _grp_lineage
                _sk_m['taxonomy'] = _sk_lineage
                for _strain in _sk_m.get('members', []):
                    _strain['taxonomy'] = _sk_lineage
    # ── NCBI FCS assembly-level annotation (--fcs_assembly_table) ───────────
    _fcs_by_acc = {}
    if getattr(args, 'fcs_assembly_table', None) and os.path.exists(args.fcs_assembly_table):
        _fcs_asm = {}
        with open(args.fcs_assembly_table) as _fh:
            _rdr = csv.DictReader(_fh, delimiter='\t')
            for _r in _rdr:
                _a = (_r.get('assembly') or '').strip()
                if _a:
                    _fcs_asm[_a] = _r
        _acc2asm = {}
        if args.match and os.path.exists(args.match):
            with open(args.match) as _fh:
                for _line in _fh:
                    _f = _line.rstrip('\n').split('\t')
                    for _c in _f[1:]:
                        if re.match(r'^GC[AF]_\d+', _c):
                            _acc2asm[_f[0]] = _c
                            break
        for _acc in reference_hits:
            _asm = _acc2asm.get(_acc)
            _r = _fcs_asm.get(_asm) if _asm else None
            if _r is None:
                continue
            def _num(x):
                try:
                    return float(x)
                except (TypeError, ValueError):
                    return None
            _fcs_by_acc[_acc] = {
                'assembly': _asm,
                'screened': _r.get('fcs_source', '') not in ('', 'not_screened'),
                'fraction_contaminated': _num(_r.get('fraction_contaminated')),
                'contaminant_bp': _num(_r.get('total_contaminant_length')),
                'contaminant_sequences': _num(_r.get('total_contaminant_accessions')),
                'masked_in_run_bp': _num(_r.get('masked_bp')),
                'source': _r.get('fcs_source', ''),
            }
        _n_flag = len({v['assembly'] for v in _fcs_by_acc.values() if (v['contaminant_bp'] or 0) > 0})
        print(f"[fcs] assembly-level FCS info for {len({v['assembly'] for v in _fcs_by_acc.values()})} "
              f"assemblies; {_n_flag} flagged as contaminated by NCBI")
        if _mask_summary is None:
            _mask_summary = {'enabled': False}
        _mask_summary['fcs_assemblies'] = len({v['assembly'] for v in _fcs_by_acc.values()})
        _mask_summary['fcs_assemblies_contaminated'] = _n_flag

    # ── Attach per-contig histogram data to JSON strains ─────────────────────
    for _grp in _json_out:
        for _sk_m in _grp.get('members', []):
            for _strain in _sk_m.get('members', []):
                _skey = str(_strain.get('key', ''))
                _contigs = _contig_by_key.get(_skey)
                if _contigs:
                    # Only include contigs with at least 1 read for compactness
                    _covered_contigs = [c for c in _contigs if c['reads'] > 0]
                    if _covered_contigs:
                        _strain['contigs'] = _covered_contigs
                _dhist = dict(_depth_hist_by_key.get(_skey, {}))
                if _dhist and any(_dhist.values()):
                    _strain['depth_histogram'] = _dhist
                _dprof = _depth_profile_by_key.get(_skey)
                if _dprof:
                    _strain['depth_profile'] = _dprof
                _bbins = _breadth_bins_by_key.get(_skey)
                if _bbins and _bbins.get('bins'):
                    import base64 as _b64
                    _encoded = _b64.b64encode(
                        bytes([min(255, round(v)) for v in _bbins['bins']])
                    ).decode()
                    _strain['breadth_histogram'] = {
                        'bin_size':     _bbins['bin_size'],
                        'total_len':    _bbins['total_len'],
                        'b64':          _encoded,
                        'breaks':       _bbins['breaks'],
                        'contig_names': _bbins.get('contig_names', []),
                    }
                    if _bbins.get('mask_bins'):
                        # per-bin % of bases masked (exclude) / outside targets
                        # (target); drawn as a hatched overlay in the report
                        _strain['breadth_histogram']['mask_b64'] = _b64.b64encode(
                            bytes([min(255, round(v)) for v in _bbins['mask_bins']])
                        ).decode()
                        _strain['breadth_histogram']['mask_mode'] = _region_mask.mode
                        # exact share of the genome not scored (masked / outside the
                        # targets), for the histogram legend; the bins are rounded
                        _lf = float(_strain.get('length_full') or 0)
                        if _lf > 0:
                            _strain['breadth_histogram']['mask_pct'] = round(
                                100.0 * float(_strain.get('masked_bp') or 0) / _lf, 3)
                    # Carry the compact covered runs through to the report so it
                    # can compute an EXACT breadth union across a specimen's
                    # samples (per-bin max is only a lower bound). Built in
                    # pass 2 and size-capped there.
                    _ci = _bbins.get('covered_intervals')
                    if _ci:
                        _strain['breadth_histogram']['covered_intervals'] = _ci
                    # scored-regions-only histogram (masked strains; see _build_scored_hist)
                    if _bbins.get('scored'):
                        _strain['breadth_histogram']['scored'] = _bbins['scored']
                if _mask_regions_by_key.get(_skey):
                    _strain['mask_regions'] = _mask_regions_by_key[_skey]
                if _fcs_by_acc:
                    _s_accs = _strain.get('accessions') or [c['name'] for c in (_contigs or [])]
                    _s_fcs = [_fcs_by_acc[a] for a in _s_accs if a in _fcs_by_acc]
                    if _s_fcs:
                        _best = max(_s_fcs, key=lambda v: v.get('contaminant_bp') or 0)
                        _strain['fcs_assembly'] = _best
                        if (_best.get('contaminant_bp') or 0) > 0:
                            _sk_m['fcs_contaminated_member'] = True
                            _grp['fcs_contaminated_member'] = True

    # ── Resolve best cutoffs from thresholds JSON (if available) ──────────
    # Extract per-group best_threshold values so create_report.py can use
    # them instead of its hard-coded sampletype defaults.
    #
    # For 3-key (domain-aware) JSONs we also build:
    #   _best_cutoffs_by_domain: {norm_domain: {granularity: {best_threshold, ...}}}
    # and stamp per-organism threshold overrides directly onto each entry in
    # _json_out so that make_report.py / create_report.py can apply the right
    # cutoff without re-loading the JSON.

    def _extract_groups_cutoffs(config_entry):
        """Return {gran: {best_threshold, fp_le_0_1pct, tp_ge_99_5pct}} from a
        thresholds config entry, or {} if the entry has no 'groups' block."""
        # Null-safe: older / hand-made JSONs may have an empty group ({}), or a null
        # fp_le_0_1pct / tp_ge_99_5pct block when no cutoff met that target.
        _gb = (config_entry or {}).get("groups") or {}
        return {
            _gname: {
                "best_threshold": _scale_tass_value(_gdata.get("best_threshold")),
                "fp_le_0_1pct":  _scale_tass_value((_gdata.get("fp_le_0_1pct") or {}).get("threshold")),
                "tp_ge_99_5pct": _scale_tass_value((_gdata.get("tp_ge_99_5pct") or {}).get("threshold")),
            }
            for _gname, _gdata in _gb.items() if isinstance(_gdata, dict)
        }

    _best_cutoffs = None
    _best_cutoffs_by_domain = {}   # norm_domain → {gran → cutoffs}  (3-key only)

    _adaptive_cutoffs = None   # cutoffs on tass_score_adaptive from the entry's 'adaptive' block (reported only)
    if thresholds_config and _st_entry is not None:
        _best_cutoffs = _extract_groups_cutoffs(_st_entry) or None
        if isinstance(_st_entry.get("adaptive"), dict):
            _adaptive_cutoffs = _extract_groups_cutoffs(_st_entry["adaptive"]) or None
        if _best_cutoffs:
            print(f"  Best cutoffs from thresholds JSON ({_st_key}):")
            for _gn, _gc in _best_cutoffs.items():
                print(f"    {_gn}: best_threshold={_gc['best_threshold']}")

    if _is_3key_thresholds and _domain_thresholds_map:
        for _dom, _dom_entry in _domain_thresholds_map.items():
            _dom_cuts = _extract_groups_cutoffs(_dom_entry)
            if _dom_cuts:
                _best_cutoffs_by_domain[_dom] = _dom_cuts
        if _best_cutoffs_by_domain:
            print(f"  Per-domain cutoffs built for: {sorted(_best_cutoffs_by_domain.keys())}")

    # ── Stamp per-organism threshold overrides into _json_out (3-key mode) ──
    # Each group/subkey/strain gets a 'tass_thresholds' field whose values
    # are drawn from the domain-specific entry, with a fallback to the global
    # _best_cutoffs if no domain match is found.
    if _best_cutoffs_by_domain:
        def _domain_cutoffs_for(lineage_dict):
            """Return the per-granularity cutoff dict for this organism's domain,
            falling back to the global cutoffs if the domain is unknown."""
            _dom_raw = (lineage_dict or {}).get('domain', '')
            _dom_key = _dom_raw.strip().lower()
            return _best_cutoffs_by_domain.get(_dom_key, _best_cutoffs or {})

        for _grp in _json_out:
            _grp_cuts = _domain_cutoffs_for(_grp.get('taxonomy', {}))
            if _grp_cuts:
                _grp['tass_thresholds'] = _grp_cuts
            for _sk_m in _grp.get('members', []):
                _sk_cuts = _domain_cutoffs_for(_sk_m.get('taxonomy', {}))
                if _sk_cuts:
                    _sk_m['tass_thresholds'] = _sk_cuts
                for _strain in _sk_m.get('members', []):
                    _strain_cuts = _domain_cutoffs_for(_strain.get('taxonomy', {}))
                    if _strain_cuts:
                        _strain['tass_thresholds'] = _strain_cuts

    # ── Parse run-level metadata ─────────────────────────────────────────────
    # Priority: --meta_csv (file-based, most reliable) > --run_metadata (JSON string)
    _run_meta = {}
    # 1. Try --meta_csv / --meta_tsv / --meta_xlsx: read the table and find the row matching this sample
    if getattr(args, 'meta_csv', None) and args.meta_csv:
        import os as _os

        _meta_path = args.meta_csv.strip()

        # Ignore the NO_FILE placeholder (empty file passed by Nextflow)
        if _meta_path and _os.path.exists(_meta_path) and _os.path.getsize(_meta_path) > 0:
            try:
                import csv as _csv_mod

                def _norm(s):
                    return str(s).strip().replace(' ', '_').lower() if s is not None else ''

                def _clean_key(k):
                    if k is None:
                        return None
                    k = str(k).strip().lstrip('\ufeff')
                    return k if k else None

                def _clean_val(v):
                    if v is None:
                        return ''
                    return str(v).strip()

                def _iter_rows_from_table(_path):
                    _ext = _os.path.splitext(_path)[1].lower()

                    # CSV / TSV
                    if _ext in ('.csv', '.tsv', '.txt'):
                        _delimiter = '\t' if _ext == '.tsv' else ','

                        # utf-8-sig removes BOM automatically if present
                        with open(_path, newline='', encoding='utf-8-sig') as _fh:
                            _reader = _csv_mod.DictReader(_fh, delimiter=_delimiter)

                            # Clean fieldnames
                            if _reader.fieldnames:
                                _reader.fieldnames = [
                                    _clean_key(f) for f in _reader.fieldnames
                                ]

                            for _row in _reader:
                                _cleaned = {}
                                for _k, _v in _row.items():
                                    _ck = _clean_key(_k)
                                    if _ck is None:
                                        continue
                                    _cleaned[_ck] = _clean_val(_v)
                                yield _cleaned

                    # XLSX
                    elif _ext == '.xlsx':
                        try:
                            from openpyxl import load_workbook
                        except ImportError:
                            raise ImportError("openpyxl is required to read .xlsx metadata files")

                        _wb = load_workbook(_path, read_only=True, data_only=True)
                        _ws = _wb.active

                        _rows = _ws.iter_rows(values_only=True)
                        _header = next(_rows, None)
                        if _header is None:
                            return

                        _fieldnames = [_clean_key(h) for h in _header]

                        for _row in _rows:
                            _cleaned = {}
                            for _k, _v in zip(_fieldnames, _row):
                                if _k is None:
                                    continue
                                _cleaned[_k] = _clean_val(_v)
                            yield _cleaned

                    else:
                        raise ValueError(f"Unsupported metadata file extension: {_ext}")

                _sample_norm = _norm(args.samplename)
                _matched = False

                for _row in _iter_rows_from_table(_meta_path):
                    print(_row.get('sample'), _row)

                    _col = (
                        _row.get('sample')
                        or _row.get('sample_name')
                        or _row.get('samplename')
                        or ''
                    )

                    if _norm(_col) == _sample_norm:
                        for _k, _v in _row.items():
                            if _k in ('sample', 'sample_name', 'samplename'):
                                continue
                            if _v:
                                _run_meta[_k] = _v

                        print(f"[match_paths] Loaded run metadata from table for sample '{args.samplename}': {list(_run_meta.keys())}")
                        _matched = True
                        break

                if not _matched:
                    print(f"[match_paths] WARNING: sample '{args.samplename}' not found in metadata file '{_meta_path}'")

            except Exception as _e:
                print(f"[match_paths] WARNING: Failed to read metadata file '{_meta_path}': {_e}")
    # 2. Fall back to --run_metadata JSON string if CSV lookup gave nothing
    if not _run_meta and getattr(args, 'run_metadata', None) and args.run_metadata:
        try:
            _parsed = _json.loads(args.run_metadata)
            if isinstance(_parsed, dict):
                _run_meta = _parsed
            else:
                print(f"WARNING: --run_metadata is not a JSON object, ignoring: {args.run_metadata}")
        except Exception as _e:
            print(f"WARNING: Failed to parse --run_metadata: {_e}. Value was: {args.run_metadata}")

    #  numeric fields to float where possible
    for _num_key in ('latitude', 'longitude', 'depth', 'salinity'):
        if _num_key in _run_meta and _run_meta[_num_key] is not None:
            try:
                _run_meta[_num_key] = float(_run_meta[_num_key])
            except (ValueError, TypeError):
                pass  # leave as string if conversion fails

    # Split comma-separated host_disease into a list of individual disease values.
    # e.g. "runny stool, cramps, cold-like symptoms" → ["runny stool", "cramps", "cold-like symptoms"]
    if "host_disease" in _run_meta and isinstance(_run_meta.get("host_disease"), str):
        _hd_parts = [_p.strip() for _p in _run_meta["host_disease"].split(",") if _p.strip()]
        if len(_hd_parts) > 1:
            _run_meta["host_disease"] = _hd_parts
        elif _hd_parts:
            _run_meta["host_disease"] = _hd_parts[0]  # single value — keep as plain string

    # ── Build metadata dict: fixed fields first, then ALL run-meta fields ───────
    # Known fixed fields (always present so make_report.py can rely on them)
    _output_metadata = {
        "sample_name":    args.samplename,
        "sample_type":    sampletype,
        "platform":       args.platform,
        # Provenance: simulated datasets are comparison inputs, not samples of the
        # run. Consumers key off this flag rather than guessing from the sample id.
        "insilico":       bool(getattr(args, "insilico", False)),
        "parent_id":      getattr(args, "parent_sample", None),
        "workflow_revision": args.workflow_revision,
        "commit_id":      args.commit_id,
        # ── Run-level metadata: known fields first (backwards compat) ──────────
        "run_id":          _run_meta.get("run_id"),
        "latitude":        _run_meta.get("latitude"),
        "longitude":       _run_meta.get("longitude"),
        "depth":           _run_meta.get("depth"),
        "salinity":        _run_meta.get("salinity"),
        "collection_time": _run_meta.get("collection_time"),
        "location":        _run_meta.get("location"),
        # ── AMD-P / Talos standard metadata fields (always present) ────────────
        # Promoted to first-class known fields so make_report.py / the interactive
        # report can drive geographic, host/disease, and instrument plots from them.
        "organism":                              _run_meta.get("organism"),
        "sample_id":                             _run_meta.get("sample_id"),
        "submitter_organization_name":           _run_meta.get("submitter_organization_name"),
        "sample_origin_country":                 _run_meta.get("sample_origin_country"),
        "sample_origin_state_province_territory": _run_meta.get("sample_origin_state_province_territory"),
        "host_scientific_name":                  _run_meta.get("host_scientific_name"),
        "environmental_site":                    _run_meta.get("environmental_site"),
        "host_disease":                          _run_meta.get("host_disease"),
        "library_preparation_kit":               _run_meta.get("library_preparation_kit"),
        "sequencing_instrument":                 _run_meta.get("sequencing_instrument"),
        "sequencing_protocol_primer_set":        _run_meta.get("sequencing_protocol_primer_set"),
        "sequencing_platform":                   _run_meta.get("sequencing_platform"),
        # ── Any extra schema-agnostic fields from the --meta CSV ───────────────
        **{k: v for k, v in _run_meta.items()
           if k not in {"run_id", "latitude", "longitude", "depth",
                        "salinity", "collection_time", "location",
                        "organism", "sample_id", "submitter_organization_name",
                        "sample_origin_country", "sample_origin_state_province_territory",
                        "sample_origin_county", "host_scientific_name",
                        "environmental_site", "host_disease", "library_preparation_kit",
                        "sequencing_instrument", "sequencing_protocol_primer_set",
                        "sequencing_platform"}},
        "total_reads": total_reads,
        # Size of what went in: read files as supplied, and the reference the
        # reads were aligned to (sequence count / bp from the BAM header).
        "input_data": {
            "bytes": args.input_bytes if args.input_bytes and args.input_bytes > 0 else None,
            "files": [f for f in (args.input_files or "").split(",") if f] or None,
            "reads": total_reads,
        },
        "reference_db": _reference_db,
        "aligned_reads": aligned_reads_total,
        "total_organism_reads": int(_total_organism_reads),
        "num_species_groups": len(final_json),
        "num_keys": len(_all_keys),
        "num_subkeys": len(_all_subkeys),
        "num_toplevelkeys": len(_all_toplevelkeys),
        "minmapq": args.minmapq,
        "masking": _mask_summary,  # None when no --mask_bed; see docs/masking.md
        **({"ungated_minhash": True} if args.ungated_minhash else {}),  # --ungated_minhash
        # multimapper rescue as scored (optimize_mce.py replays the penalty from these)
        "rescue_penalty": {
            "enabled": bool(getattr(args, "rescue_multimapped", True)),
            "in_coverage": bool(getattr(args, "rescue_in_coverage", False)),
            "strength": float(args.rescue_penalty_strength),
            "start": float(args.rescue_penalty_start),
        },
        # shared-read (uniqueness) penalty as scored (optimize_mce.py replays it)
        "uniqueness_penalty": {
            "strength": float(args.uniqueness_penalty_strength),
            "low": float(args.uniqueness_penalty_low),
            "high": float(args.uniqueness_penalty_high),
        },
        "mapq_breadth_power": args.mapq_breadth_power,
        "weights": dict(weights),
        # --adaptive_tass only (absent otherwise, so default output is unchanged)
        **({"adaptive_tass": {**_adaptive.summary(),
                              **({"cutoffs": _adaptive_cutoffs, "cutoffs_source": _st_key} if _adaptive_cutoffs else {})}}
           if _adaptive is not None else {}),
        **({"molecule": _molecule} if _molecule else {}),  # --molecule
        "min_conf_applied": None,  # populated by create_report per-sample
        "best_cutoffs": _best_cutoffs,  # from thresholds JSON; None if not available
        "best_cutoffs_source": (_st_key + (f" ({_molecule})" if (_st_entry or {}).get("molecule_applied") else "")) if _best_cutoffs else None,
        "best_cutoffs_by_domain": _best_cutoffs_by_domain if _best_cutoffs_by_domain else None,
        "preferred_granularity": args.optimize_granularity,
        "control_type": args.control_type,  # "positive", "negative", or None
        "negative_controls_used": [
            os.path.basename(p) for p in (args.negative_controls or [])
        ] or None,
        "positive_controls_used": [
            os.path.basename(p) for p in (args.positive_controls or [])
        ] or None,
        "control_fold_threshold": args.control_fold_threshold if (
            args.negative_controls or args.positive_controls) else None,
        "missing_positive_controls": _missing_pos if _missing_pos else None,
        "insilico_controls_used": [
            os.path.basename(p) for p in (args.insilico_controls or [])
        ] or None,
        "insilico_simulator_types": list(_isil_buckets.keys()) if _isil_buckets else None,
        "missing_insilico_controls": _missing_insilico if _missing_insilico else None,
        "missing_insilico_by_type": _per_type_missing if _per_type_missing else None,
    }
    output_json = {
        "metadata": _output_metadata,
        "organisms": _json_out,
    }
    if _mask_on and (_mask_cmp is not None or args.mask_baseline_json):
        import mask_compare as _mc
        _base_path = args.mask_baseline_json or (
            _mask_cmp["done"] if "done" in _mask_cmp else _mc.wait(_mask_cmp))
        if _base_path:
            try:
                with open(_base_path) as _fh:
                    _base_json = json.load(_fh)
                print(_mc.describe(_mc.merge(
                    output_json, _base_json,
                    source="inline" if _mask_cmp is not None else os.path.basename(_base_path))))
            except Exception as _e:
                print(f"[mask_compare] WARNING: merge failed: {_e}", file=sys.stderr)
    write_to_json(args.output.replace(".tsv", ".json"), output_json)

    # ── Report Metrics (TP/FP analysis with threshold percentiles) ───────────
    if args.report_metrics:
        print("\n" + "=" * 80)
        print("REPORT METRICS: Computing TP/FP metrics from ground-truth read IDs")
        print("=" * 80)

        tp_fp_counts = compute_tp_fp_counts_by_taxid(
            inputfile,
            accession_to_taxid=acc_to_key,
            debug_n=10,
        )

        # Build per-organism table from strain_summary
        organism_rows = []
        for k, data in strain_summary.items():
            taxid_str = str(data.get('key', k))
            tp_reads, fp_reads = tp_fp_counts.get(taxid_str, (0, 0))
            total_rd = tp_reads + fp_reads
            is_tp = tp_reads > 0
            organism_rows.append({
                "name": data.get('name', ''),
                "key": data.get('key', k),
                "subkey": data.get('subkey', ''),
                "subkeyname": data.get('subkeyname', ''),
                "tass_score": round(float(data.get('tass_score', 0)), 6),
                "tp_reads": int(tp_reads),
                "fp_reads": int(fp_reads),
                "total_reads": int(total_rd),
                "classification": "TP" if is_tp else "FP",
                "microbial_category": data.get('microbial_category', 'Uncategorized'),
            })

        # Filter out organisms with zero TP and zero FP reads –
        # they carry no ground-truth signal and skew mean scores.
        organism_rows = [r for r in organism_rows if (r['tp_reads'] + r['fp_reads']) >= 1]

        organism_rows.sort(key=lambda r: r['tass_score'], reverse=True)

        # Compute overall metrics at taxid level
        tp_taxa = [r for r in organism_rows if r['classification'] == 'TP']
        fp_taxa = [r for r in organism_rows if r['classification'] == 'FP']
        n_tp = len(tp_taxa)
        n_fp = len(fp_taxa)
        # FN: taxids that have ground-truth reads but aren't in strain_summary
        strain_taxids = {str(data.get('key', k)) for k, data in strain_summary.items()}
        fn_taxids = [t for t, (tp, fp) in tp_fp_counts.items() if tp > 0 and t not in strain_taxids]
        n_fn = len(fn_taxids)

        precision = n_tp / (n_tp + n_fp) if (n_tp + n_fp) > 0 else 0.0
        recall = n_tp / (n_tp + n_fn) if (n_tp + n_fn) > 0 else 0.0
        f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) > 0 else 0.0

        # Threshold-based percentile analysis
        # At each TASS cutoff, what % of TPs pass and what % of FPs pass
        import numpy as np
        thresholds = sorted(set(
            [float(x) for x in range(1, 100)] +
            [float(x * 10) for x in range(1, 10)]
        ))
        threshold_analysis = []
        for thresh in thresholds:
            tp_pass = sum(1 for r in tp_taxa if r['tass_score'] >= thresh)
            fp_pass = sum(1 for r in fp_taxa if r['tass_score'] >= thresh)
            tp_pct = (tp_pass / n_tp * 100) if n_tp > 0 else 0.0
            fp_pct = (fp_pass / n_fp * 100) if n_fp > 0 else 0.0
            threshold_analysis.append({
                "tass_cutoff": thresh,
                "tp_passing": tp_pass,
                "tp_total": n_tp,
                "tp_percent": round(tp_pct, 2),
                "fp_passing": fp_pass,
                "fp_total": n_fp,
                "fp_percent": round(fp_pct, 2),
            })

        def _build_group_metrics(group_field, acc_map, label):
            counts = compute_tp_fp_counts_by_taxid(
                inputfile,
                accession_to_taxid=acc_map,
                debug_n=10,
            )
            groups = defaultdict(list)
            for _, data in strain_summary.items():
                gval = str(data.get(group_field, data.get("key", "")))
                groups[gval].append(data)

            rows = []
            for gval, members in groups.items():
                tp_reads, fp_reads = counts.get(gval, (0, 0))
                total_rd = tp_reads + fp_reads
                tass_score = max(float(m.get("tass_score", 0)) for m in members) if members else 0.0
                rows.append({
                    "group": gval,
                    "tass_score": round(tass_score, 6),
                    "tp_reads": int(tp_reads),
                    "fp_reads": int(fp_reads),
                    "total_reads": int(total_rd),
                    "classification": "TP" if tp_reads > 0 else "FP",
                    "member_count": len(members),
                })

            # Filter out groups with zero TP and zero FP reads
            rows = [r for r in rows if (r['tp_reads'] + r['fp_reads']) >= 1]

            rows.sort(key=lambda r: r["tass_score"], reverse=True)
            tp_groups = [r for r in rows if r["classification"] == "TP"]
            fp_groups = [r for r in rows if r["classification"] == "FP"]
            n_tp_g = len(tp_groups)
            n_fp_g = len(fp_groups)

            present_groups = set(groups.keys())
            fn_groups = [g for g, (tp, _) in counts.items() if tp > 0 and g not in present_groups]
            n_fn_g = len(fn_groups)

            precision_g = n_tp_g / (n_tp_g + n_fp_g) if (n_tp_g + n_fp_g) > 0 else 0.0
            recall_g = n_tp_g / (n_tp_g + n_fn_g) if (n_tp_g + n_fn_g) > 0 else 0.0
            f1_g = (2 * precision_g * recall_g / (precision_g + recall_g)) if (precision_g + recall_g) > 0 else 0.0

            print(f"\n{label.upper()} METRICS: Precision={precision_g:.4f}  Recall={recall_g:.4f}  F1={f1_g:.4f}")
            print(f"         TP groups={n_tp_g}  FP groups={n_fp_g}  FN groups={n_fn_g}")
            print(f"\n{'GROUP':<28s} {'TASS':>8s} {'CLASS':>5s} {'TP_RD':>8s} {'FP_RD':>8s} {'MEMBERS':>8s}")
            print("-" * 70)
            for r in rows:
                print(f"{r['group'][:27]:<28s} {r['tass_score']:>8.4f} {r['classification']:>5s} "
                      f"{r['tp_reads']:>8d} {r['fp_reads']:>8d} {r['member_count']:>8d}")

            return {
                "summary": {
                    "total_groups": len(rows),
                    "true_positives": n_tp_g,
                    "false_positives": n_fp_g,
                    "false_negatives": n_fn_g,
                    "precision": round(precision_g, 6),
                    "recall": round(recall_g, 6),
                    "f1_score": round(f1_g, 6),
                    "tp_total_reads": sum(r['tp_reads'] for r in rows),
                    "fp_total_reads": sum(r['fp_reads'] for r in rows),
                },
                "groups": rows,
            }

        metrics_report = {
            "summary": {
                "total_organisms": len(organism_rows),
                "true_positives": n_tp,
                "false_positives": n_fp,
                "false_negatives": n_fn,
                "precision": round(precision, 6),
                "recall": round(recall, 6),
                "f1_score": round(f1, 6),
                "tp_total_reads": sum(r['tp_reads'] for r in organism_rows),
                "fp_total_reads": sum(r['fp_reads'] for r in organism_rows),
            },
            "organisms": organism_rows,
            "threshold_analysis": threshold_analysis,
            "subkey_metrics": _build_group_metrics("subkey", acc_to_subkey, "subkey"),
            "toplevelkey_metrics": _build_group_metrics("toplevelkey", acc_to_toplevelkey, "toplevelkey"),
            "weights_used": {k: round(v, 6) for k, v in weights.items()},
        }

        # Write JSON
        metrics_json_path = args.output.replace(".tsv", ".metrics.json")
        write_to_json(metrics_json_path, metrics_report)
        print(f"\nMetrics JSON written to: {metrics_json_path}")

        # Print to stdout
        print(f"\n{'─' * 80}")
        print(f"SUMMARY: Precision={precision:.4f}  Recall={recall:.4f}  F1={f1:.4f}")
        print(f"         TP taxa={n_tp}  FP taxa={n_fp}  FN taxa={n_fn}")
        print(f"         TP reads={metrics_report['summary']['tp_total_reads']}  "
              f"FP reads={metrics_report['summary']['fp_total_reads']}")
        print(f"{'─' * 80}")

        # Organism table
        print(f"\n{'NAME':<40s} {'KEY':<12s} {'SUBKEY':<12s} {'TASS':>8s} {'CLASS':>5s} "
              f"{'TP_RD':>8s} {'FP_RD':>8s} {'CATEGORY':<20s}")
        print("─" * 125)
        for r in organism_rows:
            print(f"{r['name'][:39]:<40s} {str(r['key']):<12s} {str(r['subkey']):<12s} "
                  f"{r['tass_score']:>8.4f} {r['classification']:>5s} "
                  f"{r['tp_reads']:>8d} {r['fp_reads']:>8d} {r['microbial_category']:<20s}")

        # Threshold table
        print(f"\n{'─' * 80}")
        print(f"THRESHOLD ANALYSIS: %% of TP/FP taxa passing at each TASS cutoff")
        print(f"{'─' * 80}")
        print(f"{'TASS_CUTOFF':>12s} {'TP_PASS':>8s} {'TP_%':>8s} {'FP_PASS':>8s} {'FP_%':>8s}")
        print("─" * 50)
        # Print at 0.05 increments for readability on stdout
        for t in threshold_analysis:
            cutoff = t['tass_cutoff']
            if cutoff * 100 % 5 == 0 or cutoff in (0.01, 0.99):
                print(f"{cutoff:>12.2f} {t['tp_passing']:>8d} {t['tp_percent']:>7.1f}% "
                      f"{t['fp_passing']:>8d} {t['fp_percent']:>7.1f}%")

        print(f"\n(Full per-0.01 breakdown available in {metrics_json_path})")
        print("=" * 80)


def random_tweak(weights, scale=0.2):
    """
    Returns a dict, each weight randomly offset by up to ±scale.
    Clamps at 0 (no negative).
    """
    new_w = {}
    for k, v in weights.items():
        delta = random.uniform(-scale, scale)
        candidate = v + delta
        if candidate < 0 :
            candidate = 0.0

        new_w[k] = candidate
    return new_w

def write_to_tsv(output_path, final_scores, header):
    total=0
    fulltotal=0
    with open (output_path, 'w') as file:
        file.write(f"{header}\n")
        for entry in final_scores:
            is_pathogen = normalize_category(entry.get('is_pathogen'))
            formatname = entry.get('formatname', "N/A")
            sample_name = entry.get('sample_name', "N/A")
            ref = entry.get('ref', "N/A")
            # Compute percent_aligned relative to total reads in sample
            _entry_total = entry.get('total_reads', 0)
            _entry_reads = entry.get('reads_aligned', 0)
            percent_aligned = (100 * _entry_reads / _entry_total) if _entry_total > 0 and _entry_reads > 0 else 0
            is_pathogen = normalize_category(entry.get('is_pathogen'))
            status = entry.get('status', "N/A")
            is_annotated= entry.get('is_annotated', "N/A")
            sample_type = entry.get('sample_type', "N/A")
            callfamclass = entry.get('callfamclass', "N/A")
            gini_coefficient = entry.get('gini_coefficient', 0)
            meanbaseq = entry.get('meanbaseq', 0)
            meanmapq = entry.get('meanmapq', 0)
            meancoverage = entry.get('meancoverage', 0)
            meandepth = entry.get('meandepth', 0)
            annClass = entry.get('annClass', "N/A")
            diamond_identity = entry.get('diamond_identity', 0)
            k2_reads = entry.get('k2_reads', 0)
            k2_parent_reads = entry.get('k2_parent_reads', 0)
            mapq_score = entry.get('alignment_score', 0)
            disparity_score = entry.get('disparity_score', 0)
            siblings_score = entry.get('siblings_score', 0)
            tass_score = entry.get('tass_score', 0)
            minhash_score = entry.get('minhash_reduction', entry.get('minhash_score', 0))
            listpathogensstrains = entry.get('listpathogensstrains', [])
            countreads = entry.get('reads_aligned', 0)
            breadth_of_coverage = entry.get('coverage', 0)
            aligned_total = entry.get('total_reads', 0)
            pathogenic_reads = entry.get('pathogenic_reads', 0)
            percent_total = entry.get('percent_total', 0)
            mmbert_proportion = entry.get('mmbert', None)
            k2_disparity_score = entry.get('k2_disparity', 0)
            hmp_percentile = entry.get('hmp_percentile', 0)
            log_breadth_weight = entry.get('log_breadth_weight', 0)
            high_conse = entry.get('high_cons', False)
            mmbert_model = entry.get('mmbert_model', None)
            # if plasmid uper or lower case doesnt matter matches then skip
            if "plasmid" in formatname.lower():
                continue
            if  (is_pathogen == "Primary" or is_pathogen=="Potential" or is_pathogen=="Opportunistic") and tass_score >= 99.0  :
                print(f"Reference: {ref} - {formatname}, High Cons?: {high_conse}")
                print(f"\tIsPathogen: {is_pathogen}")
                print(f"\tPathogenic Strains: {listpathogensstrains}")
                percentreads = f"{100*pathogenic_reads/aligned_total:.1f}" if aligned_total > 0 and pathogenic_reads>0 else 0
                print(f"\tPathogenic SubStrain Reads: {pathogenic_reads} - {percentreads}%")
                print(f"\tAligned Strains:")
                for f in entry.get('fullstrains', []):
                    print(f"\t\t{f}")
                print(f"\tTotal reads: {entry.get('total_reads', 0)}")
                print(f"\tGini Conf: {entry.get('gini_coefficient', 0):.4f}")
                print(f"\tDiamond Identity: {entry.get('diamond_identity', 0):.2f}")
                print(f"\tAlignment Score: {entry.get('alignment_score', 0):.2f}")
                print(f"\t# Reads Aligned: {entry.get('reads_aligned', 0)}")
                print(f"\tDisparity Score: {entry.get('disparity_score', 0):.2f}")
                print(f"\tK2 Disparity Score: {entry.get('k2_disparity', 0):.2f}")
                print(f"\tCoverage (Mean%): {entry.get('meancoverage', 0):.2f}")
                print(f"\tBreadth: {entry.get('coverage', 0):.2f}")
                print(f"\tMinhash score: {entry.get('minhash_reduction', entry.get('minhash_score', 0)):.2f}")
                print(f"\tDepth (Mean): {entry.get('meandepth', 0):.2f}")
                print(f"\tGT Coverage: {entry.get('gtcov', 0):.2f}")
                print(f"\tFinal Score: {entry.get('tass_score', 0):.2f}")
                print(f"\tCovered Regions: {entry.get('covered_regions', 0)}")
                print(f"\tK2 Reads: {entry.get('k2_reads', 0)}")
                print(f"\tHMP ZScore: {entry.get('zscore', 0)}")
                print(f"\tHMP Percentile: {entry.get('hmp_percentile', 0)}")
                print(f"\tLogWeightBreath: {entry.get('log_breadth_weight', 0)}")
                print(f"\tMicrobeRT Proportion: {entry.get('mmbert', 'N/A')}")
                print(f"\tMicrobeRT Model: {entry.get('mmbert_model', 'N/A')}")
                print()
                total+=1
            file.write(
                f"{formatname}\t{sample_name}\t{sample_type}\t{percent_total}\t{countreads}\t{percent_aligned}\t{breadth_of_coverage:.2f}\t{hmp_percentile:.2f}\t"
                f"{is_annotated}\t{annClass}\t{is_pathogen}\t{high_conse}\t{ref}\t{status}\t{gini_coefficient:.2f}\t"
                f"{meanbaseq:.2f}\t{meanmapq:.2f}\t{meancoverage:.2f}\t{meandepth:.2f}\t{callfamclass}\t"
                f"{k2_reads}\t{k2_parent_reads}\t{mapq_score:.2f}\t{disparity_score:.2f}\t{minhash_score:.2f}\t"
                f"{diamond_identity:.2f}\t{k2_disparity_score:.2f}\t{siblings_score:.2f}\t{log_breadth_weight}\t"
                f"{tass_score:.2f}\t{mmbert_proportion}\t{mmbert_model}\n"
            )
            fulltotal+=1
    print(f"Total pathogenic orgs: {total}, Total entire: {fulltotal}")
if __name__ == "__main__":
    sys.exit(main())
