# TASS profiles and the TASS Weight Lab (experimental)

!!! danger "Very experimental"

    Everything on this page is experimental: the profile file format, the fitting objective, the
    suggested weights and the Weight Lab page can change or disappear between releases. Weights and
    cutoffs found this way come from **labelled or simulated (in-silico) data**, so they are only as
    good as how well that data stands in for your real samples, and a fit on a handful of samples is
    easy to overfit. Check any weights on real samples before relying on them, and keep the shipped
    `assets/sampletype_best_thresholds.json` for routine use. Nothing here changes a TaxTriage run's
    own scores unless you pass the exported file yourself with `--thresholds_json`.

New to this? Start with the step-by-step guide: [How to check and tune TASS weights](tass-weights-howto.md).

## What it is for

TASS is a weighted sum of per-organism signals (breadth, MinHash, Gini, disparity, HMP, plasmid
bonus, a score power, a roll-up floor and, with `--adaptive_tass`, an adaptive layer). The shipped
weights were fitted on TaxTriage's own validation data, per sample type and platform. When you have a
new sample type, a platform or chemistry we did not fit, or a matrix with its own background, you may
want to know **what the weights should be** and **what a change would do to true and false calls**.

A **TASS profile** is a small TSV, one row per organism node (strain, species, genus) of one sample,
holding every number TASS is built from plus a truth label. Because the row carries the inputs, TASS
can be recomputed for any weights without re-running TaxTriage. On top of the profiles:

- `tass_profile.py fit` searches for weights that separate the true from the false calls and writes a
  `--thresholds_json` file;
- the **TASS Weight Lab** (an HTML page) lets you load profiles, move every weight with sliders, see
  the cutoff, true and false calls kept, ROC, which calls change and which false organisms still pass,
  and export the result.

## Getting profiles

### From an in-silico run (`--tass_profile`)

Add `--tass_profile` to any run that simulates reads (`--generate_iss`, NanoSim, a spike-in series):

```bash
nextflow run jhuapl-bio/taxtriage -r main -profile docker \
    --input samplesheet.csv --db /path/to/kraken2_db --outdir results \
    --generate_iss --sim_subsample --sim_series_counts '100,1000,10000' \
    --enable_matrix --adaptive_tass \
    --tass_profile
```

`results/report/insilico/tass_profile/` then holds:

| File                                     | What                                                                              |
| ---------------------------------------- | --------------------------------------------------------------------------------- | ------------------- | ----- |
| `tass_profiles/*.tass_profile.tsv`       | one profile per simulated dataset                                                 |
| `tass_profiles/*.tass_ani.tsv`           | ANI between detected organisms (needs `--adaptive_tass` and/or `--enable_matrix`) |
| `tass_profiles/tass_profile_summary.tsv` | per dataset: nodes, true/false species, replay check, where the labels came from  |
| `tass_profile_suggested.json`            | suggested weights for sample types without HMP data (`unknown                     | illumina`, `unknown | ont`) |
| `tass_weight_lab.html`                   | the Weight Lab with all profiles (and the suggestion) built in; works offline     |

Labels come from what was simulated: for ISS/NanoSim datasets, every organism of the simulated
community is true and anything else detected is false; for a spike-in series the spiked organisms are
true, organisms already seen in the no-spike control are `background`, and the rest are false. A
natural-background dilution (real reads only) has no truth, so its rows are `unknown` and are never
used for fitting.

### Standalone (`scripts/tass_profile.py`)

Any match_paths output (`*.paths.json`, `confidences.v2.json`) can be profiled, with the truth from a
simulated community, a spike-in manifest, a truth table, or a Kraken2 report:

```bash
# a whole in-silico run, after the fact
python3 scripts/tass_profile.py extract --json-dir results/alignment \
    --sim-dir results/simulation --manifest-dir results/simulation -o profiles/

# one sample with its own truth (taxid or accession, optional 'label' or 'abundance' column)
python3 scripts/tass_profile.py extract --json sample.paths.json --truth truth.tsv -o profiles/

# a Kraken2 report as the truth: species with >= 50 clade reads are 'true'
python3 scripts/tass_profile.py extract --json sample.paths.json --truth sample.kraken2.report --k2-min-reads 50 -o profiles/
```

`extract` prints a **replay check** per sample: the largest difference between the TASS TaxTriage
stored and the TASS recomputed from the profile with the sample's own weights. It should be 0 (up to
rounding); if it is not, the TaxTriage version that made the JSON scores differently and the profile
should not be used for fitting.

## Suggesting weights

```bash
python3 scripts/tass_profile.py fit profiles/*.tass_profile.tsv \
    --sampletype unknown --by-platform -o suggested.json          # add --adaptive to fit the adaptive layer too
```

The objective is the one the MCE optimizer uses: rank every true call above the hardest false calls
(and every false call below the weakest true calls), with extra weight on **congeners** (false calls that
are near-identical relatives of a true one, e.g. _Shigella_ beside _E. coli_). The cutoff for each
level is the best-J cutoff by default (`--rule tp99|fp1|...` for others). `--sampletype unknown` (the
default) fixes the HMP weight at 0 and scores as TaxTriage does for a sample type without HMP data.

## The TASS Weight Lab

Open `tass_weight_lab.html` from a run, or build one from any profiles:

```bash
python3 scripts/tass_profile.py lab profiles/*.tass_profile.tsv --suggested suggested.json -o lab.html
```

or open `assets/tass_weight_lab.html` directly and drop files on it. It accepts:

- **profiles** (`*.tass_profile.tsv`);
- **truth lists** to relabel the profiles: a TSV of taxids/accessions (optional `label` or `abundance`
  column), or a **Kraken2 report** (species with at least the chosen number of reads are taken as
  present). Use this when the profile came from a run without a known truth;
- **thresholds JSONs**, whose entries become presets (the shipped file, an optimizer output, a
  previous export).

Pick a preset, move the sliders, and compare against a baseline. "Suggest weights" runs a quick
coordinate search in the browser (J + ¼·AUC on the current selection); `tass_profile.py fit` is the
fuller search. **Export** writes a thresholds file for `--thresholds_json`, with all three levels,
optionally an adaptive block and a `molecules` block for `--molecule`.

## Profile columns

| Column                          | Meaning                                                                                        |
| ------------------------------- | ---------------------------------------------------------------------------------------------- |
| `sample`, `node`, `parent`      | sample; node id; parent node id (strain → species → genus, for the roll-up floor)              |
| `level`, `taxid`, `name`        | strain / species / genus                                                                       |
| `label`                         | true, false, background, unknown                                                               |
| `reads`, `k2_reads`             | aligned reads; Kraken2 reads assigned to the call                                              |
| `b`, `g`, `d`, `h`, `ps`, `sps` | breadth, Gini, disparity, HMP percentile, plasmid score, score-power scale                     |
| `mhg`, `mhu`                    | MinHash reduction with and without the coverage gate (`--ungated_minhash`)                     |
| `cx` … `cxs`                    | adaptive-TASS context (complexity, relative abundance, competitor/sibling pressure, ambiguity) |
| `cong`                          | congener flag                                                                                  |
| `tass`, `tass_adaptive`         | stored TASS (and adaptive TASS) of the run                                                     |
| `coverage`, `meandepth`, …      | coverage, depth, covered bases, reference length                                               |
| `max_ani`, `top_competitor`     | closest high-ANI organism in the sample (with `--adaptive_tass`)                               |

The first comment line of each profile repeats the experimental warning; the second (`# meta=`) is
JSON with the sample type, platform, the weights it was run with and the replay check.
