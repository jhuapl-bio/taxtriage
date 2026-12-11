# How to check and tune TASS weights (experimental)

!!! warning "Experimental"

    The tools on this page are new and can change between releases. Use them to **learn how
    the weights behave on your data** and to **test** new weights. Keep TaxTriage's shipped
    weights for routine work until weights you made here have been checked on real samples.

This guide walks you through one job, start to finish:

> **Use samples where you know the right answer** to see how well the TASS weights separate real
> organisms (true calls) from false ones, try other weights, and hand the best ones to TaxTriage.

You don't need to know how TASS works inside. If you want that, see
[TASS profiles & Weight Lab](tass-profile.md) after this page.

---

## 1. The idea in one minute

1. Every organism TaxTriage reports gets a **TASS score** (0–100). Calls at or above a **cutoff**
   are reported as passing.
2. The score is a mix of signals (breadth of coverage, MinHash, Gini, …). The **weights** say how
   much each signal counts.
3. If you have samples where you **know what is really there**, you can count how many true
   organisms pass (you want ~100%) and how many false ones pass (you want ~0%).
4. A **profile** is a small table made from a TaxTriage run: one row per organism, with all its
   signals and whether it is true or false. With a profile, any weights can be scored instantly,
   without re-running TaxTriage.
5. The **Weight Lab** is a web page: load profiles, move sliders, watch true/false calls change,
   and download the weights as a file TaxTriage can use.

```
 samples with a known answer ──► TaxTriage run ──► profiles ──► Weight Lab / fit ──► weights file
                                                                                         │
           new or held-back samples ◄── TaxTriage run with --thresholds_json ◄───────────┘
```

---

## 2. Before you start (checklist)

**Software**

| What                                          | Needed for                   | Check it with                                   |
| --------------------------------------------- | ---------------------------- | ----------------------------------------------- |
| The TaxTriage code (this repository)          | everything                   | `ls scripts/tass_profile.py`                    |
| Python 3.9 or newer, with `numpy` and `scipy` | the scripts                  | `python3 -c "import numpy, scipy; print('ok')"` |
| A web browser (Chrome, Firefox, Edge, Safari) | the Weight Lab               | —                                               |
| Nextflow and Docker (or Singularity)          | only route A (in-silico run) | `nextflow -version` and `docker --version`      |

Missing `numpy`/`scipy`? `pip install numpy scipy`.

**Data: you need samples where you know the answer.** Pick the route that matches what you have:

| Route | You have…                                                                 | Truth comes from                                  | Best for                                       |
| ----- | ------------------------------------------------------------------------- | ------------------------------------------------- | ---------------------------------------------- |
| **A** | real samples (or a background matrix) and time for a TaxTriage run        | TaxTriage simulates reads, so it knows the answer | most users; no truth file to write             |
| **B** | finished TaxTriage runs of samples you know (mock communities, spike-ins) | a truth file you write (taxids or accessions)     | validation panels, ring trials, MCE-style sets |
| **C** | finished runs and only a Kraken2 report as a reference                    | the Kraken2 report (species above N reads)        | a rough first look only (see the caution)      |

**Also decide two things up front**

- **Sample type** you are tuning for (e.g. `stool`, `blood`, or `unknown`). Use `unknown` for a
  sample type TaxTriage has no healthy-reference (HMP) data for, such as CSF, urine, wastewater,
  swabs from unusual sites, or anything not listed in TaxTriage's sample types.
- **Platform**: `illumina` or `ont`.

!!! tip "How many samples?"

    More is better. As a rough floor, aim for **10+ samples** and **at least 50 true and 50 false
    organisms** in total, and keep **a few samples aside** to check the result (step 7). A fit on 2–3
    samples will look perfect and tell you very little.

---

## 3. Route A — let TaxTriage simulate the samples (in-silico module)

TaxTriage makes synthetic reads from organisms it found in your samples (or from a list you give it),
runs them through the pipeline, and writes profiles with the right answer filled in.

**Step A1 — run TaxTriage with simulation and `--tass_profile`**

```bash
nextflow run jhuapl-bio/taxtriage -r main -profile docker \
    --input samplesheet.csv \
    --db /path/to/kraken2_db \
    --outdir results \
    --generate_iss \
    --sim_subsample --sim_series_counts '100,1000,10000' --sim_series_replicates 2 \
    --tass_profile
```

What the extra options do:

| Option                            | Meaning                                                                             |
| --------------------------------- | ----------------------------------------------------------------------------------- |
| `--generate_iss`                  | simulate Illumina reads (use `--generate_nanosim` + `--nanosim_training` for ONT)   |
| `--sim_subsample …`               | make several datasets at different depths (100, 1,000, 10,000 reads), 2 copies each |
| `--tass_profile`                  | write the profiles, a suggested weight set, and the Weight Lab page                 |
| `--sim_abundance file.tsv`        | _(optional)_ simulate a community you define (`taxid<TAB>abundance`) instead        |
| `--spikein_sheet file.csv`        | _(optional)_ spike organisms into a real background (limit-of-detection style)      |
| `--adaptive_tass --enable_matrix` | _(optional)_ also record the adaptive score and close relatives (ANI)               |

**Step A2 — find the outputs**

```
results/report/insilico/tass_profile/
├── tass_profiles/
│   ├── <dataset>.tass_profile.tsv     ← one profile per simulated dataset
│   ├── <dataset>.tass_ani.tsv         ← close relatives (only with --adaptive_tass/--enable_matrix)
│   └── tass_profile_summary.tsv       ← one line per dataset: counts and checks
├── tass_profile_suggested.json        ← suggested weights (for unknown sample types)
└── tass_weight_lab.html               ← open this in your browser
```

Go to **step 5 (check the profiles)**.

---

## 4. Route B/C — make profiles from runs you already have

You need two things per sample:

1. TaxTriage's per-sample result: `results/alignment/<sample>.paths.json`
   (some setups call it `confidences.v2.json`).
2. A **truth file** saying what is really in the sample.

**Step B1 — write a truth file** (plain text, tab-separated). Any of these work:

_Just the organisms that are present_ (taxid or accession, one per line):

```
562
1280
NC_045512.2
```

_With a label column_ (lets you mark known absent organisms or background explicitly):

```
taxid	label
562	true
1280	true
620	false
1423	background
```

_With an abundance column_ (anything above 0 counts as present, 0 counts as absent):

```
accession	abundance
NC_000913.3	0.40
NC_007795.1	0.10
NC_003310.1	0
```

_Route C — a Kraken2 report_ (`*.kraken2.report`): species with at least `--k2-min-reads` reads
are treated as present. **Caution:** Kraken2 can be wrong too, so this checks TASS against Kraken2,
not against the truth. Use it for a first look only.

Labels mean:

| Label        | Meaning                                                                                       |
| ------------ | --------------------------------------------------------------------------------------------- |
| `true`       | really in the sample                                                                          |
| `false`      | not in the sample (a false call if it passes)                                                 |
| `background` | in the sample but not what you are testing (e.g. the matrix's own flora); left out by default |
| `unknown`    | no information; never used                                                                    |

You only list what is present: every other organism TaxTriage reports becomes `false`. Strains
of a listed species, and the genus above it, are handled for you.

**Step B2 — make the profiles**

One sample:

```bash
python3 scripts/tass_profile.py extract \
    --json results/alignment/sampleA.paths.json \
    --truth truth_sampleA.tsv \
    -o profiles/
```

Several samples, each with its own truth file (bash loop):

```bash
for s in sampleA sampleB sampleC; do
  python3 scripts/tass_profile.py extract \
      --json results/alignment/$s.paths.json --truth truth_$s.tsv -o profiles/
done
```

Same truth for all samples (e.g. one mock community run several times):

```bash
python3 scripts/tass_profile.py extract --json-dir results/alignment --truth mock_community.tsv -o profiles/
```

A Kraken2 report as truth (route C):

```bash
python3 scripts/tass_profile.py extract --json results/alignment/sampleA.paths.json \
    --truth results/kraken2/sampleA.kraken2.report --k2-min-reads 50 -o profiles/
```

An in-silico run you made earlier without `--tass_profile`:

```bash
python3 scripts/tass_profile.py extract --json-dir results/alignment \
    --sim-dir results/simulation --manifest-dir results/simulation -o profiles/
```

---

## 5. Check the profiles (2 minutes, don't skip)

Each `extract` prints one line per sample, for example:

```
[extract] LabA_DNA_01: 179 nodes, species true/false = 43/70, replay |diff| = 0.0000  truth: truth_LabA_DNA_01.tsv
```

Read it like this:

| Part                         | What you want                   | If not                                                                                                                            |
| ---------------------------- | ------------------------------- | --------------------------------------------------------------------------------------------------------------------------------- |
| `species true/false = 43/70` | both numbers above 0            | `0/…`: the truth file matched nothing. Check the IDs are taxids or accessions TaxTriage uses (look in the report's taxid column). |
| `replay \|diff\| = 0.0000`   | 0 (anything under 0.05 is fine) | the JSON came from a TaxTriage version that scores differently: don't use that profile for tuning                                 |
| `truth: …`                   | the file you meant              | `none (all unknown)`: no truth was found for this sample                                                                          |

The same information for all samples is in `profiles/tass_profile_summary.tsv`.

---

## 6. Get suggested weights, then explore them

### 6a. Ask for a suggestion (optional, ~1 minute)

```bash
python3 scripts/tass_profile.py fit profiles/*.tass_profile.tsv \
    --sampletype unknown --platform illumina \
    -o suggested.json
```

Use your sample type instead of `unknown` if TaxTriage knows it (e.g. `--sampletype stool`).
Add `--by-platform` if your profiles mix Illumina and ONT.

The last lines tell you how it did, and compare with the weights the samples were run with:

```
[fit] done in 45.9s: J=0.965 (TP 99.1%, FP 2.6%) AUC=0.9960 cut=49.59  weights=breadth=0.000 minhash=0.221 gini=0.762 ...
[fit] as-run weights for comparison: J=0.957 (TP 98.1%, FP 2.3%) AUC=0.9945
```

| Term    | Plain meaning                                                              |
| ------- | -------------------------------------------------------------------------- |
| **TP**  | share of true organisms that pass the cutoff (higher is better)            |
| **FP**  | share of false organisms that pass the cutoff (lower is better)            |
| **J**   | TP − FP, one number for "how well separated" (1.0 is perfect)              |
| **AUC** | how well the score ranks true above false at _any_ cutoff (1.0 is perfect) |
| **cut** | the cutoff the numbers are measured at (best J by default)                 |

If the suggestion is only a hair better than "as-run", the current weights are already fine for
this data.

### 6b. Open the Weight Lab

Build a page with your profiles (and the suggestion) inside it:

```bash
python3 scripts/tass_profile.py lab profiles/*.tass_profile.tsv --suggested suggested.json -o my_lab.html
```

Then double-click `my_lab.html` (it works offline). Route A users can open
`results/report/insilico/tass_profile/tass_weight_lab.html` directly. You can also open the empty
page `assets/tass_weight_lab.html` and **drag files onto it**: profiles, truth files, Kraken2
reports, or any thresholds JSON (each becomes a preset).

### 6c. Use the Weight Lab (left panel → right panel)

1. **Start from** — pick a preset (the suggestion, TaxTriage defaults, or "as run") and press
   **Load into sliders**. Whatever you load is also the **baseline** the results compare against.
2. **Evaluate on** — choose which samples count: all, one sample, one sample type; and the level
   (`species` is a good default).
   - Tuning for a sample type without HMP data? Tick **no HMP data (unknown type)**.
3. **Weights** — move a slider. The numbers on the right update at once.
4. Read the **tiles** at the top: cutoff, true calls kept, false calls kept, J, AUC, and
   _congener false calls kept_ (false relatives of real organisms, e.g. _Shigella_ next to _E. coli_,
   the hardest kind).
5. Look at **Which slider matters here**: green bars show which direction helps.
6. Look at **Calls that change**: which organisms your change gained or lost. Click
   _true lost_ to see what you would miss.
7. **Suggest weights** runs a quick search in the page starting from your sliders.
8. **Export for TaxTriage** — type the sample type and platform, then **Download thresholds JSON**.
   **Download summary (.md)** saves a record of what you chose and why.

!!! tip "Pick a cutoff rule that matches your use"

    *best J* balances misses and false calls. For screening where a miss is worse than a false
    call, try **TP ≥ 99%**. For confirmatory work where false calls are costly, try **FP ≤ 1%**.

### 6d. Apply your own weights

Your weights reach TaxTriage as a **thresholds JSON**: download it from the Weight Lab and pass it with
`--thresholds_json`. Each sample uses the entry whose key matches its sample type and platform
(for example `blood|illumina`).

<div class="tt-wt-wrap">
<button type="button" class="md-button md-button--primary tt-wt-open" data-walkthrough="wt-apply-weights">▶ Show me how (5 steps)</button>
<dialog class="tt-wt" id="wt-apply-weights" aria-labelledby="wt-apply-weights-title">
<div class="tt-wt__head"><h3 id="wt-apply-weights-title">Apply your own weights</h3><button type="button" class="tt-wt__close" aria-label="Close">×</button></div>
<div class="tt-wt__slides">
<figure class="tt-wt__slide">
<img class="off-glb" src="../images/howto/apply-weights/01_tune.webp" alt="Weight Lab: Start from preset and the Weights sliders, with the score tiles" loading="lazy">
<figcaption><strong>1. Set the weights in the Weight Lab</strong>Pick a preset under <b>Start from</b> and press <b>Load into sliders</b>, then move the <b>Weights</b> sliders. The tiles show the cutoff, true and false calls kept, and the change against the baseline. Already have a thresholds JSON from someone else? Skip to step 4, or drop it on the lab first to see how it scores (it becomes a preset).</figcaption>
</figure>
<figure class="tt-wt__slide" hidden>
<img class="off-glb" src="../images/howto/apply-weights/02_key.webp" alt="Export for TaxTriage: sample type key and platform" loading="lazy">
<figcaption><strong>2. Name the key</strong>Under <b>Export for TaxTriage</b>, type the <b>sample type key</b> and choose the <b>platform</b>. They must match the samples you will run: the <code>type</code> column of the samplesheet (or <code>--type</code>) and the platform. Use <code>unknown</code> for sample types without HMP data. Tick <b>also as all|illumina</b> to add a catch-all entry for any other sample type.</figcaption>
</figure>
<figure class="tt-wt__slide" hidden>
<img class="off-glb" src="../images/howto/apply-weights/03_download.webp" alt="Download thresholds JSON button and the JSON preview" loading="lazy">
<figcaption><strong>3. Download the file</strong>Press <b>Download thresholds JSON</b>. You get <code>tass_lab_blood_illumina.json</code>: your weights under <code>best_weights</code> and the cutoff for each level under <code>groups</code>. <b>Download summary (.md)</b> keeps a record of how you got there.</figcaption>
</figure>
<figure class="tt-wt__slide" hidden>
<pre><code>nextflow run jhuapl-bio/taxtriage -r main -profile docker \
    --input samplesheet.csv \
    --db /path/to/kraken2_db \
    --outdir results \
    --thresholds_json tass_lab_blood_illumina.json</code></pre>
<figcaption><strong>4. Run TaxTriage with it</strong>Add <code>--thresholds_json</code> to your usual command. Don't also pass <code>--breadth_weight</code>, <code>--gini_weight</code> and the other weight options: anything given on the command line overrides the file. If you turned on the adaptive layer in the lab, add <code>--adaptive_tass</code>; if you used ungated MinHash, add <code>--ungated_minhash</code>.</figcaption>
</figure>
<figure class="tt-wt__slide" hidden>
<pre><code>grep -h -e "thresholds key" -e "Applied weights" work/*/*/.command.log
Thresholds JSON (2-key) loaded. Sample type 'blood' → 'blood', platform 'illumina' → 'illumina', using thresholds key: 'blood|illumina'
  Applied weights from JSON: breadth=0.325301, gini=0.301205, minhash=0.373494, hmp=0, disparity=0, plasmid_bonus=0, abundance_conf=0, score_power=0.7</code></pre>
<figcaption><strong>5. Check it was used</strong>Each sample's <code>ALIGNMENT_PER_SAMPLE</code> log names the key it picked and the weights it applied. <code>WARNING: No matching thresholds key found</code> means no entry matched the sample's type and platform. TaxTriage tries <code>type|platform</code>, <code>type|all</code>, <code>unknown|…</code> (sample types without HMP data), <code>all|platform</code> and <code>all|all</code>, in that order. Then check the calls themselves (section 7).</figcaption>
</figure>
</div>
<div class="tt-wt__nav"></div>
</dialog>
</div>

In short:

1. In the Weight Lab, set the weights, then under **Export for TaxTriage** enter the **sample type key**
   and **platform** and press **Download thresholds JSON**.
2. Run TaxTriage with `--thresholds_json <file>`. Leave out the individual weight options, because
   they override the file.
3. Check each sample's log for `using thresholds key: '<type>|<platform>'` and `Applied weights from JSON`.

---

## 7. Verify the weights and calls (do this before trusting them)

A fit always looks good on the samples it was fitted to. Check it three ways.

### 7a. On samples it has not seen (held-out check)

Fit on some samples, test on the rest:

```bash
# fit on LabA and LabB only
python3 scripts/tass_profile.py fit profiles/LabA_*.tass_profile.tsv profiles/LabB_*.tass_profile.tsv \
    --sampletype unknown -o fit_AB.json

# make a lab with only the held-out samples (LabC), offering the fit as a preset
python3 scripts/tass_profile.py lab profiles/LabC_*.tass_profile.tsv --suggested fit_AB.json -o check_C.html
```

Open `check_C.html`, load the `fit_AB` preset, and compare with the "as run" preset. If J and false
calls on LabC are about as good as the fit printed for LabA+LabB, the weights generalise. If they are
clearly worse, the fit learned something specific to those samples: add more samples or keep the
current weights.

### 7b. In TaxTriage itself (the real test)

Run TaxTriage on **samples that were not used for fitting** (held-out or new real samples) with your
file:

```bash
nextflow run jhuapl-bio/taxtriage -r main -profile docker \
    --input heldout_samplesheet.csv --db /path/to/kraken2_db --outdir results_new \
    --thresholds_json my_weights.json
```

The weights file is chosen per sample by its sample type and platform (`type` column of the
samplesheet, or `--type`). Make sure the key in your file matches, e.g. `stool|illumina`. A key
`unknown|illumina` is used for sample types without HMP data and for samples with no type.

Then confirm the calls:

1. **Did TaxTriage use your file?** In the run's log (or `.command.log` of the per-sample step) look
   for `Thresholds JSON … using thresholds key: '<your key>'` and `Applied weights from JSON: …`
   with your numbers.
2. **Do the calls look right?** Open `results_new/report/all.odr.html`. Expected organisms should
   pass, known absent ones should not.
3. **Count it** (if you have truth for these samples): make profiles from the new run and open them
   in the lab. The **as run** preset now _is_ your weights. Set **Cutoff → manual** to the
   `best_threshold` in your file to see exactly what TaxTriage called:

   ```bash
   python3 scripts/tass_profile.py extract --json-dir results_new/alignment --truth truth.tsv -o profiles_new/
   python3 scripts/tass_profile.py lab profiles_new/*.tass_profile.tsv -o verify.html
   ```

### 7c. Red flags

| You see                                               | It usually means                                                             |
| ----------------------------------------------------- | ---------------------------------------------------------------------------- |
| J = 1.000 and 0% false calls                          | too few or too easy samples; add harder ones                                 |
| one weight at 1.0, the rest 0                         | the data can be separated by one signal; check on held-out samples           |
| great on route C (Kraken2 truth), worse on real truth | the weights learned to agree with Kraken2, not with reality                  |
| held-out samples much worse than the fit              | overfitting: more samples, or keep the current weights                       |
| a cutoff below 20 or above 75                         | allowed, but unusual; double-check with the "Calls that change" list         |
| many _congener_ false calls pass                      | look at the adaptive layer (`--adaptive_tass`) and MinHash relief in the lab |

---

## 8. Troubleshooting

| Problem                                   | Fix                                                                                               |
| ----------------------------------------- | ------------------------------------------------------------------------------------------------- | --------------------- | ------------------- |
| `species true/false = 0/0`                | no truth matched: check IDs (taxid vs accession, version suffix like `.1` is ignored)             |
| `need labelled true and false calls`      | the selection has only true or only false organisms; add samples or a different truth file        |
| `No module named numpy` / `scipy`         | `pip install numpy scipy`                                                                         |
| The lab page is blank                     | load at least one `*.tass_profile.tsv`; check the "Data" box says how many rows were read         |
| TaxTriage ignores my file                 | key mismatch: the key must be `<sampletype>                                                       | <platform>`; use `all | all` as a catch-all |
| I used `--ungated` when fitting           | also run TaxTriage with `--ungated_minhash` (the file records it but TaxTriage does not apply it) |
| I turned on the adaptive layer in the lab | also run TaxTriage with `--adaptive_tass` (and `--enable_matrix` for the ANI term)                |

---

## 9. Words used on this page

| Word                  | Meaning                                                                                                       |
| --------------------- | ------------------------------------------------------------------------------------------------------------- |
| TASS                  | TaxTriage's confidence score per organism, 0–100                                                              |
| weights               | how much each signal (breadth, MinHash, Gini, disparity, HMP) counts in TASS                                  |
| cutoff                | the TASS value at or above which a call passes                                                                |
| profile               | a table of one TaxTriage run, one row per organism, with its signals and true/false label                     |
| true / false call     | an organism that is / is not really in the sample                                                             |
| congener              | a false call that is a close relative of a true organism (same genus or very similar genome)                  |
| HMP                   | healthy-body reference data; only available for some sample types (stool, nasal, skin, oral, vaginal, throat) |
| `unknown` sample type | a sample type without HMP data; its weights leave HMP out                                                     |
| thresholds JSON       | the file of weights and cutoffs TaxTriage reads with `--thresholds_json`                                      |
| held-out samples      | samples kept aside from fitting, used only to check                                                           |

More detail on every file and column: [TASS profiles & Weight Lab](tass-profile.md).
