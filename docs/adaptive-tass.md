# Adaptive TASS Weighting (opt-in)

> **New to adaptive TASS?** Start with [In plain terms](#in-plain-terms): two diagrams and an example, no formulas.

By default TaxTriage scores every organism in a sample with **one** weight vector, chosen per sample type and platform from `assets/sampletype_best_thresholds.json` (or set on the command line). This **TASS (default)** is always computed. `--adaptive_tass` adds a second, **adaptive TASS** per organism: its weights are shifted according to the situation the organism is in **within that sample**, and ambiguous calls with weak unique support are marked down.

In the pipeline outputs (`tass_score`, cutoffs, `.odr.txt` / PDF reports) TASS (default) stays the score; the adaptive score is written beside it. In the HTML report you can switch the whole report to the adaptive score (see below).

It is **off by default**. With it off, the pipeline's command lines, its `-resume` cache and every output are unchanged.

```bash
nextflow run jhuapl-bio/taxtriage ... --adaptive_tass --enable_matrix
```

`--enable_matrix` is optional but needed for the `ani` term (the main reason to use this), see [Terms](#terms).

---

## In plain terms

!!! tip "In one sentence"
    Adaptive TASS uses **the same evidence** as TASS (default). It changes **how much each piece of evidence counts**, depending on what else is in the sample, and marks down calls that could just be a close relative's reads.

**An analogy.** TASS (default) marks every exam with the same rubric. Adaptive TASS first checks who sat at the next desk. If the student's twin was there, it gives credit mainly for the answers that only this student could have written.

### The idea in one picture

```mermaid
flowchart TB
    E["<b>Evidence for one organism</b><br/>breadth · MinHash · Gini · disparity · HMP"]
    S["<b>The rest of the sample</b><br/>other calls · ANI · abundance"]

    E -->|"TASS (default), always"| D1["One fixed recipe of weights<br/>(sample type + platform)"]
    D1 --> D2["TASS formula"] --> D3["<b>TASS (default)</b><br/>drives every cutoff and output"]

    E -->|"Adaptive TASS (opt-in)"| A1["<b>Step 1:</b> ask five questions<br/>about the neighbourhood"]
    S --> A1
    A1 --> A2["Recipe adjusted<br/>for this organism"] --> A3["Same TASS formula"] --> A4["<b>Step 2:</b> look-alike check<br/>(may mark the score down)"] --> A5["<b>Adaptive TASS</b><br/>written beside it"]
```

### Step 1: five questions about the neighbourhood

For each organism, adaptive TASS looks at the other calls in the same sample and asks:

| Question                                                                     | If yes, trust more | Trust less | Why                                                                                        |
| ---------------------------------------------------------------------------- | ------------------ | ---------- | ------------------------------------------------------------------------------------------ |
| **Is the sample crowded?** (many species, evenly spread)                     | MinHash, Gini      |            | In a busy community, read counts and coverage say less about any one organism.            |
| **Is a look-alike here?** (a _different_ species with a near-identical genome) | MinHash, Gini      | Breadth    | The look-alike's reads can cover this genome too. Unique k-mers are hard for it to fake. |
| **Are other species of the same genus here?**                                | MinHash            | Breadth    | Same idea as the look-alike, but weaker (applies at strain level).                         |
| **Is this organism rare?** (under 3% of the reads)                           | MinHash, Gini      |            | A trace call should rest on distinctive, evenly spread evidence.                           |
| **Is this a species or genus built from 2+ children?**                       | Breadth, Gini      | MinHash    | Its reads are pooled from several references, so their combined coverage says more.       |

The weight only moves between the pieces of evidence; the total stays the same. For example, with a close relative in the sample:

![Weights shift from breadth to MinHash when a close relative is present](images/svgs/adaptive_tass_weights.svg)

### Step 2: the look-alike check

After scoring with the adjusted recipe, adaptive TASS asks whether the call could just be a relative's reads:

```mermaid
flowchart LR
    Q1{"Close relative<br/>in the sample?"}
    Q1 -- No --> K1["Score kept"]
    Q1 -- Yes --> Q2{"Strong unique<br/>(MinHash) evidence<br/>of its own?"}
    Q2 -- Yes --> K2["Score kept<br/>(little or no mark-down)"]
    Q2 -- No --> K3["Score marked down<br/>(up to 35% by default)"]
```

A "close relative" means a **different species** with high ANI (needs `--enable_matrix`) or another species of the **same genus**. Strains of the same species never count against each other.

### What that looks like

![Species A keeps its score while its look-alike, Species B, drops from 79.2 to 62.0](images/svgs/adaptive_tass_example.svg)

The organism that is really there keeps its score. The look-alike passed the cutoff under TASS (default) only because it borrowed its relative's reads, and adaptive TASS drops it below the cutoff. This is a made-up sample; see [Worked example](#worked-example) for the inputs and some what-ifs.

### What does _not_ change

- **It is off by default.** Without `--adaptive_tass`, nothing about a run changes.
- **TASS (default) stays in charge.** It drives every cutoff, filter and pipeline output. The adaptive score is written beside it.
- **The report can switch.** In the HTML report, **TASS used in report** can show adaptive scores everywhere instead ([details](#in-the-html-report)).
- **No MinHash, no adapting.** If the MinHash comparison did not run (for example with `--fast`), the sample keeps the default weights.
- **The amounts are heuristics.** They have not been fitted on labelled data yet ([Calibration](#calibration)).

The rest of this page is the reference: the exact terms, the formula, parameters and outputs.

---

## Why

A fixed vector is fitted to "the average sample of this type". It cannot tell the difference between:

- an organism that is alone in a clean sample, and the same numbers sitting next to a near-identical relative (for example _E. coli_ and _Shigella_), where broad coverage is expected for both and only **unique** (MinHash) support separates them;
- a dominant organism and a trace call in a complex community, where read count and breadth say less;
- a single organism and a species/genus roll-up built from several children.

The adaptive layer moves weight towards the evidence that is diagnostic in each of those situations.

---

## Terms

Each organism gets a context from the other calls at the same rank (strain, species, genus) in the same sample:

| Term            | Context                                                                                                             | Weight shift                                     | Also                      |
| --------------- | ------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------ | ------------------------- |
| `complexity`    | Sample richness × evenness (Shannon, at species level). Active above 0.45.                                          | + MinHash, + Gini                                | advisory cutoff +         |
| `ani`           | Organisms of a **different species** with ANI ≥ `--adaptive_tass_high_ani` (default `--ani_threshold`) are present. | + MinHash, − breadth, + Gini                     | ambiguity penalty         |
| `sibling`       | Other species of the same genus are present (their share of the genus reads).                                       | + MinHash, − breadth (strain level, share > 25%) | smaller ambiguity penalty |
| `low_abundance` | Under 3% of the reads at its rank.                                                                                  | + MinHash, + Gini                                |                           |
| `rollup`        | A species/genus built from ≥ 2 children.                                                                            | + breadth, + Gini, − MinHash                     | advisory cutoff −         |

Weights are shifted, clipped at 0 and re-normalised so the weighted core (breadth, MinHash, Gini, disparity, HMP, MAPQ) keeps its original total. Plasmid bonus, abundance confidence (only reduced, never raised) and the score power are left as they are. The organism is then scored with the normal TASS formula and multiplied by

$$
\text{penalty} = 1 - p_{\max}\cdot s\cdot \text{ambiguity}\cdot(1 - r\cdot\text{minhash\_reduction})
$$

where $\text{ambiguity} = 0.7\cdot\text{competitor share}\cdot\text{ANI severity} + 0.3\cdot\text{sibling share}$, $s$ is `--adaptive_tass_strength` and $p_{\max}$ is `--adaptive_tass_max_penalty` (0.35) and $r$ is `--adaptive_tass_minhash_relief` (1). A call with strong unique support keeps its score even next to a close relative; a weakly supported one drops. Lowering $r$ makes the mark-down depend less on MinHash: congeners whose reads also carry the relative's k-mers (Shigella beside _E. coli_, which keeps a high MinHash) are then marked down by their ambiguity alone.

**Strains of the same species never count against each other.** Which strain is present is an _assignment_ question, already reported (without changing TASS) by the strain-assignment step ([TASS Scoring §11](tass-scoring.md#11-aggregation-levels)). Counting them here would mark down a real species whose reads are split over several reference assemblies.

With the pipeline's grouping (`--rank genus`) the species is each organism's `subkey` and the sibling group its genus. If `match_paths.py` is run with `--rank species`, the top-level group is used as the species and the `sibling` term is inactive; the choice is recorded as `species_field` / `genus_field` in `metadata.adaptive_tass`.

The shifts and penalty are heuristics, not fitted values; see [Calibration](#calibration).

---

## Parameters

| Parameter                        | Default      | Meaning                                                                                                                                                                                                         |
| -------------------------------- | ------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--adaptive_tass`                | `false`      | Also compute the adaptive score.                                                                                                                                                                                |
| `--adaptive_tass_strength`       | `1.0`        | Scale of every shift and the penalty, 0–1. `0` makes the adaptive score equal the standard score.                                                                                                               |
| `--adaptive_tass_terms`          | `all`        | Comma-separated subset of `complexity,ani,sibling,low_abundance,rollup`, or `all` / `none`.                                                                                                                     |
| `--adaptive_tass_base`           | `sampletype` | Starting weights for the adaptive score from the thresholds JSON: `sampletype` (same `type\|platform` entry as the standard score), `platform` (`all\|<platform>`), `global` (`all\|all`). |
| `--adaptive_tass_high_ani`       | `null`       | ANI fraction for competitors; `null` = `--ani_threshold`. Needs `--enable_matrix`.                                                                                                                              |
| `--adaptive_tass_max_penalty`    | `0.35`       | Largest multiplicative mark-down at strength 1 (max 0.9).                                                                                                                                                       |
| `--adaptive_tass_minhash_relief` | `1`          | How much MinHash support offsets the penalty, 0-1 (1 = original formula, 0 = ambiguity alone).                                                                                                                  |

Out-of-range values stop the run immediately with a message (they are never silently clamped).

`--adaptive_tass_base` only changes where the adaptive score starts. The standard score always uses the usual sample-type weights and cutoffs; explicit weight flags apply to both.

---

## Outputs

Nothing is removed or renamed, and every existing value is what a run without `--adaptive_tass` writes. With `--adaptive_tass` the per-sample JSON gains:

- **`tass_score`** — unchanged: the standard score (this is what the report filters on).
- **`tass_score_adaptive`** — the adaptive score, on the same 0–100 scale, with the same region-masking penalty and its own monotone roll-up floor (a species / genus is never below its best child).
- **`adaptive_tass`** on every organism — the audit trail: `standard` (the standard raw score), `static` (the raw score under the adaptive base weights, the same as `standard` unless `--adaptive_tass_base` is set) and `adaptive` raw scores, `penalty`, the `weights` used, `weight_shift`, `complexity`, `relative_abundance`, `max_ani`, `competitors` (up to five, with ANI and reads), `competitor_pressure`, `sibling_pressure`, `ambiguity`, `n_children`, `cutoff_shift` and plain-language `reasons`. `status` is `applied`, `static` (expected fallback) or `error`.
- **`metadata.adaptive_tass`** — settings, `primary_score: "standard"`, sample complexity, whether ANI and MinHash comparison were available, per-rank counts against the standard score (changed / raised / lowered, mean and max change) and errors.

### In the HTML report

When any sample was run with `--adaptive_tass`, the report shows an **Adaptive TASS** section in the right-hand filter panel:

- **TASS used in report**: `TASS (default)` or `Adaptive TASS`. This applies to the **whole report**: every tab, table, chart, filter, cutoff check, species / genus roll-up and data export uses the chosen score. With `Adaptive TASS`, each organism that has an adaptive score uses it; organisms (or samples) without one keep TASS (default). The cutoffs do not change (the suggested cutoff shift is never applied). An **Adaptive TASS** pill shows in the banner while it is in use (click it for the comparison). Saved sessions remember the choice; the records inside a session file are always stored with TASS (default).
- **Heatmap: show change (adaptive − default)**: colours the heatmap (Value = TASS Score) by the difference. A masking before / after heatmap view, when present, turns this off and is always computed on TASS (default).
- **Show adaptive TASS beside TASS in tables** (or **Show TASS (default) beside TASS** while adaptive is in use): a small chip with the other score after each TASS in the Summary table (`A▴/A▾` = adaptive, `D▴/D▾` = default), green / red when that score would flip the call at the current cutoff.
- **Hover**: any TASS in the Summary or Table tab, or a heatmap cell, shows both scores (marking the one in use), the ambiguity mark-down and the reasons.
- A one-line summary: how many strains score higher / lower adaptively, and how many calls adaptive TASS adds or drops at the current cutoffs.
- **Adaptive vs TASS (default)** opens a comparison: what the adaptive terms do, per-sample settings and change counts, a scatter of TASS (default) (x) against adaptive (y) with the cutoff, and a sortable table (pass / fail under each score, ambiguity mark-down, suggested cutoff shift, reasons) with CSV export.

The Table tab also gets **TASS (adaptive)**, **TASS Change (adaptive)**, **Adaptive Penalty**, **Adaptive Cutoff Shift** and **Adaptive Reasons** columns. Samples run without the flag have none of these values, and the section is hidden when no sample has them.

To inspect one sample from the command line:

```bash
python bin/adaptive_tass.py summarize results/alignment/<sample>.paths.json --level all
```

### Cutoffs are not moved

The adaptive layer also works out how much the pass/fail cutoff could move for each organism. That shift is computed and reported (`cutoff_shift`, in TASS points) but **not applied**: the report keeps the sample's usual cutoff. It is there to be calibrated first.

---

## Safety rails

- Off by default; when off, `match_paths.py` never imports the module and the task script is byte-identical.
- On or off, the standard `tass_score` of every organism is identical.
- `strength 0` and `terms none` make the adaptive score equal the standard score (tested).
- Adapted weights are checked on every organism: finite, non-negative, core total unchanged, non-core weights untouched.
- If the MinHash reference comparison did not run, the whole sample keeps its static weights (`metadata.adaptive_tass.reason`), because every shift and the penalty depend on it.
- Any error for one organism keeps that organism's static score; errors are counted in `metadata.adaptive_tass.errors` and logged.
- With `--optimize`, the weights are fitted on static scores; a warning says the adaptive layer is applied on top.

---

## Worked example

A made-up sample, scored with TaxTriage's real formula. The inputs are invented to show the behaviour; they are not measurements of accuracy.

| Organism      | Situation                                         | Reads  | Breadth | Gini | MinHash |
| ------------- | ------------------------------------------------- | ------ | ------- | ---- | ------- |
| **Species A** | Really present                                    | 12,000 | 0.85    | 0.86 | 0.92    |
| **Species B** | Look-alike of A: same genus, ANI 0.98             | 9,000  | 0.80    | 0.84 | 0.18    |
| **Species C** | Really present, unrelated                         | 5,000  | 0.82    | 0.80 | 0.90    |
| **Species D** | Trace call, unrelated (1.1% of the reads)         | 300    | 0.30    | 0.70 | 0.90    |

With illustrative weights (breadth 31%, MinHash 13%, Gini 52%, other 4%), a cutoff of 75 and the default adaptive settings:

| Organism      | TASS (default) | Adaptive TASS | What happened                                                                                       |
| ------------- | -------------- | ------------- | --------------------------------------------------------------------------------------------------- |
| **Species A** | 88.6 (pass)    | 88.8 (pass)   | Has a close relative, but its own unique evidence is strong.                                        |
| **Species B** | 79.2 (pass)    | 62.0 (fail)   | Weights move from breadth to MinHash, where it is weak, then the look-alike check takes off 12%.    |
| **Species C** | 85.4 (pass)    | 85.5 (pass)   | No relative in the sample; almost no change.                                                        |
| **Species D** | 68.8 (fail)    | 70.8 (fail)   | Rare, so distinctive evidence counts for more. It gains 2 points but the call does not change.      |

### What if?

Changing one thing at a time shows what drives the result for **Species B**:

| Change                                                      | TASS (default) | Adaptive TASS |
| ----------------------------------------------------------- | -------------- | ------------- |
| None (as above)                                             | 79.2           | 62.0          |
| No ANI matrix (`--enable_matrix` off): same-genus term only | 79.2           | 72.6          |
| Half strength (`--adaptive_tass_strength 0.5`)              | 79.2           | 70.1          |
| Strength 0                                                  | 79.2           | 79.2          |
| Species A is not in the sample                              | 79.2           | 79.2          |
| Species B has strong unique evidence (MinHash 0.90)         | 86.5           | 86.7          |

The last two rows matter most: a close relative that is really present keeps its score, and nothing is marked down unless a relative is there. The other side of this is that adaptive TASS cannot catch a false call whose true source was not detected.

**Two strains of one species.** Strains scoring 85.5 and 82.5 with ANI 0.99 to each other stay at 85.5 and 82.5, because strains of the same species never compete.

These numbers are checked by `test_docs_worked_example` in `bin/test_adaptive_tass.py`.

---

## Calibration

The magnitudes are heuristics. Before relying on adaptive scores (or applying the cutoff shift), fit them on labelled data — spike-ins, simulations or adjudicated calls — the same way the sample-type weights were fitted. Every input and output needed for that is in the per-organism `adaptive_tass` block.

### Fitted settings in the thresholds JSON

A thresholds JSON can carry an adaptive fit per `sampletype|platform` entry (written by the
`optimize_mce.py` weight optimizer as `sampletype_best_thresholds.taxtriage.json`). The shipped one is
`assets/sampletype_best_thresholds_adaptive.json`: with `--adaptive_tass` and no `--thresholds_json`, the pipeline uses
it in place of the default `assets/sampletype_best_thresholds.json` (which has no `molecules` or `adaptive` blocks), so
its top-level weights and cutoffs also drive the standard `tass_score` in that run.

```json
"stool|illumina": {
  "best_weights": {...}, "groups": {...},          // standard fit: tass_score and its cutoffs
  "molecules": {"dna": {...}, "rna": {...}},       // sample type x molecule fits (--molecule)
  "adaptive": {
    "best_weights": {...},                         // base weights the adaptive score starts from
    "adaptive_tass": {"strength": 0.80, "max_penalty": 0.9, "terms": "complexity,ani,sibling,low_abundance,rollup"},
    "groups": {...},                               // cutoffs on tass_score_adaptive
    "molecules": {"dna": {...}, "rna": {...}}
  }
}
```

With `--adaptive_tass` (base `sampletype`), match_paths starts the adaptive score from the matched entry's `adaptive`
weights and takes its `strength`, `max_penalty` and `terms` unless those flags are given on the command line. With
`--molecule dna|rna` (or a samplesheet `molecule` column / `--molecule` pipeline parameter) the entry's `molecules`
block replaces its weights and cutoffs, in the standard and the adaptive fit alike. The adaptive cutoffs are written to
`metadata.adaptive_tass.cutoffs`; the report's cutoffs still apply to the standard `tass_score`. Entries without these
blocks behave exactly as before.

### Sample types without HMP data (`unknown`)

HMP scoring only has reference abundances for some body sites (stool, nasal, skin, oral, vaginal, throat). For any
other sample type (blood, csf, urine, wastewater, ...), an unrecognised one, or none at all, every organism gets the
same `hmp_percentile`, so HMP carries no information and an HMP weight only shifts every score. The thresholds JSON
can carry `unknown|<platform>` entries fitted for that case (`hmp_weight` 0, one cutoff across sample types, with
`molecules` and `adaptive` blocks like the other entries). match_paths looks keys up in this order:

1. `<sampletype>|<platform>`, `<sampletype>|all` (a sample type with its own entry keeps it, e.g. blood);
2. `unknown|<platform>`, `unknown|all`, only when the sample type has no HMP data in `--hmp` (or no `--hmp` is given);
3. `all|<platform>`, `all|all`.

`-t unknown` (the pipeline default when no type is given) uses the `unknown` entry directly.

Tests: `python3 bin/test_adaptive_tass.py`.
