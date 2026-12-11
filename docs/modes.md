# Modes (`--mode`)

A mode is a small preset of **parameters** for a kind of run. It sets what the pipeline does, never how much
hardware it uses (CPUs, memory, time), so it combines with any profile:

```bash
nextflow run jhuapl-bio/taxtriage -profile docker --mode default  --input samplesheet.csv --outdir results
nextflow run jhuapl-bio/taxtriage -profile docker --mode targeted --input panel.csv       --outdir results_panel
nextflow run jhuapl-bio/taxtriage -profile docker --mode insilico --input samplesheet.csv --outdir results_sim
```

| Mode       | What it runs                                                                                                               | Ends with                                                  |
| ---------- | -------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------- |
| `default`  | Kraken2 (standard DB) → references → alignment → TASS → report, with the shipped weights for each sample type              | the normal report                                          |
| `targeted` | `default`, scored with TASS weights for targeted / amplicon / capture panels                                               | the normal report                                          |
| `insilico` | Kraken2 → references → simulated reads (plus any dilution / spike-in series), then **stops**: no alignment, TASS or report | `simulation/summary/insilico_summary.html` + a samplesheet |

Without `--mode` nothing changes: the pipeline uses its own defaults, as before.

## Which value wins

**command line > `-profile` > `--mode` > pipeline defaults**

So a mode is a starting point you can adjust: `--mode default --db /data/k2_pluspf` uses your database,
`--mode insilico --sim_nreads 500000` simulates more reads, `--mode targeted --thresholds_json mine.json`
uses your own weights. A `-profile` that sets the same parameter (for example `lite` or `minimal`) also wins
over the mode.

## `--mode default`

| Parameter                                     | Value                                                                                                                                                                      |
| --------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--classifiers`                               | `kraken2`                                                                                                                                                                  |
| `--db` / `--download_db`                      | `standard` / `true`: the Kraken2 standard DB (~78 GB) is downloaded on first use                                                                                           |
| `--use_denovo`, `--use_diamond`, `--annotate` | off                                                                                                                                                                        |
| `--thresholds_json`                           | none: the shipped per-sample-type weights and cutoffs (`assets/sampletype_best_thresholds.json`; `assets/sampletype_best_thresholds_adaptive.json` with `--adaptive_tass`) |

**Database.** Pass `--db /path/to/k2_db` to use a Kraken2 database you already have; a path is used as it is
and nothing is downloaded. `--db_cache_dir` keeps a downloaded database between runs.

**Sample types.** Weights are picked from the samplesheet's `type` column (`stool`, `nasal`, `skin`, `oral`,
`vaginal`, `throat`, `blood`, ...). A type with no healthy-body (HMP) data uses the `unknown` weights, which
leave out the HMP term, when the thresholds file has them; otherwise the `all` weights.

## `--mode targeted`

For reads that cover only a few small regions of each genome: amplicon panels, hybrid capture, targeted
enrichment. Everything in `default`, plus:

| Parameter           | Value                                                              |
| ------------------- | ------------------------------------------------------------------ |
| `--thresholds_json` | `assets/targeted_thresholds.json` (every sample type and platform) |
| `--ungated_minhash` | `true`                                                             |

**Why these weights.** In a panel, breadth, evenness (Gini) and disparity stop separating true from false
calls: a true positive covers 1% of its genome just as a false one does. What still separates them is how
well the reads match the reference, the MinHash / ANI term, scored here without its coverage gate:

| Weight                        | Value |
| ----------------------------- | ----- |
| MinHash (ungated)             | 0.9   |
| Breadth                       | 0.1   |
| Gini, disparity, HMP, plasmid | 0     |
| score power                   | 0.3   |
| TASS cutoff                   | 75    |

These come from one simulated capture panel (2 samples, 42 true and 8 false positive calls): every true
positive scored about 97 and every false positive 64 or less. With the coverage gate on, the same term passed
only about half of the true positives. **Treat them as a starting point, not a validated setting.** To check
them on your own panel, run it with `--tass_profile` and open the TASS Weight Lab
([How-to: check and tune TASS weights](tass-weights-howto.md)); export your weights and pass them with
`--thresholds_json`.

If you also mask the references to your targets (`--mask_mode target`, see [Region Masking](masking.md)),
that still applies. The next section explains, with figures, what targeted and untargeted scoring do to the
same reads.

## Whole genome vs targeted panel: what `default` and `targeted` do

The figures in this section are schematics on a synthetic 1 Mb genome (8 targets of 400 bp, 0.32% of it),
except figure 3, which was measured on a simulated respiratory capture panel.

### Primer · Whole genome vs targeted panel

**Whole-genome shotgun** sequencing samples random fragments, so a real organism is covered thinly but
across its whole genome. A **targeted panel** (amplicon or hybrid-capture, e.g. RPIP-style) pulls out a few
short regions per organism and sequences them deeply, often well under 1% of a bacterial genome.

TASS's coverage terms (breadth, Gini) and the gate on its ANI term all measure reads against the **scored
length**, which is the whole reference unless you mask it. Scored over the whole genome, a panel organism looks
like a pile-up artefact even though every read is its own (W1, middle). Scored over the panel only, the same
reads look like a well-covered genome again (W1, right).

![Whole-genome shotgun vs targeted panel, unmasked and masked](images/modes/whole_genome_vs_targeted.png)

_Figure W1. One synthetic genome drawn as a ring, with the reads around it and what TASS sees for each case
(bars: green ≥ 0.7, amber ≥ 0.3, red below)._

![From library to TASS for shotgun, targeted, and masked targeted](images/modes/library_to_tass_flow.png)

_Figure W2. From library to TASS, step by step. The mask changes only the scored length: the reads are the same
as in the unmasked panel._

### What each mode does with each kind of data

`default` uses the shipped weights. For most sample types evenness (Gini) is the largest term, about half the
weight or more, and the ANI term is always gated by coverage, so even a sample type that weights ANI heavily
(blood) loses it on an unmasked panel. `targeted` scores almost on ungated ANI alone (0.9) plus a little
breadth (0.1).

| Your data                                                                             | `--mode default` (untargeted weights)                                                                                                                                                                                              | `--mode targeted`                                                                                                                                                                                                                         |
| ------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Whole-genome shotgun**                                                              | What the weights were fitted for. Real organisms are broad, even and pass the gate, so they score high; reads piled on one region (a conserved gene, a contaminant stretch, host-like reads) are marked down by Gini and the gate. | Real organisms still score high (their ANI is ≈ 1), but the pile-up protection is gone: a few uniquely matching reads on one small region can score as if the genome were well covered. **Expect more false positives. Not recommended.** |
| **Targeted panel, no mask**                                                           | True positives look like pile-ups: breadth < 1%, Gini ≈ 1, gate ≈ 0 (W1, middle). TASS is low and **real organisms can be missed**.                                                                                                | The ANI term ignores coverage, so true positives score high (≈ 97 in the test panel). A close relative's reads match its reference less well, so false positives scored lower (≤ 64). **Use this when you have no target list.**          |
| **Targeted panel, masked to the targets** (`--mask_mode target --mask_bed panel.bed`) | The scored length is the panel: breadth ≈ 100%, Gini ≈ 0, gate open (W1, right). Called with the normal weights, and the coverage terms still catch pile-ups inside the panel. **The safest choice when you have the target BED.** | Also works; ANI does most of the work and the mask adds little.                                                                                                                                                                           |

In short:

- **Shotgun data:** `--mode default`.
- **Panel data and you have the targets** (a BED, or gene names for `--mask_feature_select`): mask to the targets.
  `--mode default` then scores the panel the way it scores a genome.
- **Panel data without the targets:** `--mode targeted`. Check the read counts of the calls in the report:
  without the gate, ANI says _whose_ reads they are, not _how many_ or _how spread out_.
- **Never** run shotgun data with `--mode targeted`.

### Primer · Masking at a glance

A **mask** is a list of genome spans TaxTriage should not score. For a panel the useful mask is usually the
inverse: score only the panel targets, so the genome looks as small as what was actually sequenced (M1, S2).

![Mask scenarios: S1 exclude, S2 panel only, S3 soft](images/modes/mask_scenarios.png)

_Figure M1. Three kinds of mask on one genome. S1 removes hotspots or a whole organism, S2 keeps only the panel
targets (`--mask_mode target`), S3 soft-masks partial spans (lowercase) and leaves the read-drop rule to decide._

The same mask can be applied at three points (M2):

- **post**: align to the full genome and drop the masked spans when scoring (`--mask_mode target --mask_bed`,
  done in `match_paths.py`). Off-target reads still align to the right organism and are then dropped.
- **pre_N**: write `N` into the reference before alignment. Reads from masked spans go unmapped or to a
  relative, and the scored length is still the whole genome, so a panel still scores as a pile-up.
- **pre_trim**: cut the masked spans out of the reference (a reference FASTA of the targets only). The scored
  length is the panel, but reads from cut spans go unmapped or to a relative.

**post** and **pre_trim** shrink the scored length to the panel, which is what clears the Gini penalty and the
ANI coverage gate. **pre_N** does not. See [Region Masking](masking.md) for the options.

![Post vs pre_N vs pre_trim masking](images/modes/mask_where_applied.png)

_Figure M2. One panel-only mask applied after alignment, as N, or as a trimmed reference._

### Primer · Gini, ANI and a targeted panel

**Gini coefficient.** Sort every base of the scored length by read depth and ask how unequal the depths are:
0 = every base covered alike, close to 1 = all the reads piled on a few bases. TaxTriage turns it into an
evenness score (1 = even) and gives it a large weight, because a real organism in a shotgun sample is covered
across its genome, while artefacts pile up in one place.

**Why that hurts a panel.** Scored over the whole genome, a panel's true positive looks exactly like an
artefact: tiny breadth and a Gini near 1 (figure 1, middle). Masking to the targets makes the same reads even
again (figure 1, bottom).

![Gini coefficient for shotgun, targeted and masked targeted coverage](images/modes/gini_shotgun_vs_panel.png)

_Figure 1. Depth along the scored length for the three cases, with the Lorenz curve on the right (bases from
least to most covered against their share of all read depth). The further the curve sags from the diagonal,
the higher the Gini._

**The ANI / MinHash idea.** The MinHash term asks whether the reads' k-mers belong to this organism rather
than a close relative. Each read is judged on its own sequence, so a handful of regions should be enough
(figure 2). This is why `--mode targeted` leans on it.

![Coverage terms vs ANI / MinHash on targeted-panel reads](images/modes/coverage_vs_ani.png)

_Figure 2. The same panel reads as seen by the coverage terms and by ANI / MinHash._

**The catch: the coverage gate.** By default the MinHash term is multiplied by a coverage gate: depth
concentration (actual vs expected breadth for the read count) × share of contigs with reads × a breadth step
at 1% of the genome. The gate is there to stop the same pile-up artefacts Gini targets, so it also bites a
panel. In the measured panel run the raw ANI of the simulated organisms was 1.00 (median), but the gate was
0.00 unmasked and 1.00 once only the panel was scored (figure 3).

![Raw ANI vs coverage gate by masking approach](images/modes/ani_gate_measured.png)

_Figure 3. Measured on a simulated respiratory capture panel: raw ANI / MinHash, the coverage gate, and the
ANI term TASS actually uses, unmasked (baseline) and with the panel-only mask applied post-alignment, as a
trimmed reference, and as N._

So ANI only helps a panel as far as the gate lets it. There are two ways round the gate: mask to the panel
(post or pre_trim), or drop it with `--ungated_minhash`, which `--mode targeted` turns on.

![Anatomy of the MinHash coverage gate](images/modes/ani_gate_anatomy.png)

_Figure 4. How the gate is built: three factors that multiply, a floor for an organism that clearly wins its
reads from a relative, and the two ways round it._

![The ANI term and coverage gate as equations](images/modes/ani_gate_equations.png)

_Figure 5. The same as equations, gated vs `--ungated_minhash`, down to how much the gate can move TASS._

## `--mode insilico`

Makes the in-silico datasets and stops. Each input sample is classified (as in `default`) to choose the
community, its references are downloaded, and reads are simulated from them (InSilicoSeq; add
`--generate_nanosim --nanosim_training <dir>` for ONT). Any series you ask for is made as well:
`--sim_subsample` (dilution series), `--background_reads` (background depth series) or `--spikein_sheet`
(spike-ins at fixed background). See [In-Silico Simulation](in-silico.md) for those options.

| Parameter                                          | Value                                                                                |
| -------------------------------------------------- | ------------------------------------------------------------------------------------ |
| `--generate_iss`                                   | `true`                                                                               |
| `--skip_realignment`                               | `true`: no alignment, TASS or report                                                 |
| `--sim_keep_subsampled_fastq`                      | `true`: the subsampled / spiked FASTQs are published (nothing in this run uses them) |
| `--insilico_summary`                               | `true`                                                                               |
| `--tass_profile`, `--skip_multiqc`, `--skip_krona` | off / `true` / `true`                                                                |

### What you get

```
results_sim/
└── simulation/
    ├── <sample>/                  manifest, abundance.tsv (the simulated community), reference FASTA
    │   ├── iss/                   <sample>.iss_R1/R2.fastq.gz
    │   └── nanosim/               (with --generate_nanosim)
    ├── <sample>_insilico_iss/subsample/   series manifest, read indices, fastq/datasets/*.fastq.gz
    ├── <background>_background/spikein/   spike-in manifest, fastq/datasets/*.fastq.gz
    └── summary/
        ├── insilico_summary.html          the report on what was made (opens offline)
        ├── insilico_summary.md            the same, as Markdown
        ├── insilico_summary.communities.tsv  every simulated accession and its share
        └── insilico_samplesheet.csv       the datasets as a TaxTriage samplesheet
```

`insilico_summary.html` has:

- **Datasets**: every dataset made, its source sample, kind (ISS, NanoSim, subsample, background, spike-in),
  platform, target and actual read counts (from the manifests), the reads counted in the FASTQ, and its files.
- **Simulated communities**: for each source sample, the organisms its reads were simulated from with their
  share of reads and expected read count. This is the truth for any later run on these reads.
- **Subsample and spike-in series**: each series by level and replicate, with the spiked organisms.
- **Settings**: the simulation parameters of the run.

### Scoring the datasets later

`insilico_samplesheet.csv` points at the published FASTQs. Set its `type` column (it is `unknown` by default),
then run it in any mode, for example:

```bash
nextflow run jhuapl-bio/taxtriage -profile docker --mode default \
  --input results_sim/simulation/summary/insilico_samplesheet.csv --outdir results_scored --tass_profile
```

Compare the calls with the simulated communities in the summary, or use `--tass_profile` and the
TASS Weight Lab to see how the weights do on them.

To get the summary page in a run that does go on to align and report, add `--insilico_summary` to any run
with `--generate_iss`, `--background_reads` or `--spikein_sheet`.
