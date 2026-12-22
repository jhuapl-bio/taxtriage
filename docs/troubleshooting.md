# Troubleshooting & FAQ

This page covers common questions, error messages, and debugging strategies for TaxTriage.

---

## General Tips

### Reading the Nextflow Log

Red text and `ERROR` messages in the Nextflow log does **not** always mean the pipeline failed, alot of steps emit warnings as part of normal operation. Look for these indicators of an actual failure:

```
ERROR ~ Error executing process > 'NFCORE_TAXTRIAGE:TAXTRIAGE:<MODULE_NAME>'
```

The key line to read is `Command error:`, which contains the actual error message:

```
Command error:
  [CRITICAL] At least the first FASTQ file is required. On line 2.
```

### Troubleshooting Links at the End of a Run

When any step fails, TaxTriage prints a **Troubleshooting** block after the run summary. That includes steps that are allowed to fail without stopping the run. Each failed task gets one line with its exit code, the last line of its error output, its work directory, and a link to the matching section of this page:

```
-[jhuapl-bio/taxtriage] Troubleshooting: 2 failed task(s)
  ✗ ALIGNMENT:BCFTOOLS_MPILEUP (S1.refs)  exit 255  [ignored]
      error: [E::fai_build3_core] Cannot index files compressed with gzip, please use bgzip
      work:  /path/to/work/87/95eae9cb3396e51f2d7a5eec883278
      help:  https://jhuapl-bio.github.io/taxtriage/stable/troubleshooting/#compressed-gz-reference-fastas
  Full list with links: /path/to/results/pipeline_info/troubleshooting_<timestamp>.html
```

Most terminals open a URL on Cmd/Ctrl-click. The same list is written to `pipeline_info/troubleshooting_<timestamp>.html` (clickable, and safe to share) and `pipeline_info/troubleshooting_<timestamp>.tsv`. Use `--troubleshooting_url <base>` to point the links at another copy of these docs (for example a mirror inside your network), or `--troubleshooting_url false` to turn the block off.

### Why Does My Pipeline Run Slowly?

Several steps are inherently slow:

- **MultiQC** (final step) - specially with alot of samples
- **NanoPlot** - can be very slow for ONT data; off by default; only runs with `--enable_plots`
- **Alignment** - more top hits = more reference FASTAs = longer alignment
- **De novo / reference assembly** - avoid unless needed (`--use_denovo`, `--reference_assembly`)
- **Kraken2 loading** - use `--low_memory` if RAM is limited but this is much slower

---

## Input Issues

### What is a Samplesheet?

A samplesheet is a `.csv` file with one row per sample, specifying the FASTQ file paths, platform, and optional metadata. See the full [Samplesheet](samplesheet.md) reference page.

### My pipeline fails at SAMPLESHEET_CHECK

```
Command error:
  [CRITICAL] At least the first FASTQ file is required. On line 2.
```

The `fastq_1` column in your samplesheet is missing a value on that row. Each row must have a valid path to a FASTQ file (or a directory if using `--demux`). Verify your samplesheet and re-run with `-resume`.

### What is the difference between `--remove_taxids` and `--genome`/`--remove_reference_file`?

- `--remove_taxids "9606"` - removes reads **classified by Kraken2** as human (post-classification). Does not catch reads that Kraken2 missed.
- `--remove_reference_file` / `--genome` - aligns all reads against a host reference and removes those that map (pre-classification). More comprehensive but requires a host FASTA or iGenomes key.

> Neither option guarantees complete host removal. Review data privacy requirements before sharing processed data.

---

## Common Module Errors

### FASTP

Only runs when `--enable_fastp` is set.

**Symptom:** FASTP fails with exit status `255`

```
Command error:
  [WARNING] No reads passed filter...
```

**Causes and fixes:**

- Read quality is lower than `--minq` threshold - lower `--minq` or drop `--enable_fastp` (fastp is off by default)
- FASTQ file path is wrong or the file is empty - check your samplesheet paths

### KRAKEN2_KRAKEN2

**Memory error:**

```
Command error:
  Kraken2 DB could not be loaded into memory
```

- The Kraken2 database is larger than available RAM.
- Solution A: `--low_memory` - reads the DB from disk (much slower)
- Solution B: `--max_memory 13GB` - explicitly set memory limit (Nextflow 24.x - 25.x; on 26+ set `process.resourceLimits` in a config instead - see [CLI Parameters](cli-parameters.md#workflow-control-and-execution))

**Invalid or corrupt database:**

Verify the database directory contains exactly these three files:

- `hash.k2d`
- `opts.k2d`
- `taxo.k2d`

If any are missing or the directory is empty, re-download the database.

### Bowtie2 / Minimap2 (Alignment)

**Empty reference FASTA:**

```
download/<sample>.dwnld.references.fasta  (empty or missing)
```

- If using Kraken2 (default), check internet connectivity - NCBI FASTA downloads use `curl`
- Check `top/<sample>.top_report.tsv` - it must have at least one line of data
- If the file exists but is empty: you may be behind a firewall; use `--reference_fasta` with a local FASTA instead

**Minimap2: `no SQ lines in header` / `Parse error`:**

```
[WARNING] For a multi-part index, no @SQ lines will be outputted. Please use --split-prefix.
[E::sam_parse1] no SQ lines present in the header
```

This usually means the reference FASTA was loaded incorrectly. The pipeline automatically retries with increased memory up to 3 times. If it persists:

- Check that your reference FASTA file is not corrupt
- Reduce the number of top hits with `--top_hits_count` or `--top_per_taxa`
- Try `--no_split_prefix` to disable split-prefix mode

**Out of memory during alignment (e.g. exit code `143`):**

Minimap2 loads the reference index into RAM. The pipeline now backs off automatically: on each retry it shrinks the `-I` index batch (8G → 4G → 2G → 1G) and `-K` query batch (500M → 200M → 100M → 50M) while stepping the memory request up (24 → 40 → 56 → 72 GB), retrying up to 3 times. Most OOM kills resolve on a later attempt with no action needed.

If it still fails:

- Set `--mmap2_I` / `--mmap2_K` to smaller values to force low-RAM mode from attempt 1 (e.g. `--mmap2_I 1G --mmap2_K 50M`)
- Reduce `--top_hits_count` or `--top_per_taxa` to limit the number of references
- Increase Docker/Singularity memory limits
- Split the run into smaller batches of samples

### Compressed (`.gz`) reference FASTAs

Every reference input (`--reference_fasta`, `--remove_reference_file`, `--cram_reference`, `--mask_fasta`, a `--genome` FASTA) can be plain or compressed. Accepted names are `.fa`, `.fasta`, `.fna`, `.fas`, `.fsa`, `.ffn`, `.frn` or `.mfa`, each optionally followed by `.gz` or `.bgz` (case-insensitive). Anything else (a FASTQ, a BAM, a `.zip`, a typo) stops the run at startup with a message naming the parameter, before any work is queued. `--reference_fasta` directories are scanned for the same extensions.

Compressed references are passed through **compressed** end to end; nothing is decompressed up front (`--get_pathogens` also keeps its download as `pathogens.fasta.gz`). Tools that cannot read gzip unpack it inside their own task only.

| Consumer                                                                         | Reads `.gz`?                  | What TaxTriage does                                                                                                                                    |
| -------------------------------------------------------------------------------- | ----------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------ |
| minimap2 (alignment, host removal)                                               | yes                           | passes the `.gz` as is                                                                                                                                 |
| Deacon index build                                                               | yes                           | passes a single `.gz` as is; several files are streamed (decompressed on the fly) into `deacon index build -`, nothing written to disk                 |
| `fuzzy_match_assembly.py`, `resolve_fasta_taxids.py` (accession → taxid mapping) | yes                           | reads gzip/bgzip directly (detected from the file's magic bytes, so `.bgz` or a mis-named file also works)                                             |
| `match_paths.py`, `conflict_regions.py`, simulation scripts                      | yes, via `bin/fasta_utils.py` | plain and bgzip FASTA open with pysam; ordinary gzip is **streamed directly** (no decompressed copy; only a few-KB name/length/offset index is cached) |
| bowtie2-build, hisat2-build                                                      | no                            | decompressed inside the build task only (temporary)                                                                                                    |
| in-silico simulation merge                                                       | n/a                           | concatenates references with `gzip -dc` for compressed ones                                                                                            |
| bcftools mpileup (`--get_variants`, `--reference_assembly`)                      | plain or bgzip+index only     | a compressed reference is unpacked to a temporary copy **inside that task only** and removed afterwards                                                |
| bcftools consensus, bedtools maskfasta (`--reference_assembly`)                  | no                            | the reference is decompressed on the fly through a pipe (bedtools2#985) — no copy on disk                                                              |
| CRAM decoding (`--cram_reference`)                                               | plain or bgzip only           | an ordinary-gzip `--cram_reference` is decompressed once                                                                                               |
| `samtools stats` in host removal                                                 | plain or bgzip only           | a gzipped host reference is left out of the stats call (read counts are unaffected)                                                                    |

For a very large gzip reference read with heavy random access by the Python steps, `export TAXTRIAGE_GZ_FASTA=decompress` switches them to one plain copy (`<name>.taxtriage.fasta` + `.fai`) instead of streaming. Converting the file to bgzip (`gunzip -c x.fa.gz | bgzip > x.fa.bgz`) gives indexed access with no plain copy at all.

**`OSError: error when opening file 'x.fasta.gz'` from pysam (running a script by hand):** that is htslib refusing an ordinary-gzip FASTA. Current `bin/` scripts handle it automatically; with an older copy, either `gunzip` the file or recompress it with `bgzip` (`gunzip -c x.fasta.gz | bgzip > x.fasta.gz.bgz`).

### Host Removal (minimap2 / Deacon)

Covers `FILTER_MINIMAP2`, `REMOVE_HOSTREADS`, `DEACON_INDEX_BUILD`, `DEACON_FILTER`, `FETCH_HOST_REFS` and `CHECK_GZIPPED_READS`.

- **The host FASTA cannot be found or read:** `--remove_reference_file` takes plain or `.gz` FASTA files, comma-separated. Deacon also accepts one prebuilt `.idx`. Check the path from the machine that runs the tasks.
- **Every read was removed:** the sample continues with its original reads, and the log says so. A wrong host (for example a pathogen genome given as the host) produces this.
- **`FETCH_HOST_REFS` / `DEACON_INDEX_FETCH` fail:** these download from NCBI or the Deacon index host. See [Assemblies Not Downloading](#assemblies-not-downloading). With no network access, pass a local FASTA or `.idx` instead.
- **Out of memory** while minimap2 loads a large host genome: see [Out of Memory or Killed](#out-of-memory-or-killed-exit-137--143). Deacon (`--use_deacon`) needs far less memory for human-sized hosts.

### Variant Calling and Reference Assembly (BCFTOOLS / BEDTOOLS_MASKFASTA)

These steps only run with `--get_variants` or `--reference_assembly`.

- **`Cannot index files compressed with gzip` / `std::out_of_range` (bedtools):** an older TaxTriage gave bcftools/bedtools the compressed reference. Current versions decompress it inside these tasks. See [Compressed reference FASTAs](#compressed-gz-reference-fastas).
- **`head: cannot open '<ref> bowtie2'` / `<ref> hisat2`:** with `--use_bt2` or `--use_hisat2`, an older TaxTriage gave these steps the reference _and_ its index directory. Update TaxTriage.
- **`Expected -c or -m option`:** a custom config dropped the `ext.args2 = ' -c '` that `BCFTOOLS_MPILEUP` needs for `bcftools call`.
- **The VCF is empty:** no position reached the calling thresholds. That is normal for low-coverage hits, and the consensus then equals the reference.

### SAMTOOLS_HIST_COVERAGE

Make sure a `.bam` file exists in the `alignment/` directory for each sample. An empty or missing BAM indicates alignment failed upstream.

### SpAdes / FLYE (De Novo Assembly)

De novo assembly is memory-intensive. If it fails:

1. Remove `--reference_fasta` if a large FASTA was provided
2. Lower `--top_hits_count` or `--top_per_taxa` to reduce input reads
3. Increase the memory limit with `--max_memory`

### SAMTOOLS_SORT

Usually CPU-intensive, but can fail if RAM is insufficient. Ensure you have sufficient memory set with `--max_memory`, and that the input BAM is not empty.

### SAMTOOLS_VIEW

Typically fails only due to insufficient disk space or timeout. Check available storage on your system.

---

## Resource and Environment Errors

### Out of Memory or Killed (exit 137 / 143)

Exit `137` means the task was killed. Usually the operating system or the container ran out of memory. `143` means the scheduler stopped it (memory or time limit). TaxTriage retries these automatically with more memory. If a task still fails:

- Raise the ceiling with `--max_memory` (and `--max_time` for `143` on a scheduler), or give Docker Desktop more memory (Settings → Resources)
- Lower `--top_hits_count` / `--top_per_taxa` so fewer references are aligned
- For Kraken2 use `--low_memory`. For minimap2 see [Bowtie2 / Minimap2](#bowtie2--minimap2-alignment)

### Process Requirement Exceeds Available CPUs or Memory

```
Process requirement exceeds available CPUs -- req: 10; avail: 8
```

A step asked for more than the machine has. Cap requests with `--max_cpus` and `--max_memory` (for example `--max_cpus 8 --max_memory 14.GB`). Requests above these caps are clamped automatically.

### Command Not Found (exit 127) or Container Errors

`command not found` (exit `127`) means the tool is not installed where the task ran. Usually no container profile was given. Add `-profile docker` (or `singularity`, `apptainer`, `conda`). For `Cannot connect to the Docker daemon`, start Docker Desktop (or the docker service) and re-run with `-resume`. If an image cannot be pulled, check network or proxy access to `quay.io` / `docker.io` / `community.wave.seqera.io`.

### No Space Left on Device

The work directory or a temporary directory is full. Free space, move the work directory to a larger disk with `-w /big/disk/work`, and re-run with `-resume`. After a successful run, `nextflow clean -f -k` removes old work directories.

---

## Assemblies Not Downloading

**Symptom:** The pipeline stalls or fails when trying to pull assemblies from NCBI.

**Possible causes:**

- Firewall or proxy blocking outbound `curl` requests
- NCBI FTP temporarily unavailable
- Missing SSL/TLS certificates in your environment

**Solutions:**

- Use `--assembly /path/to/local_assembly_summary.txt` with a downloaded copy of the NCBI assembly summary
- Use `--reference_fasta` with manually downloaded FASTA files
- Work with your IT team to allow outbound HTTPS requests to NCBI FTP

---

## Uncommitted Changes Warning

If you see:

```
Error: Uncommitted changes in the repository
```

Run:

```bash
nextflow drop -f https://github.com/jhuapl-bio/taxtriage
```

Then re-run the pipeline. This only applies when running from the remote URL with `-latest` or `-r stable`/`-r main`.

---

## NanoPlot Failing on Empty Data

If NanoPlot fails with an empty directory or empty FASTQ, that sample had no reads pass QC. If you ran with `--enable_fastp`, check the fastp log for that sample and consider lowering `--minq` or running without `--enable_fastp`.

---

## A Species Scores 80+ but All Its Strains Score Below 10

This gap is itself the diagnosis: strain-level scores are computed directly from covered bases ÷ genome length, while species and genus levels apply roll-up coverage overrides. When the two disagree that sharply, the override is the suspect, not the alignment.

**Confirm it** by comparing two columns of the same species row in the interactive report:

| Column      | Suspicious pattern      |
| ----------- | ----------------------- |
| `Coverage`  | high - 80 - 100         |
| `Breadth %` | near zero - 0.00 - 0.05 |

Those two describe the same organism and should not disagree. `Breadth %` is honest (covered bases ÷ full genome length); `Coverage` is the roll-up override. If `Coverage` is high while `Breadth %` is ~0, the override has latched onto a small accession.

**Why it happens.** The species-level coverage override takes the maximum breadth fraction across member accessions, and an accession is one BAM reference - one _contig_. For chromosome-level assemblies one accession is the genome and this is correct. For scaffold-level draft assemblies (many eukaryotic references, and any `GCA_` assembly still in thousands of pieces) a single read covering one ~900 bp scaffold yields a 0.94 breadth fraction that is then applied to the whole genome. That value drives the breadth term _and_ opens the minhash gate - the two heaviest default weights - so TASS lands near 90 for an organism that is absent.

**What to do.** Current defaults (`--rep_breadth_min_frac 0.01`, `--rep_breadth_min_len 50000`) already require an accession to be a meaningful fraction of the genome before it can set the group maximum. If you still see the pattern, the offending accession is clearing those bars - raise either value and re-run the scoring step. Check the `[LCA] representative-breadth eligibility:` line in the `match_paths.py` log to see how many accessions were excluded.

Legitimate low-breadth detections do exist - a genuine sterile-site pathogen at very low titre. Distinguish them by checking whether reads are spread across _many_ large accessions (real) or concentrated on a few tiny ones (artefact), and by whether the same organism scores consistently across replicate samples.

See [TASS Scoring 11.3](tass-scoring.md#113-size-eligibility-for-the-representative-coverage-maximum) for the full mechanism.

---

## A Sample Is Missing From the Interactive Report

The report can hide a sample for three different reasons, and they undo in
different places. Check them in this order:

| Cause                                                   | How you can tell                                                                                                                                                                                                                         | Fix                                                                                                                                        |
| ------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| A **sample QC rule** with a _flag & hide_ action        | A note at the top of the right sidebar says how many samples Sample QC hides. With [Dev mode](interactive-report.md#dev-mode) on, the **Sample QC / Flags** panel reports a flagged / hidden count; open the dialog to see which samples | Open **Filters & flags…**, then either untick **Hide all flagged samples**, change the rule's action back to _flag it_, or delete the rule |
| Hidden **by hand**, via the eye icon on its sidebar row | Its row in the Samples list is dimmed with a crossed-out eye                                                                                                                                                                             | Click the eye icon again, or use **Hide All / Show All**                                                                                   |
| The **sidebar search** auto-hide                        | A query is present in the Samples search box and **Hide filtered-out samples** is ticked                                                                                                                                                 | Clear the search box, or untick that option                                                                                                |

None of these delete anything - the sample's data is still in the file, and the
Metadata & Mapping table keeps listing it as part of the run inventory. Only the
red **trash icon** on a sidebar row actually removes a sample from the loaded
dataset, and even that leaves the file on disk untouched.

If the sample is missing from the **Samples list itself**, it never reached the
report: check that its `<sample>.paths.json` was produced by the run, and see
[Interactive Report](interactive-report.md) for what a sample with no
alignments looks like.

If the flags were not something you configured, they came from the pipeline -
see [Report Sample-QC Flags](cli-parameters.md#report-sample-qc-flags) for the
`--report_flag_*` parameters that seed them.

---

## Steps That Failed but the Run Still Finished

Many optional steps are allowed to fail without stopping the run: per-sample alignment, coverage, variant calling, plots and parts of the report. When one fails, Nextflow prints

```
NOTE: Process `...` terminated with an error exit status (1) -- Error is ignored
```

The run ends with _Pipeline completed successfully, but with errored process(es)_. The affected output for that sample is missing or partial. Everything else is still valid. The end-of-run [Troubleshooting block](#troubleshooting-links-at-the-end-of-a-run) lists each ignored task with a link to its section here. To look at one, follow [Debugging a Specific Step](#debugging-a-specific-step).

---

## Debugging a Specific Step

When a module fails, you can inspect and rerun its exact command:

1. Find the working directory hash from the Nextflow log output:

   ```
   [28/5412a9] process > NFCORE_TAXTRIAGE:TAXTRIAGE:KRAKEN2_KRAKEN2
   ```

2. Navigate to the directory:

   ```bash
   cd work/28/
   # Tab-complete the full path:
   cd work/28/5412a9<TAB>
   ```

3. Inspect the command and its output:

   ```bash
   cat .command.sh   # The exact command that was run
   cat .command.out  # Stdout
   cat .command.err  # Stderr
   ```

4. Rerun the command:
   ```bash
   bash .command.sh
   ```

> Non-global scripts (Python/bash tools) are usually at `../../../bin/<script.py>`. Prepend that path if running from the work directory directly.

> ⚠️ Some commands require input files from the original run. Ensure those files are still present before rerunning.

---

## AWS / Nextflow Credential Warnings

```
WARN: Nextflow will attempt to connect to AWS as an anonymous user
```

This is a warning, not a failure, for most runs. However, if you use private S3 buckets, configure your AWS credentials:

```bash
export AWS_ACCESS_KEY_ID=...
export AWS_SECRET_ACCESS_KEY=...
export AWS_DEFAULT_REGION=...
```

Or use an IAM role if running on EC2.

---

## Getting Help

- **Slack:** [#taxtriage on nf-core Slack](https://nfcore.slack.com/channels/taxtriage) ([join here](https://nf-co.re/join/slack))
- **GitHub Issues:** [github.com/jhuapl-bio/taxtriage/issues](https://github.com/jhuapl-bio/taxtriage/issues)
- **Seqera/AWS:** Contact brian.merritt@jhuapl.edu for access to the JHU/APL Seqera instance
