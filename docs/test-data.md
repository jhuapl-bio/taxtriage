# Test Data

What is in the four samples that `-profile test` runs, and what TaxTriage should report for them. Use it to check that your first run looks right.

All reads are simulated, and none are human. The samples draw on 17 reference genomes: 10 bacterial, 2 yeast and 5 viral.

```bash
nextflow run https://github.com/jhuapl-bio/taxtriage -r stable -latest -profile test,docker
```

---

## Files

| Sample                 | Platform | Type  | Reads                                     | Simulator   | Files                                                                                                                                                                                                                                          |
| ---------------------- | -------- | ----- | ----------------------------------------- | ----------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Nanopore Run A         | OXFORD   | gut   | 3,000 reads, 134–29,611 bp (median 3,358) | NanoSim     | [`nanosim_metagenome.fastq.gz`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/data/nanosim_metagenome.fastq.gz)                                                                                                                   |
| Miseq Run A            | ILLUMINA | nasal | 58,669 pairs, 2 × 301 bp                  | InSilicoSeq | [`iss_reads_R1.fastq.gz`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/data/iss_reads_R1.fastq.gz), [`iss_reads_R2.fastq.gz`](https://github.com/jhuapl-bio/datasets/blob/main/sequencing/iss_reads_R2.fastq.gz)                 |
| Positive Control Miseq | ILLUMINA | nasal | 19,000 pairs, 2 × 301 bp                  | InSilicoSeq | [`pos_R1.fastq.gz`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/data/controls/positive/pos_R1.fastq.gz), [`pos_R2.fastq.gz`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/data/controls/positive/pos_R2.fastq.gz) |
| Negative Control Miseq | ILLUMINA | nasal | 86 pairs, 2 × 301 bp                      | InSilicoSeq | [`neg_R1.fastq.gz`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/data/controls/negative/neg_R1.fastq.gz), [`neg_R2.fastq.gz`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/data/controls/negative/neg_R2.fastq.gz) |

The simulators are inferred from the file and read names. `iss_reads_R2.fastq.gz` is read from the separate [`jhuapl-bio/datasets`](https://github.com/jhuapl-bio/datasets) repository; an identical copy sits beside R1 in [`examples/data`](https://github.com/jhuapl-bio/taxtriage/tree/main/examples/data).

The profile is defined by:

- [`conf/test.config`](https://github.com/jhuapl-bio/taxtriage/blob/main/conf/test.config): the settings, see [Profiles](profiles.md#workload-profiles-at-a-glance)
- [`examples/Samplesheet.csv`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/Samplesheet.csv): the four samples, see [Samplesheet](samplesheet.md)
- [`test_metagenome.tar.gz`](https://github.com/jhuapl-bio/datasets/blob/main/databases/kraken2/test_metagenome.tar.gz): the Kraken2 database behind `--db test`

!!! note "Local samplesheet edits are ignored"

    The profile reads the samplesheet from the `main` branch on GitHub. To run an
    edited copy, pass it with `--input`.

`-profile test_viral` runs the same samplesheet against the `viral` database.

---

## Composition

Counts are reads for Nanopore and read **pairs** for Illumina. They come from the FASTQ headers, where each simulated read names its source genome, so this is what was put in, not what was detected.

| Organism                                        | Source accession                  | Nanopore Run A | Miseq Run A | Positive control | Negative control |
| ----------------------------------------------- | --------------------------------- | -------------: | ----------: | ---------------: | ---------------: |
| _Pseudomonas aeruginosa_ PAO1                   | AE004091                          |              8 |      20,812 |              104 |               10 |
| _Escherichia coli_ O157:H7 Sakai                | BA000007                          |              – |       9,134 |               91 |                9 |
| _Escherichia coli_ K-12 MG1655                  | U00096                            |            134 |       7,710 |            7,710 |                8 |
| _Bacillus subtilis_ 168                         | AL009126                          |            873 |       7,003 |            7,003 |                7 |
| _Listeria monocytogenes_ EGD-e                  | AL591824                          |            199 |       4,891 |               49 |                5 |
| _Staphylococcus aureus_ NCTC 8325               | CP000253                          |            901 |       4,687 |               47 |                5 |
| _Neisseria gonorrhoeae_ TUM19854                | NZ_AP023069                       |              – |       3,601 |            3,601 |                4 |
| _Salmonella enterica_ Typhimurium LT2           | AE006468, AE006471 (pSLT plasmid) |            106 |           – |               83 |                8 |
| _Limosilactobacillus fermentum_ EFEL6800        | CP124737, CP124738 (plasmid)      |            198 |           – |               35 |                3 |
| _Enterococcus faecalis_ T5                      | KB944666–KB944668                 |             90 |           – |               48 |                5 |
| _Saccharomyces cerevisiae_ S288C                | BK006934–BK006949                 |            235 |           – |              200 |               22 |
| _Cryptococcus neoformans_ JEC21                 | AE017341–AE017353, AE017356       |            256 |           – |                – |                – |
| Monkeypox virus                                 | NC_063383                         |              – |         655 |                4 |                – |
| RSV A                                           | NC_038235                         |              – |          51 |                – |                – |
| RSV A (listed as “Respiratory syncytial virus”) | NC_001803                         |              – |          50 |                – |                – |
| SARS-CoV-2 Wuhan-Hu-1                           | NC_045512                         |              – |          50 |                – |                – |
| RSV B                                           | NC_001781                         |              – |          25 |               25 |                – |
| **Total**                                       |                                   |      **3,000** |  **58,669** |       **19,000** |           **86** |

- **Nanopore Run A** has eight bacteria and two yeasts, the same species as a ZymoBIOMICS-style mock community.
- **Miseq Run A** has seven bacterial genomes at high depth and five viral genomes at low depth (25 to 655 pairs).
- **Positive Control Miseq** is 96% _E. coli_ K-12, _B. subtilis_ and _N. gonorrhoeae_, at the same pair counts as Miseq Run A.
- **Negative Control Miseq** is not a blank. It holds 86 pairs from 11 of the genomes, with no viruses.

---

## Expected results

Species-level results with the default (non-adaptive) [TASS](tass-scoring.md) weights and cutoffs. Counts here are individual reads, so an Illumina pair counts twice.

### Nanopore Run A

Cutoff 68.23.

| Organism                        | Input reads | Kraken2 reads | Aligned reads |  TASS | Passes |
| ------------------------------- | ----------: | ------------: | ------------: | ----: | ------ |
| _Staphylococcus aureus_         |         901 |           901 |           875 |  96.0 | yes    |
| _Bacillus subtilis_             |         873 |           873 |           864 |  81.0 | yes    |
| _Cryptococcus neoformans_       |         256 |             – |             – |     – | no     |
| _Saccharomyces cerevisiae_      |         235 |           236 |           235 |  99.2 | yes    |
| _Listeria monocytogenes_        |         199 |           199 |           199 | 100.0 | yes    |
| _Limosilactobacillus fermentum_ |         198 |           198 |           109 |  95.6 | yes    |
| _Escherichia coli_              |         134 |           136 |           132 |  89.0 | yes    |
| _Salmonella enterica_           |         106 |            42 |            66 |  83.4 | yes    |
| _Enterococcus faecalis_         |          90 |            90 |            53 | 100.0 | yes    |
| _Pseudomonas aeruginosa_        |           8 |             8 |             7 |  90.2 | yes    |

### Miseq Run A

Cutoff 75.

| Organism                 | Input reads | Kraken2 reads | Aligned reads |  TASS | Passes |
| ------------------------ | ----------: | ------------: | ------------: | ----: | ------ |
| _Pseudomonas aeruginosa_ |      41,624 |        41,624 |        38,836 |  95.9 | yes    |
| _Escherichia coli_       |      33,688 |        33,678 |        31,440 |  94.1 | yes    |
| _Bacillus subtilis_      |      14,006 |        14,000 |        13,925 |  77.8 | yes    |
| _Listeria monocytogenes_ |       9,782 |         9,782 |         9,748 |  99.7 | yes    |
| _Staphylococcus aureus_  |       9,374 |         9,374 |         9,299 |  84.0 | yes    |
| _Neisseria gonorrhoeae_  |       7,202 |         7,202 |         7,182 |  92.9 | yes    |
| Monkeypox virus          |       1,310 |         1,308 |         1,288 |  98.9 | yes    |
| RSV (A and B)            |         252 |           152 |           251 | 100.0 | yes    |
| SARS-CoV-2               |         100 |           100 |           100 | 100.0 | yes    |

### Positive control

Cutoff 75.

| Organism                        | Input reads | Kraken2 reads | Aligned reads | TASS | Passes |
| ------------------------------- | ----------: | ------------: | ------------: | ---: | ------ |
| _Escherichia coli_              |      15,602 |        15,592 |        13,896 | 96.1 | yes    |
| _Bacillus subtilis_             |      14,006 |        14,006 |        13,839 | 79.1 | yes    |
| _Neisseria gonorrhoeae_         |       7,202 |         7,202 |         7,193 | 93.0 | yes    |
| _Saccharomyces cerevisiae_      |         400 |           400 |           399 | 57.5 | no     |
| _Pseudomonas aeruginosa_        |         208 |           208 |           186 | 34.8 | no     |
| _Salmonella enterica_           |         166 |           162 |           177 |  7.0 | no     |
| _Listeria monocytogenes_        |          98 |            98 |            97 | 41.9 | no     |
| _Enterococcus faecalis_         |          96 |            96 |            84 | 41.5 | no     |
| _Staphylococcus aureus_         |          94 |            94 |           120 | 23.7 | no     |
| _Limosilactobacillus fermentum_ |          70 |            70 |            68 | 89.9 | yes    |
| RSV (A and B)                   |          50 |            50 |            50 | 99.0 | yes    |
| Monkeypox virus                 |           8 |             8 |             8 | 80.4 | yes    |

### Negative control

Cutoff 75.

| Organism                        | Input reads | Kraken2 reads | Aligned reads | TASS | Passes |
| ------------------------------- | ----------: | ------------: | ------------: | ---: | ------ |
| _Saccharomyces cerevisiae_      |          44 |            44 |            44 | 28.7 | no     |
| _Escherichia coli_              |          34 |            34 |            31 | 20.9 | no     |
| _Pseudomonas aeruginosa_        |          20 |            20 |            19 | 20.0 | no     |
| _Salmonella enterica_           |          16 |            16 |            16 | 13.0 | no     |
| _Bacillus subtilis_             |          14 |            14 |            14 | 13.3 | no     |
| _Listeria monocytogenes_        |          10 |            10 |            10 | 24.5 | no     |
| _Staphylococcus aureus_         |          10 |            10 |            10 | 17.0 | no     |
| _Enterococcus faecalis_         |          10 |            10 |             9 | 21.8 | no     |
| _Neisseria gonorrhoeae_         |           8 |             8 |             8 | 20.6 | no     |
| _Limosilactobacillus fermentum_ |           6 |             6 |             4 | 18.9 | no     |

!!! info "How these numbers were made"

    Alignments and Kraken2 reports come from a December 2026 development run on
    [`Samplesheet_simulated.csv`](https://github.com/jhuapl-bio/taxtriage/blob/main/examples/Samplesheet_simulated.csv), which has the
    same reads but trims Miseq Run A. The alignments were then scored with the default
    settings. Expect small differences in your run, and larger ones after changes to
    the scoring or the reference genomes that are downloaded.

---

## Things that look wrong but are not

- **_Cryptococcus_ is not reported.** None of its 256 reads are classified as _Cryptococcus_, which appears to be missing from the test database. Most of the 317 unclassified Nanopore reads are these.
- **_Salmonella_ is low in Kraken2 for Nanopore.** It gets 42 of 106 reads, the same number as came from the chromosome. The other 64 came from the pSLT plasmid.
- **Kraken2 calls some RSV bovine.** The 50 pairs from `NC_001803` are filed under _Orthopneumovirus bovis_. They align to RSV A, so the final report has them under human RSV.
- **Strain rows can score far below their species.** Several near-identical _B. subtilis_ references are downloaded and the reads split between them. In Miseq Run A the species scores 77.8, but no strain row scores above 16.
- **Six organisms in the positive control do not pass.** They are thin background, 47 to 200 pairs each, which covers about 1% of a bacterial or yeast genome or less.
- **Host removal is not exercised.** Human (taxid 9606) is set for removal, but there are no human reads.
