# Omics16S

Reproducible processing of paired-end 16S rRNA gene amplicon sequencing data in R, from raw FASTQ files to validated genus-level abundance tables.

Author: James Li

> **Scope: one sequencing run per configuration.** Omics16S learns DADA2 error models once per read direction across all samples in a configuration, which is valid only when every sample comes from the same sequencing run. Data from several runs must be processed with one configuration (and one `output_dir`/`work_dir`) per run; merging the resulting tables is not part of this workflow. Only paired-end, single-amplicon designs are supported.

## Overview

Omics16S is a modular command-line workflow for paired-end 16S amplicon data, built on cutadapt and DADA2. Each module is a separate R script that:

- reads one JSON configuration file;
- writes its results to a fixed folder;
- validates its own outputs;
- records a machine-readable `summary.json` (status, parameters, QC metrics, warnings, errors, output files with checksums, software versions and runtime/memory use).

The workflow starts from the original paired FASTQ files and produces the following outputs:

- file-level integrity and inventory reports;
- a sequencing quality assessment;
- an optional pilot comparison of DADA2 settings;
- amplicon sequence variants (ASVs) with complete read tracking;
- taxonomic assignment with documented taxonomic QC;
- `Genus_Abundance.csv` (relative abundance, 0–100);
- `Genus_Counts.csv`;
- an optional TMM-normalized table, `Genus_TMM_CPM.csv`.

## Motivation

Amplicon studies are often hard to reproduce for three reasons:

- primer handling, truncation and taxonomic filtering are chosen interactively;
- sample identifiers are altered on the way;
- read losses are not tracked.

Omics16S addresses each of these:

- **Explicit, checked parameters.** Every processing parameter is explicit and recorded.
- **Separate samples.** Each sample is kept separately, and samples sharing a specimen remain separate rows.
- **Read tracking.** Read counts are tracked at each step.
- **Validation.** Every output table is checked before a module reports success.
- **Sensitivity checks.** The optional pilot module makes the choice of truncation lengths and quality settings a documented, data-driven decision.
- **Binned quality scores.** Instruments that report only a few quality values are handled with a binned-quality DADA2 error model, and the fitted error rates are shown next to the observed rates.

## Features

| Module | Script | Purpose | Main outputs |
|---|---|---|---|
| 01 | `scripts/01_inventory_qc.R` | Inventory, R1/R2 pairing, full-length integrity check (structure, read-ID order, mate flags, `gzip -t`), provider summary reconciliation, input checksums | `sample_manifest.csv`, `sample_qc.csv`, `inventory_report.html` |
| 02 | `scripts/02_quality_assessment.R` | Quality per cycle (binned-quality fractions), expected errors by truncation length, primers at read start, adapter read-through, robust outliers | `sample_quality_summary.csv`, `quality_report.html` |
| 03 (optional) | `scripts/03_parameter_pilot.R` | Compares candidate DADA2 settings on outlier, focus, replicate and typical samples; short-product characterization; runtime and memory extrapolation | `parameter_comparison.csv`, `pilot_report.html` |
| 04 | `scripts/04_dada2_asv.R` | Primer removal and 3' read-through trimming (cutadapt), filtering, error learning per direction, denoising, merging, chimera removal | `asv_counts.csv`, `asv_sequences.fasta`, `read_tracking.csv`, `asv_report.html` |
| 05 | `scripts/05_taxonomy_genus.R` | Taxonomy (naive Bayesian classifier), taxonomic QC, genus aggregation by lineage, relative abundance, validation, Methods paragraph | `Genus_Abundance.csv`, `Genus_Counts.csv`, `Genus_Taxonomy.csv`, `Methods.md` |
| 06 (optional) | `scripts/06_tmm_cpm.R` | TMM-normalized counts per million (edgeR) | `Genus_TMM_CPM.csv`, `TMM_Normalization_Factors.csv`, `Methods_TMM.md` |

Every module also writes `summary.json` and `log.jsonl` (structured JSON Lines log).

## Workflow

```mermaid
flowchart LR
  A[Paired FASTQ files<br/>+ optional sample sheet] --> M1[01 inventory and integrity]
  M1 --> M2[02 quality assessment]
  M2 -. optional .-> M3[03 parameter pilot]
  M3 -. informs dada2 settings .-> M4
  M1 --> M4[04 cutadapt + DADA2 ASVs]
  M4 --> M5[05 taxonomy and genus tables]
  R[(DADA2 reference<br/>training set)] --> M5
  M5 -. optional .-> M6[06 TMM-CPM]
```

## Installation

You need:

| Requirement | Notes |
|---|---|
| R ≥ 4.4 (tested with 4.6.2) | <https://cran.r-project.org> |
| Python ≥ 3.9 with cutadapt 5.2 | Installed below; only modules 03 and 04 use it |
| `gzip` | Present on macOS and Linux |
| Internet access during installation | Packages are downloaded from CRAN and Bioconductor |
| Compilers, only if a pinned package has no binary for your platform | See [docs/installation.md](docs/installation.md) |

**1. Get the code and install the R packages.** Run all commands from the repository folder:

```bash
git clone https://github.com/omicsai-lab/Omics16S.git
cd Omics16S
Rscript -e 'renv::restore(prompt = FALSE)'
```

On first use, the project file `.Rprofile` installs renv itself and then restores the exact package versions in `renv.lock` (Bioconductor 3.24) into a private project library, `renv/library/`. Your other R libraries are not changed. The module scripts activate this library automatically, also when they are called from another folder. To use your own R library instead, set `RENV_ACTIVATE_PROJECT=FALSE` and install the packages listed in [docs/installation.md](docs/installation.md).

**2. Install cutadapt** (conda, or a Python virtual environment):

```bash
conda env create -f environment.yml && conda activate omics16s
# or
python3 -m venv ~/venvs/omics16s-cutadapt
~/venvs/omics16s-cutadapt/bin/pip install cutadapt==5.2
export OMICS16S_CUTADAPT=~/venvs/omics16s-cutadapt/bin/cutadapt
```

**3. Check the installation:**

```bash
workflows/run_example.sh tests     # unit tests, a few seconds
workflows/run_example.sh example   # complete synthetic run, about 3 minutes
```

## Quick start

```bash
# 1. Unit tests (a few seconds; no external tools needed)
workflows/run_example.sh tests

# 2. Complete synthetic example: generates data and runs modules 01-06 (about 3 minutes)
workflows/run_example.sh example

# 3. Optional: checkpoint and resume integration test (about 5 minutes)
workflows/run_example.sh checkpoints

# 4. Your data: copy and edit the template, then run all modules
cp config/config_template.json my_config.json
workflows/run_example.sh full --config=my_config.json [--pilot] [--no-tmm] [--overwrite | --force]

# or run each module on its own
Rscript scripts/01_inventory_qc.R --config=my_config.json
Rscript scripts/02_quality_assessment.R --config=my_config.json
...
```

If cutadapt is not on the `PATH`, set `OMICS16S_CUTADAPT=/path/to/cutadapt` or `cutadapt.executable` in the configuration.

### Re-running: resume, `--overwrite` and `--force`

| Situation | What happens |
|---|---|
| Module run while its output folder already exists | Refused with exit code 2; nothing is changed |
| `--overwrite` | The module's output folder is replaced. Steps whose checkpoint in `work_dir` is still valid are reused; everything else is recomputed |
| `--force` | Like `--overwrite`, but every checkpoint and cache is ignored and all steps are recomputed |
| Interrupted run | Run the module again with `--overwrite`; completed steps are reused |

A checkpoint becomes invalid when any of the following change: the input FASTQ files (size or modification time), the configuration file (any change to its content), the R code of Omics16S, the cutadapt version or arguments, or the taxonomy reference (by checksum). Downstream modules are not rerun automatically. After changing an upstream module, rerun every module after it. Each `summary.json` records the checksum of the upstream `summary.json` it used. See [docs/reproducibility.md](docs/reproducibility.md).

## Inputs

Required:

- **Paired FASTQ files** (gzipped or plain) in `input_dir`. They are discovered with the configurable regular expression `files.pattern`, or listed explicitly in a sample sheet. Each sample needs exactly one complete primary pair.
- **A DADA2-formatted genus training set**, needed by modules 03 and 05. Download it separately and record its checksum in `taxonomy.reference_md5`.

Optional:

- **A sample sheet** (CSV) with `sample_id` and, optionally, `specimen_id`, `fastq_r1` and `fastq_r2`. Samples that share a `specimen_id` (technical replicates) are reported, and are never merged.
- **Provider summary files** (for example `*_stats.txt` with `bases`, `reads` and `readLength`), which are reconciled with the observed counts.

See [docs/input_formats.md](docs/input_formats.md).

## Configuration example

```json
{
  "project_name": "my_16s_project",
  "input_dir": "/data/run01/fastq",
  "sample_sheet": "samples.csv",
  "output_dir": "results",
  "work_dir": "/scratch/omics16s_work",
  "threads": 8,
  "amplicon": { "primer_forward": "CCTACGGGNGGCWGCAG", "primer_reverse": "GACTACHVGGGTATCTAATCC", "expected_length": [380, 440] },
  "quality": { "binned_quality": [2, 12, 24, 40] },
  "dada2": { "trunc_len": [260, 220], "max_ee": [2, 2] },
  "taxonomy": { "reference": "/refs/genus_training_set.fa.gz", "reference_md5": "<published md5>" }
}
```

All keys and defaults are listed in [config/config_template.json](config/config_template.json) and [docs/configuration.md](docs/configuration.md).

## Outputs

Each module writes to `<output_dir>/<module>/`. Large intermediate files go to `work_dir`: trimmed and filtered reads, error models, checkpoints, logs of external tools and `resources.csv`.

Key results:

- **`05_taxonomy_genus/Genus_Abundance.csv`**: rows are samples and the first column is `Sample_ID`. One column per genus, ordered by mean abundance, holding relative abundance in percent. The denominator is all reads retained after taxonomic QC, so it includes reads not assigned at genus level and row sums are below 100 by exactly that fraction. No prevalence filtering is applied. A genus name that occurs under two lineages is labelled `Genus (Family)`.
- **`05_taxonomy_genus/Genus_Counts.csv`** and **`Genus_Taxonomy.csv`**: genus read counts and the full lineage of every genus column.
- **`04_dada2_asv/read_tracking.csv`**: reads per sample at each step, from raw pairs to non-chimeric reads.
- **`06_tmm_cpm/Genus_TMM_CPM.csv`**: TMM-normalized counts per million, with columns `Sample_ID`, `Specimen_ID` and then the genera.
- **`*/summary.json`**: machine-readable module summary; the schema is in [docs/module_summary.schema.json](docs/module_summary.schema.json).

## Statistical considerations

- **Relative abundance is compositional.** Genus percentages are not independent and do not measure absolute load.
- **TMM-CPM assumes most features do not differ between samples.** Strong dominance by one genus or sparse profiles can produce extreme normalization factors. Module 06 reports the factor range and warns when factors are extreme.
- **Binned quality scores.** With binned qualities, error learning uses `makeBinnedQualErrfun`. Check the fitted-versus-observed tables and any non-monotonic steps before denoising results are used.
- **No association testing is performed.** Diversity analyses, decontamination and sample exclusion are study-specific decisions outside this workflow.

See [docs/statistical_methods.md](docs/statistical_methods.md).

## Limitations

- **One sequencing run per configuration** (see the scope note at the top). Only paired-end, single-amplicon designs are supported.
- Several lanes or chunks of one sample must be concatenated into one file pair first.
- The short products detected by adapter read-through are quantified but not identified.
- No contamination removal, rarefaction, diversity or differential-abundance analysis is included.
- Taxonomic resolution is limited to genus, and to the reference used.

## Reproducibility

- Every module records the following in `summary.json`:
  - the configuration path and MD5;
  - the effective parameters;
  - input and output MD5 checksums;
  - start and finish timestamps;
  - Omics16S, R, package and cutadapt versions;
  - system information.
- Exit codes are consistent across modules: 0 success, 1 error, 2 usage, 3 input, 4 validation, 5 dependency.
- External steps run as separate processes. Runtime and peak memory are measured with `/usr/bin/time` (BSD `-l` on macOS, GNU `-v` on Linux), with a wall-time fallback.
- Checkpoints in `work_dir` let interrupted runs resume. A step is repeated whenever its inputs, parameters or code change.
- R package versions are pinned in `renv.lock`, and cutadapt is pinned in `environment.yml`.

See [docs/reproducibility.md](docs/reproducibility.md) and [docs/automation_interface.md](docs/automation_interface.md).

## Documentation

| Document | Content |
|---|---|
| [installation.md](docs/installation.md) | Software requirements and installation |
| [quickstart.md](docs/quickstart.md) | Synthetic example and first real run |
| [workflow.md](docs/workflow.md) | What each module does, step by step |
| [input_formats.md](docs/input_formats.md) | FASTQ naming, sample sheets, summary files, reference format |
| [configuration.md](docs/configuration.md) | Every configuration key |
| [statistical_methods.md](docs/statistical_methods.md) | Methods, denominators and assumptions |
| [quality_control.md](docs/quality_control.md) | QC metrics, flags and validation checks |
| [reproducibility.md](docs/reproducibility.md) | Provenance, checkpoints, exit codes, logging |
| [automation_interface.md](docs/automation_interface.md) | Interface for workflow managers and other automated callers |
| [troubleshooting.md](docs/troubleshooting.md) | Common problems |

## References

- Callahan BJ, et al. DADA2: High-resolution sample inference from Illumina amplicon data. *Nat Methods*. 2016;13:581–583.
- Martin M. Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal*. 2011;17:10–12.
- Wang Q, et al. Naive Bayesian classifier for rapid assignment of rRNA sequences into the new bacterial taxonomy. *Appl Environ Microbiol*. 2007;73:5261–5267.
- Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biol*. 2010;11:R25.
- Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*. 2010;26:139–140.
- Morgan M, et al. ShortRead: a Bioconductor package for input, quality assessment and exploration of high-throughput sequence data. *Bioinformatics*. 2009;25:2607–2608.

## Roadmap

- Support for multiple sequencing runs (error learning per run).
- Optional host-read screening of short products.
- Optional diversity and composition summaries.
- Container image.

## License

No license has been assigned yet. Until a license is added, all rights are reserved by the author.
