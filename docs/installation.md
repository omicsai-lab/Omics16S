# Installation

## Requirements

| Component | Version tested | Used by |
|---|---|---|
| R | 4.6.2 (≥ 4.4 required) | all modules |
| Bioconductor | 3.24 | dada2, ShortRead, Biostrings, edgeR, limma |
| dada2 | 1.42.0 | modules 03, 04, 05 |
| ShortRead / Biostrings | 1.72.1 / 2.82.0 | modules 02, 03, 04 |
| ggplot2 | 4.0.5 | error-model plots (modules 03, 04) |
| jsonlite | 2.0.0 | all modules |
| edgeR / limma / statmod | 5.0.0 / 4.0.0 / 1.5.3 | module 06 |
| cutadapt | 5.2 | modules 03, 04 |
| gzip | any | module 01 (`gzip -t`) |
| /usr/bin/time | BSD (macOS) or GNU (Linux) | runtime and memory measurement (optional) |
| renv | 1.3.1 | installs the pinned R packages (installed automatically) |

Modules 01 and 02 need only R with jsonlite (01), and ShortRead and Biostrings (02). They can run before the DADA2 stack is installed. Base R packages used: tools, utils, stats, methods, parallel, graphics and grDevices.

## R packages

### Recommended: renv (exact versions)

From the repository folder:

```bash
Rscript -e 'renv::restore(prompt = FALSE)'
```

This command works as follows:

- The project file `.Rprofile` sources `renv/activate.R`. On first use, this downloads and installs renv 1.3.1 into the project.
- `renv::restore()` then installs the 66 packages pinned in `renv.lock` (R 4.6, Bioconductor 3.24) into `renv/library/`. It uses binary packages where CRAN and Bioconductor provide them.
- Your user and site libraries are not modified. Inside the project, renv hides every package except the base and recommended packages of R.
- Every Omics16S script activates the project library automatically, also when it is started from another folder.
- `renv::status()` should report "No issues found".

When the pinned version of a package has no binary for your platform (for example on Linux, or after CRAN has released a newer version), renv compiles it from source. This needs:

- **macOS:** Xcode command line tools (`xcode-select --install`), the gfortran build linked from <https://mac.r-project.org/tools/> (for statmod), and cmake (for RcppParallel).
- **Debian/Ubuntu:**
  ```bash
  sudo apt install build-essential gfortran cmake libcurl4-openssl-dev libssl-dev libxml2-dev zlib1g-dev libbz2-dev liblzma-dev libpng-dev libjpeg-dev
  ```

### Alternative: your own R library

Set `RENV_ACTIVATE_PROJECT=FALSE` so that the scripts do not activate renv, then install current releases:

```bash
export RENV_ACTIVATE_PROJECT=FALSE
Rscript -e 'install.packages(c("BiocManager", "jsonlite", "ggplot2")); BiocManager::install(c("dada2", "ShortRead", "Biostrings", "edgeR", "limma", "statmod"))'
```

Versions then differ from those tested. `summary.json` records the versions actually used.

## cutadapt

Install cutadapt with conda:

```bash
conda env create -f environment.yml
conda activate omics16s     # provides cutadapt 5.2 (pigz is optional and speeds up compression)
```

Without conda, use a Python virtual environment:

```bash
python3 -m venv ~/venvs/cutadapt && ~/venvs/cutadapt/bin/pip install cutadapt==5.2
export OMICS16S_CUTADAPT=~/venvs/cutadapt/bin/cutadapt
```

To tell Omics16S where cutadapt is, use one of these:

- the `PATH`;
- the `cutadapt.executable` configuration key;
- the `OMICS16S_CUTADAPT` environment variable, which takes precedence.

## Taxonomy reference

Download a DADA2-formatted genus training set, for example the SILVA or RDP training sets distributed for DADA2. Then:

1. Place it outside the repository.
2. Set `taxonomy.reference` to its path.
3. Set `taxonomy.reference_md5` to the published checksum.
4. Set `taxonomy.reference_label` to a citation label, which is used in `Methods.md`.

Reference databases are not distributed with Omics16S.

## Check the installation

```bash
workflows/run_example.sh tests     # unit tests
workflows/run_example.sh example   # synthetic end-to-end run
workflows/run_example.sh checkpoints   # optional: resume and checkpoint behaviour
```
