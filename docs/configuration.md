# Configuration

Every module takes `--config=FILE`, a JSON file. The rules are:

- Keys not given take the defaults below. The complete template is `config/config_template.json`.
- Keys starting with `_` are comments, at any level.
- Unknown top-level keys are an error (exit code 2).
- Relative paths are resolved from the folder of the configuration file.
- The configuration file's MD5 is recorded in every `summary.json`.

## Top level

| Key | Default | Meaning |
|---|---|---|
| `project_name` | `omics16s_run` | Label recorded in summaries |
| `input_dir` | – | Folder with FASTQ files (searched recursively). Required unless the sample sheet lists files. |
| `sample_sheet` | null | Optional CSV; see input_formats.md |
| `output_dir` | `results` | Module results: `<output_dir>/<module>/` |
| `work_dir` | `work` | Intermediate files, caches, checkpoints, tool logs. Use local scratch, not synced or network folders. |
| `threads` | 4 | Threads for cutadapt and DADA2 |
| `seed` | 1 | Random seed (error learning, taxonomy bootstraps) |
| `focus_samples` | [] | Samples reported individually in module 02 and always included in the pilot |

## `files`

| Key | Default | Meaning |
|---|---|---|
| `pattern` | Illumina-style (see template) | PCRE with named groups `sample`, `read` (required), `lane`, `chunk`, `version` |
| `stats_suffix` | null | Suffix of provider summary files; null disables reconciliation |
| `primary_version` | `raw` | Version name for files with an empty `version` group |

## `amplicon`

| Key | Default | Meaning |
|---|---|---|
| `region` | `V3-V4` | Label used in Methods text |
| `primer_forward`, `primer_reverse` | 341F / 805R | Primer sequences (IUPAC codes allowed) |
| `primer_forward_name`, `primer_reverse_name` | `341F`, `805R` | Labels |
| `adapter` | `CTGTCTCTTATACACATCT` | Adapter read into at the 3' end of short inserts |
| `expected_length` | [380, 440] | Expected merged length after primer removal (bp) |

## `quality` (module 02, error model)

| Key | Default | Meaning |
|---|---|---|
| `binned_quality` | [2, 12, 24, 40] | Quality values of binned-quality instruments; null for full-resolution qualities (loess error model) |
| `max_read_length` | null | null = maximum observed by module 01 |
| `chunk_size` | 50000 | Reads per streaming chunk |
| `primer_window`, `primer_max_mismatch` | 25, 2 | Primer detection at read start |
| `adapter_seed_length` | 13 | Exact adapter seed length |
| `short_product_window` | null | [start, end] adapter positions for the window metric; null = peak ± 5 |
| `ee_thresholds` | [1, 2, 3, 5] | Expected-error thresholds |
| `ee_report_lengths` | [250, 200] | Truncation lengths quoted in the findings (in addition to full length) |
| `dip_drop` | 1 | Phred drop below the running median that defines a run-wide dip |
| `robust_z_threshold` | 3.5 | Outlier threshold on robust z |
| `secondary_probe_reads` | 10000 | Reads probed per secondary-version file |

## `integrity` (module 01)

| Key | Default | Meaning |
|---|---|---|
| `chunk_records` | 100000 | Records per chunk |
| `gzip_test` | true | Run `gzip -t` on compressed files |
| `checksum` | true | MD5 of every input FASTQ |

## `cutadapt`

| Key | Default | Meaning |
|---|---|---|
| `executable` | `cutadapt` | Command or path; overridden by the environment variable `OMICS16S_CUTADAPT` |
| `error_rate` | 0.1 | Maximum error rate for primer and 3' matches |
| `min_overlap_3prime` | 10 | Minimum overlap for 3' read-through trimming |

## `dada2` (module 04: the final configuration)

| Key | Default | Meaning |
|---|---|---|
| `trunc_len` | [260, 220] | Truncation lengths after primer removal (forward, reverse) |
| `trunc_q` | 2 | Truncate at the first base with quality ≤ value |
| `max_ee` | [2, 2] | Maximum expected errors |
| `max_n` | 0 | Maximum Ns |
| `min_overlap`, `max_mismatch` | 12, 0 | Merging |
| `nbases_error` | 1e8 | Bases used per direction for error learning |
| `chimera_method` | `consensus` | `removeBimeraDenovo` method |

## `pilot` (module 03)

| Key | Default | Meaning |
|---|---|---|
| `n_typical` | 4 | Number of typical samples added |
| `ee_breaks` | [0, 0.5, 1, 2, 3, 5, 10] | Bins for expected-error distributions |
| `configs` | A_q2 (260/220), B_q2 (250/220) | List of `{id, short_products ("trim3" or "none"), trunc_len, trunc_q, denoise}`. Replaces the default list entirely. |

## `taxonomy` (modules 03, 05)

| Key | Default | Meaning |
|---|---|---|
| `reference` | – | DADA2 training FASTA |
| `reference_md5` | null | Expected MD5; a mismatch is an input error; null gives a warning |
| `reference_label` | null | Text used in Methods (for example the database name, version and DOI) |
| `min_boot` | 50 | Minimum bootstrap confidence |
| `ranks` | Kingdom … Genus | Rank names matching the reference depth; the last rank is aggregated |
| `keep_kingdom` | `Bacteria` | First-rank value retained |
| `exclude` | Family Mitochondria, Order Chloroplast | `{rank: [values]}` excluded after kingdom filtering; replaces the default entirely |

## `normalization`

| Key | Default | Meaning |
|---|---|---|
| `tmm.enabled` | true | Module 06 exits with a usage error when false |
