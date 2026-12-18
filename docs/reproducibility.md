# Reproducibility

## Module summary (`summary.json`)

Every module writes `<output_dir>/<module>/summary.json`, also when it fails. The schema is `docs/module_summary.schema.json`, version 1.0. It records:

- the module, its status (`success` or `failed`) and its exit code;
- start and finish timestamps (ISO 8601 with UTC offset) and the duration;
- the configuration path, its MD5 and the project name;
- the command line;
- the effective parameters (the configuration after defaults);
- inputs and outputs, with path, size and MD5;
- QC metrics, validation checks, warnings and typed errors;
- resources: one record per external task, with step, unit, variant, seconds, peak resident memory (bytes) and status;
- software: Omics16S, R, platform, package versions and the cutadapt version;
- the system: OS, release, machine architecture and CPU count.

The module 01 inputs include the MD5 of every FASTQ file. The module 05 inputs include the MD5 of the taxonomy reference.

## Exit codes

| Code | Name | Meaning |
|---|---|---|
| 0 | success | Module completed and every validation check passed |
| 1 | error | Unexpected failure (including a failed external tool) |
| 2 | usage | Invalid command line or configuration, or the output folder exists without `--overwrite`/`--force` |
| 3 | input | Missing or inconsistent input data, or an upstream module that has not succeeded |
| 4 | validation | Outputs were written but a validation check failed |
| 5 | dependency | Missing R package or external tool |

The same codes are used by every module, by `scripts/worker.R` and by `workflows/run_example.sh`, which stops at the first failing module and returns its code.

## Structured logging

`<output_dir>/<module>/log.jsonl` has one JSON object per line, with these fields:

```json
{"time":"2026-01-01T12:00:00.000+0000","level":"INFO","module":"04_dada2_asv","event":"task_start","message":"run denoise S1 final","step":"denoise","unit":"S1","variant":"final"}
```

- Levels are INFO, WARN and ERROR.
- `event` is a stable keyword, such as `start`, `inventory`, `pairing`, `integrity`, `assess`, `task_start`, `warning` or `failure`.
- The same messages are printed to stderr in a human-readable form.
- External tools (cutadapt and the DADA2 worker) write their full output to `<work_dir>/<stage>/logs/<task>.log`.

## Runtime and memory

External tasks run in separate processes under `/usr/bin/time`:

- **macOS:** `time -l`, which reports `real` seconds and the maximum resident set size in bytes.
- **Linux:** GNU `time -v`, which reports the elapsed wall-clock time and the maximum resident set size in kbytes, converted to bytes.
- **Fallback:** when neither is available, wall time is measured in R and memory is recorded as NA.

Measurements are appended to `<work_dir>/<stage>/resources.csv` and copied into `summary.json`.

## Checkpoints, resume, `--overwrite` and `--force`

| Invocation | Existing module output | Checkpoints and caches in `work_dir` |
|---|---|---|
| no flag | Refused with exit code 2 if the folder is non-empty | – |
| `--overwrite` | Deleted and rewritten | Reused when valid; invalid ones are recomputed |
| `--force` (implies `--overwrite`) | Deleted and rewritten | Ignored; every step is recomputed and the checkpoints are rewritten |

An interrupted module is resumed by running it again with `--overwrite`.

What makes a checkpoint invalid:

| Step | Invalidated by |
|---|---|
| Module 01 integrity check (per sample) | FASTQ path, size or modification time; `integrity` settings; the code in `R/inventory.R` |
| Module 02 assessment (per sample) | FASTQ path, size or modification time of primary and secondary files; quality settings, primers, adapter or read length; the code in `R/quality.R` |
| cutadapt primer removal (per sample) | cutadapt version; any cutadapt argument (primers, error rate, threads); FASTQ size or modification time |
| cutadapt 3' trimming (per sample) | cutadapt version and arguments; checksum of the primer-trimmed reads |
| DADA2 tasks (filtering, error learning, denoising, pooling, taxonomy, pilot tasks) | configuration file checksum; checksum of every file in `R/` and `scripts/worker.R`; Omics16S version; checksums of the files each task consumes (filtered reads, error models, denoised samples) |
| Taxonomy | additionally, the checksum of the reference file |

Notes:

- **Configuration changes are treated conservatively.** Any change to the configuration file, including comments or output paths, invalidates every DADA2 task. cutadapt steps depend only on their actual arguments.
- **Changes propagate by content.** A rerun step that produces byte-identical output does not invalidate the steps after it. A changed output reruns everything that consumes it; for example, one changed sample reruns the pooled error learning and the denoising of all samples.
- **Modules are not chained automatically.** After rerunning an upstream module, rerun the downstream modules. Each module records the checksum of every upstream `summary.json` it read (in `inputs`), so stale results can be detected.
- **Tested behaviour.** `tests/test_checkpoints.R` (`workflows/run_example.sh checkpoints`) checks all of the above on a temporary copy of the repository.

## Determinism

- **Seeds.** `seed` is set before error learning and taxonomy assignment.
- **Threads.** Multithreaded DADA2 steps can differ in floating-point order. In practice the ASV sequences and counts are stable across runs with the same thread count.
- **Synthetic data.** The data are simulated from a fixed seed. The toy reference is byte-identical across runs; its MD5 is checked in the example configuration.

## Software versions

- R packages are pinned in `renv.lock` (restore with `renv::restore()`).
- cutadapt is pinned in `environment.yml`.
- Record the reference database version and checksum in `taxonomy.reference_label` and `taxonomy.reference_md5`.

## Data protection

- Inputs are opened read-only.
- Results contain sample identifiers, read counts and sequences of ASVs. They contain no FASTQ reads, except the intermediate files in `work_dir`.
- Keep `output_dir` and `work_dir` outside version control. The provided `.gitignore` excludes the common locations.
