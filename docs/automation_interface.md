# Automation interface

Omics16S modules are designed to be called by workflow managers, schedulers or other automated callers without parsing human-readable output. No such caller is included, and no component of Omics16S makes decisions on its own: all parameter choices come from the configuration file.

## Contract

1. **Invocation.** `Rscript scripts/<module>.R --config=FILE [--overwrite | --force]`. The only side effects are writing to `<output_dir>/<module>/` and `<work_dir>/`.
2. **Result.** The process exit code (see reproducibility.md) and `<output_dir>/<module>/summary.json`, which is always written once the configuration has been read. If the configuration cannot be loaded, or the output folder exists and neither `--overwrite` nor `--force` is given, the summary goes to the R temporary directory (its path is printed) and the existing results are left untouched; and the exit code is 2 (usage) or 3 (input). Command-line errors exit with code 2 before any summary is written.
3. **Readiness of downstream modules.** A module may run when the `summary.json` of each upstream module has `"status": "success"`:
   - 02 needs 01;
   - 03 needs 02;
   - 04 needs 01;
   - 05 needs 01 and 04;
   - 06 needs 05.

   Modules check this themselves and exit with code 3 otherwise.
4. **Deterministic locations.** Output paths do not contain timestamps, so a caller can find every result from the configuration alone.
5. **Idempotence.** Re-running with `--overwrite` reuses unchanged checkpoints, and `--force` recomputes everything. Without either flag, an existing output folder is never replaced (exit code 2). Modules are not chained, so the caller decides which downstream modules to rerun; `inputs` lists the upstream `summary.json` checksums.
6. **Inspectable decisions.** QC metrics and warnings in `summary.json` are machine-readable. Examples:
   - `metrics.binned_quality_detected` and `metrics.quality_values_observed` from module 01;
   - `metrics.parameter_comparison` from module 03;
   - `metrics.error_model.non_monotonic_steps` from module 04;
   - `metrics.tmm_factors` from module 06.

   A caller can present these to a person or apply its own rules before writing a new configuration for the next module.

## Typical orchestration loop

```
run 01 -> read summary.json -> (set quality.binned_quality if needed)
run 02 -> read metrics -> (choose candidate trunc_len values)
run 03 (optional) -> read parameter_comparison -> (write dada2 settings into a new configuration)
run 04 -> 05 -> 06 -> collect outputs[] with checksums
```

A configuration change creates a new configuration MD5, which invalidates downstream checkpoints automatically.

## Validating summaries

`docs/module_summary.schema.json` is a JSON Schema (draft 2020-12) for `summary.json`. Validate with any JSON Schema validator. The `schema_version` field changes when the format changes incompatibly.
