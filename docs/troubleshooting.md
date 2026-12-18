# Troubleshooting

| Symptom | Cause and fix |
|---|---|
| Exit 2, "Output folder exists" | The module was run before. Add `--overwrite` to reuse valid checkpoints, or `--force` to recompute everything. |
| "renv" messages or packages not found | Run `Rscript -e 'renv::restore(prompt = FALSE)'` in the repository folder. To use your own library instead, set `RENV_ACTIVATE_PROJECT=FALSE`. |
| Package compilation fails during restore (gfortran, cmake) | A pinned version has no binary for your platform. Install the toolchain listed in installation.md. |
| Downstream results look outdated | Modules are not chained automatically. Rerun every module after the one you changed. |
| Exit 2, "Unknown configuration keys" | A misspelled top-level key. Compare with `config/config_template.json`. Prefix comments with `_`. |
| Exit 3, "Upstream module … has not been run" | Run the modules in order (01 → 02 → [03] → 04 → 05 → [06]), or check the upstream `summary.json`. |
| Exit 3, "No raw FASTQ pairs found" | `files.pattern` does not match your file names. Check `01_inventory_qc/unrecognized_files.csv`, adjust the pattern, or list the files in a sample sheet. |
| Exit 3, "Samples with more than one complete raw pair" | Lanes or chunks are split. Concatenate them per sample, or give one pair per sample in the sample sheet. |
| Exit 5, "cutadapt not found" | Install cutadapt and set `OMICS16S_CUTADAPT` or `cutadapt.executable`. |
| Exit 5, "Missing R packages" | Run `renv::restore()` or install the listed packages (installation.md). |
| Exit 4 (validation) | A check failed. `summary.json` lists it under `errors` and `validation`. The outputs are kept for inspection. Do not use them until the cause is understood. |
| Very low "both primers" fraction | Wrong primer sequences or orientation, primers already removed, or a different amplicon. Check module 02 `frac_*_primer_at_start`. |
| Low merge rate | `trunc_len` too short for the amplicon. The sum of the truncation lengths should be at least `expected_length[2]` + 20. Use module 02 and the pilot to choose. |
| Error-model plots show increases with quality | This can occur with sparse bins. Inspect `error_model_fitted_vs_observed.csv`, and consider more reads for error learning (`nbases_error`). |
| Memory or runtime not measured (NA) | `/usr/bin/time` is unavailable, or is not GNU time on Linux. Install GNU time (`apt install time`). Wall time is still recorded. |
| Paths with spaces or special characters | Supported. Every argument passed to external tools is shell-quoted. Use absolute paths, or paths relative to the configuration file. |
| Online-only or synced folders are slow | Run with `work_dir` on local disk. Module 01 reads every input file in full. |
