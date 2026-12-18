# Quick start

## 1. Synthetic example

```bash
workflows/run_example.sh example
```

This command does two things:

1. Runs `examples/synthetic/make_synthetic_data.R`, which writes the synthetic data to `examples/synthetic/data/`:
   - six samples, two of which come from the same specimen;
   - 2 × 301 bp reads with binned qualities;
   - primers, short products, primerless reads and chimeras;
   - mitochondrial, chloroplast and eukaryotic templates;
   - a toy reference with fictional genera.
2. Runs modules 01–06 with `examples/synthetic/config_example.json`.

Results are written to `examples/synthetic/output/results/` and intermediate files to `examples/synthetic/output/work/`. Both folders are excluded from version control. The run takes about 3 minutes on a laptop.

Start by inspecting these files:

- `01_inventory_qc/inventory_report.html`;
- `02_quality_assessment/quality_report.html`;
- `03_parameter_pilot/pilot_report.html`;
- `04_dada2_asv/asv_report.html`;
- `05_taxonomy_genus/Genus_Abundance.csv` and `Methods.md`;
- every module's `summary.json`.

`examples/synthetic/data/synthetic_truth.csv` lists the templates and their lineages, so the genus table can be compared with the truth.

## 2. Your data

1. Copy the configuration template: `cp config/config_template.json my_config.json`.
2. Edit the configuration:
   - set `input_dir` and, optionally, `sample_sheet`;
   - set `output_dir` and `work_dir` (use local scratch with enough space, roughly 1 GB per million read pairs for the intermediate files);
   - set the primers and `expected_length` for your amplicon;
   - set `taxonomy.reference` and `taxonomy.reference_md5`.
3. Run module 01 alone first and check the inventory report and `sample_manifest.csv`:
   ```bash
   Rscript scripts/01_inventory_qc.R --config=my_config.json
   ```
4. Run module 02. Use its quality report and its observed quality values to set `quality.binned_quality`. Keep `dada2.trunc_len` large enough for merging.
5. Optionally, run module 03 to compare candidate settings on a subset of samples. Then set the chosen values in `dada2`.
6. Run modules 04, 05 and, optionally, 06:
   ```bash
   workflows/run_example.sh full --config=my_config.json   # or run each module script
   ```

To repeat a module, add `--overwrite`; valid checkpoints in `work_dir` are reused. Use `--force` to recompute everything. After changing an upstream module, rerun all modules after it (see reproducibility.md).
