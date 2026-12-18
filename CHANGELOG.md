# Changelog

All notable changes to Omics16S are documented here.

## [0.1.0] - unreleased

### Added
- Module 01 `01_inventory_qc`: inventory, configurable file-name parsing and pairing, full-length FASTQ integrity checks, provider summary reconciliation, input checksums, sample manifest.
- Module 02 `02_quality_assessment`: per-cycle quality and binned-quality fractions, expected errors by truncation length, primer and adapter read-through detection, robust outliers, run-wide dips, focus samples, secondary-version probe.
- Module 03 `03_parameter_pilot` (optional): comparison of DADA2 settings on selected samples, short-product characterization, error-model diagnostics, runtime and memory extrapolation.
- Module 04 `04_dada2_asv`: cutadapt primer removal and 3' read-through trimming, DADA2 filtering, binned-quality error learning per direction, denoising, merging, chimera removal, read tracking.
- Module 05 `05_taxonomy_genus`: taxonomy assignment, configurable taxonomic QC, genus aggregation by lineage with name disambiguation, `Genus_Abundance.csv`, validation and a generated Methods paragraph.
- Module 06 `06_tmm_cpm` (optional): edgeR TMM-normalized counts per million.
- `summary.json` (schema 1.0) and `log.jsonl` for every module; consistent exit codes; runtime and memory measurement on macOS and Linux; checkpointed tasks.
- Synthetic example data generator, example configuration, unit tests, checkpoint integration test and workflow runner.
- `--force` (recompute everything) in addition to `--overwrite` (resume from valid checkpoints).
- renv project files (`.Rprofile`, `renv/activate.R`); scripts activate the project library automatically.
