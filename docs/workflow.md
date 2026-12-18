# Workflow

Each module reads the same configuration file. Downstream modules require the upstream `summary.json` with status `success`.

## 01 Inventory and integrity (`01_inventory_qc`)

1. **Inventory.** Lists every file in `input_dir`, recursively and including hidden files. Each file is classified as FASTQ, unparsed FASTQ, summary file, system file or other.
2. **Name parsing.** Parses FASTQ names with `files.pattern`, which has the named groups `sample`, `read`, `lane`, `chunk` and `version`.
3. **Pairing.** Groups files by folder, sample, lane, chunk and version, and reports missing or duplicate mates.
4. **Sample set.**
   - One complete primary-version pair per sample is required. Samples with several lanes or chunks must be concatenated or listed in a sample sheet.
   - With a sample sheet, the listed samples must all be present. FASTQ pairs not listed in the sheet are reported and left out.
   - Specimen IDs are joined on `sample_id` only.
5. **Integrity check.** Each pair is streamed to the end of file in chunks. The check covers:
   - four-line records with the `@` and `+` markers;
   - non-empty sequences in the ACGTN alphabet;
   - sequence length equal to quality length;
   - identical read IDs in the same order;
   - mate flags 1 and 2;
   - equal record counts;
   - `gzip -t`.

   Results are cached per pair, keyed on path, size, mtime and check version, so a repeated run skips unchanged pairs.
6. **Checksums.** Computes an MD5 checksum for every input FASTQ.
7. **Summary files.** Optional provider summary files are compared exactly with the observed reads and bases, per mate. Counts from secondary versions (for example provider-trimmed files) are labelled as summary-derived.
8. **Flags.** A sample is flagged, and retained, when:
   - its integrity status is not `ok`;
   - its observed counts differ from the summary;
   - its depth is below 10% of the median;
   - its specimen is sequenced in more than one sample.
9. **Outputs.** Writes `sample_manifest.csv`, which holds the absolute paths, checksums, read pairs and maximum read length used by every later module.

## 02 Quality assessment (`02_quality_assessment`)

Every read of every sample is assessed. No reads are filtered.

- **Quality per cycle.**
  - The fraction of bases in each configured quality bin.
  - The mean quality.
  - Base composition.
  - Run-wide dips: cycles where the median across samples falls more than `dip_drop` below its running median (window 11). The five cycles at each read end are excluded.
- **Expected errors.** The fraction of reads with EE ≤ 1, 2, 3 and 5 after truncation at every length from 150 bp to the read length, in steps of 10 bp. Reads shorter than the truncation length count as failing.
- **Primers.** Forward primer on R1 and reverse primer on R2, detected within the first `primer_window` bases with at most `primer_max_mismatch` mismatches.
- **Adapter read-through.** Detected with an exact seed (the first `adapter_seed_length` bases of the adapter). Three separate metrics are reported:
  - reads with read-through in either mate;
  - reads at the exact most frequent start position;
  - reads in a window around that position.
- **Robust outliers.** Robust z-scores ((value − median) / MAD) over eleven metrics. Samples with |z| > `robust_z_threshold` are listed for review only.
- **Focus samples.** Percentiles and robust z-scores for each `focus_samples` entry.
- **Secondary versions.** Primer and adapter status from the first reads of secondary file versions.

## 03 Parameter pilot (`03_parameter_pilot`, optional)

1. **Sample selection.** The pilot uses:
   - the module 02 robust outliers;
   - samples sharing a specimen;
   - the focus samples;
   - the `pilot.n_typical` samples with the smallest sum of |robust z|.
2. **cutadapt.** Runs both passes (described under module 04).
3. **Length statistics.** Records lengths after each pass and the short products. A short product is a read whose R1 was shortened by 3' trimming, which means the insert was shorter than the read. Representative sequences of the short products are kept.
4. **Comparison.** Each `pilot.configs` entry is filtered and, if `denoise` is true, denoised, merged and chimera-checked. Error models are learned once, on the first denoised configuration.
5. **Classification.** The most frequent short-product sequences, and the ASVs outside `expected_length`, are classified locally against the configured reference.
6. **Reports.** Retention at each stage, merge overlap, chimeras and ASV counts. Configurations with identical results are labelled. Runtime and peak memory are extrapolated to all samples with a linear fit on read pairs.

## 04 ASV inference (`04_dada2_asv`)

1. **cutadapt pass 1.** Removes the 5'-anchored forward primer from R1 and the reverse primer from R2 (`-e error_rate`). A pair is kept only if both primers are found (`--discard-untrimmed --pair-filter=any`).
2. **cutadapt pass 2.** Trims 3' read-through into the reverse complement of the opposite primer and into the adapter (`-n 2`, `-O min_overlap_3prime`). No reads are discarded in this pass.
3. **Filtering.** `filterAndTrim` runs on all samples at once with `trunc_len`, `max_ee`, `max_n` and `trunc_q`, and with PhiX removal. Truncation lengths refer to reads after primer removal, so reads from short inserts fall below the truncation length and are removed here.
4. **Error learning.** `learnErrors` runs per read direction over all samples, with the binned-quality error function when `quality.binned_quality` is set. The loess model is always fitted for comparison.
5. **Denoising and merging.** Samples are denoised one at a time with `dada`. `mergePairs` runs with `returnRejects` so that rejected merges can be counted.
6. **Chimera removal.** A sequence table is built and chimeras are removed with `removeBimeraDenovo` across all samples.
7. **ASV IDs.** IDs (`ASV00001`, …) follow decreasing total abundance.
8. **Read tracking and diagnostics.** Read tracking per sample, and error-model diagnostics: fitted versus observed rates at each quality bin, and steps where the error rate rises with quality.

## 05 Taxonomy and genus tables (`05_taxonomy_genus`)

1. **Reference check.** Verifies the reference MD5 when `reference_md5` is set.
2. **Assignment.** Runs `assignTaxonomy` with `min_boot`, `outputBootstraps` and `taxLevels = ranks`.
3. **Taxonomic QC.** Keeps ASVs assigned to `keep_kingdom`. It excludes ASVs with:
   - another kingdom;
   - an unassigned kingdom;
   - a value listed in `exclude` (by default family Mitochondria and order Chloroplast).

   No length or prevalence filter is applied.
4. **Genus aggregation.** ASVs with the same genus and lineage are summed. A genus name used under more than one lineage is labelled `Genus (Family)`, or `Genus (Order; Family)` if the family is not enough.
5. **Relative abundance.** Computed as 100 × genus reads / retained reads. The denominator includes reads not assigned at genus level.
6. **Validation.** Sixteen checks, plus a seventeenth when samples share a specimen; see quality_control.md.
7. **Methods text.** `Methods.md` is generated from the values of the run.

## 06 TMM-CPM (`06_tmm_cpm`, optional)

1. **Normalization.** Reads `Genus_Counts.csv` and builds an edgeR `DGEList`. The library size is each sample's genus-assigned reads. Factors come from `calcNormFactors(method = "TMM")`, and CPM from `cpm(normalized.lib.sizes = TRUE, log = FALSE)`.
2. **No filtering.** All samples and genera are kept in their original order.
3. **Validation.** Fifteen checks (sixteen when samples share a specimen), including a check that the module 05 files are unchanged.
