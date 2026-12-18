# Quality control and validation

A module reports `success` only when every validation check passes. Failed checks give exit code 4, list the failing checks in `summary.json` (`errors` and `validation`), and keep the outputs in place for inspection. Flags and warnings never remove samples.

## Module 01

**Metrics:**
- files;
- FASTQ files;
- samples;
- total and per-sample read pairs;
- integrity status counts (ok, flag, fail);
- maximum read length;
- observed quality values, and whether they look binned (eight values or fewer);
- flagged samples.

**Flags per sample (`sample_qc.csv`), all retained:**
- integrity status not ok;
- observed reads or bases differ from the summary file, or are unknown;
- depth below 10% of the median;
- specimen sequenced in more than one sample.

**Checks:**
- No pair failed the integrity check.
- Sample IDs are unique.
- Every manifest file has a checksum (when checksums are enabled).

**Warnings:**
- unparsed FASTQ names;
- groups with missing or duplicate mates;
- summary files without a FASTQ;
- FASTQ pairs not in the sample sheet;
- observed quality values not in `quality.binned_quality`.

## Module 02

**Metrics:**
- samples assessed or failed;
- median mean quality per direction;
- fraction of pairs with both primers;
- fraction of pairs with adapter read-through;
- adapter peak position;
- short-product window;
- robust outliers;
- run-wide dips.

**Checks:**
- Every sample was assessed.
- Read pairs equal module 01.
- Quality-bin fractions per cycle sum to 1.

## Module 03 (optional)

**Checks:**
- Raw pairs equal module 01 for every pilot sample.
- Read tracking is monotone for every configuration.

## Module 04

**Metrics:**
- raw pairs;
- ASVs;
- non-chimeric reads;
- primer retention and final retention (median, minimum, maximum);
- median chimeric fraction;
- overlap (median, minimum, 5th percentile);
- percentage of reads within `expected_length`;
- error model used, non-monotonic steps, and the maximum |log10(fitted / observed)| for the binned and loess models;
- number of Q2 observations;
- cutadapt version.

**Checks:**
- The ASV table has one row per manifest sample.
- Raw pairs equal module 01.
- Read tracking is monotone (raw ≥ both primers ≥ filtered ≥ merged ≥ non-chimeric).
- ASV IDs are unique.
- ASV counts equal the non-chimeric totals.

**Warnings:**
- samples without non-chimeric reads;
- non-monotonic steps in the binned error model.

## Module 05

**Checks on `Genus_Abundance.csv`, re-read from disk:**
1. Sample_ID is the first column.
2. One row per sample in the manifest.
3. Sample_ID values are unique.
4. The Sample_ID set equals the sample manifest.
5. Genus column names are unique.
6. Genus column names re-read unchanged (no truncation or mangling).
7. Every column name is a reference genus name, with a disambiguation suffix where needed.
8. All values are numeric, with no missing values.
9. All values are within 0–100.
10. No genus column is all zero.
11. Row sum + % unassigned at genus = 100.
12. Genus counts sum to the genus-assigned ASV counts.
13. The denominator is positive for every sample.
14. Read tracking is monotone.
15. Raw pairs equal module 01.
16. Non-chimeric reads equal the ASV table row sums.
17. Samples sharing a specimen are kept as separate rows (only when specimens are shared).

**Warnings:**
- reference checksum not configured;
- samples without retained reads.

## Module 06 (optional)

**Checks on `Genus_TMM_CPM.csv`, re-read from disk:**
- The first two columns are Sample_ID and Specimen_ID.
- One row per sample.
- Sample order is identical to `Genus_Counts.csv`.
- Sample_ID values are unique.
- Specimen IDs match the manifest.
- All genus columns are kept.
- Genus names and order are identical to `Genus_Counts.csv` and to `Genus_Abundance.csv`.
- Values are numeric, finite and non-negative.
- The zero pattern is identical to the counts.
- CPM = count / (library size × factor) × 10⁶.
- Row sums = 10⁶ / factor.
- Library sizes equal the genus-count row sums.
- Factors are positive, with a geometric mean of 1.
- Samples sharing a specimen are kept separate (when applicable).
- The module 05 files are unchanged (MD5 before and after).

**Warnings:**
- factors below 0.1 or above 10.
