# Statistical methods

## Expected errors

For a read truncated at length *t*:

EE = Σ₁ᵗ 10^(−Qᵢ/10)

Module 02 reports, for each truncation length, the fraction of reads with EE at or below each threshold. Reads shorter than *t* count as failing, which matches `filterAndTrim`, where such reads are discarded. With binned qualities, a single Q2 base contributes 0.63 and a Q12 base 0.063.

## Robust z-scores

z = (x − median(x)) / MAD(x)

MAD is R's default, scaled by 1.4826. Outliers (|z| > `robust_z_threshold`, default 3.5) are listed for review. Nothing is excluded. When MAD = 0 (for example, all samples share one value) the z-score is set to 0, so the metric cannot flag outliers.

## Run-wide dips

For each read direction, the per-cycle median (across samples) of the mean quality is compared with its running median (window 11, endpoints by median). A cycle is reported when the drop exceeds `dip_drop` Phred units. The five cycles at each read end are ignored.

## Primer and adapter detection (assessment)

- **Primers.** IUPAC-aware matching of the primer in the first `primer_window` bases, allowing at most `primer_max_mismatch` mismatches (Biostrings `vcountPattern`, `fixed = FALSE`).
- **Adapter read-through.** Exact match of the first `adapter_seed_length` bases of the adapter anywhere in the read. The start position equals the insert length + 1.

Module 04 does not use these assessment counts for processing. Primer removal there is done by cutadapt with its own error model.

## Error model

DADA2 learns substitution rates as a function of quality from the reads themselves.

- **Binned quality scores.** When `quality.binned_quality` is set, the error function is `makeBinnedQualErrfun(binned_quality)`. It estimates rates at the observed bins and interpolates linearly between them. The default `loessErrfun` is also fitted for comparison.
- **Fitted versus observed.** `error_model_fitted_vs_observed.csv` reports, at each bin, the observed transition fraction (from the error-learning `trans` matrix) and both fitted rates.
- **Diagnostics.** Dereplication averages the qualities of identical reads, so intermediate consensus values also appear in the data. With binned qualities, the diagnostics are therefore restricted to the configured bins. `error_model_monotonicity.csv` counts the steps where a fitted rate increases with quality. Small increases between adjacent bins can occur when the data contain few errors at a bin; inspect the plots before accepting them.

## Chimeras

`removeBimeraDenovo(method = "consensus")` is run on the sequence table of all samples. A sequence is flagged when it is a bimera of more abundant parents in a sufficient fraction of the samples in which it occurs.

## Taxonomy

The DADA2 naive Bayesian classifier is used (8-mers, 100 bootstrap replicates). A rank is assigned when its bootstrap confidence is at least `min_boot`, and it stays unassigned (NA) otherwise. Ranks below an unassigned rank are also NA.

## Genus relative abundance

For sample *s* and genus *g*:

RA(s, g) = 100 × Σ reads of ASVs assigned to g (same lineage) / D(s)

D(s) is the sum of reads of all ASVs retained after taxonomic QC. It includes ASVs not assigned at genus level. Therefore:

Σ_g RA(s, g) + U(s) = 100

U(s) is the percentage of retained reads unassigned at genus level, reported in `Sample_Taxonomy_QC.csv`.

Relative abundances are compositional: an increase in one genus decreases the others. They do not reflect absolute bacterial load. The workflow applies no rarefaction, pseudocounts or transformations.

## TMM normalization

For each sample, edgeR computes a scaling factor from the weighted trimmed mean of log-ratios (M-values) against a reference sample. By default it trims 30% of M-values and 5% of A-values, and chooses the reference as the sample whose upper quartile is closest to the mean upper quartile. The factors are scaled to a geometric mean of 1.

CPM = count / (library size × factor) × 10⁶

The library size is the number of genus-assigned reads per sample.

TMM assumes that most features do not differ between samples. In sparse microbiome data, or when one genus dominates, this assumption can fail and the factors become extreme. Module 06 reports the range, the samples with the minimum and maximum factor, and the number of factors below 0.5 and above 2. Review these before using CPM values for comparisons between samples.

## Resource extrapolation (pilot)

Per-sample task times are regressed on raw read pairs: a linear model when at least three distinct depths were measured, and the median time per sample otherwise. The model is then summed over all samples. Pooled steps are scaled by the ratio of sample counts. These are rough planning estimates for the machine on which the pilot ran.
