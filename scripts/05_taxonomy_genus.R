#!/usr/bin/env Rscript
# 05_taxonomy_genus.R - taxonomy assignment (DADA2 naive Bayesian classifier), taxonomic QC,
# genus-level counts and relative abundance (Genus_Abundance.csv), validation and a Methods
# paragraph built from the values of this run.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))

run_module("05_taxonomy_genus", "Taxonomy, taxonomic QC and genus-level relative abundance with validation and Methods text.",
           packages = c("dada2", "Biostrings"), body = function(ctx) {
  cfg <- ctx$cfg; out <- ctx$out_dir; tx_cfg <- cfg$taxonomy
  save_csv <- function(d, name) { p <- file.path(out, name); utils::write.csv(d, p, row.names = FALSE, na = ""); ctx$add_output(p); p }
  s01 <- require_upstream(cfg, "01_inventory_qc"); s04 <- require_upstream(cfg, "04_dada2_asv"); man <- read_manifest(cfg)
  if (is.null(tx_cfg$reference) || !file.exists(tx_cfg$reference)) omics_abort(paste("taxonomy.reference not found:", tx_cfg$reference), "input")
  ref_md5 <- md5_of(tx_cfg$reference); ctx$add_input(tx_cfg$reference, "taxonomy_reference")
  if (!is.null(tx_cfg$reference_md5) && !identical(ref_md5, tx_cfg$reference_md5)) omics_abort(paste("Reference md5", ref_md5, "differs from taxonomy.reference_md5"), "input")
  if (is.null(tx_cfg$reference_md5)) ctx$add_warning("taxonomy.reference_md5 is not set; the reference file was not verified against a published checksum.")
  ctx$add_input(file.path(module_dir(cfg, "04_dada2_asv"), "asv_table.rds"), "asv_table")
  ctx$set_parameters(list(taxonomy = tx_cfg, reference_md5_observed = ref_md5, expected_length = cfg$amplicon$expected_length))

  work <- file.path(cfg$work_dir, "asv")
  run_worker(ctx, work, "taxonomy", variant = "final", outputs = file.path(work, "taxonomy_final.rds"),
             extra_signature = c(ref_md5, md5_of(file.path(work, "pool_final.rds"))), worker_args = "--variant=final")
  asv <- readRDS(file.path(module_dir(cfg, "04_dada2_asv"), "asv_table.rds")); tx <- readRDS(file.path(work, "taxonomy_final.rds"))
  nc <- asv$counts; ranks <- tx_cfg$ranks
  if (!identical(rownames(tx$tax), colnames(nc))) omics_abort("Taxonomy rows do not match the ASV table.", "validation")
  tax <- tx$tax[, ranks, drop = FALSE]; boot <- tx$boot[, ranks, drop = FALSE]
  cls <- classify_asv(tax, tx_cfg$keep_kingdom, tx_cfg$exclude); keep <- cls == tx_cfg$keep_kingdom; len <- nchar(colnames(nc))

  at <- data.frame(ASV_ID = asv$ids, length = len, total_reads = colSums(nc), qc_class = cls, tax, check.names = FALSE, row.names = NULL)
  for (r in ranks) at[[paste0("boot_", r)]] <- boot[, r]
  at <- at[order(at$ASV_ID), ]; save_csv(at, "asv_taxonomy.csv")

  classes <- unique(c(tx_cfg$keep_kingdom, sort(unique(cls))))
  by_class <- vapply(classes, function(k) rowSums(nc[, cls == k, drop = FALSE]), numeric(nrow(nc))); if (is.null(dim(by_class))) by_class <- matrix(by_class, nrow = nrow(nc), dimnames = list(rownames(nc), classes))
  denom <- rowSums(nc[, keep, drop = FALSE])
  ag <- aggregate_genus(nc[, keep, drop = FALSE], tax[keep, , drop = FALSE], ranks)
  ra <- genus_relative_abundance(ag$counts, denom)
  pct_tab <- ra$pct; cnt <- ra$counts
  gpath <- save_csv(data.frame(Sample_ID = rownames(pct_tab), pct_tab, check.names = FALSE), "Genus_Abundance.csv")
  save_csv(data.frame(Sample_ID = rownames(cnt), cnt, check.names = FALSE), "Genus_Counts.csv")
  gt <- ag$taxonomy[match(colnames(pct_tab), ag$taxonomy$genus_column), ]
  gt$total_reads <- colSums(cnt); gt$prevalence_samples <- colSums(cnt > 0); save_csv(gt, "Genus_Taxonomy.csv")

  trk <- utils::read.csv(file.path(module_dir(cfg, "04_dada2_asv"), "read_tracking.csv"), stringsAsFactors = FALSE)
  sq <- data.frame(Sample_ID = man$sample_id, Specimen_ID = man$specimen_id, nonchimeric = unname(rowSums(nc)), check.names = FALSE)
  for (k in classes) sq[[paste0("reads_", gsub("[^A-Za-z0-9]+", "_", k))]] <- unname(by_class[, k])
  sq$denominator_reads <- unname(denom); sq$pct_retained_of_nonchimeric <- ifelse(sq$nonchimeric > 0, 100 * sq$denominator_reads / sq$nonchimeric, NA)
  sq$pct_unassigned_genus <- unname(ra$unclassified); sq$n_genera <- unname(rowSums(cnt > 0))
  el <- as.integer(cfg$amplicon$expected_length)
  sq$pct_retained_reads_outside_expected_length <- unname(100 * rowSums(nc[, keep & (len < el[1] | len > el[2]), drop = FALSE]) / ifelse(denom > 0, denom, NA))
  save_csv(sq, "Sample_Taxonomy_QC.csv")
  save_csv(data.frame(Sample_ID = man$sample_id, Specimen_ID = man$specimen_id, check.names = FALSE), "Sample_ID_Crosswalk.csv")

  spec <- stats::setNames(man$specimen_id, man$sample_id); if (all(is.na(spec))) spec <- NULL
  chk <- validate_genus_table(gpath, man$sample_id, pct_tab, ra$unclassified, cnt, nc[, keep, drop = FALSE][, !is.na(tax[keep, ranks[length(ranks)]]), drop = FALSE], denom, tax[, ranks[length(ranks)]], spec)
  for (n in names(chk)) ctx$add_check(n, chk[[n]])
  tk <- trk[match(man$sample_id, trk$sample_id), ]
  ctx$add_check("Read tracking monotone (raw >= primers >= filtered >= merged >= non-chimeric)",
                with(tk, all(raw_pairs >= pairs_both_primers & pairs_both_primers >= filtered & filtered >= merged & merged >= nonchimeric)))
  ctx$add_check("Raw pairs equal module 01 for every sample", identical(as.numeric(tk$raw_pairs), as.numeric(man$read_pairs)))
  ctx$add_check("Non-chimeric reads equal the ASV table row sums", isTRUE(all.equal(as.numeric(tk$nonchimeric), unname(rowSums(nc)))))
  if (any(denom == 0)) ctx$add_warning(paste("Samples without retained reads (relative abundance undefined):", paste(names(denom)[denom == 0], collapse = ", ")))

  # ---- Methods paragraph from this run's values
  mrng <- function(x) sprintf("%.1f", stats::quantile(x, c(.5, 0, 1), na.rm = TRUE))
  pr <- mrng(trk$pct_primers_of_raw); fr <- mrng(trk$pct_final_of_raw); kp <- mrng(sq$pct_retained_of_nonchimeric); un <- mrng(sq$pct_unassigned_genus)
  am <- cfg$amplicon; d2 <- cfg$dada2; bq <- cfg$quality$binned_quality
  rl <- s01$metrics$max_read_length; ref_label <- if (is.null(tx_cfg$reference_label)) basename(tx_cfg$reference) else tx_cfg$reference_label
  methods <- c("# Methods: 16S rRNA gene amplicon processing", "",
    sprintf("Paired-end reads (2 x %s bp; %s region, primers %s %s and %s %s) from %d samples were processed from the original FASTQ files. Each sample was processed independently; no sample was excluded or merged.%s",
            rl, am$region, am$primer_forward_name, am$primer_forward, am$primer_reverse_name, am$primer_reverse, nrow(man),
            if (!is.null(spec) && any(duplicated(stats::na.omit(spec)))) " Samples derived from the same specimen were kept as separate samples." else ""), "",
    sprintf(paste0("Primers were removed with %s as 5'-anchored sequences (maximum error rate %s); read pairs were retained only if both primers were found (median %s%% of raw pairs, range %s-%s%%). ",
                   "Read-through into the opposite primer and the adapter was then trimmed from the 3' ends (minimum overlap %s bp). Reads were filtered and truncated with DADA2 %s (R %s) to %d bp (forward) and %d bp (reverse) with maxEE = %s, maxN = %s, truncQ = %s and PhiX removal; reads from inserts shorter than the truncation lengths were removed at this step. ",
                   "%s Reads were denoised per sample, merged (minimum overlap %s bp, maximum mismatches %s), and chimeras were removed with the %s method across all samples, giving %s amplicon sequence variants (ASVs). Non-chimeric merged reads were a median %s%% of raw pairs (range %s-%s%%)."),
            paste("cutadapt", s04$metrics$cutadapt_version %||% ""), cfg$cutadapt$error_rate, pr[1], pr[2], pr[3], cfg$cutadapt$min_overlap_3prime, as.character(utils::packageVersion("dada2")),
            paste(R.version$major, R.version$minor, sep = "."), as.integer(d2$trunc_len[1]), as.integer(d2$trunc_len[2]), paste(d2$max_ee, collapse = "/"), d2$max_n, d2$trunc_q,
            if (!is.null(bq)) sprintf("Because the quality scores are binned (Q %s), error models were learned separately for forward and reverse reads with makeBinnedQualErrfun and inspected against observed error rates.", paste(bq, collapse = ", "))
            else "Error models were learned separately for forward and reverse reads with the default loess error function.",
            d2$min_overlap, d2$max_mismatch, d2$chimera_method, format(ncol(nc), big.mark = ","), fr[1], fr[2], fr[3]), "",
    taxonomy_methods_text(cfg, list(reference = ref_label, kept = kp)), "",
    sprintf(paste0("Genus relative abundance (Genus_Abundance.csv) was calculated per sample as 100 x (reads of ASVs assigned to the genus) / (all retained reads in the sample after the taxonomic exclusions above). ",
                   "The denominator includes retained reads not assigned to a genus (median %s%%, range %s-%s%%), so row sums are below 100 by that fraction. ASVs with the same genus assignment and lineage were summed; a genus name occurring under more than one lineage is labelled with its family (%d genus columns). Genus names are reported exactly as in the reference. Data were not rarefied."),
            un[1], un[2], un[3], ag$n_disambiguated))
  mp <- file.path(out, "Methods.md"); writeLines(methods, mp); ctx$add_output(mp)

  ctx$add_metric("asvs_total", ncol(nc)); ctx$add_metric("asvs_retained", sum(keep)); ctx$add_metric("genera", ncol(pct_tab))
  ctx$add_metric("genera_in_one_sample", sum(gt$prevalence_samples == 1)); ctx$add_metric("genera_disambiguated", ag$n_disambiguated)
  ctx$add_metric("read_share_by_class_pct", as.list(round(100 * colSums(by_class) / sum(by_class), 3)))
  ctx$add_metric("denominator_reads", list(median = stats::median(denom), min = min(denom), max = max(denom)))
  ctx$add_metric("pct_unassigned_genus", list(median = stats::median(sq$pct_unassigned_genus, na.rm = TRUE), max = max(sq$pct_unassigned_genus, na.rm = TRUE)))
  ctx$add_metric("row_sums_pct", list(median = stats::median(rowSums(pct_tab), na.rm = TRUE), min = min(rowSums(pct_tab), na.rm = TRUE)))
  ctx$add_metric("reference", list(file = basename(tx_cfg$reference), md5 = ref_md5, label = ref_label))
})
