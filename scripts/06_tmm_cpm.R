#!/usr/bin/env Rscript
# 06_tmm_cpm.R - optional: TMM-normalized counts per million at genus level (edgeR), from
# Genus_Counts.csv of module 05. All samples and all genera are kept; module 05 outputs are
# read only.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))

run_module("06_tmm_cpm", "Optional TMM-normalized counts per million (edgeR) from genus counts.", packages = c("edgeR", "limma"), body = function(ctx) {
  cfg <- ctx$cfg; out <- ctx$out_dir
  if (!isTRUE(cfg$normalization$tmm$enabled)) omics_abort("normalization.tmm.enabled is false in the configuration.", "usage")
  require_upstream(cfg, "05_taxonomy_genus"); d05 <- module_dir(cfg, "05_taxonomy_genus")
  fc <- file.path(d05, "Genus_Counts.csv"); fx <- file.path(d05, "Sample_ID_Crosswalk.csv"); fa <- file.path(d05, "Genus_Abundance.csv")
  for (f in c(fc, fx, fa)) ctx$add_input(f)
  before <- md5_of(c(fc, fx, fa))
  counts_df <- utils::read.csv(fc, check.names = FALSE, stringsAsFactors = FALSE); cw <- utils::read.csv(fx, check.names = FALSE, stringsAsFactors = FALSE)
  if (names(counts_df)[1] != "Sample_ID" || anyDuplicated(counts_df$Sample_ID) || !setequal(counts_df$Sample_ID, cw$Sample_ID)) omics_abort("Genus_Counts.csv and Sample_ID_Crosswalk.csv do not match.", "input")
  m <- as.matrix(counts_df[, -1, drop = FALSE]); rownames(m) <- counts_df$Sample_ID
  if (!is.numeric(m) || anyNA(m) || any(m < 0) || any(m != round(m))) omics_abort("Genus counts must be non-negative integers.", "input")
  if (any(rowSums(m) == 0)) omics_abort(paste("Samples with zero genus counts cannot be TMM-normalized:", paste(rownames(m)[rowSums(m) == 0], collapse = ", ")), "input")
  ctx$set_parameters(list(method = "TMM", calcNormFactors = "edgeR defaults (logratioTrim 0.3, sumTrim 0.05, automatic reference)", cpm = "normalized.lib.sizes = TRUE, log = FALSE",
                          library_size = "sum of genus-assigned reads per sample"))

  r <- tmm_cpm(m); spec <- cw$Specimen_ID[match(counts_df$Sample_ID, cw$Sample_ID)]
  res <- data.frame(Sample_ID = counts_df$Sample_ID, Specimen_ID = spec, r$cpm, check.names = FALSE)
  op <- file.path(out, "Genus_TMM_CPM.csv"); utils::write.csv(res, op, row.names = FALSE, na = ""); ctx$add_output(op)
  nf <- r$factors; nf$Specimen_ID <- spec; nfp <- file.path(out, "TMM_Normalization_Factors.csv"); utils::write.csv(nf, nfp, row.names = FALSE, na = ""); ctx$add_output(nfp)
  ga <- names(utils::read.csv(fa, check.names = FALSE, nrows = 1))[-1]
  chk <- validate_tmm_table(op, m, counts_df$Sample_ID, spec, nf, ga)
  for (n in names(chk)) ctx$add_check(n, chk[[n]])
  ctx$add_check("Module 05 outputs unchanged", identical(before, md5_of(c(fc, fx, fa))))

  f <- nf$tmm_norm_factor; rg <- range(f)
  methods <- c("# Methods: TMM-normalized genus abundance", "",
    sprintf(paste0("Genus-level read counts (Genus_Counts.csv; %d samples x %d genera) were normalized with the trimmed mean of M-values (TMM) method in edgeR %s (R %s.%s). ",
                   "A DGEList was created with genera as features and library size equal to each sample's total genus-assigned reads (median %s, range %s-%s); reads not assigned to a genus are not part of the library size. ",
                   "Normalization factors were computed with calcNormFactors(method = \"TMM\") using edgeR defaults (reference sample chosen automatically; trimming of 30%% of M-values and 5%% of A-values), and counts per million were calculated with cpm(normalized.lib.sizes = TRUE, log = FALSE), i.e. count / (library size x normalization factor) x 10^6. ",
                   "TMM normalization factors ranged from %.3f to %.3f (median %.3f). All samples and all genera were retained; no prevalence or abundance filtering, rarefaction or log transformation was applied."),
            nrow(m), ncol(m), utils::packageVersion("edgeR"), R.version$major, R.version$minor, format(stats::median(nf$lib_size), big.mark = ","),
            format(min(nf$lib_size), big.mark = ","), format(max(nf$lib_size), big.mark = ","), rg[1], rg[2], stats::median(f)))
  mp <- file.path(out, "Methods_TMM.md"); writeLines(methods, mp); ctx$add_output(mp)
  ctx$add_metric("samples", nrow(m)); ctx$add_metric("genera", ncol(m))
  ctx$add_metric("tmm_factors", list(median = stats::median(f), min = rg[1], max = rg[2], min_sample = nf$Sample_ID[which.min(f)], max_sample = nf$Sample_ID[which.max(f)],
                                     n_below_0.5 = sum(f < 0.5), n_above_2 = sum(f > 2)))
  if (rg[1] < 0.1 || rg[2] > 10) ctx$add_warning(sprintf("Extreme TMM factors (%.3f-%.3f): TMM assumes most features are not differentially abundant; dominance by one genus or sparsity can violate this.", rg[1], rg[2]))
})
