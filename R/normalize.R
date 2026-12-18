# normalize.R - TMM-normalized counts per million with edgeR.

# counts: samples x features matrix of non-negative integer counts (row names = sample IDs).
tmm_cpm <- function(counts) {
  y <- edgeR::DGEList(counts = t(counts))
  y <- suppressMessages(edgeR::calcNormFactors(y, method = "TMM"))
  cpm <- t(edgeR::cpm(y, normalized.lib.sizes = TRUE, log = FALSE))
  list(cpm = cpm, factors = data.frame(Sample_ID = colnames(y), lib_size = y$samples$lib.size, tmm_norm_factor = y$samples$norm.factors,
                                       effective_lib_size = y$samples$lib.size * y$samples$norm.factors, stringsAsFactors = FALSE))
}

validate_tmm_table <- function(path, counts, sample_ids, specimen, factors, genus_order) {
  rd <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  v <- as.matrix(rd[, -(1:2), drop = FALSE]); manual <- sweep(counts, 1, factors$effective_lib_size, "/") * 1e6
  chk <- list(
    "First two columns are Sample_ID and Specimen_ID" = identical(names(rd)[1:2], c("Sample_ID", "Specimen_ID")),
    "One row per sample" = nrow(rd) == nrow(counts),
    "Sample order identical to Genus_Counts.csv" = identical(rd$Sample_ID, sample_ids),
    "Sample_ID unique" = !anyDuplicated(rd$Sample_ID),
    "Specimen IDs match the sample manifest" = identical(ifelse(is.na(rd$Specimen_ID), "", as.character(rd$Specimen_ID)), ifelse(is.na(specimen), "", as.character(specimen))),
    "All genus columns kept (no filtering)" = ncol(v) == ncol(counts),
    "Genus names and order identical to Genus_Counts.csv" = identical(colnames(v), colnames(counts)),
    "Genus names and order identical to Genus_Abundance.csv" = identical(colnames(v), genus_order),
    "All values numeric, finite and non-negative" = is.numeric(v) && all(is.finite(v)) && all(v >= 0),
    "Zero pattern identical to counts (CPM = 0 exactly where count = 0)" = identical(unname(v == 0), unname(counts == 0)),
    "CPM equals count / (library size x TMM factor) x 1e6" = isTRUE(all.equal(unname(v), unname(manual), tolerance = 1e-10)),
    "Row sums equal 1e6 / TMM factor" = isTRUE(all.equal(unname(rowSums(v)), 1e6 / factors$tmm_norm_factor, tolerance = 1e-10)),
    "Library sizes equal genus-count row sums" = isTRUE(all.equal(factors$lib_size, unname(rowSums(counts)))),
    "TMM factors positive, geometric mean 1" = all(factors$tmm_norm_factor > 0) && isTRUE(all.equal(exp(mean(log(factors$tmm_norm_factor))), 1, tolerance = 1e-8)))
  rep_ids <- rd$Sample_ID[!is.na(rd$Specimen_ID) & nzchar(rd$Specimen_ID) & rd$Specimen_ID %in% rd$Specimen_ID[duplicated(rd$Specimen_ID)]]
  if (length(rep_ids)) chk[["Samples sharing a specimen kept as separate rows"]] <- length(unique(rep_ids)) == length(rep_ids)
  chk
}
