# taxonomy.R - taxonomic QC classes, genus aggregation, relative abundance and validation.

# QC class per ASV: "<keep_kingdom>" when retained; otherwise the reason it is excluded.
classify_asv <- function(tax, keep_kingdom = "Bacteria", exclude = list(Family = "Mitochondria", Order = "Chloroplast")) {
  k <- tax[, "Kingdom"]
  cls <- ifelse(is.na(k), "Kingdom unassigned", ifelse(k != keep_kingdom, k, keep_kingdom))
  for (rank in names(exclude)) {
    if (!rank %in% colnames(tax)) omics_abort(paste("taxonomy.exclude uses an unknown rank:", rank), "usage")
    hit <- cls == keep_kingdom & !is.na(tax[, rank]) & tax[, rank] %in% exclude[[rank]]
    cls[hit] <- tax[hit, rank]
  }
  cls
}

# Sum ASV counts per distinct genus lineage. A genus name that occurs under more than one
# lineage is labelled "Genus (Family)", then "Genus (Order; Family)" if still ambiguous.
aggregate_genus <- function(counts, tax, ranks) {
  genus_rank <- ranks[length(ranks)]; above <- ranks[-c(1L, length(ranks))]
  g <- tax[, genus_rank]; ok <- !is.na(g)
  lin <- apply(tax[, c(above, genus_rank), drop = FALSE], 1, paste, collapse = ";")
  key <- lin[ok]; ukey <- unique(key); first <- match(ukey, key)
  gname <- unname(g[ok][first]); fam <- unname(tax[ok, ranks[length(ranks) - 1L]][first]); ord <- unname(tax[ok, ranks[length(ranks) - 2L]][first])
  label <- gname; dup <- label %in% label[duplicated(label)]
  label[dup] <- paste0(gname[dup], " (", ifelse(is.na(fam[dup]), "family unassigned", fam[dup]), ")")
  dup2 <- label %in% label[duplicated(label)]; label[dup2] <- paste0(gname[dup2], " (", ord[dup2], "; ", fam[dup2], ")")
  if (anyDuplicated(label)) omics_abort("Genus labels are not unique after disambiguation.", "validation")
  sub <- counts[, ok, drop = FALSE]
  cnt <- if (ncol(sub)) t(rowsum(t(sub), factor(key, levels = ukey))) else matrix(0, nrow(counts), 0)
  cnt <- matrix(cnt, nrow = nrow(counts), dimnames = list(rownames(counts), label))
  gtax <- data.frame(genus_column = label, tax[ok, ranks, drop = FALSE][first, , drop = FALSE],
                     n_ASVs = as.integer(table(factor(key, levels = ukey))), check.names = FALSE, row.names = NULL)
  list(counts = cnt, taxonomy = gtax, n_disambiguated = sum(dup))
}

# Relative abundance (%) of each genus among all retained reads (denominator), columns ordered
# by decreasing mean abundance, ties by name.
genus_relative_abundance <- function(cnt, denom) {
  pct <- sweep(cnt, 1, ifelse(denom > 0, denom, NA), "/") * 100
  oc <- order(-colMeans(pct, na.rm = TRUE), colnames(pct))
  list(pct = pct[, oc, drop = FALSE], counts = cnt[, oc, drop = FALSE],
       unclassified = 100 * (denom - rowSums(cnt)) / ifelse(denom > 0, denom, NA))
}

# Integrity checks for the written Genus_Abundance.csv.
validate_genus_table <- function(path, expected_ids, pct, unclassified, cnt, kept_counts, denom, genus_names, specimen = NULL) {
  rd <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(rd[, -1, drop = FALSE]); rs <- rowSums(m)
  chk <- list(
    "Sample_ID is the first column" = identical(names(rd)[1], "Sample_ID"),
    "One row per sample in the manifest" = nrow(rd) == length(expected_ids),
    "Sample_ID values unique" = !anyDuplicated(rd$Sample_ID),
    "Sample_ID set equals the sample manifest" = setequal(rd$Sample_ID, expected_ids),
    "Genus column names unique" = !anyDuplicated(names(rd)),
    "Genus column names re-read unchanged (no truncation or mangling)" = identical(names(rd)[-1], colnames(pct)),
    "Every column name is a reference genus name (with disambiguation suffix where needed)" = all(sub(" \\(.*\\)$", "", names(rd)[-1]) %in% genus_names),
    "All values numeric, no missing values" = is.numeric(m) && !anyNA(m),
    "All values within 0-100" = all(m >= 0 & m <= 100),
    "No all-zero genus column" = all(colSums(m) > 0),
    "Row sum + % unassigned at genus = 100" = isTRUE(all.equal(unname(rs + unclassified[rd$Sample_ID]), rep(100, nrow(rd)), tolerance = 1e-9)),
    "Genus counts sum to the genus-assigned ASV counts" = isTRUE(all.equal(sum(cnt), sum(kept_counts))),
    "Denominator positive for every sample" = all(denom > 0))
  if (!is.null(specimen)) {
    rep_ids <- names(specimen)[specimen %in% specimen[duplicated(specimen) & !is.na(specimen)]]
    chk[["Samples sharing a specimen are kept as separate rows"]] <- all(rep_ids %in% rd$Sample_ID)
  }
  chk
}

taxonomy_methods_text <- function(cfg, values) {
  ex <- paste(vapply(names(cfg$taxonomy$exclude), function(r) paste0(tolower(r), " ", paste(cfg$taxonomy$exclude[[r]], collapse = "/")), ""), collapse = " or ")
  sprintf(paste0("Taxonomy was assigned from %s to %s with the DADA2 naive Bayesian classifier against %s with a minimum bootstrap confidence of %d. ",
                 "ASVs not assigned to %s (other kingdoms or kingdom unassigned) and ASVs assigned to %s were excluded; retained reads were a median %s%% of non-chimeric reads (range %s-%s%%). ",
                 "No length, prevalence or abundance filtering was applied."),
          cfg$taxonomy$ranks[1], cfg$taxonomy$ranks[length(cfg$taxonomy$ranks)], values$reference, as.integer(cfg$taxonomy$min_boot),
          cfg$taxonomy$keep_kingdom, ex, values$kept[1], values$kept[2], values$kept[3])
}
