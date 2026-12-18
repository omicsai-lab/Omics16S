# diagnostics.R - DADA2 error-model diagnostics and read-tracking helpers shared by the
# pilot (03) and full (04) modules.

# Fitted versus observed error rates at each observed quality value, per read direction.
# With binned qualities only the configured bins are compared: dereplication averages the
# qualities of identical reads, so intermediate consensus values also occur in $trans.
diag_qcols <- function(e, tr) { q <- colnames(tr)[colSums(tr) > 0]; if (!is.null(e$binned_quality)) intersect(as.character(e$binned_quality), q) else q }

error_model_table <- function(er) {
  do.call(rbind, lapply(names(er), function(k) {
    e <- er[[k]]; ref <- if (!is.null(e$binned)) e$binned else e$loess; tr <- ref$trans
    qcols <- diag_qcols(e, tr)
    do.call(rbind, lapply(rownames(tr), function(rn) {
      from <- substr(rn, 1, 1); if (substr(rn, 3, 3) == from) return(NULL)
      grp <- paste0(from, "2", c("A", "C", "G", "T"))
      do.call(rbind, lapply(qcols, function(q) { tot <- sum(tr[grp, q])
        data.frame(read = k, transition = rn, Q = as.integer(q), observations = tot, observed = if (tot > 0) tr[rn, q] / tot else NA,
                   fitted_binned = if (!is.null(e$binned)) e$binned$err_out[rn, q] else NA, fitted_loess = e$loess$err_out[rn, q]) }))
    }))
  }))
}

# Count steps where the fitted error rate increases with quality (over the observed Q values).
error_monotonicity <- function(er) {
  do.call(rbind, lapply(names(er), function(k) {
    e <- er[[k]]; ref <- if (!is.null(e$binned)) e$binned else e$loess; qcols <- diag_qcols(e, ref$trans)
    cnt <- function(m) { if (is.null(m)) return(NA_integer_); off <- rownames(m)[substr(rownames(m), 1, 1) != substr(rownames(m), 3, 3)]
      as.integer(sum(vapply(off, function(rn) sum(diff(m[rn, qcols]) > 0), 1))) }
    data.frame(read = k, model_used = e$used, binned_increases = cnt(e$binned$err_out), loess_increases = cnt(e$loess$err_out),
               possible_steps = 12L * (length(qcols) - 1L), files_used = length(e$files))
  }))
}

error_fit_deviation <- function(tbl) {
  d <- tbl[!is.na(tbl$observed) & tbl$observed > 0 & tbl$observations > 0, ]
  f <- function(col) if (all(is.na(d[[col]]))) NA else tapply(abs(log10(d[[col]] / d$observed)), d$read, max)
  list(binned = f("fitted_binned"), loess = f("fitted_loess"))
}

plot_error_models <- function(er, dir) {
  out <- character()
  for (k in names(er)) for (fn in c("binned", "loess")) {
    m <- er[[k]][[fn]]; if (is.null(m)) next
    g <- dada2::plotErrors(m, nominalQ = TRUE) + ggplot2::ggtitle(paste(k, "-", if (fn == "binned") "binned-quality error model" else "loess error model (default)")) + ggplot2::theme_bw(base_size = 9)
    p <- file.path(dir, paste0("errors_", k, "_", fn, ".png")); suppressWarnings(ggplot2::ggsave(p, g, width = 8, height = 7, dpi = 110)); out <- c(out, p)
  }
  out
}

median_range <- function(x, d = 1) sprintf(paste0("%.", d, "f"), stats::quantile(x, c(.5, 0, 1), na.rm = TRUE))
