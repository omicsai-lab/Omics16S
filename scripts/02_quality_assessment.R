#!/usr/bin/env Rscript
# 02_quality_assessment.R - read-only sequencing quality assessment of every sample: quality
# per cycle (including binned-quality fractions), expected errors by truncation length,
# primers at the read start, adapter read-through and robust outlier flags. No reads are
# filtered and no sample is excluded.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))
ASSESS_VERSION <- "02-v1"

run_module("02_quality_assessment", "Per-cycle quality, expected errors, primers and adapter read-through for every sample.", packages = c("ShortRead", "Biostrings"), body = function(ctx) {
  suppressPackageStartupMessages({ library(ShortRead); library(Biostrings) })
  cfg <- ctx$cfg; out <- ctx$out_dir; log <- ctx$log
  save_csv <- function(d, name) { p <- file.path(out, name); utils::write.csv(d, p, row.names = FALSE, na = ""); ctx$add_output(p); p }
  up <- require_upstream(cfg, "01_inventory_qc"); man <- read_manifest(cfg)
  ctx$add_input(file.path(module_dir(cfg, "01_inventory_qc"), "sample_manifest.csv"), "sample_manifest")
  L <- as.integer(if (is.null(cfg$quality$max_read_length)) max(man$max_read_length) else cfg$quality$max_read_length)
  S <- quality_settings(cfg, L); bins <- as.integer(cfg$quality$binned_quality); focus <- intersect(cfg$focus_samples, man$sample_id)
  if (length(setdiff(cfg$focus_samples, man$sample_id))) ctx$add_warning(paste("focus_samples not in the manifest:", paste(setdiff(cfg$focus_samples, man$sample_id), collapse = ", ")))
  ctx$set_parameters(list(read_length = L, quality = cfg$quality, primers = as.list(S$primers), adapter_seed = S$adapter_seed, focus_samples = focus, assess_version = ASSESS_VERSION))

  # secondary file versions (for example provider-trimmed files): primer probe on the first reads
  pm <- utils::read.csv(file.path(module_dir(cfg, "01_inventory_qc"), "pairing_manifest.csv"), stringsAsFactors = FALSE, na.strings = "")
  sec <- pm[pm$version != cfg$files$primary_version & pm$status == "paired", , drop = FALSE]
  n_probe <- as.integer(cfg$quality$secondary_probe_reads)

  cache <- file.path(cfg$work_dir, "quality_cache"); dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  res <- list(); tprobe <- list()
  for (i in seq_len(nrow(man))) {
    s <- man$sample_id[i]; f1 <- man$r1_path[i]; f2 <- man$r2_path[i]
    sx <- sec[sec$sample == s, , drop = FALSE][1, ]; t1 <- if (nrow(sec) && !is.na(sx$R1)) file.path(cfg$input_dir, sx$R1) else NA; t2 <- if (nrow(sec) && !is.na(sx$R2)) file.path(cfg$input_dir, sx$R2) else NA
    paths <- stats::na.omit(c(f1, f2, t1, t2)); fi <- file.info(paths)
    meta <- list(data.frame(path = paths, size = fi$size, mtime = as.numeric(fi$mtime)), S, ASSESS_VERSION, n_probe, md5_of(file.path(omics16s_root(), "R", "quality.R")))
    cf <- file.path(cache, paste0(safe_name(s), ".rds")); hit <- FALSE
    if (file.exists(cf) && !isTRUE(getOption("omics16s.force"))) { cr <- readRDS(cf); if (identical(cr$meta, meta)) { r <- cr$r; tp <- cr$tp; hit <- TRUE } }
    if (!hit) {
      log$info(sprintf("[%d/%d] %s assessing", i, nrow(man), s), event = "assess")
      r <- tryCatch(assess_pair(f1, f2, S), error = function(e) list(error = conditionMessage(e)))
      tp <- if (!is.na(t1)) rbind(R1 = probe_file(t1, "R1", n_probe, S), R2 = probe_file(t2, "R2", n_probe, S)) else NULL
      if (is.null(r$error)) saveRDS(list(meta = meta, r = r, tp = tp), cf)
    }
    if (!is.null(r$error)) log$error(sprintf("%s failed: %s", s, r$error), event = "assess_failed")
    res[[s]] <- r; tprobe[[s]] <- tp
  }
  ok <- names(res)[vapply(res, function(r) is.null(r$error), TRUE)]; failed <- setdiff(man$sample_id, ok)
  if (!length(ok)) omics_abort("No sample could be assessed.", "input")

  # ---- per-cycle table
  qv <- 0:41; bin_chars <- intToUtf8(bins + 33L, multiple = TRUE)
  cyc <- do.call(rbind, lapply(ok, function(s) do.call(rbind, lapply(c("R1", "R2"), function(k) {
    a <- res[[s]]$mates[[k]]; qc <- a$qcyc; tot <- colSums(qc); keep <- tot > 0
    d <- data.frame(sample_id = s, read = k, cycle = which(keep), reads = tot[keep], mean_q = colSums(qc[, keep, drop = FALSE] * qv) / tot[keep])
    for (j in seq_along(bins)) d[[paste0("frac_q", bins[j])]] <- qc[bin_chars[j], keep] / tot[keep]
    if (length(bins)) d$frac_other_q <- 1 - colSums(qc[bin_chars, keep, drop = FALSE]) / tot[keep]
    for (b in c("A", "C", "G", "T", "N")) d[[paste0("frac_", b)]] <- a$bcyc[b, keep] / tot[keep]
    d }))))
  save_csv(cyc, "per_cycle_quality.csv")
  q_alpha <- do.call(rbind, lapply(ok, function(s) do.call(rbind, lapply(c("R1", "R2"), function(k) {
    v <- rowSums(res[[s]]$mates[[k]]$qcyc); data.frame(sample_id = s, read = k, q = qv[v > 0], bases = v[v > 0]) }))))
  save_csv(q_alpha, "quality_value_counts.csv")

  # ---- sample summary
  peak_by_mate <- vapply(c(R1 = "R1", R2 = "R2"), function(k) which.max(Reduce(`+`, lapply(ok, function(s) res[[s]]$mates[[k]]$adapter_pos))), 1L)
  any_adapter <- sum(vapply(ok, function(s) sum(res[[s]]$mates$R1$adapter_pos), 1)) > 0
  win <- if (!is.null(cfg$quality$short_product_window)) seq(cfg$quality$short_product_window[1], cfg$quality$short_product_window[2]) else max(1L, peak_by_mate[["R1"]] - 5L):min(L, peak_by_mate[["R1"]] + 5L)
  win_lab <- paste0(min(win), "_", max(win)); rep_len <- sort(unique(c(L, as.integer(cfg$quality$ee_report_lengths))))
  rep_len <- rep_len[rep_len %in% S$trunc_grid]
  first_below <- function(d, thr) { i <- which(d$mean_q < thr); if (length(i)) min(d$cycle[i]) else NA }
  libsum <- rbind_fill(lapply(ok, function(s) {
    r <- res[[s]]; row <- data.frame(sample_id = s, specimen_id = man$specimen_id[man$sample_id == s], pairs = r$pair[["pairs"]], stage01_pairs = man$read_pairs[man$sample_id == s])
    for (k in c("R1", "R2")) {
      a <- r$mates[[k]]; d <- cyc[cyc$sample_id == s & cyc$read == k, ]; tb <- sum(a$qcyc)
      row[[paste0(k, "_mean_q")]] <- sum(rowSums(a$qcyc) * qv) / tb
      row[[paste0(k, "_frac_bases_q2")]] <- sum(a$qcyc["#", ]) / tb
      if (length(bins)) row[[paste0(k, "_frac_bases_q", max(bins))]] <- sum(a$qcyc[intToUtf8(max(bins) + 33L), ]) / tb
      row[[paste0(k, "_mean_q_last50")]] <- mean(d$mean_q[d$cycle > L - 50])
      row[[paste0(k, "_first_cycle_meanQ_lt35")]] <- first_below(d, 35); row[[paste0(k, "_first_cycle_meanQ_lt30")]] <- first_below(d, 30)
      row[[paste0(k, "_min_cycle_mean_q")]] <- min(d$mean_q)
      for (t in rep_len) row[[paste0(k, "_frac_reads_EE2_at", t)]] <- a$ee_pass[as.character(t), "EE<=2"] / a$n
      row[[paste0(k, "_frac_reads_any_N")]] <- a$any_n / a$n; row[[paste0(k, "_frac_reads_any_Q2")]] <- a$any_q2 / a$n
      row[[paste0(k, "_frac_primer_at_start")]] <- a$primer / a$n
      row[[paste0(k, "_frac_adapter_readthrough")]] <- sum(a$adapter_pos) / a$n
      row[[paste0(k, "_frac_adapter_at_peak")]] <- a$adapter_pos[peak_by_mate[[k]]] / a$n
      row[[paste0(k, "_frac_adapter_window")]] <- sum(a$adapter_pos[win]) / a$n
      tp <- tprobe[[s]]
      if (!is.null(tp)) { row[[paste0(k, "_secondary_primer")]] <- tp[k, "primer"]; row[[paste0(k, "_secondary_adapter")]] <- tp[k, "adapter"]; row[[paste0(k, "_secondary_mean_len")]] <- tp[k, "mean_len"] }
    }
    row$frac_pairs_both_primers <- r$pair[["both_primers"]] / r$pair[["pairs"]]
    row$frac_pairs_adapter_either <- r$pair[["adapter_either"]] / r$pair[["pairs"]]
    row }))
  libsum$pairs_match_stage01 <- libsum$pairs == libsum$stage01_pairs
  zcols <- c("R1_mean_q", "R2_mean_q", "R1_mean_q_last50", "R2_mean_q_last50", paste0(c("R1", "R2"), "_frac_reads_EE2_at", L),
             "R1_frac_bases_q2", "R2_frac_bases_q2", "frac_pairs_both_primers", "frac_pairs_adapter_either", "R1_frac_adapter_at_peak", "R1_frac_adapter_window")
  thr <- cfg$quality$robust_z_threshold
  for (z in zcols) libsum[[paste0("z_", z)]] <- round(robust_z(libsum[[z]]), 2)
  zmat <- as.matrix(libsum[, paste0("z_", zcols), drop = FALSE])
  libsum$robust_outlier_metrics <- apply(zmat, 1, function(v) paste(sub("^z_", "", colnames(zmat)[abs(v) > thr]), collapse = "; "))
  libsum$focus <- libsum$sample_id %in% focus
  save_csv(libsum, "sample_quality_summary.csv")
  ee_long <- do.call(rbind, lapply(ok, function(s) do.call(rbind, lapply(c("R1", "R2"), function(k) {
    a <- res[[s]]$mates[[k]]; e <- a$ee_pass / a$n; data.frame(sample_id = s, read = k, trunc_len = as.integer(rownames(e)), e, check.names = FALSE) }))))
  save_csv(ee_long, "ee_pass_by_truncation.csv")
  adp <- do.call(rbind, lapply(ok, function(s) do.call(rbind, lapply(c("R1", "R2"), function(k) {
    p <- res[[s]]$mates[[k]]$adapter_pos; i <- which(p > 0); if (!length(i)) return(NULL); data.frame(sample_id = s, read = k, adapter_start = i, reads = p[i]) }))))
  if (is.null(adp)) adp <- data.frame(sample_id = character(), read = character(), adapter_start = integer(), reads = numeric())
  save_csv(adp, "adapter_position_counts.csv")

  # ---- plots
  pd <- file.path(out, "plots"); dir.create(pd); pl <- function(n) { p <- file.path(pd, n); ctx$add_output(p); p }
  fcol <- stats::setNames(rep(SERIES, length.out = length(focus)), focus)
  p1 <- pl("quality_bins_by_cycle.png"); grDevices::png(p1, 1600, 800, res = 150); graphics::par(mfrow = c(1, 2))
  if (length(bins)) {
    cols <- rev(c(PALETTE[["bin1"]], PALETTE[["bin2"]], PALETTE[["bin3"]], PALETTE[["bin4"]], "#f3f3f3")[seq_along(bins)])
    for (k in c("R1", "R2")) { base_par(); d <- cyc[cyc$read == k, ]
      agg <- stats::aggregate(d[, c(paste0("frac_q", rev(bins)))] * d$reads, list(cycle = d$cycle), sum); n <- stats::aggregate(d$reads, list(cycle = d$cycle), sum)$x
      f <- as.matrix(agg[, -1]) / n; cum <- t(apply(f, 1, cumsum))
      plot(NA, xlim = range(agg$cycle), ylim = c(0, 1), xlab = "Cycle (base position)", ylab = "Fraction of bases", main = paste(k, "- quality bins, all samples"), bty = "n")
      lo <- rep(0, nrow(agg)); for (j in seq_along(bins)) { hi <- cum[, j]; graphics::polygon(c(agg$cycle, rev(agg$cycle)), c(lo, rev(hi)), col = rev(cols)[j], border = NA); lo <- hi }
      if (k == "R1") graphics::legend("bottomleft", paste0("Q", rev(bins)), fill = rev(cols), border = NA, bty = "o", bg = "white", box.col = "white", cex = 0.8) }
  } else { graphics::plot.new(); graphics::text(0.5, 0.5, "quality.binned_quality not set") }
  grDevices::dev.off()
  lines_plot <- function(file, ycol, ylab, main, xcol, data, ylim) {
    grDevices::png(file, 1600, 800, res = 150); graphics::par(mfrow = c(1, 2))
    for (k in c("R1", "R2")) { base_par(); d <- data[data$read == k, ]
      plot(NA, xlim = range(d[[xcol]]), ylim = ylim(d), xlab = if (xcol == "cycle") "Cycle (base position)" else "Truncation length (bp)", ylab = ylab, main = paste(k, "-", main), bty = "n")
      for (s in setdiff(ok, focus)) { x <- d[d$sample_id == s, ]; graphics::lines(x[[xcol]], x[[ycol]], col = PALETTE[["other"]], lwd = 0.8) }
      md <- stats::aggregate(d[[ycol]], list(v = d[[xcol]]), stats::median); graphics::lines(md$v, md$x, col = PALETTE[["text"]], lwd = 2, lty = 2)
      for (s in focus) { x <- d[d$sample_id == s, ]; graphics::lines(x[[xcol]], x[[ycol]], col = fcol[[s]], lwd = 2) }
      if (k == "R1") graphics::legend("bottomleft", c("Other samples", "Median of all", focus), col = c(PALETTE[["other"]], PALETTE[["text"]], fcol),
                                      lwd = c(1, 2, rep(2, length(focus))), lty = c(1, 2, rep(1, length(focus))), bty = "n", cex = 0.7) }
    grDevices::dev.off() }
  p2 <- pl("mean_quality_by_cycle.png"); lines_plot(p2, "mean_q", "Mean quality (Phred)", "mean quality per cycle", "cycle", cyc, function(d) c(min(d$mean_q), 41))
  p3 <- pl("ee_pass_by_truncation.png"); lines_plot(p3, "EE<=2", "Fraction of reads with EE <= 2", "reads passing maxEE = 2", "trunc_len", ee_long, function(d) c(0, 1))
  dot_panel <- function(v1, v2, ylab, main, lab = c("R1", "R2")) {
    x <- seq_len(nrow(libsum)); rng <- range(c(v1, v2), na.rm = TRUE); rng <- rng + c(-1, 1) * max(diff(rng) * 0.08, 1e-3)
    plot(NA, xlim = c(0.5, length(x) + 0.5), ylim = rng, xaxt = "n", xlab = "", ylab = ylab, main = main, bty = "n")
    graphics::abline(h = pretty(rng), col = PALETTE[["grid"]]); graphics::abline(v = x[libsum$focus], col = "#f6e3c6", lwd = 6)
    graphics::points(x, v1, pch = 16, col = PALETTE[["R1"]]); if (!is.null(v2)) graphics::points(x, v2, pch = 1, lwd = 2, col = PALETTE[["R2"]])
    graphics::axis(1, at = x, labels = short_labels(libsum$sample_id), tick = FALSE, cex.axis = 0.5, las = 2)
    graphics::legend("bottomleft", if (is.null(v2)) lab[1] else lab, pch = if (is.null(v2)) 16 else c(16, 1), pt.lwd = c(1, 2),
                     col = if (is.null(v2)) PALETTE[["R1"]] else PALETTE[c("R1", "R2")], bty = "n", cex = 0.75) }
  p4 <- pl("sample_quality_metrics.png"); grDevices::png(p4, 1600, 1300, res = 150); graphics::par(mfrow = c(3, 1))
  base_par(c(3, 4.6, 2.4, 1)); dot_panel(libsum$R1_mean_q, libsum$R2_mean_q, "Mean Phred", "Mean base quality per sample (focus samples shaded)")
  base_par(c(3, 4.6, 2.4, 1)); dot_panel(100 * libsum[[paste0("R1_frac_reads_EE2_at", L)]], 100 * libsum[[paste0("R2_frac_reads_EE2_at", L)]], "% reads", sprintf("Reads with EE <= 2 at full length (%d bp)", L))
  base_par(c(4, 4.6, 2.4, 1)); dot_panel(100 * libsum$R1_frac_bases_q2, 100 * libsum$R2_frac_bases_q2, "% bases", "Bases with Q2 ('#')"); grDevices::dev.off()
  pn <- cfg$amplicon
  p5 <- pl("primer_adapter.png"); grDevices::png(p5, 1600, 900, res = 150); graphics::par(mfrow = c(2, 1))
  base_par(c(3, 4.6, 2.4, 1)); dot_panel(100 * libsum$R1_frac_primer_at_start, 100 * libsum$R2_frac_primer_at_start, "% reads",
    sprintf("Primer at read start (R1: %s, R2: %s; <= %d mismatches)", pn$primer_forward_name, pn$primer_reverse_name, S$primer_mm), c(paste("R1", pn$primer_forward_name), paste("R2", pn$primer_reverse_name)))
  base_par(c(4, 4.6, 2.4, 1)); dot_panel(100 * libsum$frac_pairs_adapter_either, NULL, "% pairs", "Pairs with adapter read-through in either mate (short insert)", "Pairs"); grDevices::dev.off()
  p6 <- pl("adapter_positions.png"); grDevices::png(p6, 1600, 700, res = 150); base_par()
  if (nrow(adp)) { ap <- stats::aggregate(reads ~ read + adapter_start, adp, sum)
    plot(NA, xlim = c(1, L), ylim = c(0, max(ap$reads)), xlab = "Adapter start position in read (= insert length + 1)", ylab = "Reads (all samples)", main = "Where adapter read-through begins", bty = "n")
    graphics::abline(h = pretty(c(0, max(ap$reads))), col = PALETTE[["grid"]])
    for (k in c("R1", "R2")) { d <- ap[ap$read == k, ]; graphics::lines(d$adapter_start, d$reads, type = "h", col = PALETTE[[k]], lwd = if (k == "R1") 3 else 1.5) }
    graphics::legend("topright", c("R1", "R2"), col = PALETTE[c("R1", "R2")], lwd = c(3, 1.5), bty = "n")
  } else { graphics::plot.new(); graphics::text(0.5, 0.5, "No adapter read-through detected") }
  grDevices::dev.off()

  # ---- data-driven findings
  allq <- stats::aggregate(bases ~ q, q_alpha, sum); allq$frac <- allq$bases / sum(allq$bases)
  across <- function(col) { v <- libsum[[col]]; sprintf("median %s (range %s-%s)", pct(stats::median(v, na.rm = TRUE)), pct(min(v, na.rm = TRUE)), pct(max(v, na.rm = TRUE))) }
  across_q <- function(col) { v <- libsum[[col]]; sprintf("median %.2f (range %.2f-%.2f)", stats::median(v), min(v), max(v)) }
  cyc_med <- stats::aggregate(mean_q ~ read + cycle, cyc, stats::median)
  fb <- function(k, t) { d <- cyc_med[cyc_med$read == k, ]; i <- which(d$mean_q < t); if (length(i)) min(d$cycle[i]) else NA }
  nz <- function(x) if (is.na(x)) "never" else paste("cycle", x)
  minq <- function(k) { d <- cyc_med[cyc_med$read == k, ]; i <- which.min(d$mean_q); c(d$mean_q[i], d$cycle[i]) }
  dips <- do.call(rbind, lapply(c("R1", "R2"), function(k) { d <- cyc_med[cyc_med$read == k, ]; d <- d[order(d$cycle), ]
    if (nrow(d) < 12) return(NULL)
    rm <- stats::runmed(d$mean_q, 11, endrule = "median"); d <- d[(rm - d$mean_q) > cfg$quality$dip_drop, ]; d[d$cycle > 5 & d$cycle < max(cyc_med$cycle) - 5, ] }))
  if (is.null(dips)) dips <- data.frame(read = character(), cycle = integer(), mean_q = numeric())
  save_csv(dips, "run_wide_quality_dips.csv")
  ee_med <- stats::aggregate(`EE<=2` ~ read + trunc_len, ee_long, stats::median)
  em <- function(k, t) ee_med$`EE<=2`[ee_med$read == k & ee_med$trunc_len == t]
  has_sec <- "R1_secondary_primer" %in% names(libsum) && any(!is.na(libsum$R1_secondary_primer))
  primers_in_sec <- has_sec && isTRUE(stats::median(c(libsum$R1_secondary_primer, libsum$R2_secondary_primer), na.rm = TRUE) > 0.5)
  outl <- libsum[nzchar(libsum$robust_outlier_metrics), c("sample_id", "robust_outlier_metrics")]
  md <- function(v) stats::median(libsum[[v]], na.rm = TRUE); fm <- libsum[libsum$focus, ]
  focus_good <- nrow(fm) > 0 && all(fm$R1_mean_q >= md("R1_mean_q"), fm$R2_mean_q >= md("R2_mean_q"), fm$frac_pairs_adapter_either <= md("frac_pairs_adapter_either"))
  key <- c(
    sprintf("All %d of %d samples assessed in full (%s read pairs); read-pair counts equal module 01 for %d samples. No sample was excluded or merged.",
            length(ok), nrow(man), fmt(sum(libsum$pairs)), sum(libsum$pairs_match_stage01)),
    if (length(bins)) sprintf("%s of all bases carry one of the configured binned quality values: %s.", pct(sum(allq$frac[allq$q %in% bins])),
                              paste0("Q", allq$q[allq$q %in% bins], " (", pct(allq$frac[allq$q %in% bins], 2), ")", collapse = ", ")),
    sprintf("Mean base quality per sample: R1 %s; R2 %s.", across_q("R1_mean_q"), across_q("R2_mean_q")),
    sprintf("Median per-cycle mean quality: lowest %.1f (R1, cycle %d) and %.1f (R2, cycle %d); first below Q35: R1 %s, R2 %s; first below Q30: R1 %s, R2 %s.",
            minq("R1")[1], as.integer(minq("R1")[2]), minq("R2")[1], as.integer(minq("R2")[2]), nz(fb("R1", 35)), nz(fb("R2", 35)), nz(fb("R1", 30)), nz(fb("R2", 30))),
    sprintf("Run-wide quality dips (median > %g Phred below its local running median): %s.", cfg$quality$dip_drop,
            if (nrow(dips)) paste0(dips$read, " cycle ", dips$cycle, " (", sprintf("%.1f", dips$mean_q), ")", collapse = ", ") else "none"),
    sprintf("Reads with EE <= 2 (median across samples): %s.", paste(vapply(rep_len, function(t) sprintf("R1 %s and R2 %s at %d bp", pct(em("R1", t)), pct(em("R2", t)), t), ""), collapse = "; ")),
    sprintf("Primers at the read start: %s on R1 in %s of reads; %s on R2 in %s; both in %s of pairs.", pn$primer_forward_name, across("R1_frac_primer_at_start"),
            pn$primer_reverse_name, across("R2_frac_primer_at_start"), across("frac_pairs_both_primers")),
    if (has_sec) sprintf("Secondary file versions (first %s reads per file): forward primer at the R1 start in %s; reverse primer at the R2 start in %s. %s", fmt(n_probe),
                         across("R1_secondary_primer"), across("R2_secondary_primer"), if (primers_in_sec) "Primers are still present in the secondary files." else "Primers appear removed from most reads of the secondary files."),
    if (any_adapter) sprintf("Adapter read-through, three separate metrics: (a) either mate: %s of pairs; (b) exact peak, adapter start at position %d in R1 and %d in R2 (insert %d bp including primers): %s of R1 reads and %s of R2 reads; (c) adapter start anywhere in positions %d-%d: %s of R1 reads. The origin of these short products is not determined here.",
            across("frac_pairs_adapter_either"), peak_by_mate[["R1"]], peak_by_mate[["R2"]], peak_by_mate[["R1"]] - 1L, across("R1_frac_adapter_at_peak"), across("R2_frac_adapter_at_peak"), min(win), max(win), across("R1_frac_adapter_window"))
    else "No adapter read-through was detected.",
    if (nrow(libsum) >= 3) sprintf("Spearman correlation of read pairs with the fraction of pairs with read-through: %.2f; with the fraction carrying both primers: %.2f.",
            suppressWarnings(stats::cor(libsum$pairs, libsum$frac_pairs_adapter_either, method = "spearman")), suppressWarnings(stats::cor(libsum$pairs, libsum$frac_pairs_both_primers, method = "spearman"))),
    if (length(focus)) sprintf("Focus samples %s: %s%s.", paste(focus, collapse = ", "),
            if (!any(abs(as.matrix(libsum[libsum$focus, paste0("z_", zcols)])) > thr)) "no robust outlier on any metric" else "at least one robust outlier metric (see the focus-sample table)",
            if (focus_good) "; each is at or above the median for mean quality (both mates) and at or below the median for adapter read-through" else ""),
    sprintf("Robust outliers (|robust z| > %g on any of %d metrics): %s.", thr, length(zcols), if (nrow(outl)) paste0(outl$sample_id, " (", outl$robust_outlier_metrics, ")", collapse = "; ") else "none"))
  el <- as.integer(cfg$amplicon$expected_length)
  concerns <- c(
    if (stats::median(libsum$frac_pairs_both_primers) > 0.5) "<b>Primers present.</b> Reads begin with the PCR primers; remove them by sequence (module 04 uses cutadapt) before denoising. Degenerate primer positions otherwise create spurious ASVs.",
    if (any_adapter) sprintf("<b>Short-insert read-through.</b> %s of pairs contain adapter sequence (insert shorter than the read). An amplicon of the expected length cannot produce read-through, so these reads come from shorter products of undetermined origin. Trim 3' read-through before merging.", across("frac_pairs_adapter_either")),
    sprintf("<b>Overlap.</b> After primer removal the insert is about %d-%d bp, so post-primer-removal truncation lengths should satisfy truncR1 + truncR2 >= %d (12 bp minimum overlap plus margin).", el[1], el[2], el[2] + 20L),
    if (length(bins)) "<b>Binned qualities.</b> DADA2 error learning needs a binned-quality error function (see below).")
  if (length(failed)) concerns <- c(sprintf("<b>Failed assessments:</b> %s.", paste(failed, collapse = ", ")), concerns)
  binned <- if (length(bins)) c("<ul>",
    sprintf("<li><b>Error learning.</b> The default loess error model is poorly constrained with %d quality values and can become non-monotonic. Module 04 uses <code>makeBinnedQualErrfun(c(%s))</code> per read direction and reports fitted versus observed rates; the loess model is fitted for comparison.</li>", length(bins), paste(bins, collapse = ", ")),
    "<li><b>Expected-error filtering.</b> maxEE remains valid but coarse: one Q2 base adds 0.63 expected errors. The truncation curves show the trade-off.</li>",
    "<li><b>truncQ.</b> truncQ = 2 truncates at the first Q2 base; compare truncQ settings in the optional pilot module.</li>",
    "<li><b>Calibration.</b> Binned values are categories, not calibrated error rates; DADA2 learns empirical rates per bin.</li></ul>") else "<p>quality.binned_quality is not set; the default loess error model is used.</p>"
  focus_tbl <- if (length(focus)) do.call(rbind, lapply(focus, function(s) { r <- libsum[libsum$sample_id == s, ]
    mets <- c("pairs", "R1_mean_q", "R2_mean_q", "R1_mean_q_last50", "R2_mean_q_last50", "R1_frac_bases_q2", "R2_frac_bases_q2", "frac_pairs_both_primers", "frac_pairs_adapter_either", "R1_frac_adapter_at_peak", "R1_frac_adapter_window")
    data.frame(sample_id = s, metric = mets, value = vapply(mets, function(m) if (grepl("frac", m)) pct(r[[m]]) else if (m == "pairs") fmt(r[[m]]) else sprintf("%.2f", r[[m]]), ""),
               percentile = vapply(mets, function(m) round(100 * mean(libsum[[m]] <= r[[m]], na.rm = TRUE)), 1), robust_z = vapply(mets, function(m) round(robust_z(libsum[[m]])[libsum$sample_id == s], 2), 1)) })) else NULL
  if (!is.null(focus_tbl)) save_csv(focus_tbl, "focus_samples.csv")
  show <- libsum[, intersect(c("sample_id", "pairs", "R1_mean_q", "R2_mean_q", "R1_mean_q_last50", "R2_mean_q_last50", "R2_first_cycle_meanQ_lt35", paste0(c("R1", "R2"), "_frac_reads_EE2_at", L),
                               "frac_pairs_both_primers", "frac_pairs_adapter_either", "R1_frac_adapter_at_peak", "R1_frac_adapter_window", "robust_outlier_metrics"), names(libsum))]
  for (cn in grep("frac", names(show), value = TRUE)) show[[cn]] <- pct(show[[cn]]); for (cn in grep("mean_q", names(show), value = TRUE)) show[[cn]] <- round(show[[cn]], 2)
  ver <- versions_table(list(R = R.version.string, ShortRead = as.character(utils::packageVersion("ShortRead")), Biostrings = as.character(utils::packageVersion("Biostrings")),
                             `Assessment version` = ASSESS_VERSION, `Read length` = L, Primers = paste(pn$primer_forward_name, S$primers[["R1"]], "/", pn$primer_reverse_name, S$primers[["R2"]]),
                             `Primer window / mismatches` = paste0(S$primer_window, " bp / ", S$primer_mm), `Adapter seed` = S$adapter_seed, `Truncation grid` = paste(range(S$trunc_grid), collapse = "-"),
                             `EE thresholds` = S$ee_thresh, `Short-product window` = paste(min(win), max(win), sep = "-")))
  body <- c(if (length(failed)) sprintf("<p class='banner'><b>PARTIAL:</b> %d of %d samples assessed; failed: %s.</p>", length(ok), nrow(man), esc(paste(failed, collapse = ", ")))
            else sprintf("<p class='banner ok'><b>Complete:</b> all %d samples assessed from every read.</p>", length(ok)),
    "<h2>Key findings</h2><ul>", paste0("<li>", esc(key), "</li>"), "</ul>",
    "<h2>Potential quality concerns (for review; no action taken)</h2><ul>", paste0("<li>", concerns, "</li>"), "</ul>",
    "<h2>Per-base quality distributions</h2>", html_img(p1, "Stacked area chart of quality-bin fractions by cycle"),
    "<h2>Per-cycle mean quality by sample</h2><p>Grey: one sample each; dashed black: median; coloured: focus samples.</p>", html_img(p2, "Mean quality per cycle"),
    "<h2>Read quality summaries</h2><p>Fraction of reads with expected errors (sum of 10^(-Q/10)) at most 2 after truncation at each length; reads shorter than the truncation length count as failing.</p>", html_img(p3, "Reads passing maxEE 2 by truncation length"),
    sprintf("<h2>Sample-level variability</h2><p>Robust z = (value - median) / MAD; |z| &gt; %g is listed for review only.</p>", thr), html_img(p4, "Per-sample quality metrics"), html_table(show),
    "<h2>Primer status</h2>", html_img(p5, "Primer detection and adapter read-through per sample"),
    "<h2>Adapter read-through</h2>", html_img(p6, "Histogram of adapter start positions"),
    if (!is.null(focus_tbl)) c("<h2>Focus samples</h2><p>Percentile = % of samples with a value at or below this one.</p>", html_table(focus_tbl)),
    "<h2>Implications of binned quality scores</h2>", binned,
    "<h2>Limitations</h2><ul>", sprintf("<li>Primer detection allows %d mismatches within the first %d bases.</li>", S$primer_mm, S$primer_window),
    sprintf("<li>Adapter detection uses an exact %d-base seed, so read-through is detected only when the adapter starts at or before position %d.</li>", nchar(S$adapter_seed), L - nchar(S$adapter_seed) + 1L),
    "<li>The exact-peak metric counts reads at the single most frequent adapter start position; the window metric includes neighbouring positions and is reported separately.</li>",
    "<li>Quality scores are taken as reported; no recalibration.</li></ul>", "<h2>Parameters and versions</h2>", html_table(ver))
  rp <- file.path(out, "quality_report.html")
  writeLines(html_page("Omics16S - sequencing quality assessment", sprintf("Configuration <code>%s</code>. Assessment only: no reads were filtered. Generated %s.", esc(basename(cfg$.path)), esc(format(Sys.time()))), body), rp)
  ctx$add_output(rp)

  ctx$add_metric("samples_assessed", length(ok)); ctx$add_metric("samples_failed", failed)
  ctx$add_metric("mean_quality", list(R1_median = md("R1_mean_q"), R2_median = md("R2_mean_q")))
  ctx$add_metric("frac_pairs_both_primers", list(median = md("frac_pairs_both_primers"), min = min(libsum$frac_pairs_both_primers), max = max(libsum$frac_pairs_both_primers)))
  ctx$add_metric("frac_pairs_adapter_either", list(median = md("frac_pairs_adapter_either"), min = min(libsum$frac_pairs_adapter_either), max = max(libsum$frac_pairs_adapter_either)))
  ctx$add_metric("adapter_peak_position", as.list(peak_by_mate)); ctx$add_metric("short_product_window", c(min(win), max(win)))
  ctx$add_metric("robust_outliers", if (nrow(outl)) stats::setNames(as.list(outl$robust_outlier_metrics), outl$sample_id) else list())
  ctx$add_metric("run_wide_dips", if (nrow(dips)) paste0(dips$read, ":", dips$cycle) else character())
  ctx$add_check("Every sample assessed", !length(failed))
  ctx$add_check("Read pairs equal module 01 for every sample", all(libsum$pairs_match_stage01))
  ctx$add_check("Per-cycle quality fractions sum to 1", if (length(bins)) isTRUE(all.equal(rowSums(cyc[, c(paste0("frac_q", bins), "frac_other_q")]), rep(1, nrow(cyc)))) else TRUE)
})
