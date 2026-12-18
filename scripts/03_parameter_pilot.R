#!/usr/bin/env Rscript
# 03_parameter_pilot.R - optional: compares candidate DADA2 settings (pilot.configs) on a
# subset of samples before the full run. Selects module 02 robust outliers, focus samples,
# samples sharing a specimen and the pilot.n_typical most typical samples; reports primer
# removal, short products, expected errors, error models, retention, merging, chimeras and
# runtime/memory extrapolated to all samples. Nothing here changes the final configuration.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))

select_pilot <- function(q2, man, focus, n_typical) {
  rep_ids <- man$sample_id[!is.na(man$specimen_id) & man$specimen_id %in% man$specimen_id[duplicated(man$specimen_id) & !is.na(man$specimen_id)]]
  fx <- rbind(data.frame(sample_id = q2$sample_id[nzchar(q2$robust_outlier_metrics) & !is.na(q2$robust_outlier_metrics)], reason = "module 02 robust outlier"),
              data.frame(sample_id = rep_ids, reason = rep("specimen sequenced in more than one sample", length(rep_ids))),
              data.frame(sample_id = focus, reason = rep("focus sample", length(focus))))
  fx <- if (nrow(fx)) stats::aggregate(reason ~ sample_id, fx, function(x) paste(unique(x), collapse = "; ")) else fx
  z <- as.matrix(q2[, grep("^z_", names(q2)), drop = FALSE]); z[is.na(z)] <- 0; q2$sum_abs_z <- rowSums(abs(z))
  cand <- q2[!q2$sample_id %in% fx$sample_id, ]; cand <- cand[order(cand$sum_abs_z, cand$sample_id), ]; n <- min(n_typical, nrow(cand))
  typ <- data.frame(sample_id = utils::head(cand$sample_id, n),
                    reason = sprintf("typical (sum |robust z| = %.2f, rank %d of %d)", utils::head(cand$sum_abs_z, n), seq_len(n), nrow(cand)))
  p <- rbind(fx, typ)
  p <- merge(p, q2[, c("sample_id", "pairs", "frac_pairs_both_primers", "frac_pairs_adapter_either")], by = "sample_id")
  p$specimen_id <- man$specimen_id[match(p$sample_id, man$sample_id)]
  p[order(p$sample_id), ]
}

run_module("03_parameter_pilot", "Optional pilot comparison of DADA2 settings on a sample subset.", packages = c("dada2", "ShortRead", "Biostrings", "ggplot2"), body = function(ctx) {
  cfg <- ctx$cfg; out <- ctx$out_dir
  save_csv <- function(d, name) { p <- file.path(out, name); utils::write.csv(d, p, row.names = FALSE, na = ""); ctx$add_output(p); p }
  require_upstream(cfg, "02_quality_assessment"); man <- read_manifest(cfg)
  q2f <- file.path(module_dir(cfg, "02_quality_assessment"), "sample_quality_summary.csv"); ctx$add_input(q2f)
  q2 <- utils::read.csv(q2f, stringsAsFactors = FALSE, na.strings = "")
  if (is.null(cfg$taxonomy$reference) || !file.exists(cfg$taxonomy$reference)) omics_abort("taxonomy.reference is required to classify short products.", "input")
  ctx$add_input(cfg$taxonomy$reference, "taxonomy_reference")
  configs <- lapply(cfg$pilot$configs, function(x) get_variant(cfg, x$id)); ids <- vapply(configs, `[[`, "", "id")
  if (anyDuplicated(ids) || !length(ids)) omics_abort("pilot.configs needs at least one configuration with a unique id.", "usage")
  dcfg <- ids[vapply(configs, `[[`, TRUE, "denoise")]; if (!length(dcfg)) omics_abort("At least one pilot configuration must have denoise = true.", "usage")
  pil <- select_pilot(q2, man, intersect(cfg$focus_samples, man$sample_id), as.integer(cfg$pilot$n_typical))
  ctx$set_parameters(list(pilot = cfg$pilot, dada2 = cfg$dada2, cutadapt = cfg$cutadapt, samples = pil$sample_id))
  save_csv(pil, "pilot_samples.csv")
  work <- file.path(cfg$work_dir, "pilot"); dir.create(work, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data.frame(sample_id = pil$sample_id), file.path(work, "samples.csv"), row.names = FALSE)
  pm <- man[match(pil$sample_id, man$sample_id), ]

  run_cutadapt_all(ctx, work, pm)
  for (s in pil$sample_id) {
    d <- sample_work_dir(work, s); sig <- md5_of(file.path(d, c("p1_R1.fastq.gz", "p2_R1.fastq.gz")))
    run_worker(ctx, work, "lenstats", unit = s, outputs = file.path(d, "lenstats.rds"), extra_signature = sig, worker_args = paste0("--sample=", s))
    for (v in ids) run_worker(ctx, work, "filter", unit = s, variant = v, outputs = file.path(d, paste0("filter_", v, ".rds")), extra_signature = sig,
                              worker_args = c(paste0("--sample=", s), paste0("--variant=", v)))
  }
  # Error models are learned once, on the first denoised configuration; error rates per quality
  # value do not depend on the truncation length.
  fsig <- md5_of(file.path(vapply(pil$sample_id, function(s) sample_work_dir(work, s), ""), paste0("filter_", dcfg[1], ".rds")))
  for (k in c("R1", "R2")) run_worker(ctx, work, "learnerr", unit = k, variant = dcfg[1], outputs = file.path(work, paste0("err_", k, ".rds")), extra_signature = fsig,
                                      worker_args = c(paste0("--variant=", dcfg[1]), paste0("--direction=", k)))
  esig <- md5_of(file.path(work, c("err_R1.rds", "err_R2.rds")))
  for (v in dcfg) {
    for (s in pil$sample_id) run_worker(ctx, work, "denoise", unit = s, variant = v, outputs = file.path(sample_work_dir(work, s), paste0("denoise_", v, ".rds")),
                                        extra_signature = c(esig, md5_of(file.path(sample_work_dir(work, s), paste0("filter_", v, ".rds")))),
                                        worker_args = c(paste0("--sample=", s), paste0("--variant=", v)))
    run_worker(ctx, work, "pool", variant = v, outputs = file.path(work, paste0("pool_", v, ".rds")),
               extra_signature = md5_of(file.path(vapply(pil$sample_id, function(s) sample_work_dir(work, s), ""), paste0("denoise_", v, ".rds"))), worker_args = paste0("--variant=", v))
  }
  run_worker(ctx, work, "shortid", variant = dcfg[1], outputs = file.path(work, "shortid.rds"),
             extra_signature = c(md5_of(cfg$taxonomy$reference), md5_of(file.path(work, paste0("pool_", dcfg[1], ".rds")))), worker_args = paste0("--variant=", dcfg[1]))

  # ---- tables
  libs <- pil$sample_id; cc <- cutadapt_counts(work, libs)
  prim <- data.frame(sample_id = libs, raw_pairs = cc$raw_pairs, pairs_both_primers = cc$pairs_both_primers, frac_both = cc$pairs_both_primers / cc$raw_pairs,
                     frac_r1 = cc$r1_with_forward_primer / cc$raw_pairs, frac_r2 = cc$r2_with_reverse_primer / cc$raw_pairs,
                     module02_frac_both = pil$frac_pairs_both_primers)
  prim$raw_matches_module01 <- prim$raw_pairs == pm$read_pairs; save_csv(prim, "primer_removal.csv")
  ls <- lapply(libs, function(s) readRDS(file.path(sample_work_dir(work, s), "lenstats.rds"))); names(ls) <- libs
  sl <- Reduce(`+`, lapply(ls, `[[`, "short_len")); short_len_df <- data.frame(length = which(sl > 0), reads = sl[sl > 0])
  save_csv(short_len_df, "short_product_lengths_pooled.csv")
  peak <- if (nrow(short_len_df)) short_len_df$length[which.max(short_len_df$reads)] else NA
  sp <- do.call(rbind, lapply(libs, function(s) { x <- ls[[s]]; r <- cc[cc$sample_id == s, ]
    data.frame(sample_id = s, pairs_after_primers = x$pairs, r1_3prime_trimmed = x$short_n, frac_short = x$short_n / max(x$pairs, 1),
               frac_short_both_mates = ifelse(x$short_n > 0, x$short_both / x$short_n, NA), r1_trimmed_rc_reverse_primer = r$r1_trimmed_rc_reverse_primer,
               r1_trimmed_adapter = r$r1_trimmed_adapter, r2_trimmed_rc_forward_primer = r$r2_trimmed_rc_forward_primer, r2_trimmed_adapter = r$r2_trimmed_adapter,
               peak_length_reads = if (is.na(peak)) NA else x$short_len[peak], frac_peak_length = if (is.na(peak)) NA else x$short_len[peak] / max(x$pairs, 1)) }))
  save_csv(sp, "short_products.csv")
  sid <- readRDS(file.path(work, "shortid.rds")); mb <- cfg$taxonomy$min_boot
  tax_tbl <- function(seqs) { if (!length(seqs)) return(data.frame()); tx <- sid$tax[seqs, , drop = FALSE]; bt <- sid$boot[seqs, , drop = FALSE]
    data.frame(first_rank_boot = bt[, 1], lineage = vapply(seq_along(seqs), function(i) { v <- tx[i, ]; v <- v[!is.na(v)]
      if (!length(v)) sprintf("Unassigned (bootstrap < %s)", mb) else paste(v, collapse = "; ") }, "")) }
  st <- sid$short_top
  short_tbl <- if (nrow(st)) data.frame(id = paste0("S", seq_len(nrow(st))), length = nchar(st$seq),
    gc = round(100 * Biostrings::letterFrequency(Biostrings::DNAStringSet(st$seq), "GC", as.prob = TRUE)[, 1], 1), reads = st$n,
    pct_of_short = round(100 * st$n / sid$short_total, 2), n_samples = st$n_samples, tax_tbl(st$seq)) else data.frame()
  save_csv(short_tbl, "short_product_representatives.csv")
  oow_tbl <- if (nrow(sid$oow)) data.frame(id = paste0("O", seq_len(nrow(sid$oow))), length = sid$oow$length, reads = sid$oow$abundance, tax_tbl(sid$oow$seq)) else data.frame()
  save_csv(oow_tbl, "out_of_window_asvs.csv")

  filt <- do.call(rbind, lapply(ids, function(v) do.call(rbind, lapply(libs, function(s) { x <- readRDS(file.path(sample_work_dir(work, s), paste0("filter_", v, ".rds")))
    data.frame(config = v, sample_id = s, filter_in = x$reads_in, filtered = x$reads_out) }))))
  pools <- lapply(dcfg, function(v) readRDS(file.path(work, paste0("pool_", v, ".rds")))); names(pools) <- dcfg
  den <- do.call(rbind, lapply(dcfg, function(v) do.call(rbind, lapply(libs, function(s) { x <- readRDS(file.path(sample_work_dir(work, s), paste0("denoise_", v, ".rds"))); nc <- pools[[v]]$nochim
    data.frame(config = v, sample_id = s, denoisedF = x$denoisedF, denoisedR = x$denoisedR, merged = x$merged,
               nonchim = if (s %in% rownames(nc)) sum(nc[s, ]) else 0, asvs = if (s %in% rownames(nc)) sum(nc[s, ] > 0) else 0) }))))
  track <- merge(merge(prim[, c("sample_id", "raw_pairs", "pairs_both_primers")], filt, by = "sample_id"), den, by = c("config", "sample_id"), all.x = TRUE)
  track$frac_filtered_of_primer <- track$filtered / track$pairs_both_primers; track$frac_merged_of_filtered <- track$merged / track$filtered
  track$frac_chimeric <- 1 - track$nonchim / track$merged; track$frac_final_of_raw <- track$nonchim / track$raw_pairs
  track <- track[order(track$config, track$sample_id), ]; save_csv(track, "read_tracking.csv")
  el <- as.integer(cfg$amplicon$expected_length)
  cmp <- do.call(rbind, lapply(configs, function(cf) { v <- cf$id; t <- track[track$config == v, ]; dn <- v %in% dcfg
    nc <- if (dn) pools[[v]]$nochim else NULL; L <- if (dn) rep(nchar(colnames(nc)), colSums(nc)) else NA
    data.frame(config = v, short_products = cf$short_products, truncLen = paste(cf$trunc_len, collapse = "/"), truncQ = cf$trunc_q,
               filtered_of_primer_median = pct(stats::median(t$frac_filtered_of_primer)), filtered_of_primer_min = pct(min(t$frac_filtered_of_primer)),
               merged_of_filtered_median = if (dn) pct(stats::median(t$frac_merged_of_filtered, na.rm = TRUE)) else "not denoised",
               chimeric_reads_median = if (dn) pct(stats::median(t$frac_chimeric, na.rm = TRUE)) else "",
               final_of_raw_median = if (dn) pct(stats::median(t$frac_final_of_raw)) else "", final_of_raw_min = if (dn) pct(min(t$frac_final_of_raw)) else "",
               asvs_total = if (dn) ncol(nc) else NA, asvs_per_sample_median = if (dn) stats::median(t$asvs) else NA,
               merged_len_in_expected_window = if (dn) pct(mean(L >= el[1] & L <= el[2])) else "", merged_len_median = if (dn) stats::median(L) else NA) }))
  # Configurations with identical results are labelled together.
  sig <- vapply(configs, function(cf) paste(track$filtered[track$config == cf$id], track$nonchim[track$config == cf$id], collapse = ","), "")
  cmp$identical_to <- vapply(seq_along(sig), function(i) paste(setdiff(ids[sig == sig[i]], ids[i]), collapse = ", "), "")
  save_csv(cmp, "parameter_comparison.csv")
  ovl <- do.call(rbind, lapply(dcfg, function(v) do.call(rbind, lapply(libs, function(s) { x <- readRDS(file.path(sample_work_dir(work, s), paste0("denoise_", v, ".rds")))
    if (is.null(x$overlap)) NULL else data.frame(config = v, sample_id = s, x$overlap) }))))
  ov_q <- if (!is.null(ovl)) { ov_pool <- stats::aggregate(abundance ~ config + overlap, ovl, sum); save_csv(ov_pool, "merge_overlap_pooled.csv")
    do.call(rbind, lapply(unique(ov_pool$config), function(v) { d <- ov_pool[ov_pool$config == v, ]; x <- rep(d$overlap, d$abundance)
      data.frame(config = v, overlap_min = min(x), overlap_p05 = unname(stats::quantile(x, 0.05)), overlap_median = stats::median(x), overlap_max = max(x), frac_overlap_lt20 = pct(mean(x < 20), 2)) })) } else data.frame()
  eeh <- do.call(rbind, lapply(libs, function(s) { x <- ls[[s]]; do.call(rbind, lapply(names(x$ee_hist), function(k) data.frame(sample_id = s, read_trunc = k, bin = x$ee_levels, reads = x$ee_hist[[k]]))) }))
  save_csv(eeh, "expected_error_distribution.csv")
  er <- list(R1 = readRDS(file.path(work, "err_R1.rds")), R2 = readRDS(file.path(work, "err_R2.rds")))
  etab <- error_model_table(er); save_csv(etab, "error_model_fitted_vs_observed.csv"); mono <- error_monotonicity(er); save_csv(mono, "error_model_monotonicity.csv")
  dev <- error_fit_deviation(etab)
  pd <- file.path(out, "plots"); dir.create(pd); for (p in plot_error_models(er, pd)) ctx$add_output(p)

  # ---- plots
  p_ret <- file.path(pd, "retention_by_stage.png"); grDevices::png(p_ret, 1500, 750, res = 150); base_par(c(4.2, 4.8, 2.6, 8))
  stg <- c("raw_pairs", "pairs_both_primers", "filtered", "merged", "nonchim"); stl <- c("Raw", "Both primers", "Filtered", "Merged", "Non-chimeric")
  plot(NA, xlim = c(1, 5), ylim = c(0, 100), xaxt = "n", xlab = "", ylab = "Median % of raw pairs", main = "Read retention by stage (pilot samples)", bty = "n")
  graphics::axis(1, at = 1:5, labels = stl, tick = FALSE); graphics::abline(h = seq(0, 100, 20), col = PALETTE[["grid"]])
  for (j in seq_along(dcfg)) { t <- track[track$config == dcfg[j], ]; y <- vapply(stg, function(s) stats::median(100 * t[[s]] / t$raw_pairs, na.rm = TRUE), 1)
    graphics::lines(1:5, y, col = SERIES[(j - 1) %% length(SERIES) + 1], lwd = 2, type = "o", pch = 16) }
  graphics::legend("topright", inset = c(-0.2, 0), xpd = TRUE, dcfg, col = SERIES[(seq_along(dcfg) - 1) %% length(SERIES) + 1], lwd = 2, pch = 16, bty = "n", cex = 0.8)
  grDevices::dev.off(); ctx$add_output(p_ret)
  p_len <- file.path(pd, "short_product_lengths.png"); grDevices::png(p_len, 1500, 650, res = 150); base_par()
  if (nrow(short_len_df)) { plot(short_len_df$length, short_len_df$reads, type = "h", lwd = 2, col = PALETTE[["R1"]], bty = "n",
                                 xlab = "R1 length after 3' trimming (bp between primers)", ylab = "Reads (pilot samples)", main = "Short-product lengths") } else { graphics::plot.new(); graphics::text(0.5, 0.5, "No short products") }
  grDevices::dev.off(); ctx$add_output(p_len)

  # ---- resources and extrapolation
  rs <- utils::read.csv(file.path(work, "resources.csv"), stringsAsFactors = FALSE)
  ex <- extrapolate_resources(rs, stats::setNames(prim$raw_pairs, prim$sample_id), man$read_pairs)
  if (nrow(ex$per_unit)) save_csv(ex$per_unit, "resource_extrapolation.csv"); save_csv(rs, "resources_measured.csv")
  per_cfg_min <- if (nrow(ex$per_unit)) sum(ex$per_unit$estimated_minutes_all_samples[ex$per_unit$variant %in% c("-", dcfg[1])]) else NA
  pooled_min <- sum(ex$once$seconds[ex$once$variant %in% c("-", dcfg[1])]) / 60 * nrow(man) / length(libs)

  # ---- findings
  mr <- function(x) sprintf("median %s (range %s-%s)", pct(stats::median(x, na.rm = TRUE)), pct(min(x, na.rm = TRUE)), pct(max(x, na.rm = TRUE)))
  rho <- if (length(libs) >= 3) suppressWarnings(stats::cor(sp$frac_short, track$frac_final_of_raw[track$config == dcfg[1]], method = "spearman")) else NA
  q2obs <- sum(etab$observations[etab$Q == 2])
  key <- c(sprintf("%d pilot samples: %s.", length(libs), paste(unique(unlist(strsplit(pil$reason, "; "))), collapse = "; ")),
    sprintf("Both primers found in %s of raw pairs; module 02 estimate %s.", mr(prim$frac_both), mr(prim$module02_frac_both)),
    sprintf("Short products (R1 shortened by 3' trimming): %s of primer-trimmed pairs; most frequent length %s bp between primers. Representative sequences are classified locally; their origin is not established.", mr(sp$frac_short), peak),
    if (!is.na(rho)) sprintf("Spearman correlation of short-product fraction with final retention (%s): %.2f.", dcfg[1], rho),
    sprintf("%s: %s.", cmp$config, paste0("final ", cmp$final_of_raw_median, " of raw (min ", cmp$final_of_raw_min, "), merged ", cmp$merged_of_filtered_median,
            " of filtered, ", cmp$asvs_total, " ASVs, ", cmp$merged_len_in_expected_window, " of reads in ", el[1], "-", el[2], " bp", ifelse(nzchar(cmp$identical_to), paste0("; identical to ", cmp$identical_to), ""))),
    sprintf("Error model used: %s; increases with quality: %s. Largest |log10(fitted/observed)|: binned %s, loess %s.", paste(unique(mono$model_used), collapse = "/"),
            paste(mono$read, mono$binned_increases, collapse = ", "), paste(round(unlist(dev$binned), 2), collapse = "/"), paste(round(unlist(dev$loess), 2), collapse = "/")),
    if (q2obs == 0) "No Q2 bases survive filtering (maxN and truncQ remove them), so truncQ settings that differ only below Q12 are expected to give identical results; this was not verified base by base.",
    if (!is.na(per_cfg_min)) sprintf("Estimated runtime for all %d samples with one configuration: about %.0f min of per-sample steps plus %.0f min pooled (measured on this machine).", nrow(man), per_cfg_min, pooled_min))
  ctx$add_metric("pilot_samples", libs); ctx$add_metric("configs", ids); ctx$add_metric("parameter_comparison", cmp)
  ctx$add_metric("short_product_peak_length", peak); ctx$add_metric("estimated_minutes_all_samples", per_cfg_min)
  ctx$add_check("Raw pairs equal module 01 for every pilot sample", all(prim$raw_matches_module01))
  ctx$add_check("Read tracking monotone for every configuration", with(track[!is.na(track$merged), ], all(raw_pairs >= pairs_both_primers & pairs_both_primers >= filtered & filtered >= merged & merged >= nonchim)))
  body <- c("<p class='banner ok'>Pilot comparison only. The final configuration is set in <code>dada2</code> and used by module 04.</p>",
    "<h2>Key findings</h2><ul>", paste0("<li>", esc(key), "</li>"), "</ul>", "<h2>Pilot samples</h2>", html_table(pil),
    "<h2>Primer removal</h2>", html_table(prim), "<h2>Short products</h2>", html_img(p_len, "Short product lengths"), html_table(sp),
    "<h2>Representative short-product sequences</h2>", html_table(short_tbl), "<h2>ASVs outside the expected length</h2>", html_table(oow_tbl),
    "<h2>Error models</h2>", html_table(mono), vapply(list.files(pd, "^errors_.*png$", full.names = TRUE), function(p) html_img(p, basename(p)), ""),
    "<h2>Read retention</h2>", html_img(p_ret, "Retention by stage"), "<h2>Merging overlap</h2>", html_table(ov_q),
    "<h2>Parameter comparison</h2>", html_table(cmp), "<h2>Runtime and memory</h2>", html_table(if (nrow(ex$per_unit)) ex$per_unit else rs),
    "<h2>Limitations</h2><ul><li>Error models were learned once on the first denoised configuration and reused for all configurations.</li><li>Pilot samples are not a random sample; retention estimates are for comparison between settings.</li><li>Short-product origin is not determined.</li></ul>")
  rp <- file.path(out, "pilot_report.html"); writeLines(html_page("Omics16S - parameter pilot", sprintf("Configuration <code>%s</code>. Generated %s.", esc(basename(cfg$.path)), esc(format(Sys.time()))), body), rp); ctx$add_output(rp)
})
