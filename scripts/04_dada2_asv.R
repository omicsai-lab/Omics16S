#!/usr/bin/env Rscript
# 04_dada2_asv.R - primer removal and 3' read-through trimming (cutadapt), filtering, error
# learning per read direction (binned-quality model when configured), denoising, merging and
# consensus chimera removal. Every sample is processed independently; none is excluded.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))

run_module("04_dada2_asv", "Primer removal, DADA2 filtering, error learning, denoising, merging and chimera removal.",
           packages = c("dada2", "ShortRead", "Biostrings", "ggplot2"), body = function(ctx) {
  cfg <- ctx$cfg; out <- ctx$out_dir; log <- ctx$log
  save_csv <- function(d, name) { p <- file.path(out, name); utils::write.csv(d, p, row.names = FALSE, na = ""); ctx$add_output(p); p }
  require_upstream(cfg, "01_inventory_qc"); man <- read_manifest(cfg)
  ctx$add_input(file.path(module_dir(cfg, "01_inventory_qc"), "sample_manifest.csv"), "sample_manifest")
  v <- get_variant(cfg, "final"); work <- file.path(cfg$work_dir, "asv"); dir.create(work, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data.frame(sample_id = man$sample_id), file.path(work, "samples.csv"), row.names = FALSE)
  ctx$set_parameters(list(amplicon = cfg$amplicon, cutadapt = cfg$cutadapt, dada2 = cfg$dada2, binned_quality = cfg$quality$binned_quality, threads = cfg$threads, seed = cfg$seed, work_dir = work))

  ca_ver <- run_cutadapt_all(ctx, work, man)
  p2sig <- md5_of(file.path(vapply(man$sample_id, function(s) sample_work_dir(work, s), ""), "p2.json"))
  run_worker(ctx, work, "filter_all", variant = "final", outputs = file.path(work, "filter_all_final.rds"), extra_signature = p2sig, worker_args = "--variant=final")
  fsig <- md5_of(file.path(work, "filter_all_final.rds"))
  for (k in c("R1", "R2")) run_worker(ctx, work, "learnerr", unit = k, variant = "final", outputs = file.path(work, paste0("err_", k, ".rds")), extra_signature = fsig,
                                      worker_args = c("--variant=final", paste0("--direction=", k)))
  esig <- md5_of(file.path(work, c("err_R1.rds", "err_R2.rds")))
  for (s in man$sample_id) run_worker(ctx, work, "denoise", unit = s, variant = "final", outputs = file.path(sample_work_dir(work, s), "denoise_final.rds"),
                                      extra_signature = c(fsig, esig), worker_args = c("--variant=final", paste0("--sample=", s)))
  dsig <- md5_of(file.path(vapply(man$sample_id, function(s) sample_work_dir(work, s), ""), "denoise_final.rds"))
  run_worker(ctx, work, "pool", variant = "final", outputs = file.path(work, "pool_final.rds"), extra_signature = dsig, worker_args = "--variant=final")

  # ---- ASV table (rows = samples in manifest order, zero rows for samples without merged reads)
  pool <- readRDS(file.path(work, "pool_final.rds")); nc <- pool$nochim
  miss <- setdiff(man$sample_id, rownames(nc))
  if (length(miss)) nc <- rbind(nc, matrix(0L, length(miss), ncol(nc), dimnames = list(miss, colnames(nc))))
  nc <- nc[man$sample_id, , drop = FALSE]
  ord <- order(-colSums(nc)); ids <- character(ncol(nc)); ids[ord] <- sprintf("ASV%05d", seq_along(ord))
  asv <- list(counts = nc, ids = ids, sequences = colnames(nc))
  saveRDS(asv, file.path(out, "asv_table.rds")); ctx$add_output(file.path(out, "asv_table.rds"))
  cm <- nc[, ord, drop = FALSE]; colnames(cm) <- ids[ord]
  save_csv(data.frame(Sample_ID = rownames(cm), cm, check.names = FALSE), "asv_counts.csv")
  fa <- file.path(out, "asv_sequences.fasta"); Biostrings::writeXStringSet(Biostrings::DNAStringSet(stats::setNames(colnames(nc)[ord], ids[ord])), fa); ctx$add_output(fa)

  # ---- read tracking
  cc <- cutadapt_counts(work, man$sample_id)
  den <- lapply(man$sample_id, function(s) readRDS(file.path(sample_work_dir(work, s), "denoise_final.rds")))
  flt <- lapply(man$sample_id, function(s) readRDS(file.path(sample_work_dir(work, s), "filter_final.rds")))
  trk <- data.frame(sample_id = man$sample_id, specimen_id = man$specimen_id, raw_pairs = cc$raw_pairs, pairs_both_primers = cc$pairs_both_primers,
                    r1_3prime_trimmed = cc$r1_3prime_trimmed, r2_3prime_trimmed = cc$r2_3prime_trimmed,
                    filtered = vapply(flt, `[[`, 1, "reads_out"), denoisedF = vapply(den, `[[`, 1, "denoisedF"), denoisedR = vapply(den, `[[`, 1, "denoisedR"),
                    merged = vapply(den, `[[`, 1, "merged"), nonchimeric = unname(rowSums(nc)),
                    rejected_insufficient_overlap = vapply(den, function(x) if (is.null(x$rejects)) NA else x$rejects[["insufficient_overlap"]], 1),
                    rejected_mismatch = vapply(den, function(x) if (is.null(x$rejects)) NA else x$rejects[["mismatch_or_indel"]], 1),
                    asvs = unname(rowSums(nc > 0)))
  trk$pct_primers_of_raw <- 100 * trk$pairs_both_primers / trk$raw_pairs
  trk$pct_final_of_raw <- 100 * trk$nonchimeric / trk$raw_pairs
  trk$pct_chimeric_of_merged <- ifelse(trk$merged > 0, 100 * (1 - trk$nonchimeric / trk$merged), NA)
  save_csv(trk, "read_tracking.csv"); save_csv(cc, "cutadapt_counts.csv")

  # ---- error models, overlap and lengths
  er <- list(R1 = readRDS(file.path(work, "err_R1.rds")), R2 = readRDS(file.path(work, "err_R2.rds")))
  etab <- error_model_table(er); save_csv(etab, "error_model_fitted_vs_observed.csv")
  mono <- error_monotonicity(er); save_csv(mono, "error_model_monotonicity.csv"); dev <- error_fit_deviation(etab)
  pd <- file.path(out, "plots"); dir.create(pd); for (p in plot_error_models(er, pd)) ctx$add_output(p)
  ovl <- do.call(rbind, lapply(den, function(x) if (is.null(x$overlap)) NULL else data.frame(sample_id = x$sample, x$overlap)))
  ov_pool <- if (!is.null(ovl)) stats::aggregate(abundance ~ overlap, ovl, sum) else data.frame(overlap = integer(), abundance = numeric())
  save_csv(ov_pool, "merge_overlap.csv"); ovv <- rep(ov_pool$overlap, ov_pool$abundance)
  len_tab <- stats::aggregate(n ~ length, data.frame(length = nchar(colnames(nc)), n = colSums(nc)), sum); save_csv(len_tab, "merged_length_distribution.csv")
  el <- as.integer(cfg$amplicon$expected_length); L <- rep(len_tab$length, len_tab$n)
  q2_obs <- sum(etab$observations[etab$Q == 2])

  m <- list(read_pairs_raw = sum(trk$raw_pairs), asvs = ncol(nc), nonchimeric_reads = sum(trk$nonchimeric),
            pct_primers_of_raw = as.list(stats::setNames(as.numeric(median_range(trk$pct_primers_of_raw, 3)), c("median", "min", "max"))),
            pct_final_of_raw = as.list(stats::setNames(as.numeric(median_range(trk$pct_final_of_raw, 3)), c("median", "min", "max"))),
            pct_chimeric_of_merged_median = stats::median(trk$pct_chimeric_of_merged, na.rm = TRUE),
            overlap_bp = if (length(ovv)) list(median = stats::median(ovv), min = min(ovv), p05 = unname(stats::quantile(ovv, 0.05))) else NULL,
            pct_reads_in_expected_length = if (length(L)) 100 * mean(L >= el[1] & L <= el[2]) else NA,
            error_model = list(used = unique(mono$model_used), non_monotonic_steps = stats::setNames(as.list(mono$binned_increases), mono$read),
                               max_abs_log10_fit_vs_observed_binned = as.list(dev$binned), max_abs_log10_fit_vs_observed_loess = as.list(dev$loess), q2_observations = q2_obs),
            cutadapt_version = ca_ver)
  for (k in names(m)) ctx$add_metric(k, m[[k]])
  zero <- trk$sample_id[trk$nonchimeric == 0]; if (length(zero)) ctx$add_warning(paste("Samples with no non-chimeric reads:", paste(zero, collapse = ", ")))
  if (any(mono$binned_increases > 0, na.rm = TRUE)) ctx$add_warning(sprintf("Binned error model has %s step(s) where the error rate increases with quality; inspect the error plots.", paste(mono$read, mono$binned_increases, collapse = ", ")))
  ctx$add_check("One row per manifest sample in the ASV table", identical(rownames(nc), man$sample_id))
  ctx$add_check("Raw pairs equal module 01 for every sample", all(trk$raw_pairs == man$read_pairs))
  ctx$add_check("Read tracking monotone (raw >= primers >= filtered >= merged >= non-chimeric)",
                with(trk, all(raw_pairs >= pairs_both_primers & pairs_both_primers >= filtered & filtered >= merged & merged >= nonchimeric)))
  ctx$add_check("ASV IDs unique", !anyDuplicated(ids))
  ctx$add_check("ASV count table equals non-chimeric totals", isTRUE(all.equal(unname(rowSums(cm)), trk$nonchimeric)))

  body <- c("<h2>Read tracking</h2>", html_table(trk[, c("sample_id", "raw_pairs", "pairs_both_primers", "filtered", "merged", "nonchimeric", "asvs", "pct_final_of_raw", "pct_chimeric_of_merged")]),
    "<h2>Error models</h2>", html_table(mono), html_table(data.frame(read = names(dev$loess), max_abs_log10_binned = if (all(is.na(dev$binned))) NA else round(unname(dev$binned), 3), max_abs_log10_loess = round(unname(dev$loess), 3))),
    vapply(list.files(pd, "^errors_.*png$", full.names = TRUE), function(p) html_img(p, basename(p)), ""),
    "<h2>Merging</h2>", if (length(ovv)) sprintf("<p>Overlap of accepted merges: median %d bp (minimum %d, 5th percentile %d).</p>", as.integer(stats::median(ovv)), min(ovv), as.integer(stats::quantile(ovv, 0.05))) else "",
    sprintf("<p>%s of non-chimeric reads are within the expected length range %d-%d bp.</p>", if (length(L)) pct(mean(L >= el[1] & L <= el[2])) else "n/a", el[1], el[2]),
    "<h2>Parameters and versions</h2>", html_table(versions_table(list(cutadapt = ca_ver, dada2 = as.character(utils::packageVersion("dada2")), truncLen = v$trunc_len, truncQ = v$trunc_q,
      maxEE = cfg$dada2$max_ee, maxN = cfg$dada2$max_n, minOverlap = cfg$dada2$min_overlap, maxMismatch = cfg$dada2$max_mismatch, `Error model` = unique(mono$model_used),
      `Binned quality` = if (is.null(cfg$quality$binned_quality)) "not set" else cfg$quality$binned_quality, Chimeras = cfg$dada2$chimera_method))))
  rp <- file.path(out, "asv_report.html"); writeLines(html_page("Omics16S - ASV inference", sprintf("Configuration <code>%s</code>. Generated %s.", esc(basename(cfg$.path)), esc(format(Sys.time()))), body), rp); ctx$add_output(rp)
  file.copy(file.path(work, "resources.csv"), file.path(out, "resources_measured.csv"), overwrite = TRUE); ctx$add_output(file.path(out, "resources_measured.csv"))
})
