#!/usr/bin/env Rscript
# 01_inventory_qc.R - file inventory, R1/R2 pairing, optional provider summary reconciliation
# and full-length integrity checks of every primary FASTQ pair. Writes the sample manifest
# used by all later modules. Input files are opened read-only.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))
CHECK_VERSION <- "01-v1"

run_module("01_inventory_qc", "Inventory, pairing and full integrity check of FASTQ files; writes the sample manifest.", function(ctx) {
  cfg <- ctx$cfg; out <- ctx$out_dir; log <- ctx$log
  save_csv <- function(d, name) { p <- file.path(out, name); utils::write.csv(d, p, row.names = FALSE, na = ""); ctx$add_output(p); p }
  ctx$set_parameters(list(input_dir = cfg$input_dir, sample_sheet = cfg$sample_sheet, files = cfg$files, integrity = cfg$integrity, check_version = CHECK_VERSION))
  sheet <- read_sample_sheet(cfg$sample_sheet); if (!is.null(sheet)) ctx$add_input(cfg$sample_sheet, "sample_sheet")
  explicit <- !is.null(sheet) && all(c("fastq_r1", "fastq_r2") %in% names(sheet))
  prim <- cfg$files$primary_version

  # ---- inventory (metadata only)
  inv <- data.frame()
  if (!is.null(cfg$input_dir)) {
    files <- list.files(cfg$input_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
    inv <- parse_fastq_names(files, cfg$files$pattern, cfg$files$stats_suffix, prim)
    fi <- file.info(file.path(cfg$input_dir, files)); inv$size_bytes <- fi$size; inv$mtime <- format(fi$mtime, "%Y-%m-%d %H:%M:%S")
    save_csv(inv[, setdiff(names(inv), "pair_key")], "inventory.csv")
  }
  kinds <- table(factor(inv$kind, c("fastq", "stats", "unparsed_fastq", "other", "system")))
  log$info(sprintf("Files %d | fastq %d | stats %d | unparsed fastq %d | other %d | system %d", nrow(inv), kinds[["fastq"]], kinds[["stats"]],
                   kinds[["unparsed_fastq"]], kinds[["other"]], kinds[["system"]]), event = "inventory")
  unknown <- if (nrow(inv)) inv[inv$kind %in% c("other", "unparsed_fastq", "system"), c("file", "kind")] else data.frame(file = character(), kind = character())
  save_csv(unknown, "unrecognized_files.csv")
  if (any(unknown$kind == "unparsed_fastq")) ctx$add_warning(sprintf("%d FASTQ file(s) did not match files.pattern; see unrecognized_files.csv.", sum(unknown$kind == "unparsed_fastq")))

  # ---- pairing and sample set
  fq <- if (nrow(inv)) inv[inv$kind == "fastq", ] else inv
  pairs <- make_pairs(fq); save_csv(pairs[, setdiff(names(pairs), "pair_key")], "pairing_manifest.csv")
  if (explicit) {
    man <- data.frame(sample_id = sheet$sample_id, fastq_r1 = sheet$fastq_r1, fastq_r2 = sheet$fastq_r2, stringsAsFactors = FALSE)
    base <- if (is.null(cfg$input_dir)) dirname(cfg$sample_sheet) else cfg$input_dir
    man$r1_path <- vapply(man$fastq_r1, function(p) resolve_path(p, base), ""); man$r2_path <- vapply(man$fastq_r2, function(p) resolve_path(p, base), "")
    miss <- man$sample_id[!file.exists(man$r1_path) | !file.exists(man$r2_path)]
    if (length(miss)) omics_abort(paste("FASTQ files listed in the sample sheet are missing for:", paste(miss, collapse = ", ")), "input")
  } else {
    pp <- pairs[pairs$version == prim, ]
    if (!nrow(pp)) omics_abort(paste0("No ", prim, " FASTQ pairs found in input_dir with files.pattern."), "input")
    bad <- pp[pp$status != "paired", ]
    if (nrow(bad)) ctx$add_warning(sprintf("%d pairing group(s) with a missing or duplicate mate: %s", nrow(bad), paste(unique(bad$sample), collapse = ", ")))
    pp <- pp[pp$status == "paired", ]
    multi <- names(which(table(pp$sample) > 1))
    if (length(multi)) omics_abort(paste0("Samples with more than one complete ", prim, " pair (lanes or chunks): ", paste(multi, collapse = ", "),
                                          ". Concatenate them or list one pair per sample in a sample sheet (fastq_r1, fastq_r2)."), "input")
    man <- data.frame(sample_id = pp$sample, fastq_r1 = pp$R1, fastq_r2 = pp$R2, stringsAsFactors = FALSE)
    man$r1_path <- file.path(cfg$input_dir, man$fastq_r1); man$r2_path <- file.path(cfg$input_dir, man$fastq_r2)
    if (!is.null(sheet)) {
      absent <- setdiff(sheet$sample_id, man$sample_id)
      if (length(absent)) omics_abort(paste("Samples in the sample sheet without a complete FASTQ pair:", paste(absent, collapse = ", ")), "input")
      extra <- setdiff(man$sample_id, sheet$sample_id)
      if (length(extra)) ctx$add_warning(paste("FASTQ pairs not listed in the sample sheet (not included in the manifest):", paste(extra, collapse = ", ")))
      man <- man[man$sample_id %in% sheet$sample_id, ]
    }
  }
  man$specimen_id <- if (!is.null(sheet) && "specimen_id" %in% names(sheet)) sheet$specimen_id[match(man$sample_id, sheet$sample_id)] else NA
  man <- man[order(man$sample_id), ]
  if (anyDuplicated(man$sample_id)) omics_abort("Duplicate sample IDs in the manifest.", "input")
  log$info(sprintf("Samples: %d complete %s pairs", nrow(man), prim), event = "pairing")

  # ---- provider summary files (optional)
  st <- NULL
  if (!is.null(cfg$files$stats_suffix) && nrow(fq)) {
    stx <- inv[inv$kind == "stats", ]
    fq$stats_file <- stx$file[match(paste(fq$dir, fq$stem), paste(stx$dir, stx$stem))]
    st <- do.call(rbind, lapply(seq_len(nrow(fq)), function(i) {
      if (is.na(fq$stats_file[i])) return(data.frame(file = fq$file[i], stats_file = NA, stats_ok = FALSE, bases = NA, reads = NA, mean_length = NA, stats_note = "stats file missing"))
      s <- parse_stats_file(file.path(cfg$input_dir, fq$stats_file[i]))
      data.frame(file = fq$file[i], stats_file = fq$stats_file[i], stats_ok = s$ok, bases = if (s$ok) s$bases else NA, reads = if (s$ok) s$reads else NA,
                 mean_length = if (s$ok) s$mean_length else NA, stats_note = s$note)
    }))
    st <- merge(fq[, c("file", "sample", "lane", "chunk", "read", "version", "size_bytes")], st, by = "file")
    save_csv(st, "stats_summaries.csv")
    orphan <- setdiff(stx$file, fq$stats_file)
    if (length(orphan)) ctx$add_warning(sprintf("%d summary file(s) without a matching FASTQ.", length(orphan)))
  }

  # ---- full integrity check with cache
  code_md5 <- md5_of(file.path(omics16s_root(), "R", "inventory.R"))
  cache <- file.path(cfg$work_dir, "integrity_cache"); dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  rows <- list(); lenrows <- list(); md5s <- list()
  for (i in seq_len(nrow(man))) {
    f1 <- man$r1_path[i]; f2 <- man$r2_path[i]; fi <- file.info(c(f1, f2))
    meta <- list(data.frame(path = normalizePath(c(f1, f2)), size = fi$size, mtime = as.numeric(fi$mtime)), code_md5, cfg$integrity)
    cf <- file.path(cache, paste0(safe_name(man$sample_id[i]), ".rds")); r <- NULL; src <- "computed"
    if (file.exists(cf) && !isTRUE(getOption("omics16s.force"))) { cr <- readRDS(cf); if (identical(cr$meta, meta) && identical(cr$check, CHECK_VERSION) && cr$res$status != "fail") { r <- cr$res; md5s[[i]] <- cr$md5; src <- "cache" } }
    if (is.null(r)) {
      log$info(sprintf("[%d/%d] %s checking pair", i, nrow(man), man$sample_id[i]), event = "integrity")
      r <- check_pair(f1, f2, chunk_records = as.integer(cfg$integrity$chunk_records), gzip = isTRUE(cfg$integrity$gzip_test))
      md5s[[i]] <- if (isTRUE(cfg$integrity$checksum)) md5_of(c(f1, f2)) else c(NA, NA)
      saveRDS(list(meta = meta, check = CHECK_VERSION, res = r, md5 = md5s[[i]]), cf)
    }
    lr <- lapply(c("R1", "R2"), function(k) { v <- as.integer(names(r$len[[k]])); if (!length(v)) return(c(min = NA, max = NA, mean = NA))
      cnt <- as.numeric(r$len[[k]]); c(min = min(v), max = max(v), mean = sum(v * cnt) / sum(cnt)) })
    rows[[i]] <- data.frame(sample_id = man$sample_id[i], check_status = r$status, result_source = src, observed_pairs = if (r$status == "fail") NA else r$pairs,
      R1_min_len = lr[[1]][["min"]], R1_max_len = lr[[1]][["max"]], R1_mean_len = lr[[1]][["mean"]], R2_min_len = lr[[2]][["min"]], R2_max_len = lr[[2]][["max"]],
      R2_mean_len = lr[[2]][["mean"]], R1_bases = if (r$status == "fail") NA else r$bases[["R1"]], R2_bases = if (r$status == "fail") NA else r$bases[["R2"]],
      id_order_mismatches = r$id_mismatch, mate_flag_mismatches = r$mate_flag_mismatch, malformed_records = r$bad_records,
      R1_gzip = r$gzip[["R1"]], R2_gzip = r$gzip[["R2"]], R1_quality_chars = r$qual_chars[["R1"]], R2_quality_chars = r$qual_chars[["R2"]],
      seconds = round(r$seconds, 1), error = r$error)
    for (k in c("R1", "R2")) if (length(r$len[[k]])) lenrows[[length(lenrows) + 1L]] <- data.frame(sample_id = man$sample_id[i], read = k, length = as.integer(names(r$len[[k]])), reads = as.numeric(r$len[[k]]))
  }
  integ <- do.call(rbind, rows); save_csv(integ, "integrity_results.csv")
  lend <- if (length(lenrows)) do.call(rbind, lenrows) else data.frame(); save_csv(lend, "read_length_distribution.csv")
  man$r1_md5 <- vapply(md5s, `[`, "", 1); man$r2_md5 <- vapply(md5s, `[`, "", 2)
  man$read_pairs <- integ$observed_pairs[match(man$sample_id, integ$sample_id)]
  man$max_read_length <- pmax(integ$R1_max_len, integ$R2_max_len)[match(man$sample_id, integ$sample_id)]
  for (i in seq_len(nrow(man))) for (k in c("r1", "r2"))
    ctx$inputs[[length(ctx$inputs) + 1L]] <- list(name = paste(man$sample_id[i], toupper(k)), path = man[[paste0(k, "_path")]][i],
                                                 bytes = file.info(man[[paste0(k, "_path")]][i])$size, md5 = man[[paste0(k, "_md5")]][i])

  # ---- per-sample QC table
  q <- data.frame(sample_id = man$sample_id, specimen_id = man$specimen_id, check_status = integ$check_status[match(man$sample_id, integ$sample_id)],
                  observed_pairs = man$read_pairs, stringsAsFactors = FALSE)
  ratio <- function(a, b) ifelse(!is.na(a) & !is.na(b) & b > 0, a / b, NA)
  sec_versions <- character()
  if (!is.null(st)) {
    sv <- function(ver, mate, col) { d <- st[st$version == ver & st$read == mate, ]; stats::setNames(d[[col]], d$sample) }
    m <- match(q$sample_id, integ$sample_id)
    for (k in c("R1", "R2")) {
      q[[paste0(k, "_stats_reads")]] <- unname(sv(prim, k, "reads")[q$sample_id]); q[[paste0(k, "_stats_bases")]] <- unname(sv(prim, k, "bases")[q$sample_id])
      q[[paste0(k, "_obs_vs_stats_reads_equal")]] <- q$observed_pairs == q[[paste0(k, "_stats_reads")]]
      q[[paste0(k, "_obs_vs_stats_bases_equal")]] <- integ[[paste0(k, "_bases")]][m] == q[[paste0(k, "_stats_bases")]]
    }
    sec_versions <- setdiff(unique(st$version), prim)
    for (ver in sec_versions) for (k in c("R1", "R2")) {
      q[[paste0(k, "_", ver, "_stats_reads")]] <- unname(sv(ver, k, "reads")[q$sample_id])
      q[[paste0(k, "_", ver, "_read_retention")]] <- ratio(q[[paste0(k, "_", ver, "_stats_reads")]], q[[paste0(k, "_stats_reads")]])
      q[[paste0(k, "_", ver, "_mean_len")]] <- unname(sv(ver, k, "mean_length")[q$sample_id])
    }
  }
  q$R1_len_range <- paste(integ$R1_min_len, integ$R1_max_len, sep = "-")[match(q$sample_id, integ$sample_id)]
  q$R2_len_range <- paste(integ$R2_min_len, integ$R2_max_len, sep = "-")[match(q$sample_id, integ$sample_id)]
  med <- stats::median(q$observed_pairs, na.rm = TRUE)
  q$flags <- vapply(seq_len(nrow(q)), function(i) { r <- q[i, ]; f <- character()
    if (r$check_status != "ok") f <- c(f, paste("integrity", r$check_status))
    if (!is.null(st)) for (k in c("R1", "R2")) {
      if (!isTRUE(r[[paste0(k, "_obs_vs_stats_reads_equal")]])) f <- c(f, paste(k, "observed reads != summary (or unknown)"))
      if (!isTRUE(r[[paste0(k, "_obs_vs_stats_bases_equal")]])) f <- c(f, paste(k, "observed bases != summary (or unknown)")) }
    if (!is.na(r$observed_pairs) && r$observed_pairs < 0.1 * med) f <- c(f, "depth <10% of median")
    if (!is.na(r$specimen_id) && sum(q$specimen_id == r$specimen_id, na.rm = TRUE) > 1) f <- c(f, "specimen sequenced in >1 sample")
    paste(f, collapse = "; ") }, "")
  save_csv(q, "sample_qc.csv")
  save_csv(man[, c("sample_id", "specimen_id", "fastq_r1", "fastq_r2", "r1_path", "r2_path", "r1_md5", "r2_md5", "read_pairs", "max_read_length")], "sample_manifest.csv")

  # ---- reconciliation
  rec <- data.frame(check = c("FASTQ files", "Complete pairs in manifest", "Pairing groups with missing or duplicate mate", "Unrecognized or unparsed files",
                              "Pairs ok / flag / fail", "Sum observed read pairs"),
                    observed = c(kinds[["fastq"]], nrow(man), sum(pairs$status != "paired"), nrow(unknown),
                                 paste(sum(integ$check_status == "ok"), sum(integ$check_status == "flag"), sum(integ$check_status == "fail"), sep = " / "),
                                 fmt(sum(q$observed_pairs, na.rm = TRUE))),
                    expected = c("", "", "0", "0", paste(nrow(man), 0, 0, sep = " / "), ""))
  if (!is.null(st)) rec <- rbind(rec, data.frame(check = c("FASTQ files with a summary file", "Samples where observed == summary (reads and bases, both mates)"),
                                                  observed = c(sum(!is.na(fq$stats_file)), sum(q$R1_obs_vs_stats_reads_equal & q$R2_obs_vs_stats_reads_equal & q$R1_obs_vs_stats_bases_equal & q$R2_obs_vs_stats_bases_equal, na.rm = TRUE)),
                                                  expected = c(kinds[["fastq"]], nrow(man))))
  rec$match <- ifelse(rec$expected == "", "", ifelse(rec$expected == rec$observed, "yes", "NO"))
  save_csv(rec, "reconciliation.csv")

  # ---- plots and report
  pd <- file.path(out, "plots"); dir.create(pd)
  p1 <- file.path(pd, "depth.png"); grDevices::png(p1, 1400, max(600, 60 + 22 * nrow(q)), res = 150); base_par(c(4.5, 8, 2.5, 1))
  o <- order(q$observed_pairs); v <- q$observed_pairs[o]
  plot(NA, xlim = c(0, max(v, na.rm = TRUE) * 1.05), ylim = c(0.5, length(v) + 0.5), yaxt = "n", xlab = "Read pairs (counted to end of file)", ylab = "", main = "Sequencing depth per sample", bty = "n")
  graphics::abline(v = pretty(c(0, max(v, na.rm = TRUE))), col = PALETTE[["grid"]])
  graphics::rect(0, seq_along(v) - 0.32, v, seq_along(v) + 0.32, col = PALETTE[["R1"]], border = NA)
  graphics::abline(v = med, lty = 2, col = PALETTE[["text"]])
  graphics::axis(2, at = seq_along(v), labels = q$sample_id[o], tick = FALSE, cex.axis = 0.6); grDevices::dev.off(); ctx$add_output(p1)
  lens_all <- if (nrow(lend)) stats::aggregate(reads ~ read + length, lend, sum) else data.frame()
  len_text <- if (!nrow(lens_all)) "No length data." else paste(vapply(c("R1", "R2"), function(k) { d <- lens_all[lens_all$read == k, ]
    if (nrow(d) == 1L) sprintf("%s: all %s reads are %d bp.", k, fmt(d$reads), d$length)
    else sprintf("%s: %d distinct lengths, %d-%d bp; %.4f%% at the most common length.", k, nrow(d), min(d$length), max(d$length), 100 * max(d$reads) / sum(d$reads)) }, ""), collapse = " ")
  qchars <- unique(unlist(strsplit(c(integ$R1_quality_chars, integ$R2_quality_chars), "")))
  qvals <- sort(utf8ToInt(paste(qchars, collapse = "")) - 33L)
  fails <- q[q$check_status != "ok" | nzchar(q$flags), c("sample_id", "check_status", "flags")]
  complete <- all(integ$check_status != "fail")
  body <- c(if (complete) sprintf("<p class='banner ok'><b>Complete:</b> all %d pairs read to end of file%s.</p>", nrow(man), if (isTRUE(cfg$integrity$gzip_test)) " and gzip-tested" else "")
            else sprintf("<p class='banner'><b>PARTIAL:</b> %d of %d pairs failed the integrity check.</p>", sum(integ$check_status == "fail"), nrow(man)),
    "<h2>Reconciliation</h2>", html_table(rec), "<h2>Depth</h2>", html_img(p1, "Bar chart of read pairs per sample"),
    sprintf("<h2>Read lengths</h2><p>%s Full distribution in <code>read_length_distribution.csv</code>.</p>", esc(len_text)),
    sprintf("<h2>Quality values</h2><p>Distinct Phred values in the first reads of each file: %s. %s</p>", paste(qvals, collapse = ", "),
            if (length(qvals) <= 8) "Few distinct values indicate binned quality scores; set quality.binned_quality to these values for DADA2 error learning." else ""),
    "<h2>Flagged samples (retained for review)</h2>", html_table(fails), "<h2>Sample table</h2>", html_table(q), "<h2>Unrecognized files</h2>", html_table(unknown),
    "<h2>Method and limitations</h2><ul>",
    sprintf("<li>Each pair is streamed together in chunks of %s records to the end of file: 4-line structure, '@' and '+' markers, non-empty sequence, sequence length = quality length, ACGTN alphabet, identical read IDs in order (text before the first space, /1 /2 removed), mate flags 1/2 and equal mate counts; then <code>gzip -t</code>.</li>", fmt(as.integer(cfg$integrity$chunk_records))),
    "<li>Optional provider summary files are compared exactly with observed reads and bases; counts from secondary file versions are summary-derived.</li>",
    "<li>Content correctness beyond format and count agreement is not verified. MD5 checksums of each input are recorded in sample_manifest.csv and summary.json.</li></ul>")
  rp <- file.path(out, "inventory_report.html")
  writeLines(html_page("Omics16S - file inventory and integrity", sprintf("Configuration <code>%s</code>. Generated %s.", esc(basename(cfg$.path)), esc(format(Sys.time()))), body), rp); ctx$add_output(rp)

  ctx$add_metric("files_total", nrow(inv)); ctx$add_metric("fastq_files", unname(kinds[["fastq"]])); ctx$add_metric("samples", nrow(man))
  ctx$add_metric("read_pairs_total", sum(q$observed_pairs, na.rm = TRUE))
  ctx$add_metric("read_pairs_per_sample", list(min = min(q$observed_pairs, na.rm = TRUE), median = med, max = max(q$observed_pairs, na.rm = TRUE)))
  ctx$add_metric("integrity", list(ok = sum(integ$check_status == "ok"), flag = sum(integ$check_status == "flag"), fail = sum(integ$check_status == "fail")))
  ctx$add_metric("max_read_length", max(man$max_read_length, na.rm = TRUE)); ctx$add_metric("quality_values_observed", qvals)
  ctx$add_metric("binned_quality_detected", length(qvals) <= 8); ctx$add_metric("samples_flagged", fails$sample_id)
  ctx$add_check("No pair failed the integrity check", complete)
  ctx$add_check("Sample IDs unique", !anyDuplicated(man$sample_id))
  ctx$add_check("Every manifest file has a checksum or checksums are disabled", !isTRUE(cfg$integrity$checksum) || !anyNA(c(man$r1_md5, man$r2_md5)))
  if (any(integ$check_status == "flag")) ctx$add_warning(paste("Pairs flagged (read-ID order, mate flag or malformed records):", paste(integ$sample_id[integ$check_status == "flag"], collapse = ", ")))
  if (!is.null(cfg$quality$binned_quality) && !all(qvals %in% cfg$quality$binned_quality))
    ctx$add_warning(paste("Observed quality values", paste(qvals, collapse = ","), "are not all in quality.binned_quality", paste(cfg$quality$binned_quality, collapse = ",")))
  if (is.null(cfg$quality$binned_quality) && length(qvals) <= 8)
    ctx$add_warning(paste("Quality values appear binned (", paste(qvals, collapse = ","), "); consider setting quality.binned_quality."))
})
