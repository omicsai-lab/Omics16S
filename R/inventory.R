# inventory.R - FASTQ file discovery, name parsing, pairing, sample sheets, provider summary
# files and full-length integrity checks of paired FASTQ files (base R).

# Extract named capture groups (PCRE) from x; missing groups give "".
regex_groups <- function(x, pattern, groups) {
  m <- regexpr(pattern, x, perl = TRUE)
  st <- attr(m, "capture.start"); ln <- attr(m, "capture.length"); nm <- attr(m, "capture.names")
  out <- lapply(groups, function(g) {
    j <- match(g, nm)
    if (is.na(j)) return(rep("", length(x)))
    v <- substring(x, st[, j], st[, j] + ln[, j] - 1L); v[m < 0 | st[, j] < 0] <- ""; v
  })
  names(out) <- groups
  list(matched = m > 0, groups = out)
}

FASTQ_EXT_RE <- "[.](fastq|fq)([.]gz)?$"

# Classify and parse file names (paths relative to the input folder).
parse_fastq_names <- function(rel, pattern, stats_suffix = NULL, primary_version = "raw") {
  if (!all(c("sample", "read") %in% regmatches(pattern, gregexpr("(?<=\\(\\?<)[A-Za-z_]+(?=>)", pattern, perl = TRUE))[[1]]))
    omics_abort("files.pattern must define named groups (?<sample>...) and (?<read>...)", "usage")
  base <- basename(rel)
  g <- regex_groups(base, pattern, c("sample", "read", "lane", "chunk", "version"))
  is_fq <- grepl(FASTQ_EXT_RE, base, ignore.case = TRUE)
  is_stats <- if (!is.null(stats_suffix) && nzchar(stats_suffix)) endsWith(base, stats_suffix) else rep(FALSE, length(base))
  kind <- ifelse(is_stats, "stats", ifelse(is_fq & g$matched, "fastq", ifelse(is_fq, "unparsed_fastq", "other")))
  kind[startsWith(base, "._") | base %in% c(".DS_Store", "Thumbs.db")] <- "system"
  fq <- kind == "fastq"
  read <- g$groups$read; read <- ifelse(read %in% c("1", "R1"), "R1", ifelse(read %in% c("2", "R2"), "R2", NA))
  kind[fq & is.na(read)] <- "unparsed_fastq"; fq <- kind == "fastq"
  ver <- sub("^[_.-]+", "", g$groups$version); ver[!nzchar(ver)] <- primary_version
  out <- data.frame(file = rel, dir = dirname(rel), filename = base, kind = kind,
                    sample = ifelse(fq, g$groups$sample, NA), read = ifelse(fq, read, NA),
                    lane = ifelse(fq, g$groups$lane, NA), chunk = ifelse(fq, g$groups$chunk, NA),
                    version = ifelse(fq, ver, NA), stringsAsFactors = FALSE)
  out$stem <- ifelse(fq, sub(FASTQ_EXT_RE, "", base, ignore.case = TRUE), ifelse(kind == "stats", substr(base, 1, nchar(base) - nchar(if (is.null(stats_suffix)) "" else stats_suffix)), NA))
  out$pair_key <- ifelse(fq, paste(out$dir, out$sample, out$lane, out$chunk, out$version, sep = "|"), NA)
  out
}

# One row per pairing group with status paired / missing mate / duplicate mate.
make_pairs <- function(fq) {
  if (!nrow(fq)) return(data.frame(sample = character(), lane = character(), chunk = character(), version = character(), dir = character(),
                                   status = character(), R1 = character(), R2 = character(), pair_key = character()))
  do.call(rbind, lapply(split(fq, fq$pair_key), function(d) {
    r1 <- d$file[d$read == "R1"]; r2 <- d$file[d$read == "R2"]
    status <- if (length(r1) > 1L || length(r2) > 1L) "duplicate mate" else if (!length(r1) || !length(r2)) "missing mate" else "paired"
    data.frame(sample = d$sample[1], lane = d$lane[1], chunk = d$chunk[1], version = d$version[1], dir = d$dir[1], status = status,
               R1 = paste(r1, collapse = " | "), R2 = paste(r2, collapse = " | "), pair_key = d$pair_key[1], stringsAsFactors = FALSE)
  }))
}

# Optional CSV sample sheet: sample_id (required), specimen_id, fastq_r1, fastq_r2 (optional).
read_sample_sheet <- function(path) {
  if (is.null(path)) return(NULL)
  if (!file.exists(path)) omics_abort(paste("sample_sheet not found:", path), "input")
  s <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (!"sample_id" %in% names(s)) omics_abort("The sample sheet must have a sample_id column.", "input")
  if (anyNA(s$sample_id) || anyDuplicated(s$sample_id)) omics_abort("sample_id values in the sample sheet must be present and unique.", "input")
  if (xor("fastq_r1" %in% names(s), "fastq_r2" %in% names(s))) omics_abort("Give both fastq_r1 and fastq_r2 columns, or neither.", "input")
  s
}

# Provider summary file with whitespace-separated key/value tokens: bases N reads N readLength X.
parse_stats_file <- function(path) {
  txt <- tryCatch(readLines(path, warn = FALSE), error = function(e) NA_character_)
  if (length(txt) == 1L && is.na(txt)) return(list(ok = FALSE, note = "unreadable"))
  tok <- strsplit(trimws(paste(txt, collapse = " ")), "[[:space:]]+")[[1]]
  want <- c("bases", "reads", "readLength")
  if (length(tok) %% 2L) return(list(ok = FALSE, note = "odd token count"))
  kv <- stats::setNames(tok[c(FALSE, TRUE)], tok[c(TRUE, FALSE)])
  val <- suppressWarnings(as.numeric(kv[want])); names(val) <- want
  miss <- want[is.na(val)]; extra <- setdiff(names(kv), want)
  list(ok = !length(miss), bases = val[["bases"]], reads = val[["reads"]], mean_length = val[["readLength"]],
       note = paste(c(if (length(miss)) paste("missing/non-numeric:", paste(miss, collapse = ",")),
                      if (length(extra)) paste("extra fields:", paste(extra, collapse = ","))), collapse = "; "))
}

gzip_test <- function(path) {
  if (!grepl("[.]gz$", path, ignore.case = TRUE)) return(list(ok = TRUE, msg = "not gzip"))
  out <- suppressWarnings(system2("gzip", c("-t", shQuote(path)), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status"); ok <- is.null(st) || st == 0L
  list(ok = ok, msg = if (ok) "ok" else paste(out, collapse = " "))
}

# Stream a FASTQ pair to EOF and check structure, alphabet, lengths, read-ID order and mate flags.
check_pair <- function(f1, f2, chunk_records = 100000L, max_records = Inf, gzip = TRUE, qual_sample = 10000L) {
  t0 <- Sys.time()
  res <- list(status = "fail", error = "", pairs = 0, id_mismatch = 0, mate_flag_mismatch = 0, bad_records = 0,
              len = list(R1 = numeric(), R2 = numeric()), bases = c(R1 = 0, R2 = 0), qual_chars = c(R1 = "", R2 = ""),
              gzip = c(R1 = "", R2 = ""), seconds = NA)
  warn <- character()
  body <- function() {
    c1 <- gzfile(f1, "rt"); on.exit(close(c1), add = TRUE)
    c2 <- gzfile(f2, "rt"); on.exit(close(c2), add = TRUE)
    lens <- list(R1 = numeric(1000), R2 = numeric(1000)); first <- TRUE
    repeat {
      n <- if (is.finite(max_records)) min(chunk_records, max_records - res$pairs) else chunk_records
      if (n <= 0) break
      a <- readLines(c1, n = 4L * n); b <- readLines(c2, n = 4L * n)
      if (!length(a) && !length(b)) break
      if (length(a) %% 4L || length(b) %% 4L) stop("truncated record at end of file (line count not a multiple of 4)")
      if (length(a) != length(b)) stop(sprintf("mate record counts differ after %d pairs", res$pairs))
      h <- seq.int(1L, length(a), 4L)
      for (k in c("R1", "R2")) {
        x <- if (k == "R1") a else b
        w <- nchar(x[h + 1L], type = "bytes"); q <- nchar(x[h + 3L], type = "bytes")
        bad <- !startsWith(x[h], "@") | !startsWith(x[h + 2L], "+") | w == 0L | w != q | grepl("[^ACGTNacgtn]", x[h + 1L])
        res$bad_records <<- res$bad_records + sum(bad)
        mw <- max(c(w, 1L)); if (mw > length(lens[[k]])) lens[[k]] <- c(lens[[k]], numeric(mw - length(lens[[k]])))
        lens[[k]] <- lens[[k]] + tabulate(pmax(w, 1L), nbins = length(lens[[k]]))
        res$bases[[k]] <<- res$bases[[k]] + sum(as.numeric(w))
        if (first) res$qual_chars[[k]] <<- paste(sort(unique(unlist(strsplit(x[h + 3L][seq_len(min(length(h), qual_sample))], "")))), collapse = "")
      }
      id1 <- sub("/[12]$", "", sub("[[:space:]].*$", "", a[h])); id2 <- sub("/[12]$", "", sub("[[:space:]].*$", "", b[h]))
      res$id_mismatch <<- res$id_mismatch + sum(id1 != id2)
      m1 <- substr(sub("^[^[:space:]]*[[:space:]]*", "", a[h]), 1, 1); m2 <- substr(sub("^[^[:space:]]*[[:space:]]*", "", b[h]), 1, 1)
      res$mate_flag_mismatch <<- res$mate_flag_mismatch + sum(!(m1 %in% c("1", "")) | !(m2 %in% c("2", "")))
      res$pairs <<- res$pairs + length(h); first <- FALSE
    }
    if (!res$pairs) stop("empty FASTQ")
    res$len <<- lapply(lens, function(v) { i <- which(v > 0); stats::setNames(v[i], i) })
  }
  ok <- tryCatch(withCallingHandlers(body(), warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
                 error = function(e) { res$error <<- conditionMessage(e); FALSE })
  if (!identical(ok, FALSE)) res$status <- "ok"
  if (gzip && is.infinite(max_records)) {
    g1 <- gzip_test(f1); g2 <- gzip_test(f2); res$gzip <- c(R1 = g1$msg, R2 = g2$msg)
    if (!g1$ok || !g2$ok) { res$status <- "fail"; res$error <- paste(c(res$error[nzchar(res$error)], "gzip -t failed"), collapse = "; ") }
  }
  if (length(warn)) { res$error <- paste(c(res$error[nzchar(res$error)], paste("warnings:", paste(unique(warn), collapse = " | "))), collapse = "; "); res$status <- "fail" }
  if (res$status == "ok" && (res$id_mismatch || res$bad_records || res$mate_flag_mismatch)) res$status <- "flag"
  res$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res
}

# Manifest consumed by downstream modules: one complete primary-version pair per sample.
read_manifest <- function(cfg) {
  f <- file.path(module_dir(cfg, "01_inventory_qc"), "sample_manifest.csv")
  if (!file.exists(f)) omics_abort(paste("Sample manifest not found:", f, "- run 01_inventory_qc first."), "input")
  m <- utils::read.csv(f, stringsAsFactors = FALSE, na.strings = "")
  if (!all(file.exists(m$r1_path), file.exists(m$r2_path))) omics_abort("FASTQ files listed in the sample manifest are missing.", "input")
  m
}
