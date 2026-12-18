# quality.R - per-sample sequencing quality accumulators (ShortRead/Biostrings): quality
# values per cycle, base composition, expected errors by truncation length, primers at the
# read start and adapter read-through positions.

QCHARS <- intToUtf8(33:74, multiple = TRUE)   # Phred+33, Q0..Q41

quality_settings <- function(cfg, read_length) {
  q <- cfg$quality
  grid <- sort(unique(c(seq(min(150L, read_length), read_length, by = 10L), read_length)))
  list(read_length = read_length, chunk = as.integer(q$chunk_size), trunc_grid = grid, ee_thresh = as.numeric(q$ee_thresholds),
       primers = c(R1 = cfg$amplicon$primer_forward, R2 = cfg$amplicon$primer_reverse),
       primer_window = as.integer(q$primer_window), primer_mm = as.integer(q$primer_max_mismatch),
       adapter_seed = substr(cfg$amplicon$adapter, 1, as.integer(q$adapter_seed_length)))
}

new_acc <- function(S) {
  L <- S$read_length
  list(n = 0, widths = numeric(L), qcyc = matrix(0, length(QCHARS), L, dimnames = list(QCHARS, NULL)),
       bcyc = matrix(0, 5, L, dimnames = list(c("A", "C", "G", "T", "N"), NULL)),
       ee_pass = matrix(0, length(S$trunc_grid), length(S$ee_thresh), dimnames = list(S$trunc_grid, paste0("EE<=", S$ee_thresh))),
       meanq_hist = numeric(42), any_n = 0, any_q2 = 0, primer = 0, adapter_pos = numeric(L))
}

chunk_stats <- function(fq, mate, acc, S) {
  sq <- ShortRead::sread(fq); qs <- Biostrings::quality(Biostrings::quality(fq)); n <- length(sq); w <- Biostrings::width(sq)
  acc$n <- acc$n + n
  acc$widths <- acc$widths + tabulate(w, nbins = S$read_length)
  ab <- ShortRead::alphabetByCycle(qs, alphabet = QCHARS); j <- seq_len(ncol(ab)); acc$qcyc[, j] <- acc$qcyc[, j] + ab
  bc <- ShortRead::alphabetByCycle(sq)[c("A", "C", "G", "T", "N"), , drop = FALSE]; j <- seq_len(ncol(bc)); acc$bcyc[, j] <- acc$bcyc[, j] + bc
  m <- methods::as(Biostrings::quality(fq), "matrix"); na <- is.na(m); m[na] <- 0
  e <- 10^(-m / 10); e[na] <- 0                                      # no error mass past the read end
  L <- ncol(m); tg <- S$trunc_grid; tgi <- tg[tg <= L]
  ee <- matrix(Inf, n, length(tg))
  if (length(tgi)) { eei <- e %*% (outer(seq_len(L), tgi, "<=") * 1); eei[outer(w, tgi, "<")] <- Inf; ee[, seq_along(tgi)] <- eei }
  for (k in seq_along(S$ee_thresh)) acc$ee_pass[, k] <- acc$ee_pass[, k] + colSums(ee <= S$ee_thresh[k])
  meanq <- rowSums(m) / w
  acc$meanq_hist <- acc$meanq_hist + tabulate(pmin(41L, floor(meanq)) + 1L, nbins = 42L)
  acc$any_n <- acc$any_n + sum(Biostrings::vcountPattern("N", sq) > 0)
  acc$any_q2 <- acc$any_q2 + sum(grepl("#", as.character(qs), fixed = TRUE))
  p <- Biostrings::DNAString(S$primers[[mate]])
  hit <- Biostrings::vcountPattern(p, Biostrings::subseq(sq, 1L, pmin(w, S$primer_window)), max.mismatch = S$primer_mm, fixed = FALSE) > 0
  acc$primer <- acc$primer + sum(hit)
  pos <- regexpr(S$adapter_seed, as.character(sq), fixed = TRUE)
  acc$adapter_pos <- acc$adapter_pos + tabulate(pos[pos > 0], nbins = S$read_length)
  list(acc = acc, hit = hit, adapter = pos > 0)
}

assess_pair <- function(f1, f2, S) {
  t0 <- Sys.time()
  s1 <- ShortRead::FastqStreamer(f1, S$chunk); on.exit(close(s1), add = TRUE)
  s2 <- ShortRead::FastqStreamer(f2, S$chunk); on.exit(close(s2), add = TRUE)
  a <- list(R1 = new_acc(S), R2 = new_acc(S))
  pair <- c(both_primers = 0, r1_only = 0, r2_only = 0, neither = 0, adapter_either = 0, adapter_both = 0, pairs = 0)
  repeat {
    x1 <- ShortRead::yield(s1); x2 <- ShortRead::yield(s2)
    if (!length(x1) && !length(x2)) break
    if (length(x1) != length(x2)) stop("mate chunk lengths differ")
    if (max(Biostrings::width(x1), Biostrings::width(x2)) > S$read_length) stop("read longer than ", S$read_length)
    r1 <- chunk_stats(x1, "R1", a$R1, S); a$R1 <- r1$acc
    r2 <- chunk_stats(x2, "R2", a$R2, S); a$R2 <- r2$acc
    pair <- pair + c(sum(r1$hit & r2$hit), sum(r1$hit & !r2$hit), sum(!r1$hit & r2$hit), sum(!r1$hit & !r2$hit),
                     sum(r1$adapter | r2$adapter), sum(r1$adapter & r2$adapter), length(x1))
  }
  list(mates = a, pair = pair, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# Primer and adapter status from the first n reads of a secondary (e.g. provider-trimmed) file.
probe_file <- function(f, mate, n, S) {
  if (!file.exists(f)) return(c(reads = NA, primer = NA, adapter = NA, mean_len = NA))
  s <- ShortRead::FastqStreamer(f, n); on.exit(close(s)); fq <- ShortRead::yield(s); sq <- ShortRead::sread(fq)
  if (!length(sq)) return(c(reads = 0, primer = NA, adapter = NA, mean_len = NA))
  p <- Biostrings::DNAString(S$primers[[mate]])
  hit <- Biostrings::vcountPattern(p, Biostrings::subseq(sq, 1L, pmin(Biostrings::width(sq), S$primer_window)), max.mismatch = S$primer_mm, fixed = FALSE) > 0
  c(reads = length(sq), primer = mean(hit), adapter = mean(regexpr(S$adapter_seed, as.character(sq), fixed = TRUE) > 0), mean_len = mean(Biostrings::width(sq)))
}
