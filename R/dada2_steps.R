# dada2_steps.R - DADA2 task implementations executed by scripts/worker.R (one task per process).
# Work layout: <work>/samples.csv, <work>/<sample>/{p1,p2,filt_<variant>}_R{1,2}.fastq.gz and
# per-task .rds results; pooled results in <work>/.

# Processing variant: the final configuration ("final", from cfg$dada2) or a pilot configuration.
get_variant <- function(cfg, id) {
  if (identical(id, "final")) return(list(id = "final", short_products = "trim3", trunc_len = as.integer(cfg$dada2$trunc_len),
                                          trunc_q = as.integer(cfg$dada2$trunc_q), denoise = TRUE))
  for (v in cfg$pilot$configs) if (identical(v$id, id)) {
    v$trunc_len <- as.integer(v$trunc_len); v$trunc_q <- as.integer(v$trunc_q); v$denoise <- isTRUE(v$denoise)
    if (!v$short_products %in% c("trim3", "none")) omics_abort("pilot config short_products must be 'trim3' or 'none'.", "usage")
    return(v)
  }
  omics_abort(paste("Unknown processing variant:", id), "usage")
}

work_samples <- function(work) utils::read.csv(file.path(work, "samples.csv"), stringsAsFactors = FALSE)$sample_id
variant_inputs <- function(work, s, v) { d <- sample_work_dir(work, s); p <- if (v$short_products == "trim3") "p2" else "p1"
  file.path(d, paste0(p, c("_R1.fastq.gz", "_R2.fastq.gz"))) }
filtered_files <- function(work, s, id) file.path(sample_work_dir(work, s), paste0("filt_", id, c("_R1.fastq.gz", "_R2.fastq.gz")))
binned_q <- function(cfg) { b <- cfg$quality$binned_quality; if (is.null(b) || !length(b)) NULL else as.numeric(b) }

# Lengths after each cutadapt pass, short-insert classification, representative short-product
# sequences and expected-error distributions at the candidate truncation lengths (pilot).
task_lenstats <- function(cfg, work, s) {
  d <- sample_work_dir(work, s); L <- 1000L
  st <- lapply(c("p1_R1", "p1_R2", "p2_R1", "p2_R2"), function(f) ShortRead::FastqStreamer(file.path(d, paste0(f, ".fastq.gz")), 1e5))
  on.exit(lapply(st, close))
  n <- 0; p1len <- list(R1 = numeric(L), R2 = numeric(L)); p2len <- p1len
  short_len <- numeric(L); short_both <- 0; short_n <- 0; short_seq <- character()
  truncs <- sort(unique(unlist(lapply(cfg$pilot$configs, function(v) as.integer(v$trunc_len)))))
  brk <- c(as.numeric(cfg$pilot$ee_breaks), Inf)
  lev <- c(levels(cut(0, brk, right = TRUE, include.lowest = TRUE)), "shorter than truncation")
  ee_h <- list(); for (k in c("R1", "R2")) for (t in truncs) ee_h[[paste(k, t)]] <- numeric(length(lev))
  repeat {
    x <- lapply(st, ShortRead::yield); if (!length(x[[1]])) break
    stopifnot(length(unique(lengths(x))) == 1L)
    n <- n + length(x[[1]]); w <- lapply(x, Biostrings::width)
    tb <- function(v) tabulate(pmax(pmin(v, L), 1L), L)
    p1len$R1 <- p1len$R1 + tb(w[[1]]); p1len$R2 <- p1len$R2 + tb(w[[2]]); p2len$R1 <- p2len$R1 + tb(w[[3]]); p2len$R2 <- p2len$R2 + tb(w[[4]])
    sh <- w[[3]] < w[[1]]                                       # R1 was 3'-trimmed: insert shorter than the read
    short_n <- short_n + sum(sh); short_both <- short_both + sum(sh & w[[4]] < w[[2]])
    short_len <- short_len + tb(w[[3]][sh]); short_seq <- c(short_seq, as.character(ShortRead::sread(x[[3]])[sh]))
    for (k in c("R1", "R2")) {
      q <- Biostrings::quality(if (k == "R1") x[[3]] else x[[4]]); wq <- Biostrings::width(q)
      m <- methods::as(q, "matrix"); e <- 10^(-m / 10); e[is.na(e)] <- 0
      cs <- e %*% (outer(seq_len(ncol(e)), truncs, "<=") * 1)
      for (j in seq_along(truncs)) { t <- truncs[j]
        ee <- if (ncol(e) >= t) cs[, j] else rep(NA_real_, length(wq)); ee[wq < t] <- NA
        h <- table(cut(ee[!is.na(ee)], brk, right = TRUE, include.lowest = TRUE))
        ee_h[[paste(k, t)]] <- ee_h[[paste(k, t)]] + c(as.numeric(h), sum(is.na(ee))) }
    }
  }
  tab <- sort(table(short_seq), decreasing = TRUE)
  saveRDS(list(sample = s, pairs = n, p1len = p1len, p2len = p2len, short_n = short_n, short_both = short_both, short_len = short_len,
               short_top = utils::head(tab, 500), short_unique = length(tab), ee_hist = ee_h, ee_levels = lev), file.path(d, "lenstats.rds"))
}

filter_one <- function(cfg, inputs, outputs, v) {
  dada2::filterAndTrim(inputs[, 1], outputs[, 1], inputs[, 2], outputs[, 2], truncLen = v$trunc_len, maxN = cfg$dada2$max_n,
                       maxEE = as.numeric(cfg$dada2$max_ee), truncQ = v$trunc_q, rm.phix = TRUE, compress = TRUE,
                       multithread = cfg$threads, verbose = FALSE)
}

task_filter <- function(cfg, work, s, v) {
  r <- filter_one(cfg, matrix(variant_inputs(work, s, v), 1), matrix(filtered_files(work, s, v$id), 1), v)
  saveRDS(list(sample = s, variant = v$id, reads_in = r[1, 1], reads_out = r[1, 2]), file.path(sample_work_dir(work, s), paste0("filter_", v$id, ".rds")))
}

# All samples in one filterAndTrim call so that files are processed in parallel.
task_filter_all <- function(cfg, work, v) {
  ss <- work_samples(work)
  i <- t(vapply(ss, function(s) variant_inputs(work, s, v), c("", ""))); o <- t(vapply(ss, function(s) filtered_files(work, s, v$id), c("", "")))
  r <- filter_one(cfg, i, o, v)
  for (j in seq_along(ss)) saveRDS(list(sample = ss[j], variant = v$id, reads_in = r[j, 1], reads_out = r[j, 2]),
                                   file.path(sample_work_dir(work, ss[j]), paste0("filter_", v$id, ".rds")))
  saveRDS(r, file.path(work, paste0("filter_all_", v$id, ".rds")))
}

# Error models per read direction. With binned qualities the binned model is used for
# denoising and the default loess model is fitted for comparison only.
task_learnerr <- function(cfg, work, direction, v) {
  k <- if (direction == "R1") 1L else 2L
  files <- vapply(work_samples(work), function(s) filtered_files(work, s, v$id)[k], "")
  files <- files[file.exists(files) & file.info(files)$size > 100]
  if (!length(files)) stop("no filtered reads available for error learning")
  bq <- binned_q(cfg); out <- list(direction = direction, files = basename(files), binned_quality = bq)
  if (!is.null(bq)) { set.seed(cfg$seed)
    out$binned <- dada2::learnErrors(files, nbases = cfg$dada2$nbases_error, errorEstimationFunction = dada2::makeBinnedQualErrfun(bq),
                                     multithread = cfg$threads, randomize = TRUE, verbose = 0) }
  set.seed(cfg$seed)
  out$loess <- dada2::learnErrors(files, nbases = cfg$dada2$nbases_error, errorEstimationFunction = dada2::loessErrfun,
                                  multithread = cfg$threads, randomize = TRUE, verbose = 0)
  out$used <- if (!is.null(bq)) "binned" else "loess"
  saveRDS(out, file.path(work, paste0("err_", direction, ".rds")))
}

task_denoise <- function(cfg, work, s, v) {
  f <- filtered_files(work, s, v$id)
  eF <- readRDS(file.path(work, "err_R1.rds")); eR <- readRDS(file.path(work, "err_R2.rds"))
  errF <- eF[[eF$used]]; errR <- eR[[eR$used]]
  out <- list(sample = s, variant = v$id, input = 0, denoisedF = 0, denoisedR = 0, merged = 0,
              merged_df = data.frame(sequence = character(), abundance = integer()), overlap = NULL, rejects = NULL)
  if (all(file.exists(f)) && all(file.info(f)$size > 100)) {
    dF <- dada2::derepFastq(f[1]); dR <- dada2::derepFastq(f[2])
    aF <- dada2::dada(dF, err = errF, multithread = cfg$threads, verbose = 0); aR <- dada2::dada(dR, err = errR, multithread = cfg$threads, verbose = 0)
    mg <- dada2::mergePairs(aF, dF, aR, dR, minOverlap = cfg$dada2$min_overlap, maxMismatch = cfg$dada2$max_mismatch, returnRejects = TRUE)
    ov <- mg$nmatch + mg$nmismatch + mg$nindel; acc <- mg[mg$accept, ]
    out$input <- sum(dF$uniques); out$denoisedF <- sum(dada2::getUniques(aF)); out$denoisedR <- sum(dada2::getUniques(aR))
    out$merged <- sum(acc$abundance); out$merged_df <- acc[, c("sequence", "abundance")]
    if (nrow(acc)) out$overlap <- stats::aggregate(abundance ~ overlap, data.frame(overlap = ov[mg$accept], abundance = acc$abundance), sum)
    rj <- mg[!mg$accept, ]; rov <- rj$nmatch + rj$nmismatch + rj$nindel
    out$rejects <- c(insufficient_overlap = sum(rj$abundance[rov < cfg$dada2$min_overlap]), mismatch_or_indel = sum(rj$abundance[rov >= cfg$dada2$min_overlap]))
  }
  saveRDS(out, file.path(sample_work_dir(work, s), paste0("denoise_", v$id, ".rds")))
}

task_pool <- function(cfg, work, v) {
  ss <- work_samples(work)
  dl <- lapply(ss, function(s) readRDS(file.path(sample_work_dir(work, s), paste0("denoise_", v$id, ".rds")))); names(dl) <- ss
  keep <- vapply(dl, function(x) nrow(x$merged_df) > 0, TRUE)
  if (!any(keep)) stop("no merged reads in any sample")
  st <- dada2::makeSequenceTable(lapply(dl[keep], function(x) x$merged_df))
  nc <- dada2::removeBimeraDenovo(st, method = cfg$dada2$chimera_method, multithread = cfg$threads, verbose = FALSE)
  saveRDS(list(variant = v$id, seqtab = st, nochim = nc), file.path(work, paste0("pool_", v$id, ".rds")))
}

task_taxonomy <- function(cfg, work, v) {
  nc <- readRDS(file.path(work, paste0("pool_", v$id, ".rds")))$nochim
  set.seed(cfg$seed)
  tx <- dada2::assignTaxonomy(colnames(nc), cfg$taxonomy$reference, minBoot = cfg$taxonomy$min_boot, outputBootstraps = TRUE,
                              taxLevels = cfg$taxonomy$ranks, multithread = cfg$threads, verbose = FALSE)
  saveRDS(list(variant = v$id, tax = tx$tax, boot = tx$boot, reference = basename(cfg$taxonomy$reference),
               md5 = unname(tools::md5sum(cfg$taxonomy$reference))), file.path(work, paste0("taxonomy_", v$id, ".rds")))
}

# Representative short-product sequences and merged ASVs outside the expected length window,
# classified against the configured reference (pilot).
task_shortid <- function(cfg, work, v) {
  ss <- work_samples(work)
  ls <- lapply(ss, function(s) readRDS(file.path(sample_work_dir(work, s), "lenstats.rds")))
  all <- do.call(rbind, lapply(ls, function(x) if (length(x$short_top)) data.frame(sample = x$sample, seq = names(x$short_top), n = as.numeric(x$short_top))))
  top <- data.frame(seq = character(), n = numeric(), n_samples = integer()); short_total <- 0
  if (!is.null(all) && nrow(all)) {
    tot <- stats::aggregate(n ~ seq, all, sum); tot <- tot[order(-tot$n), ]; short_total <- sum(tot$n); top <- utils::head(tot, 25)
    top$n_samples <- vapply(top$seq, function(s) length(unique(all$sample[all$seq == s])), 1L)
  }
  pool <- readRDS(file.path(work, paste0("pool_", v$id, ".rds")))$nochim
  len <- nchar(colnames(pool)); ab <- colSums(pool); el <- as.integer(cfg$amplicon$expected_length)
  oow <- colnames(pool)[len < el[1] | len > el[2]]; oow <- utils::head(oow[order(-ab[oow])], 25)
  seqs <- unique(c(top$seq, oow)); tx <- NULL
  if (length(seqs)) { set.seed(cfg$seed)
    tx <- dada2::assignTaxonomy(seqs, cfg$taxonomy$reference, minBoot = cfg$taxonomy$min_boot, outputBootstraps = TRUE,
                                taxLevels = cfg$taxonomy$ranks, multithread = cfg$threads, verbose = FALSE) }
  saveRDS(list(short_top = top, short_total = short_total, oow = data.frame(seq = oow, length = nchar(oow), abundance = unname(ab[oow])),
               tax = tx$tax, boot = tx$boot), file.path(work, "shortid.rds"))
}
