#!/usr/bin/env Rscript
# make_synthetic_data.R - writes a small, deterministic, entirely synthetic paired-end 16S
# amplicon data set for testing Omics16S end to end. No real sequencing data are used:
# template "16S" sequences are random, genera are fictional, and the taxonomy reference is a
# toy DADA2-formatted training set built from the same random templates.
#
#   Rscript examples/synthetic/make_synthetic_data.R [OUTPUT_DIR]   (default: examples/synthetic/data)
#
# Contents: 6 samples (two from the same specimen), 2 x 301 bp reads with binned quality
# values (Q2/12/24/40), V3-V4-style primers at the read starts, short products with adapter
# read-through (248 bp between primers), primerless reads, chimeras, mitochondrial,
# chloroplast and eukaryotic templates, templates absent from the reference, a genus name used
# under two lineages, provider-style summary files and a second "trimmed" file version.

args <- commandArgs(trailingOnly = TRUE)
here <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); dirname(normalizePath(f)) })
out <- if (length(args)) args[1] else file.path(here, "data")
dir.create(file.path(out, "fastq"), recursive = TRUE, showWarnings = FALSE)
set.seed(20261217)

FWD <- "CCTACGGGNGGCWGCAG"; REV <- "GACTACHVGGGTATCTAATCC"; ADAPTER <- "CTGTCTCTTATACACATCT"; READ_LEN <- 301L
IUPAC <- list(A = "A", C = "C", G = "G", T = "T", N = c("A", "C", "G", "T"), W = c("A", "T"), H = c("A", "C", "T"), V = c("A", "C", "G"))
comp <- c(A = "T", C = "G", G = "C", T = "A", N = "N")
rc <- function(s) paste(rev(comp[strsplit(s, "")[[1]]]), collapse = "")
rand_seq <- function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
realize <- function(p) paste(vapply(strsplit(p, "")[[1]], function(b) sample(IUPAC[[b]], 1), ""), collapse = "")
mutate <- function(s, rate) { x <- strsplit(s, "")[[1]]; i <- which(stats::runif(length(x)) < rate)
  for (j in i) x[j] <- sample(setdiff(c("A", "C", "G", "T"), x[j]), 1); paste(x, collapse = "") }

# ---- templates (sequence between the primers) and fictional lineages
tmpl <- data.frame(id = character(), lineage = character(), in_reference = logical(), stringsAsFactors = FALSE); seqs <- character()
add <- function(id, lineage, len, in_ref = TRUE) { tmpl[nrow(tmpl) + 1L, ] <<- list(id, lineage, in_ref); seqs[id] <<- rand_seq(len) }
B <- function(p, c, o, f, g) paste("Bacteria", p, c, o, f, g, sep = ";")
add("t01", B("Synthetobacteria", "Synthobacteria", "Synthales", "Synthaceae", "Alphagenus"), 405)
add("t02", B("Synthetobacteria", "Synthobacteria", "Synthales", "Synthaceae", "Betagenus"), 410)
add("t03", B("Synthetobacteria", "Synthobacteria", "Fictales", "Fictaceae", "Gammagenus"), 402)
add("t04", B("Imaginota", "Imaginia", "Imaginales", "Imaginaceae", "Deltagenus"), 415)
add("t05", B("Imaginota", "Imaginia", "Imaginales", "Imaginaceae", "Epsilongenus"), 420)
add("t06", B("Imaginota", "Imaginia", "Modelales", "Modelaceae", "Zetagenus"), 408)
add("t07", B("Imaginota", "Imaginia", "Modelales", "Modelaceae", "Sharedgenus"), 412)        # same genus name ...
add("t08", B("Synthetobacteria", "Synthobacteria", "Fictales", "Simulaceae", "Sharedgenus"), 404)  # ... under another family
add("t09", B("Mockeota", "Mockia", "Mockales", "Mockaceae", NA), 418)                       # assigned only to family
add("t10", B("Mockeota", "Mockia", "Mockales", "Mitochondria", "Mitogenus"), 395)           # excluded: family Mitochondria
add("t11", B("Mockeota", "Plastidia", "Chloroplast", "Plastidaceae", "Plastigenus"), 400)    # excluded: order Chloroplast
add("t12", paste("Eukaryota", "Eukaryota_p", "Eukaryota_c", "Eukaryota_o", "Eukaryota_f", "Eukaryota_g", sep = ";"), 425)
add("t13", "novel", 409, in_ref = FALSE)                                                     # absent from the reference
add("t14", B("Synthetobacteria", "Synthobacteria", "Synthales", "Synthaceae", "Etagenus"), 430)
short_tmpl <- rand_seq(248)                                                                  # short product, 248 bp between primers

# ---- toy taxonomy reference (DADA2 training format: >Kingdom;Phylum;Class;Order;Family;Genus;)
ref <- character()
for (j in which(tmpl$in_reference)) {
  lin <- strsplit(tmpl$lineage[j], ";")[[1]]; lin <- lin[!is.na(lin) & lin != "NA"]
  hdr <- paste0(">", paste(lin, collapse = ";"), ";")
  for (v in 1:8) ref <- c(ref, hdr, mutate(seqs[[tmpl$id[j]]], if (v == 1) 0 else 0.01))
}
writeLines(ref, file.path(out, "toy_reference.fa"))

# ---- samples: two (SYN05A, SYN05B) are technical replicates of one specimen
samples <- data.frame(sample_id = c("SYN01", "SYN02", "SYN03", "SYN04", "SYN05A", "SYN05B"),
                      specimen_id = c("SPEC01", "SPEC02", "SPEC03", "SPEC04", "SPEC05", "SPEC05"),
                      pairs = c(4200L, 3600L, 5000L, 3000L, 4400L, 4100L), stringsAsFactors = FALSE)
base_w <- c(t01 = 30, t02 = 18, t03 = 12, t04 = 10, t05 = 8, t06 = 6, t07 = 4, t08 = 3, t09 = 3, t10 = 2, t11 = 1.5, t12 = 1.5, t13 = 1, t14 = 2)
spec_w <- lapply(1:5, function(i) { w <- base_w * stats::rgamma(length(base_w), 2, 2); w / sum(w) })
spec_w <- c(spec_w, spec_w[5]); names(spec_w) <- samples$sample_id

# ---- quality model: binned values, more low values towards the 3' end and on R2
qual_string <- function(n, mate) {
  pos <- seq_len(n) / n; low <- (if (mate == 1) 0.005 else 0.01) + (if (mate == 1) 0.03 else 0.08) * pos^3
  u <- stats::runif(n)
  ifelse(u < low * 0.01, 2L, ifelse(u < low * 0.3, 12L, ifelse(u < low, 24L, 40L)))
}
err_p <- c(`2` = 0.75, `12` = 0.06, `24` = 0.004, `40` = 0.0001)
sequence_read <- function(s, mate) {
  s <- substr(paste0(s, ADAPTER, strrep("G", READ_LEN)), 1, READ_LEN)
  q <- qual_string(READ_LEN, mate); x <- strsplit(s, "")[[1]]
  e <- stats::runif(READ_LEN) < err_p[as.character(q)]
  for (j in which(e)) x[j] <- sample(setdiff(c("A", "C", "G", "T"), x[j]), 1)
  x[q == 2L] <- "N"
  c(paste(x, collapse = ""), intToUtf8(q + 33L))
}

stats_txt <- function(reads, bases) sprintf("bases %.0f reads %d readLength %.4f\n", bases, reads, bases / reads)
for (i in seq_len(nrow(samples))) {
  s <- samples$sample_id[i]; n <- samples$pairs[i]; w <- spec_w[[s]]
  kind <- sample(c("amplicon", "short", "primerless", "chimera"), n, TRUE, prob = c(0.86, 0.07, 0.04, 0.03))
  r1 <- character(n); q1 <- character(n); r2 <- character(n); q2 <- character(n)
  for (k in seq_len(n)) {
    ins <- switch(kind[k],
      amplicon = seqs[[sample(names(w), 1, prob = w)]],
      short = short_tmpl,
      chimera = { p <- sample(names(w)[1:6], 2, prob = w[1:6]); a <- seqs[[p[1]]]; b <- seqs[[p[2]]]; cut <- sample(150:250, 1)
                  paste0(substr(a, 1, cut), substr(b, cut + 1, nchar(b))) },
      primerless = NA)
    if (is.na(ins)) { frag <- rand_seq(450); x <- sequence_read(frag, 1); y <- sequence_read(rc(frag), 2) }
    else { full <- paste0(realize(FWD), ins, rc(realize(REV))); x <- sequence_read(full, 1); y <- sequence_read(rc(full), 2) }
    r1[k] <- x[1]; q1[k] <- x[2]; r2[k] <- y[1]; q2[k] <- y[2]
  }
  ids <- sprintf("@SYNTH:1:FC0001:1:%d:%d:%d", 1101 + (seq_len(n) %/% 1000), 1000 + seq_len(n), 2000 + i)
  for (m in 1:2) for (ver in c("", "_trimmed")) {
    seqm <- if (m == 1) r1 else r2; qm <- if (m == 1) q1 else q2
    if (nzchar(ver)) { cut <- regexpr(substr(ADAPTER, 1, 13), seqm, fixed = TRUE)          # provider-style adapter trimming only
      keep <- ifelse(cut > 0, cut - 1L, nchar(seqm)); keep <- pmax(keep, 1L); seqm <- substr(seqm, 1, keep); qm <- substr(qm, 1, keep) }
    stem <- sprintf("%s_S%d_L001_R%d_001%s", s, i, m, ver)
    con <- gzfile(file.path(out, "fastq", paste0(stem, ".fastq.gz")), "w")
    writeLines(c(rbind(paste0(ids, " ", m, ":N:0:1"), seqm, "+", qm)), con); close(con)
    writeLines(stats_txt(n, sum(nchar(seqm))), file.path(out, "fastq", paste0(stem, "_stats.txt")), sep = "")
  }
}
utils::write.csv(samples[, c("sample_id", "specimen_id")], file.path(out, "sample_sheet.csv"), row.names = FALSE)

utils::write.csv(data.frame(template = tmpl$id, lineage = tmpl$lineage, in_reference = tmpl$in_reference, length = nchar(seqs[tmpl$id])),
                 file.path(out, "synthetic_truth.csv"), row.names = FALSE)
cat("Synthetic data written to", normalizePath(out), "\n")
cat("toy_reference.fa md5:", unname(tools::md5sum(file.path(out, "toy_reference.fa"))), "\n")
