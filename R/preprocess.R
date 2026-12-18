# preprocess.R - primer removal and 3' read-through trimming with cutadapt.
#
# Pass 1 removes the 5'-anchored primers (forward on R1, reverse on R2) and keeps a pair only
# when both primers are found (--discard-untrimmed with the default --pair-filter=any).
# Pass 2 trims 3' read-through into the reverse complement of the opposite primer and the
# adapter, without discarding reads; reads from short inserts become shorter than the
# truncation length and are removed by filterAndTrim later.

revcomp <- function(s) as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))

sample_work_dir <- function(work, sample) file.path(work, safe_name(sample))

cutadapt_pass1_args <- function(cfg, r1, r2, d) {
  c("-g", paste0("^", cfg$amplicon$primer_forward), "-G", paste0("^", cfg$amplicon$primer_reverse),
    "-e", cfg$cutadapt$error_rate, "--discard-untrimmed", "--pair-filter=any", "-j", cfg$threads,
    "--json", file.path(d, "p1.json"), "-o", file.path(d, "p1_R1.fastq.gz"), "-p", file.path(d, "p1_R2.fastq.gz"), r1, r2)
}

cutadapt_pass2_args <- function(cfg, d) {
  c("-a", paste0("rc_reverse_primer=", revcomp(cfg$amplicon$primer_reverse)), "-a", paste0("adapter=", cfg$amplicon$adapter),
    "-A", paste0("rc_forward_primer=", revcomp(cfg$amplicon$primer_forward)), "-A", paste0("adapter=", cfg$amplicon$adapter),
    "-n", 2, "-O", cfg$cutadapt$min_overlap_3prime, "-e", cfg$cutadapt$error_rate, "-j", cfg$threads,
    "--json", file.path(d, "p2.json"), "-o", file.path(d, "p2_R1.fastq.gz"), "-p", file.path(d, "p2_R2.fastq.gz"),
    file.path(d, "p1_R1.fastq.gz"), file.path(d, "p1_R2.fastq.gz"))
}

cutadapt_version <- function(cfg) {
  v <- tryCatch(suppressWarnings(system2(cfg$cutadapt$executable, "--version", stdout = TRUE, stderr = FALSE)), error = function(e) character())
  if (!length(v) || !nzchar(v[1])) omics_abort(paste0("cutadapt not found or not runnable (cutadapt.executable = '", cfg$cutadapt$executable, "')."), "dependency")
  v[1]
}

# Run both cutadapt passes for every sample (checkpointed).
run_cutadapt_all <- function(ctx, work, manifest) {
  cfg <- ctx$cfg; ver <- cutadapt_version(cfg); ctx$cutadapt_used <- cfg$cutadapt$executable
  for (i in seq_len(nrow(manifest))) {
    s <- manifest$sample_id[i]; d <- sample_work_dir(work, s); dir.create(d, recursive = TRUE, showWarnings = FALSE)
    r1 <- manifest$r1_path[i]; r2 <- manifest$r2_path[i]; fi <- file.info(c(r1, r2))
    a1 <- cutadapt_pass1_args(cfg, r1, r2, d)
    run_task(ctx, work, "cutadapt_primers", s, "-", paste(c(ver, a1, fi$size, fi$mtime), collapse = "|"), cfg$cutadapt$executable, a1,
             file.path(d, c("p1_R1.fastq.gz", "p1_R2.fastq.gz", "p1.json")))
    a2 <- cutadapt_pass2_args(cfg, d)
    run_task(ctx, work, "cutadapt_3prime", s, "-", paste(c(ver, a2, md5_of(file.path(d, c("p1_R1.fastq.gz", "p1_R2.fastq.gz")))), collapse = "|"),
             cfg$cutadapt$executable, a2, file.path(d, c("p2_R1.fastq.gz", "p2_R2.fastq.gz", "p2.json")))
  }
  invisible(ver)
}

# Per-sample primer and 3'-trimming counts from the cutadapt JSON reports.
cutadapt_counts <- function(work, samples) {
  do.call(rbind, lapply(samples, function(s) {
    d <- sample_work_dir(work, s)
    j1 <- jsonlite::fromJSON(file.path(d, "p1.json")); j2 <- jsonlite::fromJSON(file.path(d, "p2.json"), simplifyVector = FALSE)
    tot <- function(a, nm) { for (x in a) if (identical(x$name, nm)) return(sum(vapply(x$three_prime_end$trimmed_lengths, function(t) sum(unlist(t$counts)), 1))); 0 }
    data.frame(sample_id = s, raw_pairs = j1$read_counts$input, r1_with_forward_primer = j1$read_counts$read1_with_adapter,
               r2_with_reverse_primer = j1$read_counts$read2_with_adapter, pairs_both_primers = j1$read_counts$output,
               r1_3prime_trimmed = j2$read_counts$read1_with_adapter, r2_3prime_trimmed = j2$read_counts$read2_with_adapter,
               r1_trimmed_rc_reverse_primer = tot(j2$adapters_read1, "rc_reverse_primer"), r1_trimmed_adapter = tot(j2$adapters_read1, "adapter"),
               r2_trimmed_rc_forward_primer = tot(j2$adapters_read2, "rc_forward_primer"), r2_trimmed_adapter = tot(j2$adapters_read2, "adapter"),
               stringsAsFactors = FALSE)
  }))
}
