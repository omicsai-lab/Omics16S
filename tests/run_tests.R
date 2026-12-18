#!/usr/bin/env Rscript
# run_tests.R - unit and interface tests for Omics16S (base R; no test framework needed).
#   Rscript tests/run_tests.R
# Tests needing optional packages (ShortRead, Biostrings, edgeR) are skipped when absent.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))
ROOT <- getOption("omics16s.root")
results <- data.frame(test = character(), status = character(), message = character(), stringsAsFactors = FALSE)
test <- function(name, code, needs = character()) {
  miss <- needs[!vapply(needs, requireNamespace, TRUE, quietly = TRUE)]
  if (length(miss)) { results[nrow(results) + 1L, ] <<- list(name, "SKIP", paste("needs", paste(miss, collapse = ", "))); return(invisible()) }
  r <- tryCatch({ force(code); list("PASS", "") }, error = function(e) list("FAIL", conditionMessage(e)))
  results[nrow(results) + 1L, ] <<- list(name, r[[1]], r[[2]])
}
expect <- function(cond, msg = deparse(substitute(cond))) if (!isTRUE(cond)) stop("expectation failed: ", msg)
expect_error_type <- function(expr, type) {
  e <- tryCatch({ expr; NULL }, error = function(e) e)
  if (is.null(e)) stop("expected an error of type ", type)
  if (!identical(condition_type(e), type)) stop("expected error type ", type, ", got ", condition_type(e), ": ", conditionMessage(e))
}
tmp <- tempfile("omics16s_tests_"); dir.create(tmp)
write_fastq <- function(path, ids, seqs, quals) { con <- gzfile(path, "w"); writeLines(c(rbind(ids, seqs, "+", quals)), con); close(con) }
write_json_cfg <- function(x, path) { jsonlite::write_json(x, path, auto_unbox = TRUE, null = "null"); path }

# ------------------------------------------------------------------ file names and pairing
test("parser: default pattern, lanes, chunks, versions and system files", {
  cfg <- config_defaults()
  f <- c("A_S1_L001_R1_001.fastq.gz", "A_S1_L001_R2_001.fastq.gz", "A_S1_L001_R1_001_trimmed.fastq.gz", "A_S1_L001_R2_001_trimmed.fastq.gz",
         "B-7V3_R1.fq.gz", "B-7V3_R2.fq.gz", "C_S3_L001_R1_001.fastq.gz", "notes.txt", ".DS_Store", "weird.fastq.gz", "A_S1_L001_R1_001_stats.txt")
  p <- parse_fastq_names(f, cfg$files$pattern, "_stats.txt", "raw")
  expect(identical(p$kind, c(rep("fastq", 7), "other", "system", "unparsed_fastq", "stats")))
  expect(identical(p$sample[1:7], c("A", "A", "A", "A", "B-7V3", "B-7V3", "C")))
  expect(identical(p$version[1:4], c("raw", "raw", "trimmed", "trimmed")))
  expect(identical(p$lane[1], "L001") && identical(p$chunk[1], "001") && identical(p$lane[5], ""))
  expect(identical(p$stem[11], p$stem[1]), "stats stem matches FASTQ stem")
  pr <- make_pairs(p[p$kind == "fastq", ])
  expect(nrow(pr) == 4L); expect(sum(pr$status == "paired") == 3L); expect(pr$status[pr$sample == "C"] == "missing mate")
})
test("parser: duplicate mates and pattern without required groups", {
  p <- parse_fastq_names(c("x/A_R1.fastq.gz", "x/A_R2.fastq.gz", "y/A_R1.fastq.gz", "x/A_R1.fq.gz"), config_defaults()$files$pattern)
  pr <- make_pairs(p); expect(pr$status[pr$dir == "x"] == "duplicate mate"); expect(pr$status[pr$dir == "y"] == "missing mate")
  expect_error_type(parse_fastq_names("a_R1.fastq", "^(?<id>.+)_R1"), "usage")
})
test("parser: user-defined pattern with custom read labels", {
  p <- parse_fastq_names(c("run1.sampleX.1.fq", "run1.sampleX.2.fq"), "^run1[.](?<sample>[^.]+)[.](?<read>[12])[.]fq$")
  expect(all(p$kind == "fastq") && identical(p$read, c("R1", "R2")) && all(make_pairs(p)$status == "paired"))
})

# ------------------------------------------------------------------ sample sheet and stats files
test("sample sheet: required and paired columns", {
  f <- file.path(tmp, "ss1.csv"); writeLines(c("sample_id,specimen_id", "A,S1", "B,S1"), f); s <- read_sample_sheet(f)
  expect(nrow(s) == 2L && identical(s$specimen_id, c("S1", "S1")))
  writeLines(c("sample_id,fastq_r1", "A,a.fq"), f); expect_error_type(read_sample_sheet(f), "input")
  writeLines(c("sample_id", "A", "A"), f); expect_error_type(read_sample_sheet(f), "input")
  writeLines(c("id", "A"), f); expect_error_type(read_sample_sheet(f), "input")
})
test("stats files: parse, missing fields and odd tokens", {
  f <- file.path(tmp, "s.txt"); writeLines("bases 3010 reads 10 readLength 301.0", f); s <- parse_stats_file(f)
  expect(s$ok && s$reads == 10 && s$bases == 3010)
  writeLines("bases 3010 reads", f); expect(!parse_stats_file(f)$ok)
  writeLines("bases 3010 reads x readLength 3", f); s <- parse_stats_file(f); expect(!s$ok && is.na(s$reads))
})

# ------------------------------------------------------------------ integrity check
test("check_pair: valid pair, length distribution and quality characters", {
  ids <- sprintf("@r%d", 1:5); s <- c("ACGTACGT", "ACGTNCGT", "ACGT", "ACGTACGT", "AC")
  q <- vapply(nchar(s), function(n) strrep("I", n), ""); q[2] <- "IIII#III"
  f1 <- file.path(tmp, "ok_R1.fastq.gz"); f2 <- file.path(tmp, "ok_R2.fastq.gz")
  write_fastq(f1, paste(ids, "1:N:0:1"), s, q); write_fastq(f2, paste(ids, "2:N:0:1"), s, q)
  r <- check_pair(f1, f2, chunk_records = 2L)
  expect(r$status == "ok" && r$pairs == 5 && r$bases[["R1"]] == sum(nchar(s)))
  expect(identical(as.numeric(r$len$R1[c("2", "4", "8")]), c(1, 1, 3))); expect(r$qual_chars[["R1"]] == "#I")
})
test("check_pair: ID order, mate flags, malformed records and truncation", {
  f1 <- file.path(tmp, "bad_R1.fastq.gz"); f2 <- file.path(tmp, "bad_R2.fastq.gz")
  write_fastq(f1, c("@a 1:N", "@b 1:N"), c("ACGT", "ACGT"), c("IIII", "IIII")); write_fastq(f2, c("@a 2:N", "@c 1:N"), c("ACGT", "ACXT"), c("IIII", "III"))
  r <- check_pair(f1, f2); expect(r$status == "flag" && r$id_mismatch == 1 && r$mate_flag_mismatch == 1 && r$bad_records == 1)
  con <- gzfile(f2, "w"); writeLines(c("@a 2:N", "ACGT", "+"), con); close(con)
  r <- check_pair(f1, f2); expect(r$status == "fail" && grepl("truncated", r$error))
  write_fastq(f2, "@a 2:N", "ACGT", "IIII"); r <- check_pair(f1, f2); expect(r$status == "fail" && grepl("differ", r$error))
})
test("check_pair: corrupt gzip is reported, not fatal", {
  f1 <- file.path(tmp, "gz_R1.fastq.gz"); f2 <- file.path(tmp, "gz_R2.fastq.gz")
  write_fastq(f1, "@a", "ACGT", "IIII"); write_fastq(f2, "@a", "ACGT", "IIII")
  b <- readBin(f2, "raw", file.info(f2)$size); writeBin(b[seq_len(length(b) - 6L)], f2)
  r <- check_pair(f1, f2); expect(r$status == "fail")
})

# ------------------------------------------------------------------ configuration and CLI
test("config: merge, comments, relative paths and replace-whole lists", {
  d <- file.path(tmp, "cfgdir"); dir.create(file.path(d, "in"), recursive = TRUE)
  p <- write_json_cfg(list(`_comment` = "x", input_dir = "in", output_dir = "out", dada2 = list(trunc_len = c(250, 200)),
                           taxonomy = list(exclude = list(Order = "Chloroplast"))), file.path(d, "c.json"))
  cfg <- load_config(p)
  expect(cfg$input_dir == normalizePath(file.path(d, "in")) && cfg$output_dir == file.path(normalizePath(d), "out"))
  expect(identical(as.integer(cfg$dada2$trunc_len), c(250L, 200L)) && cfg$dada2$max_n == 0)
  expect(identical(names(cfg$taxonomy$exclude), "Order")); expect(nchar(cfg$.md5) == 32L)
})
test("config: unknown keys, invalid JSON and missing inputs are typed errors", {
  d <- file.path(tmp, "cfgdir2"); dir.create(d)
  expect_error_type(load_config(write_json_cfg(list(input_dir = ".", bogus = 1), file.path(d, "a.json"))), "usage")
  writeLines("{ not json", file.path(d, "b.json")); expect_error_type(load_config(file.path(d, "b.json")), "usage")
  expect_error_type(load_config(write_json_cfg(list(input_dir = "nope"), file.path(d, "c.json"))), "input")
  expect_error_type(load_config(file.path(d, "missing.json")), "usage")
  expect_error_type(load_config(write_json_cfg(list(input_dir = ".", dada2 = list(trunc_len = 250)), file.path(d, "e.json"))), "usage")
})
test("cli: options, flags and unknown arguments", {
  x <- parse_cli(c("--config=a.json", "--overwrite"), "overwrite", "config")
  expect(x$options$config == "a.json" && "overwrite" %in% x$flags)
  expect_error_type(parse_cli("--nope=1", character(), "config"), "usage"); expect_error_type(parse_cli("--nope", character(), "config"), "usage")
})

# ------------------------------------------------------------------ runtime measurement
test("time parser: macOS (BSD) and Linux (GNU) formats", {
  bsd <- c("        1.52 real         1.20 user         0.10 sys", "  45678592  maximum resident set size", "         0  average shared memory size")
  r <- parse_time_output(bsd); expect(r$seconds == 1.52 && r$max_rss_bytes == 45678592)
  gnu <- c("\tCommand being timed: \"true\"", "\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03.5", "\tMaximum resident set size (kbytes): 2048")
  r <- parse_time_output(gnu); expect(abs(r$seconds - 3723.5) < 1e-9 && r$max_rss_bytes == 2048 * 1024)
  r <- parse_time_output(c("\tElapsed (wall clock) time (h:mm:ss or m:ss): 0:01.25")); expect(r$seconds == 1.25 && is.na(r$max_rss_bytes))
  r <- parse_time_output(character()); expect(is.na(r$seconds) && is.na(r$max_rss_bytes))
})
test("run_measured: exit status, log capture and timing on this system", {
  lf <- file.path(tmp, "m.log"); r <- run_measured("sh", c("-c", "echo hello; exit 3"), lf)
  expect(r$status == 3L && any(grepl("hello", readLines(lf))) && is.finite(r$seconds))
  if (r$memory_measured) expect(is.finite(r$max_rss_bytes) && r$max_rss_bytes > 0, "peak memory measured")
})
test("resource extrapolation: linear fit and median fallback", {
  rs <- data.frame(step = "denoise", unit = c("a", "b", "c", "x"), variant = "v", seconds = c(10, 20, 30, 5), max_rss_bytes = 1e9, status = "ok")
  e <- extrapolate_resources(rs, c(a = 100, b = 200, c = 300), c(100, 200, 300, 400))
  expect(abs(e$per_unit$estimated_minutes_all_samples - 100 / 60) < 1e-9 && nrow(e$once) == 1L)
  e2 <- extrapolate_resources(rs[1:2, ], c(a = 100, b = 200), c(1, 2, 3)); expect(abs(e2$per_unit$estimated_minutes_all_samples - 45 / 60) < 1e-9)
})

# ------------------------------------------------------------------ taxonomy and genus tables
mk_tax <- function() {
  t <- rbind(c("Bacteria", "P1", "C1", "O1", "F1", "G1"), c("Bacteria", "P1", "C1", "O1", "F1", "G1"), c("Bacteria", "P1", "C1", "O2", "F2", "G2"),
             c("Bacteria", "P2", "C2", "O3", "F3", "G2"), c("Bacteria", "P1", "C1", "O1", "F1", NA), c("Bacteria", "P3", "C3", "O4", "Mitochondria", "M"),
             c("Bacteria", "P4", "C4", "Chloroplast", "F5", "X"), c("Eukaryota", NA, NA, NA, NA, NA), c(NA, NA, NA, NA, NA, NA))
  colnames(t) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus"); rownames(t) <- paste0("s", 1:9); t }
test("taxonomy: QC classes", {
  cls <- classify_asv(mk_tax())
  expect(identical(unname(cls), c(rep("Bacteria", 5), "Mitochondria", "Chloroplast", "Eukaryota", "Kingdom unassigned")))
  expect_error_type(classify_asv(mk_tax(), exclude = list(Tribe = "x")), "usage")
})
test("taxonomy: genus aggregation by lineage with disambiguation", {
  tax <- mk_tax()[1:5, ]; cnt <- matrix(c(1, 2, 3, 4, 5, 10, 20, 30, 40, 50), 2, byrow = TRUE, dimnames = list(c("A", "B"), rownames(tax)))
  ag <- aggregate_genus(cnt, tax, colnames(tax))
  expect(identical(colnames(ag$counts), c("G1", "G2 (F2)", "G2 (F3)")) && ag$n_disambiguated == 2L)
  expect(identical(unname(ag$counts["A", ]), c(3, 3, 4)) && identical(ag$taxonomy$n_ASVs, c(2L, 1L, 1L)))
  ra <- genus_relative_abundance(ag$counts, rowSums(cnt))
  expect(isTRUE(all.equal(unname(rowSums(ra$pct) + ra$unclassified), c(100, 100))))
  expect(identical(colnames(ra$pct)[1], "G2 (F3)"), "columns ordered by mean abundance")
})
test("taxonomy: validation detects a corrupted table", {
  tax <- mk_tax()[1:5, ]; cnt <- matrix(c(1, 2, 3, 4, 5, 10, 20, 30, 40, 50), 2, byrow = TRUE, dimnames = list(c("A", "B"), rownames(tax)))
  ag <- aggregate_genus(cnt, tax, colnames(tax)); den <- rowSums(cnt); ra <- genus_relative_abundance(ag$counts, den)
  f <- file.path(tmp, "g.csv"); utils::write.csv(data.frame(Sample_ID = rownames(ra$pct), ra$pct, check.names = FALSE), f, row.names = FALSE)
  args <- list(f, c("A", "B"), ra$pct, ra$unclassified, ra$counts, cnt[, 1:4], den, tax[, "Genus"], c(A = "S1", B = "S1"))
  chk <- do.call(validate_genus_table, args); expect(all(unlist(chk)), paste(names(chk)[!unlist(chk)], collapse = "; "))
  args[[2]] <- c("A", "B", "C"); chk <- do.call(validate_genus_table, args); expect(!all(unlist(chk)))
})
test("TMM: CPM identity and validation checks", {
  set.seed(3); m <- matrix(stats::rpois(60, 50), 6, dimnames = list(paste0("S", 1:6), paste0("G", 1:10))); m[1, 1] <- 0
  r <- tmm_cpm(m); f <- file.path(tmp, "t.csv"); spec <- c("a", "b", "c", "d", "e", "e")
  utils::write.csv(data.frame(Sample_ID = rownames(m), Specimen_ID = spec, r$cpm, check.names = FALSE), f, row.names = FALSE)
  chk <- validate_tmm_table(f, m, rownames(m), spec, r$factors, colnames(m)); expect(all(unlist(chk)), paste(names(chk)[!unlist(chk)], collapse = "; "))
  chk <- validate_tmm_table(f, m, rownames(m), spec, r$factors, rev(colnames(m))); expect(!all(unlist(chk)))
}, needs = c("edgeR", "limma"))

# ------------------------------------------------------------------ quality accumulators
test("quality: per-cycle counts, EE pass, primer and adapter detection", {
  cfg <- config_defaults(); cfg$quality$chunk_size <- 2L; S <- quality_settings(cfg, 60L)
  pf <- "CCTACGGGAGGCAGCAG"; pr <- "GACTACAAGGGTATCTAATCC"; ad <- cfg$amplicon$adapter
  r1 <- c(substr(paste0(pf, strrep("ACGT", 20)), 1, 60), substr(paste0(pf, "ACGTACGTAC", ad, strrep("G", 40)), 1, 60), strrep("T", 60))
  r2 <- c(substr(paste0(pr, strrep("TGCA", 20)), 1, 60), substr(paste0(pr, strrep("TGCA", 20)), 1, 60), strrep("A", 60))
  q <- c(strrep("I", 60), paste0(strrep("I", 30), strrep("-", 30)), strrep("#", 60))
  f1 <- file.path(tmp, "q_R1.fastq.gz"); f2 <- file.path(tmp, "q_R2.fastq.gz")
  write_fastq(f1, sprintf("@r%d", 1:3), r1, q); write_fastq(f2, sprintf("@r%d", 1:3), r2, q)
  a <- assess_pair(f1, f2, S)
  expect(a$pair[["pairs"]] == 3 && a$pair[["both_primers"]] == 2 && a$pair[["neither"]] == 1)
  expect(a$mates$R1$adapter_pos[28] == 1 && sum(a$mates$R1$adapter_pos) == 1)
  expect(sum(a$mates$R1$qcyc) == 180 && a$mates$R1$qcyc["#", 1] == 1)
  expect(identical(rownames(a$mates$R1$ee_pass), "60"), "truncation grid limited to the read length")
  expect(a$mates$R1$ee_pass["60", "EE<=1"] == 1 && a$mates$R1$ee_pass["60", "EE<=2"] == 2, "30 x Q12 gives EE 1.9")
}, needs = c("ShortRead", "Biostrings"))

# ------------------------------------------------------------------ module interface
rscript <- file.path(R.home("bin"), "Rscript")
run_mod <- function(module, args) suppressWarnings(system2(rscript, c(file.path(ROOT, "scripts", paste0(module, ".R")), args), stdout = FALSE, stderr = FALSE))
test("modules: help, usage errors and exit codes", {
  expect(run_mod("01_inventory_qc", "--help") == 0L)
  expect(run_mod("01_inventory_qc", "--bogus") == EXIT_CODES[["usage"]])
  expect(run_mod("01_inventory_qc", "--config=/nonexistent/c.json") == EXIT_CODES[["usage"]])
})
test("modules: summary.json on input error and upstream dependency", {
  d <- file.path(tmp, "modrun"); dir.create(file.path(d, "in"), recursive = TRUE)
  cf <- write_json_cfg(list(input_dir = "in", output_dir = "res", work_dir = "work"), file.path(d, "c.json"))
  expect(run_mod("01_inventory_qc", paste0("--config=", cf)) == EXIT_CODES[["input"]])
  s <- jsonlite::read_json(file.path(d, "res", "01_inventory_qc", "summary.json"))
  expect(s$status == "failed" && s$exit_code == EXIT_CODES[["input"]] && length(s$errors) == 1L && s$errors[[1]]$type == "input")
  expect(all(c("schema_version", "module", "started_at", "finished_at", "config", "parameters", "inputs", "outputs", "metrics", "validation",
               "warnings", "errors", "resources", "software", "system") %in% names(s)))
  expect(run_mod("05_taxonomy_genus", paste0("--config=", cf)) == EXIT_CODES[["input"]])
  s0 <- unname(tools::md5sum(file.path(d, "res", "01_inventory_qc", "summary.json")))
  expect(run_mod("01_inventory_qc", paste0("--config=", cf)) == EXIT_CODES[["usage"]], "existing output needs --overwrite")
  expect(identical(unname(tools::md5sum(file.path(d, "res", "01_inventory_qc", "summary.json"))), s0), "refused run leaves the earlier summary untouched")
}, needs = "jsonlite")
test("summary schema file is valid JSON and lists required keys", {
  sc <- jsonlite::read_json(file.path(ROOT, "docs", "module_summary.schema.json"))
  expect(all(c("status", "exit_code", "validation", "outputs") %in% unlist(sc$required)))
}, needs = "jsonlite")

# ------------------------------------------------------------------ report
unlink(tmp, recursive = TRUE)
for (i in seq_len(nrow(results))) cat(sprintf("%-4s %s%s\n", results$status[i], results$test[i], if (nzchar(results$message[i])) paste0("  -- ", results$message[i]) else ""))
cat(sprintf("\n%d passed, %d failed, %d skipped\n", sum(results$status == "PASS"), sum(results$status == "FAIL"), sum(results$status == "SKIP")))
quit(save = "no", status = if (any(results$status == "FAIL")) 1L else 0L)
