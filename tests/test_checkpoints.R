#!/usr/bin/env Rscript
# test_checkpoints.R - integration test of resume, --overwrite, --force and checkpoint
# invalidation. Works on a temporary copy of the repository with freshly generated synthetic
# data, so the checkout itself is never modified. Needs cutadapt (PATH or OMICS16S_CUTADAPT)
# and the R packages of modules 01-06. Runtime: a few minutes.
#   Rscript tests/test_checkpoints.R
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))
SRC <- getOption("omics16s.root")
W <- file.path(tempfile("omics16s_ckpt_")); dir.create(W)
for (d in c("R", "scripts", "examples/synthetic")) dir.create(file.path(W, d), recursive = TRUE)
file.copy(list.files(file.path(SRC, "R"), full.names = TRUE), file.path(W, "R"))
file.copy(list.files(file.path(SRC, "scripts"), full.names = TRUE), file.path(W, "scripts"))
file.copy(file.path(SRC, "examples/synthetic", c("make_synthetic_data.R", "config_example.json")), file.path(W, "examples/synthetic"))
# Child processes use this session's libraries; the copy has no renv library of its own.
Sys.setenv(RENV_ACTIVATE_PROJECT = "FALSE", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
rs <- file.path(R.home("bin"), "Rscript"); EX <- file.path(W, "examples/synthetic"); RES <- file.path(EX, "output/results")
sh <- function(script, args) suppressWarnings(system2(rs, c(file.path(W, script), args), stdout = FALSE, stderr = FALSE))
cfg_file <- function(name, edit = identity) { x <- jsonlite::read_json(file.path(EX, "config_example.json")); x <- edit(x)
  p <- file.path(EX, name); jsonlite::write_json(x, p, auto_unbox = TRUE, null = "null", pretty = TRUE); p }
run <- function(m, cfg, ...) sh(file.path("scripts", paste0(m, ".R")), c(paste0("--config=", cfg), ...))
summ <- function(m) jsonlite::read_json(file.path(RES, m, "summary.json"))
executed <- function(m) { r <- summ(m)$resources; if (!length(r)) return(table(character())); table(vapply(r, `[[`, "", "step")) }
n_exec <- function(m, step = NULL) { e <- executed(m); if (is.null(step)) sum(e) else if (step %in% names(e)) e[[step]] else 0L }
computed01 <- function() sum(utils::read.csv(file.path(RES, "01_inventory_qc", "integrity_results.csv"))$result_source == "computed")
out <- data.frame(scenario = character(), expectation = character(), observed = character(), pass = logical())
chk <- function(scn, what, obs, ok) { out[nrow(out) + 1L, ] <<- list(scn, what, paste(obs, collapse = " "), isTRUE(ok)); cat(sprintf("%-4s %s: %s [%s]\n", if (isTRUE(ok)) "PASS" else "FAIL", scn, what, paste(obs, collapse = " "))) }
chain <- c("01_inventory_qc", "02_quality_assessment", "04_dada2_asv", "05_taxonomy_genus", "06_tmm_cpm")

sh("examples/synthetic/make_synthetic_data.R", character())
base <- cfg_file("ckpt.local.json", function(x) { x$taxonomy$reference_md5 <- NULL; x })
for (m in chain) stopifnot(run(m, base) == 0L)
ga <- function() unname(tools::md5sum(file.path(RES, "05_taxonomy_genus", "Genus_Abundance.csv")))
ga0 <- ga(); n_samples <- 6L

# 1. existing results are protected; --overwrite resumes from checkpoints
s_before <- unname(tools::md5sum(file.path(RES, "04_dada2_asv", "summary.json")))
chk("resume", "rerun without --overwrite exits 2", run("04_dada2_asv", base), run("04_dada2_asv", base) == 2L)
chk("resume", "refused rerun leaves the earlier results and summary.json untouched", summ("04_dada2_asv")$status,
    identical(unname(tools::md5sum(file.path(RES, "04_dada2_asv", "summary.json"))), s_before))
run("04_dada2_asv", base, "--overwrite"); chk("resume", "--overwrite with nothing changed executes 0 tasks", n_exec("04_dada2_asv"), n_exec("04_dada2_asv") == 0L)
run("01_inventory_qc", base, "--overwrite"); chk("resume", "module 01 reuses its integrity cache", computed01(), computed01() == 0L)
run("05_taxonomy_genus", base, "--overwrite"); chk("resume", "unchanged Genus_Abundance.csv", ga(), ga() == ga0)

# 2. --force recomputes everything
run("04_dada2_asv", base, "--force"); e <- executed("04_dada2_asv")
chk("force", "--force re-executes every 04 task (2 cutadapt per sample + filter_all + 2 learnerr + denoise per sample + pool)", sum(e), sum(e) == 3L * n_samples + 4L)
run("01_inventory_qc", base, "--force"); chk("force", "--force rechecks every pair in 01", computed01(), computed01() == n_samples)

# 3. analytical parameter change: cutadapt steps reused, DADA2 steps recomputed
p2 <- cfg_file("ckpt_param.local.json", function(x) { x$taxonomy$reference_md5 <- NULL; x$dada2$max_ee <- c(2, 3); x })
run("04_dada2_asv", p2, "--overwrite"); e <- executed("04_dada2_asv")
chk("parameter", "dada2.max_ee change: cutadapt cached, filter/learnerr/denoise/pool rerun",
    paste(names(e), e), !any(grepl("cutadapt", names(e))) && n_exec("04_dada2_asv", "denoise") == n_samples && n_exec("04_dada2_asv", "filter_all") == 1L)
p3 <- cfg_file("ckpt_primer.local.json", function(x) { x$taxonomy$reference_md5 <- NULL; x$cutadapt$error_rate <- 0.12; x })
run("04_dada2_asv", p3, "--overwrite")
chk("parameter", "cutadapt.error_rate change reruns primer removal for every sample", n_exec("04_dada2_asv", "cutadapt_primers"), n_exec("04_dada2_asv", "cutadapt_primers") == n_samples)
run("04_dada2_asv", base, "--overwrite"); run("05_taxonomy_genus", base, "--overwrite")
chk("parameter", "returning to the original configuration reproduces the original table", ga(), ga() == ga0)

# 4. reference database change (same path, new content)
ref <- file.path(EX, "data", "toy_reference.fa"); ref_orig <- readLines(ref)
run("05_taxonomy_genus", base, "--overwrite"); chk("reference", "unchanged reference: taxonomy cached", n_exec("05_taxonomy_genus"), n_exec("05_taxonomy_genus") == 0L)
writeLines(c(ref_orig, ">Bacteria;Extra;Extra;Extra;Extra;Extragenus;", paste(rep("ACGT", 100), collapse = "")), ref)
run("05_taxonomy_genus", base, "--overwrite"); chk("reference", "modified reference: taxonomy re-executed", n_exec("05_taxonomy_genus", "taxonomy"), n_exec("05_taxonomy_genus", "taxonomy") == 1L)
pin <- cfg_file("ckpt_pin.local.json")   # reference_md5 pinned to the original file
chk("reference", "pinned reference_md5 that no longer matches exits 3", run("05_taxonomy_genus", pin, "--overwrite"), run("05_taxonomy_genus", pin, "--overwrite") == 3L)
writeLines(ref_orig, ref)

# 5. input FASTQ change (one sample loses its last read pair)
fq <- file.path(EX, "data", "fastq", c("SYN04_S4_L001_R1_001.fastq.gz", "SYN04_S4_L001_R2_001.fastq.gz"))
for (f in fq) { x <- readLines(gzfile(f)); con <- gzfile(f, "w"); writeLines(utils::head(x, -4L), con); close(con) }
run("01_inventory_qc", base, "--overwrite")
chk("input", "module 01 rechecks only the changed pair", computed01(), computed01() == 1L)
chk("input", "module 01 records the new read count", utils::read.csv(file.path(RES, "01_inventory_qc", "sample_manifest.csv"))$read_pairs[4], utils::read.csv(file.path(RES, "01_inventory_qc", "sample_manifest.csv"))$read_pairs[4] == 2999)
run("04_dada2_asv", base, "--overwrite"); e <- executed("04_dada2_asv")
chk("input", "changed sample re-trimmed; pooled DADA2 steps rerun", paste(names(e), e),
    n_exec("04_dada2_asv", "cutadapt_primers") == 1L && n_exec("04_dada2_asv", "filter_all") == 1L && n_exec("04_dada2_asv", "pool") == 1L)
chk("input", "module 04 still validates", summ("04_dada2_asv")$status, summ("04_dada2_asv")$status == "success")

# 6. code change in the analysis library
cat("\n# local modification\n", file = file.path(W, "R", "dada2_steps.R"), append = TRUE)
run("04_dada2_asv", base, "--overwrite"); e <- executed("04_dada2_asv")
chk("code", "R/dada2_steps.R change: DADA2 tasks rerun, cutadapt (external tool, unchanged arguments) cached",
    paste(names(e), e), !any(grepl("cutadapt", names(e))) && n_exec("04_dada2_asv", "denoise") == n_samples)
cat("\n# local modification\n", file = file.path(W, "R", "inventory.R"), append = TRUE)
run("01_inventory_qc", base, "--overwrite"); chk("code", "R/inventory.R change: module 01 rechecks every pair", computed01(), computed01() == n_samples)

unlink(W, recursive = TRUE)
cat(sprintf("\n%d passed, %d failed\n", sum(out$pass), sum(!out$pass)))
quit(save = "no", status = if (all(out$pass)) 0L else 1L)
