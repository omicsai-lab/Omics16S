#!/usr/bin/env Rscript
# worker.R - runs one DADA2 task in its own process so the calling module can measure its
# runtime and peak memory. Called by modules 03 and 04; not normally run by hand.
#   Rscript scripts/worker.R --task=TASK --config=FILE --work=DIR [--sample=ID] [--variant=ID] [--direction=R1|R2]
# Tasks: lenstats, filter, filter_all, learnerr, denoise, pool, taxonomy, shortid.
local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
        options(omics16s.root = normalizePath(file.path(dirname(f), ".."))) })
source(file.path(getOption("omics16s.root"), "scripts", "bootstrap.R"))
status <- tryCatch({
  cli <- parse_cli(commandArgs(trailingOnly = TRUE), character(), c("task", "config", "work", "sample", "variant", "direction"))
  o <- cli$options
  if (is.null(o$task) || is.null(o$config) || is.null(o$work)) omics_abort("worker.R needs --task, --config and --work", "usage")
  suppressPackageStartupMessages({ library(dada2); library(ShortRead); library(Biostrings) })
  cfg <- load_config(o$config); set.seed(cfg$seed)
  v <- if (!is.null(o$variant)) get_variant(cfg, o$variant) else NULL
  switch(o$task,
         lenstats = task_lenstats(cfg, o$work, o$sample),
         filter = task_filter(cfg, o$work, o$sample, v),
         filter_all = task_filter_all(cfg, o$work, v),
         learnerr = task_learnerr(cfg, o$work, o$direction, v),
         denoise = task_denoise(cfg, o$work, o$sample, v),
         pool = task_pool(cfg, o$work, v),
         taxonomy = task_taxonomy(cfg, o$work, v),
         shortid = task_shortid(cfg, o$work, v),
         omics_abort(paste("Unknown task:", o$task), "usage"))
  0L
}, error = function(e) { message("worker error: ", conditionMessage(e)); EXIT_CODES[[condition_type(e)]] })
quit(save = "no", status = status)
