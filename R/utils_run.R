# utils_run.R - external commands with runtime and peak-memory measurement (macOS and Linux),
# task checkpoints and the single-task worker interface.

# Parse the output of /usr/bin/time. macOS (BSD) `time -l` reports "<sec> real" and
# "<bytes> maximum resident set size"; Linux (GNU) `time -v` reports "Elapsed (wall clock) time"
# and "Maximum resident set size (kbytes)".
parse_time_output <- function(lines) {
  seconds <- NA_real_; rss <- NA_real_
  bsd_real <- grep("^\\s*[0-9.]+ real", lines, value = TRUE)
  if (length(bsd_real)) seconds <- as.numeric(sub("^\\s*([0-9.]+) real.*$", "\\1", bsd_real[1]))
  bsd_rss <- grep("maximum resident set size", lines, value = TRUE)
  if (length(bsd_rss)) rss <- as.numeric(sub("^\\s*([0-9]+)\\s+maximum resident set size.*$", "\\1", bsd_rss[1]))
  gnu_wall <- grep("Elapsed \\(wall clock\\) time", lines, value = TRUE)
  if (length(gnu_wall)) {
    v <- trimws(sub("^.*\\):", "", gnu_wall[1])); p <- as.numeric(strsplit(v, ":", fixed = TRUE)[[1]])
    seconds <- sum(p * 60^rev(seq_along(p) - 1L))
  }
  gnu_rss <- grep("Maximum resident set size \\(kbytes\\)", lines, value = TRUE)
  if (length(gnu_rss)) rss <- 1024 * as.numeric(trimws(sub("^.*\\):", "", gnu_rss[1])))
  list(seconds = seconds, max_rss_bytes = rss)
}

time_command_prefix <- function() {
  os <- Sys.info()[["sysname"]]
  if (!file.exists("/usr/bin/time")) return(NULL)
  if (os == "Darwin") return(c("/usr/bin/time", "-l"))
  if (os == "Linux") {
    ok <- suppressWarnings(system2("/usr/bin/time", c("-v", "true"), stdout = FALSE, stderr = FALSE))
    if (identical(as.integer(ok), 0L)) return(c("/usr/bin/time", "-v"))
  }
  NULL
}

# Run a command; stdout and stderr go to log_file. Returns status, seconds and peak RSS (NA when
# /usr/bin/time is unavailable, in which case wall time is measured in R).
run_measured <- function(cmd, args, log_file, env = character()) {
  pre <- time_command_prefix(); tf <- tempfile()
  t0 <- Sys.time()
  full <- c(pre[-1], shQuote(cmd), vapply(args, shQuote, ""))
  exe <- if (is.null(pre)) shQuote(cmd) else pre[1]
  if (is.null(pre)) full <- vapply(args, shQuote, "")
  st <- suppressWarnings(system2(exe, full, stdout = log_file, stderr = tf, env = env))
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  tl <- if (file.exists(tf)) readLines(tf, warn = FALSE) else character()
  cat(tl, file = log_file, sep = "\n", append = TRUE)
  m <- parse_time_output(tl)
  list(status = as.integer(st), seconds = if (is.na(m$seconds)) wall else m$seconds, max_rss_bytes = m$max_rss_bytes,
       memory_measured = !is.null(pre), tail = utils::tail(tl, 20))
}

# ---------------------------------------------------------------- checkpointed tasks
# A task is skipped when its .done file holds the same signature (inputs + parameters + code
# version) and all outputs exist. Every executed task appends one row to resources.csv.
run_task <- function(ctx, work, step, unit, variant, signature, cmd, args, outputs, env = character()) {
  key <- gsub("[^A-Za-z0-9_-]", "_", paste(step, unit, variant, sep = "__"))
  done <- file.path(work, "done", paste0(key, ".done")); dir.create(dirname(done), recursive = TRUE, showWarnings = FALSE)
  if (!isTRUE(getOption("omics16s.force")) && file.exists(done) && identical(readLines(done, warn = FALSE), signature) && all(file.exists(outputs))) return(invisible("cached"))
  dir.create(file.path(work, "logs"), showWarnings = FALSE)
  lf <- file.path(work, "logs", paste0(key, ".log"))
  ctx$log$info(paste("run", step, unit, variant), event = "task_start", step = step, unit = unit, variant = variant)
  r <- run_measured(cmd, args, lf, env)
  row <- data.frame(step = step, unit = unit, variant = variant, seconds = r$seconds, max_rss_bytes = r$max_rss_bytes,
                    status = if (r$status == 0L) "ok" else paste("exit", r$status), finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  rf <- file.path(work, "resources.csv")
  utils::write.table(row, rf, sep = ",", row.names = FALSE, col.names = !file.exists(rf), append = file.exists(rf))
  ctx$resources[[length(ctx$resources) + 1L]] <- as.list(row)
  if (r$status != 0L) omics_abort(paste0(step, " ", unit, " ", variant, " failed (exit ", r$status, "); log: ", lf, "\n",
                                         paste(utils::tail(c(readLines(lf, warn = FALSE)), 15), collapse = "\n")))
  writeLines(signature, done)
  invisible("ran")
}

# Invoke scripts/worker.R for one task in its own process.
run_worker <- function(ctx, work, task, unit = "-", variant = "-", outputs, extra_signature = NULL, worker_args = character()) {
  root <- omics16s_root()
  a <- c(file.path(root, "scripts", "worker.R"), paste0("--task=", task), paste0("--config=", ctx$cfg$.path),
         paste0("--work=", work), worker_args)
  sig <- paste(c(OMICS16S_VERSION, task, unit, variant, worker_args, ctx$cfg$.md5, extra_signature,
                 tools::md5sum(c(file.path(root, "scripts", "worker.R"), list.files(file.path(root, "R"), full.names = TRUE)))), collapse = "|")
  run_task(ctx, work, task, unit, variant, sig, file.path(R.home("bin"), "Rscript"), a, outputs)
}

md5_of <- function(paths) unname(tools::md5sum(paths))
safe_name <- function(x) gsub("[^A-Za-z0-9_.-]", "_", x)

omics16s_root <- function() {
  r <- getOption("omics16s.root"); if (!is.null(r)) return(r)
  stop("omics16s.root is not set; run module scripts through scripts/*.R")
}

# Extrapolate per-sample task times to all samples: a linear fit of seconds on read pairs over
# the measured samples (median time per sample when fewer than three distinct depths).
# pairs_measured: named vector (sample -> pairs) for measured samples; pairs_all: pairs of every sample.
extrapolate_resources <- function(rs, pairs_measured, pairs_all) {
  rs <- rs[rs$status == "ok", , drop = FALSE]
  rs <- rs[!duplicated(rs[, c("step", "unit", "variant")], fromLast = TRUE), , drop = FALSE]
  rs$pairs <- unname(pairs_measured[rs$unit])
  per <- rs[!is.na(rs$pairs), , drop = FALSE]; once <- rs[is.na(rs$pairs), , drop = FALSE]
  if (!nrow(per)) return(list(per_unit = data.frame(), once = once))
  keys <- unique(per[, c("step", "variant")])
  est <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- per[per$step == keys$step[i] & per$variant == keys$variant[i], ]
    fit <- if (nrow(d) >= 3 && length(unique(d$pairs)) >= 3) stats::lm(seconds ~ pairs, d) else NULL
    pred <- if (!is.null(fit)) sum(pmax(stats::predict(fit, data.frame(pairs = pairs_all)), 0)) else stats::median(d$seconds) * length(pairs_all)
    data.frame(step = keys$step[i], variant = keys$variant[i], samples_measured = nrow(d), seconds_total = sum(d$seconds),
               median_seconds_per_sample = stats::median(d$seconds), max_rss_gb = suppressWarnings(max(d$max_rss_bytes) / 1e9),
               estimated_minutes_all_samples = pred / 60)
  }))
  list(per_unit = est, once = once)
}
