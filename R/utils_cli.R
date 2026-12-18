# utils_cli.R - configuration, command-line parsing, structured logging, module summaries
# and exit codes shared by all Omics16S modules.

OMICS16S_VERSION <- "0.1.0"
SUMMARY_SCHEMA_VERSION <- "1.0"

# Exit codes (documented in docs/reproducibility.md and returned in summary.json)
EXIT_CODES <- c(success = 0L, error = 1L, usage = 2L, input = 3L, validation = 4L, dependency = 5L)

# ---------------------------------------------------------------- typed errors
omics_abort <- function(message, type = c("error", "usage", "input", "validation", "dependency")) {
  type <- match.arg(type)
  cond <- structure(class = c(paste0("omics16s_", type), "omics16s_condition", "error", "condition"),
                    list(message = message, call = NULL, type = type))
  stop(cond)
}
condition_type <- function(e) if (inherits(e, "omics16s_condition")) e$type else "error"

require_packages <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) omics_abort(paste("Missing R packages:", paste(miss, collapse = ", "),
                                      "- see docs/installation.md"), "dependency")
  invisible(TRUE)
}

# ---------------------------------------------------------------- command line
parse_cli <- function(args, flags = character(), options = character()) {
  out <- list(flags = character(), options = list(), positional = character())
  for (a in args) {
    if (a %in% c("-h", "--help")) { out$flags <- c(out$flags, "help"); next }
    if (startsWith(a, "--") && grepl("=", a, fixed = TRUE)) {
      k <- sub("^--([^=]+)=.*$", "\\1", a); v <- sub("^--[^=]+=", "", a)
      if (!k %in% options) omics_abort(paste0("Unknown option --", k, "="), "usage")
      out$options[[k]] <- v
    } else if (startsWith(a, "--")) {
      k <- sub("^--", "", a)
      if (!k %in% flags) omics_abort(paste0("Unknown flag --", k), "usage")
      out$flags <- c(out$flags, k)
    } else out$positional <- c(out$positional, a)
  }
  out
}

# ---------------------------------------------------------------- configuration
config_defaults <- function() {
  list(
    project_name = "omics16s_run",
    input_dir = NULL, sample_sheet = NULL, output_dir = "results", work_dir = "work",
    threads = 4L, seed = 1L,
    files = list(pattern = "^(?<sample>.+?)(_S[0-9]+)?(_(?<lane>L[0-9]{3}))?_R(?<read>[12])(_(?<chunk>[0-9]{3}))?(?<version>_trimmed)?\\.(fastq|fq)(\\.gz)?$",
                 stats_suffix = NULL, primary_version = "raw"),
    amplicon = list(region = "V3-V4", primer_forward = "CCTACGGGNGGCWGCAG", primer_reverse = "GACTACHVGGGTATCTAATCC",
                    primer_forward_name = "341F", primer_reverse_name = "805R",
                    adapter = "CTGTCTCTTATACACATCT", expected_length = c(380L, 440L)),
    quality = list(binned_quality = c(2L, 12L, 24L, 40L), max_read_length = NULL, chunk_size = 50000L,
                   primer_window = 25L, primer_max_mismatch = 2L, adapter_seed_length = 13L,
                   short_product_window = NULL, ee_thresholds = c(1, 2, 3, 5), ee_report_lengths = c(250L, 200L),
                   dip_drop = 1, robust_z_threshold = 3.5, secondary_probe_reads = 10000L),
    integrity = list(chunk_records = 100000L, gzip_test = TRUE, checksum = TRUE),
    focus_samples = character(),
    cutadapt = list(executable = "cutadapt", error_rate = 0.1, min_overlap_3prime = 10L),
    dada2 = list(trunc_len = c(260L, 220L), trunc_q = 2L, max_ee = c(2, 2), max_n = 0L, min_overlap = 12L,
                 max_mismatch = 0L, nbases_error = 1e8, chimera_method = "consensus"),
    pilot = list(n_typical = 4L, ee_breaks = c(0, 0.5, 1, 2, 3, 5, 10),
                 configs = list(
                   list(id = "A_q2", short_products = "trim3", trunc_len = c(260L, 220L), trunc_q = 2L, denoise = TRUE),
                   list(id = "B_q2", short_products = "trim3", trunc_len = c(250L, 220L), trunc_q = 2L, denoise = TRUE))),
    taxonomy = list(reference = NULL, reference_md5 = NULL, reference_label = NULL, min_boot = 50L,
                    ranks = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus"),
                    keep_kingdom = "Bacteria", exclude = list(Family = "Mitochondria", Order = "Chloroplast")),
    normalization = list(tmm = list(enabled = TRUE)))
}

REPLACE_WHOLE <- c("exclude", "configs")   # configuration lists that a user value replaces instead of merging

merge_lists <- function(base, over) {
  for (k in names(over)) {
    if (!k %in% REPLACE_WHOLE && is.list(base[[k]]) && is.list(over[[k]]) && !is.null(names(over[[k]])) && length(names(base[[k]])))
      base[[k]] <- merge_lists(base[[k]], over[[k]])
    else base[k] <- list(over[[k]])
  }
  base
}

resolve_path <- function(p, base_dir) {
  if (is.null(p) || !length(p) || is.na(p) || !nzchar(p)) return(NULL)
  p <- path.expand(p)
  if (!grepl("^/", p)) p <- file.path(base_dir, p)
  normalizePath(p, mustWork = FALSE)
}

load_config <- function(path) {
  if (is.null(path) || !nzchar(path)) omics_abort("A configuration file is required: --config=FILE", "usage")
  if (!file.exists(path)) omics_abort(paste("Configuration file not found:", path), "usage")
  user <- tryCatch(jsonlite::read_json(path, simplifyVector = TRUE, simplifyDataFrame = FALSE),
                   error = function(e) omics_abort(paste("Configuration is not valid JSON:", conditionMessage(e)), "usage"))
  strip <- function(x) { if (!is.list(x) || is.null(names(x))) return(x); x <- x[!startsWith(names(x), "_")]; lapply(x, strip) }
  user <- strip(user)                                   # keys starting with "_" are comments, at any level
  unknown <- setdiff(names(user), names(config_defaults()))
  if (length(unknown)) omics_abort(paste("Unknown configuration keys:", paste(unknown, collapse = ", ")), "usage")
  cfg <- merge_lists(config_defaults(), user)
  base <- dirname(normalizePath(path))
  for (k in c("input_dir", "sample_sheet", "output_dir", "work_dir")) cfg[[k]] <- resolve_path(cfg[[k]], base)
  cfg$taxonomy$reference <- resolve_path(cfg$taxonomy$reference, base)
  if (nzchar(Sys.getenv("OMICS16S_CUTADAPT"))) cfg$cutadapt$executable <- Sys.getenv("OMICS16S_CUTADAPT")   # machine-specific override
  cx <- cfg$cutadapt$executable
  if (!is.null(cx) && grepl("/", cx)) cfg$cutadapt$executable <- resolve_path(cx, base)
  if (is.null(cfg$input_dir) && is.null(cfg$sample_sheet)) omics_abort("Set input_dir and/or sample_sheet in the configuration.", "usage")
  if (!is.null(cfg$input_dir) && !dir.exists(cfg$input_dir)) omics_abort(paste("input_dir not found:", cfg$input_dir), "input")
  cfg$threads <- as.integer(cfg$threads); cfg$seed <- as.integer(cfg$seed)
  if (length(cfg$dada2$trunc_len) != 2L) omics_abort("dada2.trunc_len must have two values (forward, reverse).", "usage")
  cfg$.path <- normalizePath(path); cfg$.md5 <- unname(tools::md5sum(cfg$.path))
  cfg
}

module_dir <- function(cfg, module) file.path(cfg$output_dir, module)

# ---------------------------------------------------------------- structured logging
new_logger <- function(module, log_file) {
  emit <- function(level, event, message, ...) {
    rec <- c(list(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3%z"), level = level, module = module,
                  event = event, message = message), list(...))
    cat(jsonlite::toJSON(rec, auto_unbox = TRUE, null = "null", na = "null", digits = NA), "\n", file = log_file, append = TRUE, sep = "")
    message(format(Sys.time(), "%H:%M:%S"), " [", level, "] ", module, ": ", message)
  }
  list(info = function(message, event = "info", ...) emit("INFO", event, message, ...),
       warn = function(message, event = "warning", ...) emit("WARN", event, message, ...),
       error = function(message, event = "error", ...) emit("ERROR", event, message, ...))
}

# ---------------------------------------------------------------- provenance
file_record <- function(path, name = basename(path), checksum = TRUE) {
  fi <- file.info(path)
  list(name = name, path = normalizePath(path, mustWork = FALSE), bytes = if (is.na(fi$size)) NULL else fi$size,
       md5 = if (checksum && isTRUE(!fi$isdir) && file.exists(path)) unname(tools::md5sum(path)) else NULL)
}

software_versions <- function(pkgs = character(), cutadapt = NULL) {
  v <- list(omics16s = OMICS16S_VERSION, R = paste(R.version$major, R.version$minor, sep = "."),
            platform = R.version$platform)
  pv <- lapply(pkgs, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NULL)
  names(pv) <- pkgs; v$packages <- pv[!vapply(pv, is.null, logical(1))]
  if (!is.null(cutadapt)) v$cutadapt <- tryCatch(system2(cutadapt, "--version", stdout = TRUE, stderr = FALSE)[1], error = function(e) NULL)
  v
}

system_info <- function() {
  si <- Sys.info()
  list(os = unname(si[["sysname"]]), os_release = unname(si[["release"]]), machine = unname(si[["machine"]]),
       cpus = parallel::detectCores(logical = TRUE))
}

# ---------------------------------------------------------------- module runner
# Every module script calls run_module(). The body receives a context object and records
# metrics, outputs, checks and warnings through it. summary.json is always written, also on
# failure, and the process exits with the code from EXIT_CODES.
run_module <- function(module, description, body, args = commandArgs(trailingOnly = TRUE),
                       flags = character(), options = character(), packages = character()) {
  started <- Sys.time()
  usage <- paste0("Usage: Rscript scripts/", module, ".R --config=FILE [--overwrite] [--force]",
                  if (length(options)) paste0(" [", paste0("--", options, "=VALUE", collapse = "] ["), "]"),
                  if (length(flags)) paste0(" [", paste0("--", flags, collapse = "] ["), "]"), "\n  ", description)
  cli <- tryCatch(parse_cli(args, c("overwrite", "force", flags), c("config", options)),
                  error = function(e) { message(conditionMessage(e)); message(usage); quit(save = "no", status = EXIT_CODES[["usage"]]) })
  if ("help" %in% cli$flags) { cat(usage, "\n"); quit(save = "no", status = 0L) }

  # --overwrite replaces this module's output folder and reuses valid checkpoints in work_dir;
  # --force (implies --overwrite) also ignores checkpoints and caches and recomputes everything.
  force <- "force" %in% cli$flags; options(omics16s.force = force)
  ctx <- new.env(); assign(".omics16s_ctx", ctx, envir = globalenv())
  ctx$module <- module; ctx$cli <- cli; ctx$metrics <- list(); ctx$outputs <- list(); ctx$inputs <- list()
  ctx$checks <- list(); ctx$warnings <- character(); ctx$resources <- list(); ctx$parameters <- list()
  ctx$add_metric <- function(name, value) ctx$metrics[[name]] <- value
  ctx$add_output <- function(path, name = basename(path)) ctx$outputs[[length(ctx$outputs) + 1L]] <- file_record(path, name)
  ctx$add_input <- function(path, name = basename(path), checksum = TRUE) ctx$inputs[[length(ctx$inputs) + 1L]] <- file_record(path, name, checksum)
  ctx$add_check <- function(name, passed, detail = NULL) ctx$checks[[length(ctx$checks) + 1L]] <- list(check = name, passed = isTRUE(passed), detail = detail)
  ctx$add_warning <- function(msg) { ctx$warnings <- c(ctx$warnings, msg); if (!is.null(ctx$log)) ctx$log$warn(msg) }
  ctx$set_parameters <- function(p) ctx$parameters <- p

  status <- "failed"; exit <- EXIT_CODES[["error"]]; errors <- list(); out_dir <- NULL; out_ready <- FALSE
  res <- tryCatch({
    require_packages(c("jsonlite", packages))
    cfg <- load_config(cli$options$config); ctx$cfg <- cfg
    out_dir <- module_dir(cfg, module)
    if (dir.exists(out_dir) && length(list.files(out_dir)) && !any(c("overwrite", "force") %in% cli$flags))
      omics_abort(paste("Output folder exists:", out_dir, "- use --overwrite to replace it (or --force to also recompute cached steps)."), "usage")
    if (dir.exists(out_dir)) unlink(out_dir, recursive = TRUE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); out_ready <- TRUE
    dir.create(cfg$work_dir, recursive = TRUE, showWarnings = FALSE)
    ctx$out_dir <- out_dir
    ctx$log <- new_logger(module, file.path(out_dir, "log.jsonl"))
    ctx$log$info(paste("Started", module, "- Omics16S", OMICS16S_VERSION), event = "start", config = cfg$.path, force = force)
    set.seed(cfg$seed)
    withCallingHandlers(body(ctx), warning = function(w) {
      ctx$warnings <- c(ctx$warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
    failed_checks <- vapply(ctx$checks, function(x) !x$passed, logical(1))
    if (any(failed_checks)) omics_abort(paste("Output validation failed:", paste(vapply(ctx$checks[failed_checks], `[[`, "", "check"), collapse = "; ")), "validation")
    status <- "success"; exit <- EXIT_CODES[["success"]]
  }, error = function(e) {
    type <- condition_type(e); exit <<- EXIT_CODES[[type]]
    errors <<- list(list(type = type, message = conditionMessage(e)))
    if (!is.null(ctx$log)) ctx$log$error(conditionMessage(e), event = "failure", type = type) else message("ERROR: ", conditionMessage(e))
  })

  finished <- Sys.time()
  summary <- list(
    schema_version = SUMMARY_SCHEMA_VERSION, module = module, description = description, status = status, exit_code = unname(exit),
    started_at = format(started, "%Y-%m-%dT%H:%M:%S%z"), finished_at = format(finished, "%Y-%m-%dT%H:%M:%S%z"),
    duration_seconds = round(as.numeric(difftime(finished, started, units = "secs")), 2),
    config = if (!is.null(ctx$cfg)) list(path = ctx$cfg$.path, md5 = ctx$cfg$.md5, project_name = ctx$cfg$project_name) else NULL,
    command = paste(c("Rscript", paste0("scripts/", module, ".R"), args), collapse = " "),
    parameters = ctx$parameters, inputs = ctx$inputs, outputs = ctx$outputs, metrics = ctx$metrics,
    validation = ctx$checks, warnings = as.list(unique(ctx$warnings)), errors = errors, resources = ctx$resources,
    software = software_versions(c("jsonlite", packages), cutadapt = ctx$cutadapt_used), system = system_info())
  if (out_ready && dir.exists(out_dir)) {   # never touch results of an earlier run that this run did not replace
    jsonlite::write_json(summary, file.path(out_dir, "summary.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA)
    message("Summary: ", file.path(out_dir, "summary.json"))
  } else {
    tf <- file.path(tempdir(), paste0(module, "_summary.json"))
    jsonlite::write_json(summary, tf, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA)
    message("Summary (module folder not written): ", tf)
  }
  message(module, ": ", status, " (exit ", exit, ")")
  quit(save = "no", status = unname(exit))
}

# Read a previous module's summary and require that it succeeded.
require_upstream <- function(cfg, module) {
  f <- file.path(module_dir(cfg, module), "summary.json")
  if (!file.exists(f)) omics_abort(paste0("Upstream module ", module, " has not been run (", f, " missing)."), "input")
  s <- jsonlite::read_json(f, simplifyVector = TRUE)
  if (!identical(s$status, "success")) omics_abort(paste0("Upstream module ", module, " did not succeed (status ", s$status, ")."), "input")
  ctx <- get0(".omics16s_ctx", envir = globalenv())
  if (!is.null(ctx)) ctx$add_input(f, paste0(module, "/summary.json"))   # links this run to the exact upstream run
  s
}

if (!exists("%||%", baseenv())) `%||%` <- function(a, b) if (is.null(a)) b else a
