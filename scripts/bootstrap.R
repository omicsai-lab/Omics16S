# bootstrap.R - shared start-up for every Omics16S entry script: activates the renv project
# library (unless RENV_ACTIVATE_PROJECT=FALSE) and loads the R/ function files.
local({
  root <- getOption("omics16s.root")
  if (is.null(root)) stop("set options(omics16s.root) before sourcing bootstrap.R")
  act <- file.path(root, "renv", "activate.R")
  if (file.exists(act) && !identical(toupper(Sys.getenv("RENV_ACTIVATE_PROJECT")), "FALSE") && !"renv" %in% loadedNamespaces()) {
    Sys.setenv(RENV_PROJECT = root)
    owd <- setwd(root); on.exit(setwd(owd))
    source(act)
  }
  for (s in list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE)) sys.source(s, envir = globalenv())
})
