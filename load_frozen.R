## ms_final5/load_frozen.R
##
## Replaces analysis/00_setup/load_data.R. Every analysis and figure script in this tree
## starts with:
##
##     source("load_frozen.R")
##
## and then uses cbe_df, guide_universe, manifest and the rest exactly as before.
##
## What it replaces. load_data.R called devtools::load_all() over 85 package files, ran
## the annotation pipeline when its cache was stale, and restored a single 809 MB
## session_data.qs holding twelve objects. Only seven of those twelve are used by the
## manuscript at all. Here the tables are pre-built by freeze/ and there is no pipeline
## to fall back to: if a table is missing this errors and tells you which freeze script
## makes it, rather than silently rebuilding something slightly different.
##
## Loading is lazy, and that is the point. The frozen set is 162 MB across eight files,
## but almost no script needs more than one of them -- 91 of the 97 cache readers in
## ms_final4 read cbe_df and nothing else. Each name below is a PROMISE: the file is read
## the first time the symbol is touched, so a script that only looks at cbe_df never
## pays for guide_depletion (29 MB) or guide_universe (32 MB). Sourcing this file costs
## nothing.
##
## Nothing here reaches outside ms_final5. That is the contract the tree exists for.

local({

  ## The tree root, however the script was invoked: Rscript from anywhere, source() from
  ## a subdirectory, or an interactive session with the working directory already set.
  find_root <- function() {
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(a)) {
      d <- dirname(normalizePath(sub("^--file=", "", a[1])))
      while (!file.exists(file.path(d, "load_frozen.R")) && dirname(d) != d) d <- dirname(d)
      if (file.exists(file.path(d, "load_frozen.R"))) return(d)
    }
    d <- normalizePath(getwd())
    while (!file.exists(file.path(d, "load_frozen.R")) && dirname(d) != d) d <- dirname(d)
    if (file.exists(file.path(d, "load_frozen.R"))) return(d)
    stop("[load_frozen] cannot locate the ms_final5 root (no load_frozen.R above ",
         getwd(), ")")
  }

  ROOT   <- find_root()
  FROZEN <- file.path(ROOT, "data", "frozen")

  if (!dir.exists(FROZEN))
    stop("[load_frozen] ", FROZEN, " does not exist.\n",
         "  Build it from the pipeline side first:  Rscript freeze/00_freeze_all.R")

  ## name -> (file, the freeze script that makes it, one-line description)
  TABLES <- list(
    cbe_df              = c("cbe_df.qs",              "freeze/01", "scored variants, 138 cols + 4 alignment features"),
    guide_universe      = c("guide_universe.qs",      "freeze/01", "every guide the library carries, measured or not"),
    ## NOT the reported gene score -- that is 06_gene_level/02_gene_score.R's
    ## class-balanced table. This is the joint fixed-effect fit, read by the two
    ## 09_gof_biology scripts and by nothing else. Until 2026-10-22 this name was
    ## served by a 5,960-row freeze/01 table that no run ever opened, because
    ## _scaffolds/gene_score.R assigned the 5,947-row one over the promise below
    ## before anything forced it. One name, one table now.
    cbe_gene_stat_joint = c("cbe_gene_stat_joint.qs", "freeze/04", "joint gene-level scores (5,947)"),
    manifest            = c("array_manifest.qs",      "freeze/01", "twist order, targeting guides, rguides"),
    rguide_df           = c("rguide_df.qs",           "freeze/01", "non-targeting controls"),
    ## No randomer_guide_df. The randomer controls (36 rows) were registered here and
    ## read by nothing -- the analyses that discuss randomers select them out of
    ## guide_universe by `chr == "rndmer"` / `CONSEQUENCE == "randomer"` instead.
    ## `randomer_guides.qs` is a different thing and IS live: figS_guide_model.R reads it.
    guide_depletion     = c("guide_depletion.qs",     "freeze/01", "per-guide depletion statistics"),
    population_zygosity = c("population_zygosity.tsv","freeze/05", "per-variant zygosity in the ~3,000 isolates")
  )

  ## A table is read once, on first touch. data.table-ness is restored here rather than
  ## left to each caller, because a plain data.frame silently changes `[` semantics.
  reader <- function(nm) {
    spec <- TABLES[[nm]]
    f <- file.path(FROZEN, spec[1])
    if (!file.exists(f))
      stop("[load_frozen] missing: ", f, "\n  It is built by ", spec[2],
           ". Run:  Rscript ", spec[2], "_*.R", call. = FALSE)
    x <- if (grepl("[.]tsv$", spec[1])) data.table::fread(f) else qs2::qs_read(f)
    if (is.data.frame(x)) x <- data.table::as.data.table(x)
    message(sprintf("[load_frozen] %s (%.1f MB)", nm, file.size(f) / 1024^2))
    x
  }

  ## Already present -- forced or still a promise -- is left alone, so sourcing this
  ## twice in one session is free and never discards a table already read.
  ##
  ## Each promise gets its own eval.env. A delayedAssign written in the obvious way
  ## closes over the loop VARIABLE, not its current value, so every promise would see
  ## whatever `nm` held when the loop ended and all nine names would resolve to the last
  ## table. Binding the name into a fresh environment per iteration is what makes them
  ## independent.
  for (nm in names(TABLES)) {
    if (exists(nm, envir = .GlobalEnv, inherits = FALSE)) next
    e <- new.env(parent = environment())
    assign("..nm", nm, envir = e)
    delayedAssign(nm, reader(..nm), eval.env = e, assign.env = .GlobalEnv)
  }

  assign(".MS5_ROOT",   ROOT,   envir = .GlobalEnv)
  assign(".MS5_FROZEN", FROZEN, envir = .GlobalEnv)

  ## Path helpers, the ms_final5 counterparts of ms_results()/ms_plots(). Results live
  ## inside this tree, so a ported script keeps writing to results/<section>/<script>.
  assign("ms_results", function(section, script) {
    p <- file.path(.MS5_ROOT, "results", section, script)
    dir.create(p, recursive = TRUE, showWarnings = FALSE); p
  }, envir = .GlobalEnv)

  assign("ms_frozen", function(...) file.path(.MS5_FROZEN, ...), envir = .GlobalEnv)

  ## Vendored published data: the SGD reference and anything else that is downloaded
  ## rather than computed. Tracked in git, never regenerated, so it gets its own helper
  ## rather than being reached via ms_frozen("..", "external", ...).
  assign("ms_external", function(...)
    file.path(.MS5_ROOT, "data", "external", ...), envir = .GlobalEnv)

  n <- sum(vapply(names(TABLES), function(nm)
    file.exists(file.path(FROZEN, TABLES[[nm]][1])), logical(1)))
  message(sprintf("[load_frozen] %d/%d frozen tables available, loaded on first use",
                  n, length(TABLES)))
})
