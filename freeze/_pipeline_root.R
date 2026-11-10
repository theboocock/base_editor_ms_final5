## freeze/_pipeline_root.R -- where the upstream pipeline repository is.
##
## Every script in freeze/ reads from it; NOTHING ELSE IN THE TREE DOES. That is the
## whole point of the frozen tier: freeze/ crosses the boundary once, writes
## data/frozen/, and the 65 analysis scripts read only that. check_selfcontained.R
## scans analysis/, figures/, _scaffolds/ and the root Rmds -- deliberately not
## freeze/ -- so nothing will ever flag a path here. It is on you.
##
## Until 2026-11-10 all eleven scripts carried the same absolute path to one directory
## on one laptop, which meant the frozen tier could be rebuilt on exactly that machine
## and nowhere else, and that the repository named a person's home directory in eleven
## places. The location is a property of the machine, so it now comes from the machine.
##
## Resolution order:
##
##   1. $MS_FINAL5_PIPELINE
##   2. the path on the first non-blank, non-comment line of freeze/.pipeline_root,
##      which is untracked -- this is the convenient one for a working checkout
##   3. stop, with instructions
##
## Sets PIPELINE_ROOT. Scripts assign it to their own PIPE or PARENT.

local({
  here <- dirname(sub("^--file=", "",
                      grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
  src  <- NULL
  root <- Sys.getenv("MS_FINAL5_PIPELINE", "")
  if (nzchar(root)) {
    src <- "$MS_FINAL5_PIPELINE"
  } else {
    f <- file.path(here, ".pipeline_root")
    if (file.exists(f)) {
      ln <- trimws(readLines(f, warn = FALSE))
      ln <- ln[nzchar(ln) & !startsWith(ln, "#")]
      if (length(ln)) { root <- ln[1]; src <- f }
    }
  }

  if (!nzchar(root)) {
    stop("freeze/: the upstream pipeline repository has not been located.\n",
         "  Set it one of two ways, then re-run:\n",
         "    export MS_FINAL5_PIPELINE=/path/to/pipeline\n",
         "    echo /path/to/pipeline > freeze/.pipeline_root\n\n",
         "  It is the repository the frozen tier is BUILT FROM, holding data/cache/,\n",
         "  data/121725_BE/, data/yeast_ref/ and results/. It is not needed to RUN\n",
         "  this tree -- only to rebuild data/frozen/ from source. If you have the\n",
         "  frozen tier already, you do not need freeze/ at all.",
         call. = FALSE)
  }

  root <- path.expand(root)
  if (!dir.exists(root))
    stop("freeze/: pipeline root from ", src, " does not exist: ", root, call. = FALSE)
  if (!dir.exists(file.path(root, "data")))
    stop("freeze/: ", root, " (from ", src, ") has no data/ directory, so it is not\n",
         "  the pipeline repository. Check the path.", call. = FALSE)

  assign("PIPELINE_ROOT", normalizePath(root), envir = .GlobalEnv)
  cat(sprintf("[freeze] pipeline root: %s  (from %s)\n", normalizePath(root), src))
})
