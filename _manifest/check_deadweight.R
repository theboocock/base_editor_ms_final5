#!/usr/bin/env Rscript
## ms_final5/check_deadweight.R
##
## THE INCLUSION TEST, AUTOMATED. check_selfcontained.R asks whether a path escapes the
## tree. This asks the other question the tree exists to answer: does a reader actually
## depend on this? Two kinds of dead weight, which are the same bug at two depths:
##
##   A. RESULT FILES NOTHING READS. A script computes and writes a table, and no Rmd,
##      figure, downstream script or the workbook ever opens it.
##   B. Rmd VARIABLES NOTHING PRINTS. The document reads a file into a name and the
##      name is never used -- so the file passes test A on a technicality while still
##      reaching no reader. This is how `.ppmv`, `scr1v` and the five `shen_*` names
##      survived; a read is not a use.
##
## IT WORKS FROM WHAT WAS PRODUCED, NOT FROM WHAT THE CODE SAYS. Resolving
## file.path(OUT, "x.csv") back to a results path means parsing every writer's OUT, and
## `numbers.csv` alone is written by thirty scripts, so basenames cannot be matched on
## their own. Walking results/ instead gives every file at its real path for free.
## Run it after a build; it needs results/ to be populated.
##
##     Rscript check_deadweight.R              # against results/
##     Rscript check_deadweight.R <dir>        # against a snapshot of results/
##
## A FINDING IS A QUESTION, NOT A VERDICT. Four of these are load-bearing by a route
## the scan cannot see -- a file read by a path this builds from a variable, say -- so
## read each one before cutting it. It has been wrong in that direction before.

args <- commandArgs(trailingOnly = TRUE)
## Lives in _manifest/ rather than the tree root: it is a cleanup helper, not part of
## what ships. So the root is one level up from this file, not the file's own directory.
setwd(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
                        commandArgs(FALSE), value = TRUE)[1]))), ".."))
RES <- if (length(args)) args[1] else "results"
if (!dir.exists(RES)) stop("no results directory: ", RES, "\n  Build the tree first.")

## Everything that could possibly read a result. freeze/ is excluded: it writes the
## frozen inputs and never consumes results.
readers <- c(list.files(".", pattern = "[.]Rmd$", full.names = TRUE),
             list.files(c("analysis", "figures", "R", "_scaffolds"), recursive = TRUE,
                        pattern = "[.](R|py)$", full.names = TRUE),
             list.files(".", pattern = "[.]py$", full.names = TRUE))
readers <- readers[!grepl("_archive|check_deadweight", readers)]
## COMMENTS ARE NOT READS. Stripping them matters for the ambiguous-basename rule
## below: `numbers.csv` is written by thirty scripts, so a hit only counts when the
## directory name appears too -- and a stale COMMENT naming the directory satisfies
## that. 08_noncoding/04_predictor_by_class/numbers.csv stayed "read" on the strength
## of nine lines of commentary describing a read that had already been deleted.
src <- lapply(readers, function(f) {
  l <- readLines(f, warn = FALSE)
  paste(sub("(^|[^\'\"])#.*$", "\\1", l), collapse = "\n")
})
names(src) <- readers

## ---- A. result files nothing reads ------------------------------------------------
## MATCHING ON THE BASENAME ALONE IS RIGHT FOR MOST FILES AND WRONG FOR A FEW.
## Readers rarely spell the whole path. They build it -- fread(file.path(M("03_top_
## features"), "xgb_top_features.csv")), or .rd("08_noncoding", "04_predictor_by_class",
## "predictor_by_class.csv"), or a file.path() split over two lines -- so the directory
## and the basename never appear as one string and often not even on one line. A first
## version of this check demanded both and called 106 of 255 files dead; three of the
## first six spot-checked were live, every one of them read through a helper.
##
## So the basename is the match, EXCEPT where it is ambiguous. `numbers.csv` is written
## by thirty scripts and read by full path thirty times, so a basename hit there means
## nothing. Those are detected rather than listed by hand: any basename produced in more
## than one results directory must match the directory too.
files <- list.files(RES, recursive = TRUE, full.names = FALSE)
files <- files[!grepl("^[.]", files)]
ambig <- names(which(table(unique(data.frame(b = basename(files),
                                             d = dirname(files)))$b) > 1L))
orphan <- character(0)
for (f in files) {
  d <- dirname(f); b <- basename(f)
  ## A script may read a sibling's output, so the writer is excluded by name rather
  ## than assumed: results/<section>/<dir>/ is written by analysis/<section>/<dir>.R.
  ##
  ## EXCEPT WHEN THE WRITER IS ALSO THE READER, which is not an orphan at all and was
  ## reported as one four times. 12_replication/03_coupled_crispr copies four frozen
  ## tables into results/ verbatim -- deliberately, "so the frozen inputs are auditable"
  ## -- and then freads them back; 08_render_interface writes _markers.png and reads it
  ## again to locate each label by colour. Excluding the writer unconditionally makes
  ## both look dead, and deleting either would have broken the script that needs it.
  ## A file whose writer reads it is counted as read.
  writer <- grepl(paste0("/", basename(d), "[.](R|py)$"), readers)
  if (any(writer)) {
    ws <- paste(src[writer], collapse = "\n")
    nread <- length(gregexpr(paste0("(fread|read_csv|read\\.csv|readRDS|qs_read|read_delim|",
                                    "read_tsv|readPNG|image_read|Image\\.open)[^\\n]{0,80}",
                                    gsub("([.])", "[.]", b)), ws)[[1]])
    if (nread > 0L && !grepl("^-1$", nread)) next
  }
  hit <- vapply(readers, function(r) {
    s <- src[[r]]
    if (grepl(f, s, fixed = TRUE)) return(TRUE)
    if (!grepl(b, s, fixed = TRUE)) return(FALSE)
    !(b %in% ambig) || grepl(basename(d), s, fixed = TRUE)
  }, logical(1))
  if (!any(hit & !writer)) orphan <- c(orphan, f)
}

if (length(orphan)) {
  message("A. RESULT FILES NO READER OPENS: ", length(orphan), " of ", length(files), "\n")
  for (d in unique(dirname(orphan))) {
    message("  ", d)
    for (b in basename(orphan[dirname(orphan) == d])) message("      ", b)
  }
  message("")
} else message("A. every result file has a reader (", length(files), " checked)\n")

## ---- B. Rmd names assigned and never used -----------------------------------------
## Top-level assignments only: `name <- ...` in column 1 of a chunk. A name that occurs
## exactly once in the whole document occurs only in its own assignment. Multi-line
## assignments repeat the name on continuation lines, so those score higher and are
## reported as "check" rather than dead -- the scan does not guess.
## A CHILD DOCUMENT SHARES THE PARENT'S SCOPE, and reading each Rmd on its own gets
## this exactly backwards. manuscript.Rmd pulls METHODS.Rmd in with
## ```{r methods, child="METHODS.Rmd"}, so a name defined in the parent and used only
## in the child is LIVE -- and to a per-file scan it looks dead. Four were removed on
## that reasoning (shen_med, pwc_lam_shift, pwc_s80, cbn) and the knit caught them one
## at a time; shen_med had taken a reported Methods statistic down with it, because the
## fold CI it carries exists in no other table.
##
## So usage is counted against every Rmd at once. Definitions stay per-file, since that
## is where the name would be deleted from, but a use anywhere in the set counts.
.rmds <- list.files(".", pattern = "[.]Rmd$")
.all_rmd <- paste(unlist(lapply(.rmds, readLines, warn = FALSE)), collapse = "\n")

dead <- list()
for (f in .rmds) {
  L <- readLines(f, warn = FALSE)
  whole <- .all_rmd
  nm <- unique(na.omit(sub("^([.A-Za-z][.A-Za-z0-9_]*)\\s*<-.*$", "\\1",
                           grep("^[.A-Za-z][.A-Za-z0-9_]*\\s*<-", L, value = TRUE))))
  ## \b IS THE WRONG BOUNDARY HERE, and it inverts the result rather than loosening it.
  ## A dot is not a word character, so "\b\.sup\b" cannot match ` .sup` -- every
  ## dot-prefixed name scored zero and was reported dead. This document's whole helper
  ## layer is dot-prefixed (.refs, .anchor, .panels, .unfence), so the first run of this
  ## check flagged most of the machinery the manuscript depends on. Lookarounds over the
  ## identifier characters are what R names need.
  ## COUNT USES, NOT OCCURRENCES. The first version called a name dead when it appeared
  ## at most once, reasoning that the one occurrence was its own assignment. That misses
  ## a name assigned TWICE and used never -- which is exactly what `gsea` was: read at
  ## line 277 inside a tryCatch, re-read at 615 behind a file.exists guard, consumed
  ## nowhere, and sourced from a script that no longer exists in any tree. Subtracting
  ## the assignment sites from the total is what catches it, at any multiplicity.
  for (v in nm) {
    pat <- paste0("(?<![A-Za-z0-9._])", gsub("([.])", "\\\\\\1", v), "(?![A-Za-z0-9._])")
    m <- gregexpr(pat, whole, perl = TRUE)[[1]]
    n <- if (m[1] == -1L) 0L else length(m)
    assigns <- sum(grepl(paste0("^", gsub("([.])", "[.]", v), "\\s*<-"), L))
    if (n - assigns <= 0L) dead[[length(dead) + 1]] <- data.frame(file = f, name = v, n = n)
  }
}
if (length(dead)) {
  d <- do.call(rbind, dead)
  message("B. Rmd NAMES ASSIGNED AND NEVER USED: ", nrow(d), "\n")
  for (f in unique(d$file)) {
    message("  ", f)
    for (v in d$name[d$file == f]) message("      ", v)
  }
} else message("B. every Rmd name assigned is used")
