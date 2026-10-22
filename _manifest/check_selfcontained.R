#!/usr/bin/env Rscript
## ms_final5/check_selfcontained.R
##
## THE TEST THAT THE SPLIT HOLDS. Walks analysis/, figures/, _scaffolds/ and the
## Rmds, and fails on any quoted path that escapes this tree.
##
## A path is allowed if it is relative and lands inside ms_final5 (data/frozen,
## data/external, results, figures_final, R, _scaffolds). It is a violation if it
## starts with ../, is absolute, or names one of the parent repo's top-level
## directories. freeze/ is exempt: reaching into the parent repo is its job.
##
## Run it after every batch of moved scripts. A tree that passes this can be
## tarred and handed to someone with no access to the pipeline.

## Lives in _manifest/ rather than the tree root: it is a cleanup helper, not part of
## what ships. So the root is one level up from this file, not the file's own directory.
setwd(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
                        commandArgs(FALSE), value = TRUE)[1]))), ".."))

## Parent-repo directories a path must not name. `results/` is deliberately NOT
## here: ms_final5 has its own results/ and that is where those paths resolve.
FORBIDDEN <- c("data/cache", "data/121725_BE", "data/081626_BE", "data/3000",
               "data/yeast_ref", "data/variant_annotations", "data/yeast_alignments",
               "data/sanger", "data/wetlab", "data/olgaschubert", "data/foldx",
               "data/interpro", "data/esm", "tools/")

## R/ IS SCANNED TOO. It was not at first, and that is exactly where the one escape
## this check has ever missed was living.
files <- list.files(c("analysis", "figures", "_scaffolds", "R"), recursive = TRUE,
                    pattern = "[.](R|Rmd|py)$", full.names = TRUE)
files <- c(files, list.files(".", pattern = "[.]Rmd$"))
files <- files[!grepl("_archive", files)]

## A PATH DOES NOT HAVE TO CONTAIN A SLASH TO BE A PATH.
##
##     .attach_offtarget_flags <- function(d,
##       cache = file.path("data", "cache", "offtarget_load.qs")) {
##
## Three string literals, not one of them containing "/", so a scan over quoted strings
## sees nothing to flag. That call sat in R/fit_joint_logistic.R reading the pipeline's
## cache while this check reported the tree self-contained -- and when the file was
## absent the function warned and set ot_loose = 0 rather than failing, so every
## covariate-adjusted fit in the tree silently lost a term. Rewriting each file.path()
## of adjacent literals into the joined path before scanning is what closes that hole.
## Each file.path() of all-literal arguments is replaced by the single joined string it
## builds. Replacing match by match matters: collapsing '", "' across the whole line
## would also weld together two unrelated strings that merely sit next to each other.
## file.path(VAR, "x") is left alone, since it cannot be resolved without running it.
PAT <- 'file\\.path\\(\\s*"[^"]+"(?:\\s*,\\s*"[^"]+")*\\s*\\)'
.join_file_path <- function(line) {
  m <- gregexpr(PAT, line, perl = TRUE)[[1]]
  if (m[1] == -1L) return(line)
  hits <- regmatches(line, gregexpr(PAT, line, perl = TRUE))[[1]]
  joined <- vapply(hits, function(h) {
    parts <- regmatches(h, gregexpr('"[^"]+"', h))[[1]]
    paste0('"', paste(gsub('"', "", parts), collapse = "/"), '"')
  }, character(1), USE.NAMES = FALSE)
  regmatches(line, gregexpr(PAT, line, perl = TRUE)) <- list(joined)
  line
}

## A file.path() CALL CAN SPAN LINES, and then the joiner above never fires.
##
##     fig_ipl1_traces <- function(cache = file.path(
##           "ms_final4", "results", "12_validation_panel", "06_sanger_genotyping",
##           "traces", "traces_IPL1.rds")) {
##
## The opening line holds no literal at all, and each continuation line holds literals
## with no "/" in any of them, so every line is skipped twice over: once for having
## nothing to join, once for having no slash. That call sat in figures/supp/panels/
## reading ms_final4/results/ while this check reported 25 escapes and not this one.
## Gluing a call to its continuation lines, reported against the line it opens on, is
## what makes the single-line joiner's guarantee hold for the multi-line form too.
##
## Balance is counted from the first file.path( on the line, which assumes no literal
## inside the call carries an unmatched parenthesis. No path in this tree does.
.glue_continuations <- function(src) {
  closed <- function(line) {
    s <- sub("^.*?file\\.path\\(", "", line, perl = TRUE)
    nchar(gsub("[^)]", "", s)) > nchar(gsub("[^(]", "", s))
  }
  out <- src
  for (i in seq_along(src)) {
    if (!grepl("file\\.path\\(", out[i])) next
    j <- i
    while (!closed(out[i]) && j < length(src)) {
      j <- j + 1L
      out[i] <- paste0(sub("\\s+$", "", out[i]), src[j])
    }
  }
  out
}

## A PATH THAT DOES NOT ESCAPE CAN STILL BE MISSING, and this check could not see it.
## Three live scripts read "analysis/11_validation_panel/validation_panel.tsv" while the
## file had never been copied into the tree. Nothing escapes, so nothing was reported;
## the scripts simply failed when run. Committed INPUTS are checked for existence here.
##
## Outputs are not: results/ and figures_final/ are built by running the tree, and a
## fresh clone has neither. Only paths under the directories that ship with the tree are
## tested, and only when the literal is a plain path -- a sprintf or glob pattern names
## no single file, so it is skipped rather than guessed at.
INPUT_DIRS <- c("analysis/", "data/", "R/", "_scaffolds/", "figures/", "freeze/")

## YAML DECLARES INPUTS TOO, and a scan over quoted R strings cannot see them.
## manuscript.Rmd carries `bibliography: references.bib`, that file was never copied
## into the tree, and nothing noticed until the first successful knit died in
## pandoc-citeproc with error 83 -- after every other check in here had passed. The
## keys that name a file are checked for existence the same way a committed input is.
.yaml_inputs <- function() {
  out <- character(0)
  for (f in list.files(".", pattern = "[.]Rmd$")) {
    L <- readLines(f, warn = FALSE)
    e <- grep("^---\\s*$", L); if (length(e) < 2L) next
    for (l in L[(e[1] + 1L):(e[2] - 1L)]) {
      m <- regmatches(l, regexec("^\\s*(bibliography|csl|reference_docx|template|includes)\\s*:\\s*\"?([^\"#]+?)\"?\\s*$", l))[[1]]
      if (length(m) == 3L) out <- c(out, setNames(trimws(m[3]), paste0(f, " [", m[2], "]")))
    }
  }
  out
}
.ymiss <- .yaml_inputs()
.ymiss <- .ymiss[!file.exists(.ymiss)]
if (length(.ymiss)) {
  message("MISSING YAML INPUT: ", length(.ymiss), "\n")
  for (i in seq_along(.ymiss)) message("  ", names(.ymiss)[i], ": ", .ymiss[i])
  message("")
}

bad <- list()
gone <- list()
for (f in files) {
  src <- readLines(f, warn = FALSE)
  src <- sub("#.*$", "", src)                       # drop comments
  src <- .glue_continuations(src)
  src <- vapply(src, .join_file_path, character(1), USE.NAMES = FALSE)
  for (i in seq_along(src)) {
    for (p in regmatches(src[i], gregexpr('"[^"]+"', src[i]))[[1]]) {
      p <- gsub('"', "", p)
      if (!grepl("/", p)) next
      ## A separator is not a path. Run over all 112 scripts to be ported, bare "/"
      ## inside a cat()/paste() is the ONLY false positive the rule produces (7
      ## occurrences; the other 311 flags are real). So it is excluded by that
      ## narrow fact rather than by a general heuristic, which would risk
      ## swallowing a genuine escape such as "data/cache/%s.qs".
      if (!grepl("[A-Za-z0-9]", gsub("[/.]", "", p))) next
      hit <- startsWith(p, "../") || startsWith(p, "/") ||
             any(vapply(FORBIDDEN, function(d) startsWith(p, d), logical(1))) ||
             startsWith(p, "ms_final")
      if (hit) {
        bad[[length(bad) + 1]] <- data.frame(file = f, line = i, path = p)
      } else if (any(vapply(INPUT_DIRS, function(d) startsWith(p, d), logical(1))) &&
                 !grepl("[%*?]|\\$\\{", p) && !file.exists(p)) {
        gone[[length(gone) + 1]] <- data.frame(file = f, line = i, path = p)
      }
    }
  }
}

if (length(gone)) {
  g <- do.call(rbind, gone)
  g <- g[!duplicated(g$path), ]
  message("MISSING INPUTS: ", nrow(g), " committed path(s) that nothing provides\n")
  for (f in unique(g$file)) {
    message("  ", f)
    for (i in which(g$file == f)) message("      line ", g$line[i], ": ", g$path[i])
  }
  message("")
}

if (!length(bad)) {
  message("SELF-CONTAINED: ", length(files), " files, no path escapes ms_final5/")
  quit(status = if (length(gone)) 1 else 0)
}
b <- do.call(rbind, bad)
message("NOT SELF-CONTAINED: ", nrow(b), " escaping path(s) in ",
        length(unique(b$file)), " file(s)\n")
for (f in unique(b$file)) {
  message("  ", f)
  for (i in which(b$file == f)) message("      line ", b$line[i], ": ", b$path[i])
}
quit(status = 1)
