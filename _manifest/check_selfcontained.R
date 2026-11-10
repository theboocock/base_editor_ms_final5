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

## _scaffolds/ IS SCANNED TOO. It was not at first, and the shared-helper directory is
## exactly where the one escape this check has ever missed was living.
files <- list.files(c("analysis", "figures", "_scaffolds"), recursive = TRUE,
                    pattern = "[.](R|Rmd|py)$", full.names = TRUE)
files <- c(files, list.files(".", pattern = "[.]Rmd$"))
files <- files[!grepl("_archive", files)]

## A PATH DOES NOT HAVE TO CONTAIN A SLASH TO BE A PATH.
##
##     .attach_offtarget_flags <- function(d,
##       cache = file.path("data", "cache", "offtarget_load.qs")) {
##
## Three string literals, not one of them containing "/", so a scan over quoted strings
## sees nothing to flag. That default sat in a shared helper (since moved to
## yeastedit, where the parameter is now required and has no default) reading the
## pipeline's cache while this check reported the tree self-contained -- and when the file was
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
INPUT_DIRS <- c("analysis/", "data/", "_scaffolds/", "figures/", "freeze/")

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

.r_lines <- function(f) {
  L <- readLines(f, warn = FALSE)
  if (grepl("[.]Rmd$", f)) {
    fence <- grepl("^\\s*```", L)
    open  <- grepl("^\\s*```+\\s*\\{[rR][ ,}]", L)
    inside <- logical(length(L)); on <- FALSE
    for (i in seq_along(L)) {
      if (fence[i]) { if (!on && open[i]) { on <- TRUE; next }; if (on) { on <- FALSE; next } }
      inside[i] <- on
    }
    L <- L[inside]
  }
  sub("(^|[^'\"])#.*$", "\\1", L)
}

## ---------------------------------------------------------------------------
## B2. A READER WITH NO FILE. INPUT_DIRS deliberately excludes results/, because results
## are generated and a fresh clone has none -- so a path under results/ was never
## existence-checked. That is how manuscript.Rmd came to read
## results/09_gof_biology/03_stop_enriched_missense_depleted/enriching_in_essential_alleles.csv
## for months after the fwrite that produced it was deleted: the IPL1 W33* effect and its
## P rendered as NA in the main text and every check passed. check_deadweight asks the
## other direction -- does every file on disk have a reader -- and a deleted file is not
## on disk, so nothing asked about it.
##
## Only meaningful on a populated tree, so it is skipped when results/ is empty.
orphan <- list()
if (dir.exists("results") && length(list.files("results", recursive = TRUE))) {
  for (f in files) {
    L <- .r_lines(f)
    for (i in seq_along(L)) {
      for (p in regmatches(L[i], gregexpr('"results/[^"]+"', L[i]))[[1]]) {
        p <- gsub('"', "", p)
        if (grepl("[%*?]|\\$\\{", p) || file.exists(p)) next
        orphan[[length(orphan) + 1]] <- data.frame(file = f, line = i, path = p)
      }
    }
  }
}
## AND THE SAME QUESTION FOR PATHS BUILT WITH file.path(). fig3B reads
## ms_read(file.path(R, "ade1_red_white.csv")) -- no "results/..." literal anywhere, so
## the scan above cannot see it. Matching on the BASENAME instead catches those: if a
## reader names foo.csv and no foo.csv exists anywhere under results/, the reader is
## pointing at nothing. Basenames are not unique across the tree, so this cannot say
## WHICH directory was meant, only that none has it -- which is the question here.
if (dir.exists("results") && length(list.files("results", recursive = TRUE))) {
  ## data/ COUNTS TOO. A first pass built this set from results/ alone and flagged five
  ## readers that were pointing at data/external and data/frozen -- ms_external("wetlab",
  ## "optimization_tRNA.csv") and the like. A basename carries no directory, so the only
  ## honest question it can answer is "does a file of this name exist anywhere the tree
  ## produces or vendors data", and that means both roots.
  have <- unique(c(basename(list.files("results", recursive = TRUE)),
                   basename(list.files("data", recursive = TRUE))))
  for (f in files) {
    L <- .r_lines(f)
    for (i in seq_along(L)) {
      for (b in regmatches(L[i], gregexpr('"[A-Za-z0-9_.-]+[.]csv"', L[i]))[[1]]) {
        b <- gsub('"', "", b)
        if (b %in% have) next
        ## only count it when the line is plainly reading, not writing
        if (!grepl("read|fread|ms_read|scan|load", L[i])) next
        orphan[[length(orphan) + 1]] <- data.frame(file = f, line = i, path = b)
      }
    }
  }
}

if (length(orphan)) {
  o <- do.call(rbind, orphan); o <- o[!duplicated(o$path), ]
  message("READ BUT NEVER WRITTEN: ", nrow(o), " results path(s) nothing produces\n")
  for (k in seq_len(nrow(o)))
    message("      ", sub("^[.]/", "", o$file[k]), ":", o$line[k], "  ", o$path[k])
  message("")
}

## ---------------------------------------------------------------------------
## C. PACKAGE DEPENDENCIES. Path checking cannot see these. The tree calls two
## sibling packages by namespace; if neither is installed every path in the tree
## still resolves and this check still passed, which is how a "self-contained"
## tree can fail on a clean machine at the first yeastannot:: call.
## ONLY R CODE COUNTS. A first pass scanned whole files and reported three missing
## packages: CAN1, cp and hc. CAN1::HIS3MX is a yeast genotype in the Methods prose,
## and .cp::before / .hc::before are CSS pseudo-elements in the Rmd style block. So an
## Rmd contributes only the lines inside its ```{r} chunks, which is what "the tree
## calls this package" actually means.
pkgs <- sort(unique(unlist(lapply(files, function(f) {
  L <- .r_lines(f)
  regmatches(L, gregexpr("(?<![A-Za-z0-9._])[a-zA-Z][a-zA-Z0-9.]*(?=::)", L, perl = TRUE))
}))))
missing_pkgs <- pkgs[!vapply(pkgs, function(p)
  requireNamespace(p, quietly = TRUE), logical(1))]
if (length(missing_pkgs)) {
  message("MISSING PACKAGES: ", length(missing_pkgs), " namespace(s) the tree calls ",
          "but this machine does not have\n")
  for (p in missing_pkgs) {
    local_sib <- file.path("..", p, "DESCRIPTION")
    message("      ", p,
            if (file.exists(local_sib)) paste0("   (sibling in this repo: R CMD INSTALL ../", p) else "",
            if (file.exists(local_sib)) ")" else "")
  }
  message("")
}

if (!length(bad)) {
  message("SELF-CONTAINED: ", length(files), " files, no path escapes ms_final5/")
  message("DEPENDENCIES:   ", length(pkgs), " packages, all installed",
          if (length(missing_pkgs)) paste0(" EXCEPT ", length(missing_pkgs)) else "")
  quit(status = if (length(gone) || length(missing_pkgs) || length(orphan)) 1 else 0)
}
b <- do.call(rbind, bad)
message("NOT SELF-CONTAINED: ", nrow(b), " escaping path(s) in ",
        length(unique(b$file)), " file(s)\n")
for (f in unique(b$file)) {
  message("  ", f)
  for (i in which(b$file == f)) message("      line ", b$line[i], ": ", b$path[i])
}
quit(status = 1)
