#!/usr/bin/env Rscript
## ms_final5/_manifest/check_cut.R -- did a deletion leave a dangling reference?
##
##     Rscript _manifest/check_cut.R <before.R> <after.R>
##
## Why this exists. Cutting dead code out of a script is the most common edit in this
## tree, and it has the same failure mode every time: the block goes, a `print()` or a
## downstream filter that used its name stays, and the script dies at RUNTIME rather
## than at parse. parse() is happy -- a bare symbol is valid syntax -- so every static
## check passes and the error only appears when the script is run, which for the slow
## ones is half an hour later.
##
## It happened three times on 2026-10-21 alone:
##   03_shen_median_adjusted  betas removed, print(betas) left behind
##   abstract_numbers         tab_rep removed, ess_rows/ne_rows still filtering it
##   05_gsea                  (caught before it happened, by accident)
##
## The automated prune in the scratchpad never had this problem, because it only
## removes names nothing references. Hand edits bypass that, so this is the same
## guarantee for them: list the top-level names the BEFORE file defined, find the ones
## the AFTER file no longer defines, and report any that the AFTER file still mentions.
##
## It is deliberately narrow. It does not try to find every undefined symbol -- that
## needs a scope analysis, and data.table's column references make it a swamp of false
## positives. It answers exactly one question: did I delete something that is still
## being used?

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: check_cut.R <before.R> <after.R>", call. = FALSE)
before <- args[1]; after <- args[2]
for (f in c(before, after)) if (!file.exists(f)) stop("no such file: ", f, call. = FALSE)

## .R ONLY. parse() cannot read an Rmd, and rather than crash with a syntax error ten
## lines down, say so: the equivalent check for a document is check_deadweight.R's
## part B, which reports any name the Rmd assigns and never uses. The two answer
## different questions -- this one asks whether a DELETION left a reference behind,
## that one asks whether anything is unused at all -- but for an Rmd, part B is the
## one that runs.
if (any(grepl("[.]Rmd$", c(before, after), ignore.case = TRUE)))
  stop("check_cut.R reads .R files. For an Rmd use:\n",
       "  Rscript _manifest/check_deadweight.R <results dir>   (part B)", call. = FALSE)

## Top-level `name <- ...` assignments, from the parser rather than a regex, so a
## multi-line assignment counts once and a `<-` inside a string or comment counts never.
defines <- function(f) {
  ex <- parse(f, keep.source = FALSE)
  out <- character(0)
  for (e in ex)
    if (is.call(e) && length(e) >= 3L && identical(as.character(e[[1]]), "<-") &&
        is.name(e[[2]])) out <- c(out, as.character(e[[2]]))
  unique(out)
}

occ <- function(v, txt) {
  ## `(?<=\\.\\.)` admits data.table's ..var: without it the lookbehind rejects the
  ## preceding dot and `s[, ..keep]` does not count as a use of `keep`, so a live
  ## column selector reads as dead. That cost 09_gof_biology/05 a rebuild.
  pat <- paste0("(?:(?<![A-Za-z0-9._])|(?<=\\.\\.))", gsub("([.])", "\\\\\\1", v), "(?![A-Za-z0-9._])")
  m <- gregexpr(pat, txt, perl = TRUE)[[1]]
  if (m[1] == -1L) 0L else length(m)
}

gone <- setdiff(defines(before), defines(after))
## Comments are stripped: a note explaining what was removed will name it on purpose,
## and that is documentation, not a reference.
src <- readLines(after, warn = FALSE)
code <- paste(sub("#.*$", "", src), collapse = "\n")

bad <- gone[vapply(gone, function(v) occ(v, code) > 0L, logical(1))]

if (!length(gone)) {
  message("nothing was removed (", basename(after), ")")
  quit(status = 0)
}
message(length(gone), " top-level name(s) removed: ", paste(gone, collapse = ", "))
if (!length(bad)) {
  message("OK -- none of them is still referenced in ", basename(after))
  quit(status = 0)
}
message("\nDANGLING: ", length(bad), " removed name(s) still used\n")
for (v in bad) {
  message("  ", v)
  for (i in grep(paste0("(^|[^A-Za-z0-9._])", gsub("([.])", "[.]", v),
                        "([^A-Za-z0-9._]|$)"), sub("#.*$", "", src)))
    message("      line ", i, ": ", trimws(src[i]))
}
quit(status = 1)
