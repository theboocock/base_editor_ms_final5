#!/usr/bin/env Rscript
## ms_final5/_manifest/trim_script.R -- remove an unread output AND the work behind it.
##
##     Rscript _manifest/trim_script.R <script.R> <unread1.csv> [<unread2.csv> ...]
##     Rscript _manifest/trim_script.R <script.R> --dry <unread1.csv> ...
##
## Why a tool and not 37 hand edits. Deleting the fwrite() is the easy half and buys
## nothing: the work was already done by the time the file is written. The value is in
## what becomes unreachable once that write goes -- in 02_class_effect_distribution it
## was a 2,000-replicate bootstrap, a quantile regression and two more tables, which is
## 950s down to 46s. Doing that by hand is how dangling references get left behind:
## three times on 2026-10-21 a removed block kept a print() or a filter that used its
## name, which parse() accepts and only fails at runtime.
##
## HOW IT WORKS. Remove the named fwrite()s, then iterate: any top-level `name <- ...`
## whose name is no longer mentioned anywhere else in the script is itself dead, so
## remove it and look again. Expression extents come from the parser, so a local({...})
## or a multi-line rbindlist goes whole or not at all. Repeats to a fixpoint, because
## removing one consumer usually exposes its producer.
##
## GUARDS. An expression is never removed if it contains `<<-` (it assigns outside
## itself), or a call with an effect the name does not capture -- another fwrite, a
## ggsave, a source(), a set.seed(), a dir.create(). Those have to be looked at by hand.
##
## Verify after, always: _manifest/check_cut.R on the before/after pair, then re-run the
## script and byte-compare the outputs that are still READ. This tool decides what is
## unreachable; it cannot tell you whether the file was unread for a good reason.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: trim_script.R <script.R> [--dry] <unread files...>")
f <- args[1]; dry <- "--dry" %in% args
targets <- setdiff(args[-1], "--dry")
if (!file.exists(f)) stop("no such script: ", f, call. = FALSE)

L0 <- readLines(f, warn = FALSE); L <- L0

SIDE <- c("fwrite", "write_csv", "write.csv", "saveRDS", "qs_save", "ggsave", "png",
          "pdf", "dev.off", "source", "library", "require", "set.seed", "dir.create",
          "sink", "writeLines", "file.copy", "unlink", "system", "system2")

occ <- function(v, txt) {
  m <- gregexpr(paste0("(?:(?<![A-Za-z0-9._])|(?<=\\.\\.))", gsub("([.])", "\\\\\\1", v),
                       "(?![A-Za-z0-9._])"), txt, perl = TRUE)[[1]]
  if (m[1] == -1L) 0L else length(m)
}

## the write statements that produce the named files
drop_writes <- function(L) {
  ex <- tryCatch(parse(text = L, keep.source = TRUE), error = function(e) NULL)
  if (is.null(ex)) return(NULL)
  sr <- attr(ex, "srcref"); kill <- integer(0); hit <- character(0)
  for (k in seq_along(ex)) {
    blk <- paste(L[sr[[k]][1]:sr[[k]][3]], collapse = "\n")
    if (!grepl("fwrite|write_csv|write\\.csv|saveRDS|qs_save", blk)) next
    for (t in targets) if (grepl(t, blk, fixed = TRUE)) {
      kill <- c(kill, sr[[k]][1]:sr[[k]][3]); hit <- c(hit, t); break
    }
  }
  list(kill = unique(kill), hit = unique(hit))
}

w <- drop_writes(L)
if (is.null(w)) stop("script does not parse: ", f, call. = FALSE)
if (!length(w$kill)) { message("no write found for: ", paste(targets, collapse = ", ")); quit(status = 0) }
L <- L[-w$kill]
message("removed ", length(w$hit), " write(s): ", paste(w$hit, collapse = ", "))

total <- 0L; rounds <- 0L
repeat {
  rounds <- rounds + 1L
  ex <- tryCatch(parse(text = L, keep.source = TRUE), error = function(e) NULL)
  if (is.null(ex)) stop("trim produced an unparseable script; aborting", call. = FALSE)
  sr <- attr(ex, "srcref"); whole <- paste(sub("#.*$", "", L), collapse = "\n")
  kill <- integer(0); got <- character(0)
  for (k in seq_along(ex)) {
    e <- ex[[k]]
    if (!is.call(e) || length(e) < 3L) next
    if (!identical(as.character(e[[1]]), "<-") || !is.name(e[[2]])) next
    v <- as.character(e[[2]])
    if (occ(v, whole) > 1L) next                       # still used somewhere
    a <- sr[[k]][1]; b <- sr[[k]][3]
    ## It must own every line it sits on. Deleting is by line range, so an expression
    ## sharing a line with another statement cannot be removed without taking the
    ## neighbour too. That is not hypothetical: 08_noncoding/05 declared
    ##   SCR1_CHR <- "chrV"; SCR1_START <- 441987L; SCR1_END <- 442508L
    ## on one line, two of the three were dead, and removing them deleted the live
    ## SCR1_START as well. The script still PARSED -- a bare symbol is valid syntax --
    ## and failed 38 steps into a rebuild. Comparing the expression's own source against
    ## the full text of its lines is what detects a shared line.
    own <- paste(as.character(sr[[k]]), collapse = "")
    txt <- gsub("[[:space:]]", "", paste(L[a:b], collapse = ""))
    src <- gsub("[[:space:]]", "", paste(deparse(e), collapse = ""))
    if (nchar(txt) > nchar(src) + 2L && grepl(";", paste(L[a:b], collapse = " "))) next
    blk <- paste(L[a:b], collapse = "\n")
    if (grepl("<<-", blk, fixed = TRUE)) next
    if (any(vapply(SIDE, function(s) grepl(paste0("(?<![A-Za-z0-9._])", s, "\\s*\\("),
                                           blk, perl = TRUE), logical(1)))) next
    kill <- c(kill, a:b); got <- c(got, v)
  }
  if (!length(kill)) break
  message(sprintf("  round %d: %d now-unused name(s): %s", rounds, length(got),
                  paste(got, collapse = ", ")))
  total <- total + length(got); L <- L[-kill]
}
message(sprintf("%d lines -> %d  (%d names removed over %d round(s))",
                length(L0), length(L), total, rounds - 1L))
if (!dry) writeLines(L, f)
