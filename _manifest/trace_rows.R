#!/usr/bin/env Rscript
## ms_final5/_manifest/trace_rows.R -- for ONE key/value result table, show who reads
## each row.
##
##     Rscript _manifest/trace_rows.R results/<dir>/<file>.csv
##
## check_dead_rows.R says WHICH rows look unread, across the whole tree. This says WHY,
## for one table: it prints each key beside the line that quotes it, so the judgement
## call ("is this reachable through a variable I cannot see?") is made against the
## reader's actual source rather than against a yes/no.
##
## It also prints how the table is BOUND -- `x <- read_csv(...)`, deframe(), setNames()
## -- because that determines whether a literal-key search is even the right question.
## A table read into a wide data frame and plotted whole has no unread rows by this
## measure and should not be judged by it.

args <- commandArgs(trailingOnly = TRUE)
setwd(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
                        commandArgs(FALSE), value = TRUE)[1]))), ".."))
if (!length(args)) stop("usage: trace_rows.R results/<dir>/<file>.csv")
f <- args[1]
if (!file.exists(f)) stop("no such file: ", f)

d <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
keys <- as.character(d[[1]])

readers <- c(list.files(".", pattern = "[.]Rmd$", full.names = TRUE),
             list.files(c("analysis", "figures", "_scaffolds"), recursive = TRUE,
                        pattern = "[.](R|py)$", full.names = TRUE))
readers <- readers[!grepl("_archive", readers)]
own <- paste0(basename(dirname(f)), ".(R|py)$")
readers <- readers[!grepl(own, readers)]
src <- setNames(lapply(readers, function(r)
  sub("(^|[^'\"])#.*$", "\\1", readLines(r, warn = FALSE))), readers)

## how is the table bound?
stem <- sub("^results/", "", f)
cat("== BINDINGS of ", stem, " ==\n", sep = "")
nb <- 0L; binders <- character(0)
## A BINDER NAMES THE TABLE EITHER WAY. The path literal
## "results/12_replication/06_ung1_editor_cost/numbers.csv" is one form; the figures
## use the other, ms_results("12_replication", "06_ung1_editor_cost"). Matching only
## the literal dropped fig3A and fig3B from the reader set and reported four of their
## rows UNREAD -- a false negative, which is the dangerous direction here, because it
## argues for deleting something live. Both forms count.
subdir <- basename(dirname(f))
for (r in names(src)) {
  hit <- union(grep(stem, src[[r]], fixed = TRUE),
               grep(subdir, src[[r]], fixed = TRUE))
  for (i in hit) {
    cat(sprintf("   %s:%d  %s\n", sub("^[.]/", "", r), i, trimws(src[[r]][i])))
    nb <- nb + 1L
  }
  if (length(hit)) binders <- c(binders, r)
}
if (!nb) cat("   (nothing names this path -- the reader may build it from parts)\n")

## ONLY FILES THAT BIND THIS TABLE COUNT AS READERS. A first version searched every
## file in the tree for each key, and reported `n_enriched` as read by seven scripts --
## every one of which had its own local variable of that name and never opened this
## table. A generic key is a word, not an address. So the search is restricted to the
## files listed above, the ones that actually name this path; a reader that builds the
## path from parts shows up there as "nothing names this path" and has to be chased by
## hand.
src <- src[names(src) %in% binders]

## WHOLE KEYS, NOT SUBSTRINGS. fixed = TRUE reported ade2_wt_gal_red as read, because
## the prose quotes ade2_wt_gal_red_pct and the shorter key is a prefix of the longer
## one. Every such pair -- *_pct beside its count, *_p beside *_pct -- reads as live
## when it is dead. The key has to be matched as a whole token, which is the same
## boundary discipline the other checkers here already had to learn.
.whole <- function(k, lines) {
  pat <- paste0("(?<![A-Za-z0-9._])", gsub("([.])", "\\\\\\1", k), "(?![A-Za-z0-9._])")
  grep(pat, lines, perl = TRUE)
}

cat("\n== ROWS (", length(keys), ") ==\n", sep = "")
dead <- character(0)
for (k in keys) {
  where <- character(0)
  for (r in names(src)) {
    i <- .whole(k, src[[r]])
    if (length(i)) where <- c(where, sprintf("%s:%d", sub("^[.]/", "", r), i[1]))
  }
  if (!length(where)) { dead <- c(dead, k); cat(sprintf("   %-34s UNREAD\n", k)) }
  else cat(sprintf("   %-34s %s\n", k, paste(where, collapse = ", ")))
}
cat(sprintf("\n%d of %d rows unread\n", length(dead), length(keys)))
if (length(dead)) cat("   ", paste(dead, collapse = " "), "\n")
