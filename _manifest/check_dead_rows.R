#!/usr/bin/env Rscript
## ms_final5/_manifest/check_dead_rows.R -- work computed inside a LIVE file that
## nothing quotes.
##
##     Rscript _manifest/check_dead_rows.R [results-dir]
##
## Why file-level checks cannot find this. check_deadweight asks whether a FILE has a
## reader. 09_auroc_vs_logistic_sensitivity/summary.csv had one, so every file in its
## chain looked alive -- and yet half of it was dead. The script emitted three domains,
## missense, noncoding and all; the supplementary note calls avl() exactly twice and
## both calls name "missense". The noncoding row was computed on every run, by a
## 290-line upstream script fitting phyloP, phastCons and Evo 2 AUROCs across six
## noncoding classes, and then read by nobody. Dropping it retired that whole script.
##
## What this looks for. Result tables carry a stratifying column -- domain, stratum,
## set, class, model, scope, comparison -- whose values ARE the units a reader quotes:
## avl("missense", ...), cpw("glucose-specific", ...), .m("all guides"). So each
## distinct value is looked for as a literal across every reader. A value that appears
## in no reader is a row computed for nobody.
##
## It reports, it does not delete. A reader can select a row through a variable rather
## than a literal -- `for (s in sets) ...` -- and that is invisible here, so every hit
## needs a look before anything goes. Treat the output as a list of questions.
## Single-row tables and columns with more than 24 distinct values are skipped: the
## first cannot have an unread row, the second is an identifier column, not a stratum.

args <- commandArgs(trailingOnly = TRUE)
setwd(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
                        commandArgs(FALSE), value = TRUE)[1]))), ".."))
RES <- if (length(args)) args[1] else "results"
if (!dir.exists(RES)) stop("no results directory: ", RES)

readers <- c(list.files(".", pattern = "[.]Rmd$", full.names = TRUE),
             list.files(c("analysis", "figures", "_scaffolds"), recursive = TRUE,
                        pattern = "[.](R|py)$", full.names = TRUE),
             list.files(".", pattern = "[.]py$", full.names = TRUE))
readers <- readers[!grepl("_archive|check_dead_rows", readers)]
src <- setNames(lapply(readers, function(f)
  paste(sub("(^|[^'\"])#.*$", "\\1", readLines(f, warn = FALSE)), collapse = "\n")), readers)

## Keys read through a constructed name (paste0/sprintf) are invisible to the literal
## search below; _manifest/dynamic_keys.txt lists them, each with where it is read.
DYNAMIC <- local({
  f <- "_manifest/dynamic_keys.txt"
  if (!file.exists(f)) character(0) else {
    l <- trimws(sub("#.*$", "", readLines(f, warn = FALSE)))
    sub("\\s.*$", "", l[nzchar(l)])
  }
})

STRAT <- c("domain", "stratum", "set", "class", "model", "scope", "comparison",
           "block", "group", "label", "kind", "arm", "subset", "term", "metric")

files <- list.files(RES, recursive = TRUE, full.names = TRUE, pattern = "[.]csv$")
hits <- list()
for (f in files) {
  d <- tryCatch(utils::read.csv(f, nrows = 4000, check.names = FALSE,
                                stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || !nrow(d) || nrow(d) < 2L) next
  owner <- basename(dirname(f))
  ## Key/value lookups only. A two- or three-column metric/value table is a lookup:
  ## a reader asks for one key by name, so a key nothing names is dead. A wide data
  ## table is the opposite -- a figure plots every row without naming any -- and
  ## treating its label column the same way flags every strain in the validation panel
  ## as unquoted when a panel draws all of them. That distinction is the difference
  ## between a real finding and twenty false ones.
  if (!(ncol(d) <= 3L && any(c("value", "n", "x") %in% names(d)))) next
  for (col in intersect(names(d), STRAT)) {
    v <- unique(as.character(d[[col]]))
    v <- v[!is.na(v) & nzchar(v) & nchar(v) < 48]
    ## The 24-value cap is for strata, not keys. A many-valued stratum column is an
    ## identifier, but the metric column of a key/value lookup is exactly the case this
    ## check exists for, and it is usually LONG -- 08_noncoding/01's numbers.csv has
    ## ~70 keys. The cap skipped every numbers.csv over 24 rows, which is why this
    ## reported "every stratum quoted" while futr_genes, ed_3utr_rho and a dozen others
    ## were written and never read (found 2026-11-11).
    if (length(v) < 2L || (length(v) > 24L && col != "metric")) next
    dead <- character(0)
    for (x in v) {
      seen <- x %in% DYNAMIC
      for (r in names(src)) {
        if (grepl(paste0("/", owner, "[.](R|py)$"), r)) next      # the producer
        ## Whole token, not substring. fixed = TRUE counted a key as read whenever a
        ## LONGER key containing it was quoted -- ade1_wt_gal_red live because the
        ## prose names ade1_wt_gal_red_pct. Every count/percentage pair in the tree
        ## hid behind that, so this check was systematically optimistic.
        pat <- paste0("(?<![A-Za-z0-9._])", gsub("([.])", "\\\\\\1", x),
                      "(?![A-Za-z0-9._])")
        if (grepl(pat, src[[r]], perl = TRUE)) { seen <- TRUE; break }
      }
      if (!seen) dead <- c(dead, x)
    }
    if (length(dead) && length(dead) < length(v))
      hits[[length(hits) + 1]] <- data.frame(
        file = sub(paste0("^", RES, "/"), "", f), col = col,
        dead = paste(dead, collapse = " | "),
        n_dead = length(dead), n_total = length(v))
  }
}

if (!length(hits)) {
  message("every stratum of every result table is quoted somewhere")
  quit(status = 0)
}
h <- do.call(rbind, hits)
h <- h[order(-h$n_dead), ]
message("ROWS COMPUTED BUT NEVER QUOTED: ", nrow(h), " table/column pair(s)\n")
for (i in seq_len(nrow(h)))
  message(sprintf("  %-58s %s: %d of %d unquoted\n      %s",
                  h$file[i], h$col[i], h$n_dead[i], h$n_total[i], h$dead[i]))
message("\nA reader may select rows through a variable, which is invisible here.",
        "\nCheck each before removing anything.")
