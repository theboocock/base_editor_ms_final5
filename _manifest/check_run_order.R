#!/usr/bin/env Rscript
## ms_final5/_manifest/check_run_order.R
##
## The execution order in run_all.R is a dependency graph maintained by hand, and until
## 2026-10-21 nothing checked it. Four bugs were sitting in it, and none could be found
## by running the tree the way it is normally run -- an incremental run finds the
## previous run's files already on disk, so a script that reads a LATER script's output
## succeeds every time. Only a run against an empty results/ exposes them, and that run
## costs an hour, stops at the first one, and tells you nothing about the other 45
## scripts behind it. This check is that run, done statically, in under a second.
##
## What it found the first time:
##   05_variant_classes/09_auroc_vs_logistic  read 07 and 08   (killed the clean run)
##   06_gene_level/06_gal_pathway_recovery    read 02_gene_score, which ran later
##   08_noncoding/03_subclass_rate_adjustment read 10_natural_variants/03
##   06_gene_level/03_gene_reproducibility    listed under its PRE-RENUMBER name, so it
##                                            never ran at all -- and the manuscript
##                                            read of its table sits in a tryCatch
##
## The dependencies themselves are mostly not the problem. 14 of 62 scripts read another
## script's results, and 12 of those cannot be written any other way: the
## 11_validation_panel chain is a wet-lab workflow (traces -> colony calls -> report)
## that no amount of frozen screen data can reconstruct, and 09_auroc_vs_logistic exists
## precisely to join two other scripts' tables. What was wrong was that the order
## encoding them was unverified, not that they exist.
##
##     Rscript _manifest/check_run_order.R
##
## Exit 1 on any forward dependency or any listed script that is missing.

setwd(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
                        commandArgs(FALSE), value = TRUE)[1]))), ".."))

L <- readLines("run_all.R", warn = FALSE)
s <- grep("^ANALYSIS <- c\\(", L)
e <- grep("^\\)", L); e <- e[e > s][1]
scripts <- regmatches(L[s:e], regexpr("analysis/[A-Za-z0-9_/]+\\.R", L[s:e]))
key <- sub("^analysis/(.*)\\.R$", "\\1", scripts)

## 1. every listed script must exist. run_all.R used to SKIP a missing one with a
##    message, which is how a renumbered script came to be dropped silently.
missing <- scripts[!file.exists(scripts)]

## 1b. AND EVERY SCRIPT ON DISK MUST BE LISTED. This check validated only the scripts
##     IN the list for its first few hours of life, and so could not see the opposite
##     failure: a script sitting in analysis/ that nothing ever runs. There were five,
##     every one of them live -- 08_noncoding/02_noncoding_rates_and_loci feeds fig2A,
##     a MAIN figure panel, plus three analysis scripts; 09_gof_biology/06_panel_criterion
##     feeds manuscript.Rmd; 11_validation_panel/03_editing_survival feeds two scripts
##     that ARE listed. The tree as listed could not build itself, and no clean run
##     would have said so until it reached them.
##
##     _archive/ and _-prefixed helpers are excluded: they are deliberately not run.
ondisk <- list.files("analysis", recursive = TRUE, pattern = "[.]R$")
ondisk <- ondisk[!grepl("_archive|(^|/)_", ondisk)]
unlisted <- setdiff(file.path("analysis", ondisk), scripts)

## 2. results/<section>/<dir> is produced by analysis/<section>/<dir>.R, so a read of
##    one whose producer sits LATER in the list is a forward dependency. Both spellings
##    are matched: the literal path, and the ms_results("<section>", "<dir>") form.
##    Comments are stripped first -- several scripts name a sibling in their header to
##    explain where a number came from, and that is documentation, not a read.
bad <- list()
for (i in seq_along(scripts)) {
  if (!file.exists(scripts[i])) next
  src <- gsub("(?m)^\\s*##.*$", "",
              paste(readLines(scripts[i], warn = FALSE), collapse = "\n"), perl = TRUE)
  h1 <- gsub("^results/", "", regmatches(src,
          gregexpr("results/[0-9]{2}_[A-Za-z0-9_]+/[0-9]{2}[A-Za-z0-9_]*", src))[[1]])
  two <- regmatches(src, gregexpr(
          '"[0-9]{2}_[A-Za-z0-9_]+"[[:space:]]*,[[:space:]]*"[0-9]{2}[A-Za-z0-9_]*"', src))[[1]]
  h2 <- if (length(two))
          vapply(two, function(z) paste(regmatches(z,
                   gregexpr("[0-9]{2}[A-Za-z0-9_]*", z))[[1]], collapse = "/"),
                 character(1), USE.NAMES = FALSE) else character(0)
  for (h in setdiff(unique(c(h1, h2)), key[i])) {
    j <- match(h, key)
    if (!is.na(j) && j > i)
      bad[[length(bad) + 1]] <- data.frame(at = i, script = scripts[i], needs = h, from = j)
  }
}

ok <- TRUE
if (length(missing)) {
  ok <- FALSE
  message("LISTED BUT MISSING: ", length(missing), "\n")
  for (m in missing) message("  ", m)
  message("")
}
if (length(unlisted)) {
  ok <- FALSE
  message("ON DISK BUT NEVER RUN: ", length(unlisted), "\n")
  for (m in unlisted) message("  ", m)
  message("\nAdd each to ANALYSIS in run_all.R, or move it to analysis/_archive/.\n")
}
if (length(bad)) {
  ok <- FALSE
  b <- do.call(rbind, bad)
  message("FORWARD DEPENDENCIES: ", nrow(b), "\n")
  for (i in seq_len(nrow(b)))
    message(sprintf("  [%2d] %-46s needs %s (produced at %d)",
                    b$at[i], basename(b$script[i]), b$needs[i], b$from[i]))
  message("\nMove the producer earlier, or the consumer later, in run_all.R's ANALYSIS.")
}
if (ok) message("RUN ORDER OK: ", length(scripts),
                " scripts, all present, all of analysis/ listed, no forward dependencies")
quit(status = if (ok) 0 else 1)
