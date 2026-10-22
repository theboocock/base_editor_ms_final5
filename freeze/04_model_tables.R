#!/usr/bin/env Rscript
## freeze/04_model_tables.R -- the three cache tables that the scaffolds reach for by a
## path they BUILD rather than quote.
##
## WHY THESE WERE MISSED THE FIRST TIME. check_selfcontained.R looks at quoted strings
## containing a slash. All three of these are assembled from pieces --
##
##     file.path("data", "cache", "offtarget_load.qs")
##
## -- so no single string has a slash in it and the scan saw nothing. The tree passed the
## self-containment check while three tables were still being read out of the pipeline
## repo. The checker now walks R/ as well and understands this construction; these are
## the tables it should have caught.
##
## WHAT THE MISS COST, CONCRETELY. yeastedit::attach_offtarget_flags() does not fail when its cache
## is absent. It warns and sets ot_loose = 0 for every row, after which
## attach_editing_covariates() drops the column as zero-variance and the fit proceeds
## with one covariate fewer. So 01_class_severity_stats.R ran green and wrote
## syn_vs_nonsyn_adjusted.csv with p_cov = 1.83e-50 where ms_final4 gives 1.64e-50. Every
## raw statistic matched exactly; only the adjusted ones moved, which is precisely the
## signature that is easy to read as rounding and let through. Caught by byte-comparing
## against ms_final4 rather than by anything failing.
##
##   offtarget_load.qs               guide -> n_near_le3, the ot_loose covariate
##   cbe_gene_stat_joint_ms3.qs      the joint fixed-effect gene score, SUPERSEDED
##   cbe_gene_stat_joint_ms3_cov.qs  its covariate-adjusted repeat
##
## THE _ms3 PAIR IS NOT THE REPORTED GENE SCORE. manuscript.Rmd says so outright at the
## class-balanced block: "This is the REPORTED gene score. The joint fixed-effect table
## it replaced is not read anywhere in the Methods." cbe_gene_stat_joint is never named
## in either Rmd. The reported score is 06_gene_level/02_gene_score.R's class-balanced
## table, which does not use this pair at all.
##
## It is still frozen because _scaffolds/gene_score.R loads it and two 09_gof_biology
## scripts genuinely read it. Every other consumer sources that scaffold and references
## nothing from it. If the 09_gof_biology audit clears those two, this pair and the
## gene_score.R scaffold can both go.
##
## These are also NOT cbe_gene_stat_joint.qs, which freeze/01 carries separately
## (5,947 rows vs 5,960).
##
## Output: data/frozen/{offtarget_load,cbe_gene_stat_joint_ms3,cbe_gene_stat_joint_ms3_cov}.qs

suppressPackageStartupMessages({ library(data.table); library(qs2) })
setDTthreads(1)

PIPE <- "/media/theboocock/Data/Dropbox/Postdoc/projects/baseeditor/2025_jan"
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

copy_table <- function(name, check) {
  src <- file.path(PIPE, "data", "cache", name)
  if (!file.exists(src)) stop("[freeze/04] missing pipeline input: ", src)
  x <- qs2::qs_read(src)
  check(x)
  dst <- file.path(OUT, name)
  qs2::qs_save(x, dst)
  cat(sprintf("[freeze/04] %-34s %7s rows  %.1f MB\n",
              name, format(nrow(x), big.mark = ","), file.size(dst) / 1024^2))
}

## The two columns yeastedit::attach_offtarget_flags joins on. Without n_near_le3 the flag it
## builds is all zero, which is the silent failure this script exists to remove.
copy_table("offtarget_load.qs", function(x)
  stopifnot(all(c("guide", "n_near_le3") %in% names(x))))

## gene_score.R reads both or rebuilds both; in this tree there is no rebuild path, so
## they travel together and are checked for the columns it goes on to use.
gene_cols <- function(x)
  stopifnot(all(c("GENEID", "p", "padj") %in% names(x)), nrow(x) > 5000L)
copy_table("cbe_gene_stat_joint_ms3.qs",     gene_cols)
copy_table("cbe_gene_stat_joint_ms3_cov.qs", gene_cols)

cat("[freeze/04] done\n")
