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
##   offtarget_load.qs        guide -> n_near_le3, the ot_loose covariate
##   cbe_gene_stat_joint.qs   the joint fixed-effect gene score (the _ms3 fit)
##
## THIS IS NOT THE REPORTED GENE SCORE. manuscript.Rmd says so outright at the
## class-balanced block: "This is the REPORTED gene score. The joint fixed-effect table
## it replaced is not read anywhere in the Methods." The reported score is
## 06_gene_level/02_gene_score.R's class-balanced table, which does not use this at all.
##
## It is frozen because two 09_gof_biology scripts genuinely read it --
## 02_mating_pathway_comprehensive and 03_stop_enriched_missense_depleted, both quoted in
## manuscript.Rmd -- and nothing else does.
##
## THE AUDIT THIS HEADER USED TO ASK FOR WAS RUN, 2026-10-22, and came out the other way
## round. Four of the six scripts that sourced _scaffolds/gene_score.R referenced nothing
## from it; the two 09_gof_biology ones needed it. So the scaffold went, not this table.
##
## Three files went with it, all confirmed unread:
##   cbe_gene_stat_joint_ms3_cov.qs  read only to print a count in gene_score.R's
##                                   startup message -- a model fit for one log line
##   cbe_gene_stat_joint.qs (fr/01)  a delayedAssign promise that gene_score.R assigned
##                                   over before anything forced it; never opened
##   cbe_gene_stat.qs (freeze/01)    appeared only in load_frozen.R's registry
##
## The survivor takes the name cbe_gene_stat_joint.qs so that one name means one table.
## It did not before: freeze/01 shipped a 5,960-row table under that name while every
## consumer saw this 5,947-row one, thirteen genes apart, with nothing to say so.
##
## Output: data/frozen/{offtarget_load,cbe_gene_stat_joint}.qs

suppressPackageStartupMessages({ library(data.table); library(qs2) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## `as` lets the frozen name differ from the cache name, which is the whole point for the
## gene table: the pipeline calls it _ms3 after the manuscript revision that produced it,
## and that suffix is what let a second table sit under the plain name.
copy_table <- function(name, check, as = name) {
  src <- file.path(PIPE, "data", "cache", name)
  if (!file.exists(src)) stop("[freeze/04] missing pipeline input: ", src)
  x <- qs2::qs_read(src)
  check(x)
  dst <- file.path(OUT, as)
  qs2::qs_save(x, dst)
  cat(sprintf("[freeze/04] %-34s %7s rows  %.1f MB\n",
              as, format(nrow(x), big.mark = ","), file.size(dst) / 1024^2))
}

## The two columns yeastedit::attach_offtarget_flags joins on. Without n_near_le3 the flag it
## builds is all zero, which is the silent failure this script exists to remove.
copy_table("offtarget_load.qs", function(x)
  stopifnot(all(c("guide", "n_near_le3") %in% names(x))))

## Checked for the columns the two 09_gof_biology readers go on to use: they take
## `effect` (renamed to gene_effect), `padj`, and GENEID as the join key.
gene_cols <- function(x)
  stopifnot(all(c("GENEID", "effect", "p", "padj") %in% names(x)), nrow(x) > 5000L)
copy_table("cbe_gene_stat_joint_ms3.qs", gene_cols, as = "cbe_gene_stat_joint.qs")

cat("[freeze/04] done\n")
