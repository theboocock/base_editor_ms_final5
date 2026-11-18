#!/usr/bin/env Rscript
## freeze/04_model_tables.R -- two tables the analysis reads by a path it BUILDS rather
## than quotes, now taken from the manifest build (since 2026-11-18; before that, copied
## out of 2025_jan's session cache, where nothing recorded how they were made).
##
##   offtarget_load.qs        guide -> n_near_le3, the ot_loose covariate. Built by
##                            `make offtarget-load` (yeastedit/tools/offtarget_load/
##                            01_scan.R). Read by _scaffolds/editing_covariates.R and
##                            04_fitness_genomewide/02_offtarget_confound.R.
##   cbe_gene_stat_joint.qs   the joint fixed-effect gene score. Built by
##                            build/02_callset.R. Read by 09_gof_biology/
##                            02_mating_pathway_comprehensive and
##                            03_stop_enriched_missense_depleted, both quoted in
##                            manuscript.Rmd, and nothing else.
##
## WHY THE OFF-TARGET TABLE IS CHECKED HARD. yeastedit::attach_offtarget_flags() used to
## warn and set ot_loose = 0 when its cache was absent; attach_editing_covariates() then
## dropped the column as zero-variance and every adjusted fit ran green with one
## covariate fewer (01_class_severity_stats wrote p_cov = 1.83e-50 instead of 1.64e-50;
## caught only by byte-comparing against ms_final4).
##
## THE GENE TABLE IS NOT THE REPORTED GENE SCORE. That is 06_gene_level/02_gene_score.R's
## class-balanced table, which does not use this one.
##
## $MS_FINAL5_BUILD overrides the build location, as in freeze/01.
## Output: data/frozen/{offtarget_load,cbe_gene_stat_joint}.qs

suppressPackageStartupMessages({ library(data.table); library(qs2) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
BUILD <- Sys.getenv("MS_FINAL5_BUILD",
                    file.path(dirname(PIPELINE_ROOT), "base_editor_manifest", "build", "out"))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

copy_table <- function(name, check) {
  src <- file.path(BUILD, name)
  if (!file.exists(src))
    stop("[freeze/04] missing ", src,
         "\n  build it: cd base_editor_manifest && make main", call. = FALSE)
  x <- qs2::qs_read(src)
  check(x)
  dst <- file.path(OUT, name)
  qs2::qs_save(x, dst)
  cat(sprintf("[freeze/04] %-26s %7s rows  %.1f MB\n",
              name, format(nrow(x), big.mark = ","), file.size(dst) / 1024^2))
}

## The two columns attach_offtarget_flags joins on, and a scan that found something:
## an all-zero n_near_le3 is the silent failure described above.
copy_table("offtarget_load.qs", function(x)
  stopifnot(all(c("guide", "n_near_le3") %in% names(x)), any(x$n_near_le3 > 0)))

## The columns the two 09_gof_biology readers use: `effect` (renamed to gene_effect),
## `padj`, and GENEID as the join key.
copy_table("cbe_gene_stat_joint.qs", function(x)
  stopifnot(all(c("GENEID", "effect", "p", "padj") %in% names(x)), nrow(x) > 5000L))

cat("[freeze/04] done\n")
