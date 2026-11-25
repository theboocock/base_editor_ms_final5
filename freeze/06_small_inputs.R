#!/usr/bin/env Rscript
## freeze/06_small_inputs.R -- large upstream files that two scripts read a sliver of.
##
## figS_guide_model.R opened data/121725_BE/CBE_variant_statistic.csv to recover which
## guides are randomers, so it can exclude them from the guide-model panel. It reads
## three columns out of a large CSV and keeps a character vector. That vector is what is
## frozen here.
##
##   rnd <- unique(fread(..., select = c("guide","chr","CONSEQUENCE"))[
##            chr == "rndmer" | CONSEQUENCE == "randomer"]$guide)
##
## Output: data/frozen/randomer_guides.qs   (character vector)
##         data/frozen/scr1_fold.tsv        (the SCR1 rows of the RNAfold table)

suppressPackageStartupMessages({ library(data.table); library(qs2) })
setDTthreads(1)
source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## Since 2026-11-17 from the manifest build's cbe_full_export (the design universe),
## not 2025_jan's CBE_variant_statistic.csv, whose origin is untraced. Same 75 guides; the
## vector's order differs, and its one reader uses it as a set (%chin%).
##
## SORTED, so the frozen file does not depend on the export's row order. Both readers use
## it as a set -- figS_guide_model.R with %chin%, and 01_recovery_and_depletion.R
## recomputes its own copy from guide_universe -- so the order was never observable, but it
## WAS unstable: a clean rebuild (2026-11-24) produced the same 75 guides in a different
## order than the working build, which is a byte difference in a frozen artifact with no
## meaning behind it. Sorting removes the only way this file can differ between runs.
BUILD <- Sys.getenv("MS_FINAL5_BUILD",
                    file.path(dirname(PIPE), "base_editor_manifest", "build", "out"))
SRC <- file.path(BUILD, "cbe_full_export.qs")
if (!file.exists(SRC)) stop("[freeze/06] missing build input: ", SRC)
d <- as.data.table(qs2::qs_read(SRC)$df)[, .(guide, chr, CONSEQUENCE)]
rnd <- sort(unique(d[chr == "rndmer" | CONSEQUENCE == "randomer"]$guide))
stopifnot(length(rnd) > 0L, !anyNA(rnd))
f <- file.path(OUT, "randomer_guides.qs")
qs2::qs_save(rnd, f)
cat(sprintf("[freeze/06] %s randomer guides -> %s (%.1f KB)\n",
            format(length(rnd), big.mark = ","), f, file.size(f) / 1024))

## -- the SCR1 rows of the ncRNA fold table ----------------------------------
## 05_scr1_structure_domains.R and 06_srpdb_global_alignment.R both open
## results/rnafold_ncrna/ncrna_fold_scores.tsv -- 1.1 MB, every scored ncRNA, written by
## tools/rnafold_ncrna/02_score_ncrna_fold.py in the PARENT repo, not in ms_final4. Each
## then immediately filters to alias == "SCR1". That filter is applied here instead, so
## the tree carries the rows it uses rather than a tools/ output it cannot rebuild.
FOLD <- file.path(PIPE, "results", "rnafold_ncrna", "ncrna_fold_scores.tsv")
if (!file.exists(FOLD)) stop("[freeze/06] missing pipeline input: ", FOLD)
fo <- fread(FOLD)[alias == "SCR1"]
stopifnot(nrow(fo) > 0L, "ref_seq" %in% names(fo))
g <- file.path(OUT, "scr1_fold.tsv")
fwrite(fo, g, sep = "\t")
cat(sprintf("[freeze/06] SCR1 fold rows: %s of %s -> %s (%.1f KB)\n",
            format(nrow(fo), big.mark = ","),
            format(nrow(fread(FOLD, select = 1L)), big.mark = ","), g, file.size(g) / 1024))
