#!/usr/bin/env Rscript
## freeze/12_guide_tally.R -- the per-guide library census behind figS_screen_design B/C.
##
## WHAT THIS REPLACES. figS_screen_design reads guide_tally_summary.csv: 353,268 guides
## x (n_barcodes, t0_umi, total_umi), 11 MB. **No script in any tree wrote it.** Searched
## ms_final, ms_final2, ms_final3, ms_final4 and the pipeline: the name occurs only in
## the two scripts that READ it. It was summarised once, by hand, and committed as a
## result -- so two panels of a supplementary figure rested on a file no committed code
## could rebuild. This is the second instance of that pattern, after
## 09_class_balanced_gene_score.
##
## THE SOURCE IS ALREADY THE FILTERED TABLE, which is the part worth getting right.
## ms_final4's comment warns that "summarising from the raw tally instead would have to
## re-derive the min30/min3 filter and would answer a different question".
## data/121725_BE/CBE_longdata.qs IS the post-filter per-guide data the Poisson fits ran
## on -- a NAMED LIST of 353,268 data.tables, one per guide, keyed <gRNA, barcode>:
##
##     gRNA  barcode  name(sample)  value(UMIs)  tot  t(0/24/48/72/96)  off
##
## So this aggregates; it never re-derives the filter, and the trap the comment points
## at does not arise.
##
##   n_barcodes  distinct barcoded lineages carrying the guide
##   t0_umi      UMIs at t = 0, before induction -- the evenness panel
##   total_umi   UMIs summed over all five timepoints
##
## LEGACY qs, NOT qs2. qs2::qs_read refuses this file outright ("qs-legacy format
## detected"); it needs qs::qread, and the read alone takes ~4 minutes. qs is in
## requirements.txt for this one script. The output is written as plain CSV, the same
## format the figure already expects.
##
## Output: data/frozen/guide_tally_summary.csv

suppressPackageStartupMessages({ library(data.table); library(qs) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## screenfit's build of the 121725 longdata (make -C screenfit longdata_121725),
## identical() to 2025_jan's data/121725_BE/CBE_longdata.qs, which this read until
## 2026-11-17. $MS_FINAL5_LONGDATA overrides.
src <- Sys.getenv("MS_FINAL5_LONGDATA", file.path(dirname(HERE), "screenfit", "results",
                  "screen_121725", "CBE_longdata.qs"))
if (!file.exists(src)) stop("[freeze/12] missing ", src,
                          "\n  build it: make -C screenfit longdata_121725", call. = FALSE)

message("[freeze/12] reading CBE_longdata.qs (240 MB, legacy qs, ~4 min)...")
L <- qs::qread(src)
message(sprintf("[freeze/12] %s guides", format(length(L), big.mark = ",")))

e <- L[[1]]
if (!all(c("barcode", "value", "t") %in% names(e)))
  stop("[freeze/12] per-guide table lacks barcode/value/t; schema changed")

message("[freeze/12] aggregating...")
m <- vapply(L, function(d)
  c(uniqueN(d$barcode), sum(d$value[d$t == 0]), sum(d$value)),
  numeric(3), USE.NAMES = FALSE)

tally <- data.table(guide      = names(L),
                    n_barcodes = as.integer(m[1, ]),
                    t0_umi     = as.integer(m[2, ]),
                    total_umi  = as.integer(m[3, ]))

## THE PUBLISHED CHECK. figS_screen_design prints the barcode median and IQR straight
## into panel B, and ms_final4's comment names three independent sources that agree on
## 28 (this table, the nbarcodes column of CBE_variant_statistic.csv over 351,286
## guides, and the second screen). If this moves, the aggregation is wrong.
med <- median(tally$n_barcodes); iqr <- quantile(tally$n_barcodes, c(0.25, 0.75))
if (med != 28 || iqr[1] != 24 || iqr[2] != 33)
  stop(sprintf("[freeze/12] barcode median %s IQR %s-%s; expected 28 and 24-33",
               med, iqr[1], iqr[2]))

dst <- file.path(OUT, "guide_tally_summary.csv")
fwrite(tally, dst)

cat(sprintf("[freeze/12] guide_tally_summary.csv  %s guides  %.1f MB\n",
            format(nrow(tally), big.mark = ","), file.size(dst) / 1024^2))
cat(sprintf("[freeze/12] barcodes median %d IQR %d-%d | t0 UMIs median %d | %.1f%% within 2-fold\n",
            med, iqr[1], iqr[2], median(tally$t0_umi),
            100 * mean(tally$t0_umi >= median(tally$t0_umi) / 2 &
                       tally$t0_umi <= median(tally$t0_umi) * 2)))
