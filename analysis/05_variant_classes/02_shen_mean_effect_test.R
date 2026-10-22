## Effect-size distribution by variant class, as a quantile grid for the figure.
##
## WHAT THIS USED TO BE. It was the Shen central-tendency test: class means and medians
## with gene-cluster bootstraps, the syn-vs-nonsyn contrast, the distance-to-neutral
## comparison and a quantile regression, across eight output tables. Seven of the eight
## reached no reader, and the eighth -- median_contrast.csv -- held three numbers that
## 03_shen_median_adjusted.R already emits BIT-IDENTICALLY from its unadjusted fit
## (-0.070332364006 and -0.201160653407 %/gen, fold 2.860143495113). An rq() on a single
## two-level factor IS the per-class sample median, so the two agree by construction,
## not by luck. The manuscript now takes all four of its numbers -- the two medians, the
## fold and the P -- from 03, which is the fit the adjusted comparison beside it uses.
## That left this script with one job, and it went from 950s to seconds.
##
## WHY A QUANTILE GRID AND NOT THE RAW ESTIMATES. It pins the ECDF exactly, keeps the
## figure script self-contained (no variant cache to load), and is a few kB. The
## non-targeting controls go in as the neutral reference, so the panel shows both the
## syn-vs-nonsyn gap and each class's distance from neutral -- the two things the
## paragraph claims. That framing is Shen's own: they report the two distributions as
## distinct but with near-identical central tendency (medians 0.989 vs 0.988, both far
## closer to each other than to the neutral expectation of 1), so a reader needs to see
## where neutral sits to judge it.
##
## bases.edited == 1 is NOT stratified here. It was, for the central-tendency tests,
## because synonymous variants carry systematically fewer edited bases (1.10 vs 1.56)
## and that is definitional rather than biological. The figure draws the pooled
## distributions; 03 is where the stratified repeat lives.
##
## Output: results/05_variant_classes/02_shen_mean_effect_test/
##           effect_ecdf_by_class.csv   quantile grid, 3 classes x 199 probabilities

source("load_frozen.R")
source("_scaffolds/units.R")  # HOURS_PER_GENERATION, pct_per_gen()
suppressPackageStartupMessages({ library(data.table) })

OUT <- ms_results("05_variant_classes", "02_shen_mean_effect_test")
set.seed(1L)

KEEP <- c("stop_gained", "nonsynonymous", "synonymous", "noncoding")
cb <- as.data.table(cbe_df)[is_variant_rep == TRUE & CONSEQUENCE %in% KEEP &
                            !is.na(estimate) & !is.na(model_gene_id)]
ctrl <- as.data.table(rguide_df)[!is.na(estimate), estimate]
cat(sprintf("[02c] %d variants, %d genes, %d non-targeting controls\n",
            nrow(cb), uniqueN(cb$model_gene_id), length(ctrl)))


## ── effect distribution per class, for the main figure ──────────────────────
## A fine quantile grid rather than raw estimates: it pins the ECDF exactly, keeps
## the figure script self-contained (no variant cache), and is a few kB. The
## non-targeting controls go in as the neutral reference, so the panel shows both
## the syn-vs-nonsyn gap and each class's distance from neutral -- the two things
## the paragraph claims.
PRB <- seq(0.005, 0.995, by = 0.005)
ecdf_rows <- rbindlist(c(
  lapply(c("synonymous", "nonsynonymous"), function(cl)
    data.table(class = cl, p = PRB,
               pct_gen = pct_per_gen(quantile(cb[CONSEQUENCE == cl, estimate],
                                              PRB, na.rm = TRUE)))),
  list(data.table(class = "non-targeting control", p = PRB,
                  pct_gen = pct_per_gen(quantile(ctrl, PRB, na.rm = TRUE))))))
fwrite(ecdf_rows, file.path(OUT, "effect_ecdf_by_class.csv"))
cat(sprintf("\nECDF grid written: %d rows over %d classes\n",
            nrow(ecdf_rows), uniqueN(ecdf_rows$class)))

cat(sprintf("\nsaved to %s/\n", OUT))
