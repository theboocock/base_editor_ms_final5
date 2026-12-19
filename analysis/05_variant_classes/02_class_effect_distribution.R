## Effect-size distribution by variant class, as a quantile grid for the figure.
##
## What this used to be. It was the Shen central-tendency test: class means and medians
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
## Why a quantile grid and not the raw estimates. It pins the ECDF exactly, keeps the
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
## Output: results/05_variant_classes/02_class_effect_distribution/
##           effect_ecdf_by_class.csv   quantile grid, 3 classes x 199 probabilities

source("load_frozen.R")
source("_scaffolds/units.R")  # HOURS_PER_GENERATION, pct_per_gen()
suppressPackageStartupMessages({ library(data.table) })

OUT <- ms_results("05_variant_classes", "02_class_effect_distribution")
set.seed(1L)

KEEP <- c("stop_gained", "nonsynonymous", "synonymous", "noncoding")
cb <- as.data.table(cbe_df)[is_variant_rep == TRUE & CONSEQUENCE %in% KEEP &
                            !is.na(estimate) & !is.na(model_gene_id)]
ctrl <- as.data.table(rguide_df)[!is.na(estimate), estimate]
cat(sprintf("[02] %d variants, %d genes, %d non-targeting controls\n",
            nrow(cb), uniqueN(cb$model_gene_id), length(ctrl)))


## The median bootstrap is back (2026-10-21, same day it was cut). Collapsing this
## script to the ECDF grid was wrong: METHODS.Rmd:745-747 quotes the fold and its 95%
## CI -- shen_med$fold, $fold_ci_lo, $fold_ci_hi -- and the fold interval exists only
## here. 03's bootstrap puts its interval on the DIFFERENCE in %/gen, not on the ratio,
## so it cannot stand in. The cut was made on a scan that read manuscript.Rmd alone;
## METHODS.Rmd is a CHILD document, so names defined in the parent are in scope for it
## and a name used only in the child looked dead. The knit caught it, nothing else did.
##
## What stayed cut, because it really is unread: the 2,000-replicate mean bootstrap,
## the per-essentiality repeat of this median bootstrap, the quantile regression, the
## distance-to-neutral table and the syn-vs-nonsyn KS. 950s -> ~45s, not -> 9s.

## not a ratio of sums, so there are no sufficient statistics to resample: gene ->
## row indices are precomputed once and the values gathered per replicate. Fewer
## replicates than the mean bootstrap because each one is far more expensive.
boot_class_medians <- function(d, n_boot = 1000L) {
  genes <- unique(d$model_gene_id)
  idx   <- split(seq_len(nrow(d)), d$model_gene_id)
  cls   <- d$CONSEQUENCE; est <- d$estimate
  out <- matrix(NA_real_, n_boot, length(KEEP), dimnames = list(NULL, KEEP))
  for (i in seq_len(n_boot)) {
    rows <- unlist(idx[sample(genes, length(genes), replace = TRUE)], use.names = FALSE)
    e <- est[rows]; c2 <- cls[rows]
    for (cl in KEEP) {
      v <- e[c2 == cl]
      if (length(v)) out[i, cl] <- stats::median(v)
    }
  }
  out
}

STRATA <- list(list("all guides", cb), list("bases.edited==1", cb[bases.edited == 1]))

## Median contrast: the direct analogue of Shen's reported statistic. Difference and
## fold are both bootstrapped within replicate, so the gene resampling is shared.
med <- rbindlist(lapply(STRATA, function(s) {
  d  <- s[[2]]; bm <- boot_class_medians(d)
  ok <- is.finite(bm[, "synonymous"]) & is.finite(bm[, "nonsynonymous"])
  dif  <- bm[ok, "nonsynonymous"] - bm[ok, "synonymous"]
  fold <- bm[ok, "nonsynonymous"] / bm[ok, "synonymous"]
  ms <- stats::median(d[CONSEQUENCE == "synonymous",    estimate])
  mn <- stats::median(d[CONSEQUENCE == "nonsynonymous", estimate])
  data.table(set = s[[1]], n_boot = sum(ok),
             median_syn_pct_gen    = pct_per_gen(ms),
             median_nonsyn_pct_gen = pct_per_gen(mn),
             diff_pct_gen  = pct_per_gen(mn - ms),
             diff_ci_lo    = pct_per_gen(unname(quantile(dif, 0.025))),
             diff_ci_hi    = pct_per_gen(unname(quantile(dif, 0.975))),
             fold          = mn / ms,
             fold_ci_lo    = unname(quantile(fold, 0.025)),
             fold_ci_hi    = unname(quantile(fold, 0.975)),
             p_boot = max(2 * min(mean(dif >= 0), mean(dif <= 0)), 1 / sum(ok)))
}))
fwrite(med, file.path(OUT, "median_contrast.csv"))
cat("\n=== MEDIAN contrast (Shen's reported statistic), gene-bootstrap ===\n")
print(med, class = FALSE, digits = 3)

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
