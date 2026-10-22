## Manuscript section: "Variants in the pheromone cascade act in both directions."
##
## DO PREMATURE STOPS AND MISSENSE POINT OPPOSITE WAYS IN THE MAPK MODULE?
##
## The figure-5 tracks show it by eye: in STE7 and STE11 the stops sit above zero and the
## nonsynonymous variants below. Until now that was asserted and never tested, and the
## only numbers behind it were counts of SIGNIFICANT calls -- 3 enriching stops against 3
## depleting missense in STE7. Conditioning on significance is the weak way to ask: it
## throws away most of the data and it selects on the thing being measured.
##
## This asks the same question of EVERY scored variant in these genes, significant or not.
## Two statistics, on the same rows:
##
##   SIGN   fraction with a positive point estimate, stops vs nonsynonymous, Fisher.
##          Assumes nothing about the effect distribution and does not care that a
##          handful of variants have very large estimates. This is the primary.
##   MEAN   Welch t on the effect in %/gen, as the companion that keeps the magnitude.
##
## THE GENOME-WIDE ARM IS THE POINT, not context. Across non-essential genes, premature
## stops are MORE depleted than nonsynonymous -- the ordinary direction, and strongly so.
## If the module's result were a general property of how the screen scores stops, it would
## appear there too. It does not; the sign reverses. That contrast is what makes the
## module's pattern a result rather than a quirk of the class.
##
## WHY NOT A LOSS-OF-FUNCTION STORY. A premature stop is the cleanest null allele the
## screen makes. If a missense in the same protein depletes while the stops enrich, the
## missense cannot be acting by removing the protein, because removing the protein is what
## the stops do and it goes the other way.
##
## Inputs:  cbe_df (frozen)
## Outputs: results/09_gof_biology/08_stop_vs_missense_sign/
##            stop_vs_missense_sign.csv
source("load_frozen.R")

suppressMessages({library(data.table)})
source("_scaffolds/units.R")

OUT <- "results/09_gof_biology/08_stop_vs_missense_sign"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

CAS <- c("STE5", "STE7", "STE11")
d <- data.table::copy(cbe_df)

## Every scored variant of either class. No FDR filter anywhere in this script.
v <- d[CONSEQUENCE %chin% c("stop_gained", "nonsynonymous") & !is.na(estimate)]
v[, pct := pct_per_gen(estimate)]
v[, cls := factor(CONSEQUENCE, c("stop_gained", "nonsynonymous"),
                  c("stop", "nonsynonymous"))]
v[, pos := pct > 0]

## one row per gene, plus the pooled module and the genome-wide arm
grps <- c(lapply(CAS, function(g) list(lab = g, dt = v[ALIAS == g])),
          list(list(lab = "MAPK module", dt = v[ALIAS %chin% CAS])),
          list(list(lab = "genome-wide non-essential", dt = v[essential == FALSE])))

res <- rbindlist(lapply(grps, function(g) {
  x <- g$dt
  tab <- table(factor(x$cls, c("stop", "nonsynonymous")), factor(x$pos, c(TRUE, FALSE)))
  ft  <- fisher.test(tab)
  tt  <- tryCatch(t.test(pct ~ cls, data = x), error = function(e) NULL)
  data.table(
    group          = g$lab,
    n_stop         = sum(x$cls == "stop"),
    n_nonsyn       = sum(x$cls == "nonsynonymous"),
    pct_pos_stop   = round(100 * mean(x[cls == "stop"]$pos), 1),
    pct_pos_nonsyn = round(100 * mean(x[cls == "nonsynonymous"]$pos), 1),
    or_sign        = unname(ft$estimate),
    p_sign         = ft$p.value,
    mean_stop      = round(mean(x[cls == "stop"]$pct), 3),
    mean_nonsyn    = round(mean(x[cls == "nonsynonymous"]$pct), 3),
    p_mean         = if (is.null(tt)) NA_real_ else tt$p.value)
}))
res[, diff_pct_pos := pct_pos_stop - pct_pos_nonsyn]

fwrite(res, file.path(OUT, "stop_vs_missense_sign.csv"))
cat("\n== fraction with a positive point estimate, stops vs nonsynonymous ==\n")
print(res[, .(group, n_stop, n_nonsyn, pct_pos_stop, pct_pos_nonsyn,
              diff_pct_pos, or_sign = round(or_sign, 2), p_sign = signif(p_sign, 3))])
cat("\n== mean effect companion ==\n")
print(res[, .(group, mean_stop, mean_nonsyn, p_mean = signif(p_mean, 3))])
cat("\nsaved to", OUT, "\n")

