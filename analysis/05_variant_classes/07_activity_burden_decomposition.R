## Essential-gene premature stops as a ground-truth editing readout, used to
## decompose the confound-adjustment terms into three DISTINCT signals:
##   (1) editing activity        - does the guide edit at all?
##   (2) focal-edit dilution      - for fixed activity, competing cytosines in the
##                                  window lower the probability the specific
##                                  (lethal) C is installed
##   (3) off-canonical bystander  - editable C's at off-window positions, which do
##                                  not compete for the focal edit
##
## Logic: an essential-gene PTC is lethal IF installed, so its depletion is a
## phenotypic "did this guide edit?" readout, independent of the predicted
## forecast_be_score. We therefore regress essential-stop depletion on predicted
## activity + the position-tiered editable-cytosine burden and read off which
## term carries which signal. Motivates why the enrichment / class-comparison
## models adjust for activity AND canonical burden AND off-canonical burden
## (they are not redundant: see the canonical-tier sign reversal below).
##
## Output: results/05_variant_classes/07_activity_burden_decomposition/
##           quartile_rates.csv, decomposition_betas.csv, summary.csv

suppressPackageStartupMessages({ library(data.table) })
source("load_frozen.R")
OUT <- ms_results("05_variant_classes", "07_activity_burden_decomposition")

d <- copy(cbe_df)[is_variant_rep == TRUE]
e <- d[CONSEQUENCE == "stop_gained" & essential == TRUE &
       !is.na(estimate) & !is.na(FDR) & !is.na(forecast_be_score)]
e[, dep     := as.integer(FDR < 0.05 & estimate < 0)]
e[, n_high  := c_at_10 + c_at_16]                          # off-canonical {10,16}
e[, n_other := c_at_3 + c_at_9 + c_at_11 + c_at_12]        # off-canonical {3,9,11,12}
Z <- function(x) as.numeric(scale(x))

## ── activity-quartile depletion (validation: forecast_be = editing readout) ──
e[, q := cut(forecast_be_score, quantile(forecast_be_score, 0:4/4),
             include.lowest = TRUE, labels = c("Q1", "Q2", "Q3", "Q4"))]
qt <- e[, .(n = .N, dep_rate = round(mean(dep), 4),
            median_canonical_C = as.numeric(median(c_count_4_8))), by = q][order(q)]
fwrite(qt, file.path(OUT, "quartile_rates.csv"))

## ── joint decomposition: what predicts ACTUAL editing (essential-stop dep) ──
m  <- glm(dep ~ Z(forecast_be_score) + Z(c_count_4_8) + Z(n_high) + Z(n_other),
          e, family = binomial())
cm <- summary(m)$coef
mk <- function(term) list(or = exp(cm[term, 1]), p = cm[term, 4])
act <- mk("Z(forecast_be_score)"); can <- mk("Z(c_count_4_8)")
hi  <- mk("Z(n_high)");            ot  <- mk("Z(n_other)")
## canonical burden ALONE (marginal), to show the sign reversal vs conditional
can_alone_or <- exp(coef(glm(dep ~ Z(c_count_4_8), e, family = binomial()))[2])

betas <- data.table(
  term = c("activity (forecast_be)", "canonical burden {4-8}",
           "off-canonical {10,16}", "off-canonical {3,9,11,12}"),
  or_per_sd = round(c(act$or, can$or, hi$or, ot$or), 3),
  p = signif(c(act$p, can$p, hi$p, ot$p), 3))
fwrite(betas, file.path(OUT, "decomposition_betas.csv"))

sm <- data.table(
  metric = c("n_ess_stop", "dep_q1_pct", "dep_q4_pct",
             "or_activity", "p_activity",
             "or_canonical_alone", "or_canonical_cond", "p_canonical_cond",
             "or_high", "p_high", "or_other", "p_other"),
  value = c(nrow(e), 100 * qt[q == "Q1", dep_rate], 100 * qt[q == "Q4", dep_rate],
            round(act$or, 2), signif(act$p, 3),
            round(can_alone_or, 2), round(can$or, 2), signif(can$p, 3),
            round(hi$or, 2), signif(hi$p, 3), round(ot$or, 2), signif(ot$p, 3)))
fwrite(sm, file.path(OUT, "summary.csv"))

cat("=== essential-stop depletion by forecast_be quartile ===\n"); print(qt)
cat("\n=== decomposition (predict essential-stop depletion) ===\n"); print(betas)
cat(sprintf("\ncanonical burden OR: alone=%.2f  conditional on activity=%.2f (sign reversal)\n",
            can_alone_or, can$or))
