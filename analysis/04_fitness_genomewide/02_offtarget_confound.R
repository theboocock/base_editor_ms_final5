## Is off-target editing a confounder of the depletion signal?
##
## Companion to 05_offtarget_edit_predictions.R (per-construct QC). This asks the
## population question: does off-target load bias the measured depletion, the way
## edit-burden does? If guides with off-targets deplete MORE, off-target inflates
## the signal (a false-positive confound) and should be controlled/filtered.
##
## Two off-target metrics, both genome-wide:
##   strict = guidePAM12PMcount > 1        (a perfect seed+PAM match elsewhere)
##   loose  = offtarget_load n_near_le3 >0 (>=1 site within <=3 total mismatches,
##            valid NGG/NAG PAM; from data/frozen/offtarget_load.qs)
## Per class, logistic depletion ~ off-target + activity + tiered burden.
## Plus a covariate test: does adding off-target change the burden-free class
## estimates? (redundancy check vs the tiered burden).
##
## ms_final4: the outcome is the one callset
##   dep_raw := FDR < 0.05 & estimate < 0
##
## NO SEPARATE `_cov` SENSITIVITY EXISTS HERE: every model in this script ALREADY
## enters the editing nuisances as covariate terms (activity `az`, in-window edit
## count `n_be`, and the two elevated off-window burden tiers `n_high` /
## `n_other`), so a covariate-augmented refit would be the same fit.
##
## Result (documented for the supplement): off-target does NOT inflate depletion
## at either stringency (OR <= 1 in every class except nonsynonymous, where it is
## ~1.0, i.e. if anything DOWNWARD -- multi-targeting guides edit each site less
## efficiently and under-detect depletion), and once the tiered burden is in the
## model off-target adds nothing (class estimates unchanged). So it is not a
## covariate/filter -- confined to per-construct validation.
##
## Inputs:  cbe_df (frozen), data/frozen/offtarget_load.qs
## Outputs: results/04_fitness_genomewide/02_offtarget_confound/
##            per_class_association.csv, covariate_test.csv, summary.csv
source("load_frozen.R")

suppressPackageStartupMessages({ library(data.table) })
OUT <- ms_results("04_fitness_genomewide", "02_offtarget_confound")
CLASSES <- c("stop_gained", "nonsynonymous", "noncoding", "synonymous")

d  <- data.table::copy(cbe_df)[is_variant_rep == TRUE]
ot <- as.data.table(qs2::qs_read(ms_frozen("offtarget_load.qs")))
d  <- merge(d, ot, by = "guide", all.x = TRUE); d[is.na(n_near_le3), n_near_le3 := 0L]
d  <- d[!is.na(forecast_be_score) & CONSEQUENCE %in% CLASSES]
d[, dep_raw := as.integer(FDR < 0.05 & estimate < 0)]
d[, az        := as.numeric(scale(forecast_be_score))]
d[, n_be := bases.edited]                                     # canonical in-window edit count
d[, n_high := c_at_10 + c_at_16][, n_other := c_at_3 + c_at_9 + c_at_11 + c_at_12]
d[, n_sens := n_high + n_other]
d[, ot_strict := as.integer(guidePAM12PMcount > 1)]
d[, ot_loose  := as.integer(n_near_le3 > 0)]
d[, ot_z      := as.numeric(scale(n_near_le3))]

## ── 1. association: does off-target predict depletion? (with activity + tiered
##    burden already entered as covariate terms, on the measured callset).
assoc <- rbindlist(lapply(CLASSES, function(cl) {
  dc <- d[CONSEQUENCE == cl]
  fit <- function(v) { co <- summary(glm(reformulate(c(v, "az", "n_be", "n_high", "n_other"), "dep_raw"),
                                         dc, family = binomial()))$coef
    c(OR = exp(co[v, 1]), p = co[v, 4]) }
  s  <- fit("ot_strict"); l  <- fit("ot_loose")
  data.table(class = cl, n = nrow(dc),
             dep_no_ot = round(mean(dc[ot_loose == 0]$dep_raw), 4),
             dep_ot    = round(mean(dc[ot_loose == 1]$dep_raw), 4),
             OR_strict = round(s["OR"], 3), p_strict = signif(s["p"], 3),
             OR_loose  = round(l["OR"], 3), p_loose  = signif(l["p"], 3))
}))
fwrite(assoc, file.path(OUT, "per_class_association.csv"))

## ── 2. covariate test: does adding off-target move the class estimates? ──
cov <- rbindlist(lapply(CLASSES, function(cl) {
  dc <- d[CONSEQUENCE == cl]
  fA <- glm(reformulate(c("n_be", "n_high", "n_other", "az"),         "dep_raw"), dc, family = binomial())
  fB <- glm(reformulate(c("n_be", "n_high", "n_other", "az", "ot_z"), "dep_raw"), dc, family = binomial())
  r <- c(A = unname(predict(fA, data.table(n_be = 1, n_high = 0, n_other = 0, az = 0), type = "response")),
         B = unname(predict(fB, data.table(n_be = 1, n_high = 0, n_other = 0, az = 0, ot_z = 0), type = "response")))
  data.table(class = cl, clean_no_ot = round(r["A"], 4), clean_with_ot = round(r["B"], 4),
             delta_pp = round(100 * (r["B"] - r["A"]), 3))
}))

## ── summary for the supplement ──────────────────────────────────────
otz_or <- round(exp(summary(glm(reformulate(c("n_be", "n_high", "n_other", "az", "ot_z"), "dep_raw"),
                     d[CONSEQUENCE == "nonsynonymous"], family = binomial()))$coef["ot_z", 1]), 2)
sm <- data.table(
  ## One row, because the prose quotes one number from here. The per-class odds ratios
  ## it used to restate are quoted straight from the per-class table instead, via
  ## otcls(); the strict-PAM percentage and the two covariate-shift summaries had no
  ## reader at all.
  ## PER SCORED VARIANT, not per guide: d is cbe_df[is_variant_rep] filtered to the four
  ## classes with a forecast score. figS_offtarget panel A is per GUIDE over the whole
  ## offtarget_load table (338,670 guides, 83.5% with none, i.e. 16.5% with one or more),
  ## so this number and that one are on different denominators and do not sum to 100.
  ## Note 3 names its denominator for that reason -- keep it named.
  metric = "ot_pct_loose",
  value  = round(100 * mean(d$ot_loose), 1))
fwrite(sm, file.path(OUT, "summary.csv"))

cat("=== off-target association per class (measured callset; adj. activity + tiered burden) ===\n"); print(assoc, class = FALSE)
cat("\n=== covariate test: burden-free class estimate, no-OT vs +OT ===\n"); print(cov, class = FALSE)
cat("\n=== summary ===\n"); print(sm, class = FALSE)
