## Empirical justification for the off-window bystander-burden tiers.
##
## Every test in ms_final4 controls for off-window bystander opportunity with three
## consequence-agnostic editable-cytosine counts entered as covariates, tiered by
## editing sensitivity (R/fit_joint_logistic.R::.attach_tiered_burden_z):
##   high  {10,16}     other {3,9,11,12}     outer (every remaining off-window pos)
## The canonical window {4-8} holds the focal edit and is modelled separately
## (bases.edited). This script earns that parameterisation on single-edit,
## efficient guides -- the focal edit is fixed at one in-window C, so any
## ADDITIONAL editable cytosine is pure bystander opportunity:
##   (A) scan every protospacer-relative position for how strongly "a C is present
##       here" tracks the screen estimate, per consequence class -- the tiers are
##       recovered from the data, not imposed;
##   (B) regress the estimate on the editable-C COUNT in each off-window tier
##       (high, other, outer) to test that each carries burden signal;
##   (C) compare parameterisations -- three tiers vs a single out-of-window count
##       vs high+other only.
## Uses the measured `estimate`: the burden->estimate relationship is exactly what
## the covariate must capture, so a response with it removed would be circular.
## Output: results/05_variant_classes/08_bystander_position_justification/
##           {per_position_correlations.csv, tier_burden_coefs.csv,
##            burden_model_comparison.csv, numbers.csv}

suppressPackageStartupMessages({library(data.table)})
source("load_frozen.R")
OUT <- ms_results("05_variant_classes", "08_bystander_position_justification")

d <- copy(cbe_df); d <- unique(d, by = "gUID")

## single-base-edited, efficient guides with a measured effect, classed
d <- d[!is.na(estimate) & guide_is_efficient %in% TRUE & bases.edited == 1]
d[, cls := fcase(
  CONSEQUENCE %in% c("nonsynonymous","missense"), "missense",
  CONSEQUENCE == "synonymous",                    "synonymous",
  CONSEQUENCE %in% c("stop_gained","nonsense","ptc"), "ptc",
  CONSEQUENCE == "noncoding",                     "noncoding")]
d <- d[!is.na(cls)]
d <- as.data.frame(d)

## g30 layout: 4bp 5' flank + 20bp protospacer + 3bp PAM + 3bp 3' flank.
## protospacer-relative position p: p in 1..20 from `guide`; else from g30[p+4].
SCAN <- c(-4:-1, 1:20, 21:26)
base_at <- function(x, p) if (p >= 1 && p <= 20) substr(x$guide, p, p) else substr(x$g30, p + 4, p + 4)
count_C <- function(dd, positions) {
  if (!length(positions)) return(rep(0L, nrow(dd)))
  m <- vapply(positions, function(p) as.integer(base_at(dd, p) == "C"), integer(nrow(dd)))
  if (is.null(dim(m))) m <- matrix(m, nrow = nrow(dd))
  rowSums(m, na.rm = TRUE)
}
## Correlations AND their tests. The tier definitions below are read off the ranking
## these produce, so the ranking needs a test behind it: a position ordered above
## another on a coefficient alone could be ordered on noise. BH is applied across the
## scanned positions within each class, since the scan is the multiple-comparison set.
corr_for <- function(v, e) {
  ok <- !is.na(v) & !is.na(e)
  if (sum(ok) < 100 || length(unique(v[ok])) < 2)
    return(c(n = sum(ok), spearman = NA, pearson = NA, p_spearman = NA, p_pearson = NA))
  sp <- suppressWarnings(stats::cor.test(v[ok], e[ok], method = "spearman"))
  pe <- stats::cor.test(v[ok], e[ok])
  c(n = sum(ok), spearman = unname(sp$estimate), pearson = unname(pe$estimate),
    p_spearman = sp$p.value, p_pearson = pe$p.value)
}

## tier definitions (protospacer-relative). outer = everything in the protospacer
## outside the canonical window and the named off-window tiers.
CANON <- 4:8; HIGH <- c(10, 16); OTHER <- c(3, 9, 11, 12)
OUTER <- setdiff(1:20, c(CANON, HIGH, OTHER))          # {1,2,13,14,15,17,18,19,20}
CLASSES <- c("ptc", "missense", "synonymous", "noncoding")

## ── (A) per-position marginal correlation: recover which positions carry signal ─
rows <- list()
for (cl in CLASSES) {
  dd <- d[d$cls == cl, , drop = FALSE]
  if (nrow(dd) < 100) next
  for (p in SCAN) {
    v <- as.integer(base_at(dd, p) == "C")
    m <- corr_for(v, dd$estimate)
    tier <- fcase(p %in% CANON, "canonical", p %in% HIGH, "high",
                  p %in% OTHER, "other", p %in% 1:20, "outer", default = "flank/PAM")
    rows[[paste(cl, p)]] <- data.frame(consequence_class = cl, position = p, tier = tier,
      n = unname(m["n"]), pct_C = mean(v, na.rm = TRUE),
      spearman = unname(m["spearman"]), pearson = unname(m["pearson"]),
      p_spearman = unname(m["p_spearman"]), p_pearson = unname(m["p_pearson"]))
  }
}
pos_out <- do.call(rbind, rows)
## BH within class across the scanned positions
pos_out <- as.data.table(pos_out)
pos_out[, p_spearman_BH := stats::p.adjust(p_spearman, "BH"), by = consequence_class]
fwrite(pos_out, file.path(OUT, "per_position_correlations.csv"))

## ── (B) tier COUNT regression: does each off-window tier carry burden signal? ──
## ── (C) parameterisation comparison: 3-tier vs single out-of-window vs high+other
tier_rows <- list(); cmp_rows <- list()
for (cl in CLASSES) {
  dd <- d[d$cls == cl, , drop = FALSE]
  if (nrow(dd) < 200) next
  dd$n_high  <- count_C(dd, HIGH)
  dd$n_other <- count_C(dd, OTHER)
  dd$n_outer <- count_C(dd, OUTER)
  dd$n_off   <- dd$n_high + dd$n_other + dd$n_outer          # single out-of-window count
  f3  <- lm(estimate ~ n_high + n_other + n_outer, dd)       # three tiers
  f1  <- lm(estimate ~ n_off, dd)                            # single out-of-window count
  fho <- lm(estimate ~ n_high + n_other, dd)                 # high + other only (outer dropped)
  co  <- summary(f3)$coefficients
  for (tier in c("n_high", "n_other", "n_outer")) {
    tier_rows[[paste(cl, tier)]] <- data.frame(consequence_class = cl, tier = tier,
      mean_count = mean(dd[[tier]]), beta = co[tier, 1], se = co[tier, 2],
      t = co[tier, 3], p = co[tier, 4])
  }
  cmp_rows[[cl]] <- data.frame(consequence_class = cl, n = nrow(dd),
    adjR2_3tier = summary(f3)$adj.r.squared,
    adjR2_single = summary(f1)$adj.r.squared,
    adjR2_high_other = summary(fho)$adj.r.squared,
    dAIC_3tier_vs_single = AIC(f3) - AIC(f1),
    dAIC_3tier_vs_high_other = AIC(f3) - AIC(fho))
}
tier_out <- do.call(rbind, tier_rows); cmp_out <- do.call(rbind, cmp_rows)
fwrite(tier_out, file.path(OUT, "tier_burden_coefs.csv"))
fwrite(cmp_out,  file.path(OUT, "burden_model_comparison.csv"))

## ── numbers: peak positions + the outer-tier verdict ─────────────────────────
agg <- as.data.table(pos_out)[!(position %in% CANON) & position %in% 1:20,
        .(mean_abs_spearman = mean(abs(spearman), na.rm = TRUE)), by = position][order(-mean_abs_spearman)]
to <- as.data.table(tier_out)
nums <- data.table(
  metric = c("canonical_window", "high_tier", "other_tier", "outer_positions",
             "top_offcanonical_pos",
             "outer_beta_missense", "outer_p_missense",
             "outer_beta_noncoding", "outer_p_noncoding",
             "dAIC_3tier_vs_high_other_missense"),
  value  = c("4-8", "10,16", "3,9,11,12", paste(OUTER, collapse = ","),
             paste(head(agg$position, 5), collapse = ","),
             signif(to[consequence_class == "missense" & tier == "n_outer", beta], 3),
             signif(to[consequence_class == "missense" & tier == "n_outer", p], 3),
             signif(to[consequence_class == "noncoding" & tier == "n_outer", beta], 3),
             signif(to[consequence_class == "noncoding" & tier == "n_outer", p], 3),
             round(cmp_out$dAIC_3tier_vs_high_other[cmp_out$consequence_class == "missense"], 1)))
fwrite(nums, file.path(OUT, "numbers.csv"))

cat("== per-tier burden coefficients (RAW estimate ~ n_high + n_other + n_outer) ==\n")
print(tier_out, row.names = FALSE)
cat("\n== parameterisation comparison (adj R^2; dAIC<0 favours 3-tier) ==\n")
print(cmp_out, row.names = FALSE)
cat("\n== top off-canonical positions by mean |Spearman| ==\n"); print(head(agg, 8))
cat("\nnumbers.csv:\n"); print(nums)
