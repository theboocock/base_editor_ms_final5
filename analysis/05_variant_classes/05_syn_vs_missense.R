## Synonymous vs missense selection, split by gene essentiality (BOTH strata).
## Ported from presentations/yeast26/scripts/slide_shen_three_panel.R with two
## changes requested for the manuscript:
##   - depletion called at FDR < 0.05 (slide used nominal p < 0.05)
##   - reported for essential AND non-essential genes (slide was non-essential only)
##
## % depleted (FDR < 0.05 & estimate < 0), synonymous vs missense, per essentiality
## stratum and pooled, with Fisher's exact test on the rate.
##
## THE CROSS-SPECIES HALF IS GONE (2026-11-11). This script also split depletion by
## whether the alternate allele is seen in another Saccharomyces species
## (mut_*_freq_narrow) and wrote four cross_species_*.csv tables; nothing in the
## manuscript, Methods, figures or workbook read them, so they and the alignment
## columns they needed were removed. The file was 05_syn_vs_missense_cross_species.R.
##
## Variant-level: one representative guide per focal edit (gEdit) via the
## baked-in effect-independent flag (see R/mark_variant_representative.R).
## Output: results/05_variant_classes/05_syn_vs_missense/
##
## Every REPORTED rate and test is on the one callset,
## depleted_raw := FDR < 0.05 & estimate < 0.
##
## SENSITIVITY (`_cov`): each Fisher test is paired with a Wald OR/P from a logistic
## on the SAME outcome with the editing nuisances entered as covariate terms --
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts) plus two off-target indicators,
## assembled by _scaffolds/editing_covariates.R. The callset is held fixed.
suppressPackageStartupMessages({library(data.table)})
source("load_frozen.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
OUT <- ms_results("05_variant_classes", "05_syn_vs_missense")

d   <- copy(cbe_df)
d <- d[is_variant_rep == TRUE &
       CONSEQUENCE %in% c("synonymous", "nonsynonymous")]
d[, class := c(synonymous = "synonymous", nonsynonymous = "missense")[CONSEQUENCE]]
d[, ess   := ifelse(essential %in% TRUE, "essential", "non-essential")]
d[, depleted_raw := FDR < 0.05 & estimate < 0]   # reported

## editing-nuisance covariate terms for the `_cov` sensitivity refits
.ec <- attach_editing_covariates(d); d <- .ec$d
COV_RHS <- .ec$rhs

## ── Panel A (Fig 1D): deleterious fraction, syn vs missense, per stratum ──────
rateA <- d[, .(n = .N, n_dep = sum(depleted_raw), pct_dep = round(100 * mean(depleted_raw), 2)),
           by = .(ess, class)]
## Pooled across essentiality (ess = "all"). The manuscript reports the syn-vs-nonsyn
## rate contrast pooled, matching the median comparison in 02c/02e, which is also
## pooled; splitting one and not the other would be a mismatch. The per-stratum rows
## above remain for the essentiality section and Fig 2C.
rateA <- rbind(rateA,
               d[, .(ess = "all", n = .N, n_dep = sum(depleted_raw),
                     pct_dep = round(100 * mean(depleted_raw), 2)), by = class])
fisherA <- rbindlist(lapply(c(sort(unique(d$ess)), "all"), function(e) {
  dc <- if (e == "all") copy(d) else d[ess == e]
  f  <- fisher.test(table(factor(dc$class, c("synonymous", "missense")), dc$depleted_raw))
  ## same contrast, same outcome, editing nuisances as covariates
  dc[, cls2 := relevel(factor(class, c("synonymous", "missense")), ref = "synonymous")]
  ca <- summary(glm(as.formula(paste("depleted_raw ~ cls2 +", COV_RHS)),
                    data = dc, family = binomial()))$coef["cls2missense", ]
  data.table(ess = e, or = unname(f$estimate), p = f$p.value,
             or_cov = exp(unname(ca[1])), wald_p_cov = unname(ca[4]))
}))
fwrite(rateA[order(ess, class)],   file.path(OUT, "deleterious_rates.csv"))
fwrite(fisherA[order(ess)],        file.path(OUT, "deleterious_syn_vs_missense_tests.csv"))

cat("\n== % depleted (FDR<0.05) syn vs missense ==\n"); print(rateA[order(ess, class)])
print(fisherA[order(ess)])
