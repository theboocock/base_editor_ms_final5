## Manuscript Section: "Fitness effects of coding variants" — predictor
## enrichment for missense depletion.
##
## For each conservation / structural predictor, fits logistic regression
##   glm(depleted ~ scale(predictor), family = binomial)
## within each essentiality stratum + pooled. Reports β (log OR per SD
## change of the predictor), Wald 95% CI, and Wald P. Cross-feature
## comparable on a uniform log-OR scale.
##
## This is the PROPER enrichment statistic for the section. The tier-based
## bar plots in 03_missense_feature_enrichment.R are descriptive
## stratifications (no null) — the logistic β here has an explicit null:
## β = 0 means the predictor carries no information about depletion.
##
## ----------------------------------------------------------------------
## Outcome = the one callset (FDR < 0.05 & estimate < 0). Activity / bystander
## confounding is handled INSIDE the regression, as covariate terms on that same
## outcome (the `_cov` refit).
## ----------------------------------------------------------------------
##
## Inputs: cbe_df with predictor columns + estimate / FDR + the editing
##         covariate sources (forecast_be_score, bases.edited, c_at_*,
##         *_count_outer)
## Outputs:
##   results/07_coding_biology/02_missense_logistic_enrichment/
##     logistic_betas.csv  - predictor × stratum × β / se / z / p / OR / CI
##                           (reported) + the same fit with the editing
##                           nuisances as covariates under `_cov` (sensitivity)

## The REPORTED statistic is the logistic on the one callset,
## depleted_raw := FDR < 0.05 & estimate < 0.
##
## SENSITIVITY (`_cov`): the SAME model on the SAME outcome, with the three
## editing nuisances entered as COVARIATE TERMS —
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts) plus two off-target indicators,
## assembled by ms_final4/_scaffolds/editing_covariates.R. The
## callset is held FIXED: a covariate can shrink or kill the predictor effect but
## cannot reclassify a variant into a category. n_dep is therefore identical
## between the two fits and is reported once.
##
## Column convention in logistic_betas.csv: every column whose name ends in
## `_cov` is the same quantity from the covariate-augmented fit; `p_cov_BH` is
## its BH companion (mirroring the primary `p_adj_BH`).
source("load_frozen.R")
source("_scaffolds/gene_score.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
source("_scaffolds/alignment_features.R")  # aa_simpson_overall, n_species_overall
suppressPackageStartupMessages({ library(data.table); library(dplyr) })

OUT <- ms_results("07_coding_biology", "02_missense_logistic_enrichment")

## VARIANT-LEVEL predictors only (trimmed 2026-08-06).
##
## Gene-level features were REMOVED: gene_esm1b_median, gene_esm1b_sd,
## gene_gal_2pct_log2_mean_fpkm, costanzo_gal_fitness, ppi_degree_total,
## ppi_in_complex, protein_length_codons. They are constant within a gene, so
## broadcasting them to every variant pseudo-replicates them: the effective sample
## size is genes, not variants, and the SEs here were understated by roughly the
## mean number of variants per gene. That produced conclusions this manuscript
## contradicts elsewhere -- ppi_degree_total came out at q = 2e-68 in this table
## while the gene-level fit (06_gene_level/07_gene_level_feature_predictors, n = 1,046
## essential genes) puts it at q = 0.43, and the gene-level prose correctly says PPI
## degree does not predict depletion. All seven belong to that analysis, which already
## reports them at the right denominator.
##
## The alignment features are kept at the OVERALL panel only (1,106 budding-yeast
## species; the panel manifest lists 1,128 but 22 never enter the alignments). narrow (10 spp) and broad (26 spp) are weaker on the same axis
## (aa_simpson marginal OR 0.523 / 0.475 vs 0.453) and add nothing the overall panel
## does not already carry once ESM1b is in the model; see 02g for that comparison.
## Two GROUPS, kept distinct because they answer different questions.
##
## SUBSTITUTION-LEVEL: takes the specific amino-acid change and returns a value for it.
## Change the substituted residue and the score changes.
##
## POSITION-LEVEL: describes the residue's context and assigns every variant at that
## position the same value. Restored 2026-08-09 (they were dropped on 2026-08-07 when
## the prose named substitution-level predictors only) because the main text now
## reports them as an explicitly weaker, explicitly labelled contrast, and the
## "all P" claim spans both groups in both strata. Alignment diversity was previously
## excluded here because the text did not name it; the text now reports it alongside
## ESM1b as the strongest discriminator, so it needs a covariate companion like the rest.
PREDICTORS <- c(
  ## substitution-level
  "sift_score", "provean_score_min",
  "esm1b_score_min", "evo2_delta_score",
  "foldx_ddg",
  ## position-level
  "rsa", "phylop_score", "aa_simpson_overall")

## Some predictors have negative sign for "deleterious" (SIFT, ESM, PROVEAN,
## Evo2 delta, mut_aa_freq) — others positive (PhyloP, PhastCons,
## entropy, FoldX). For consistent interpretation we report β
## as-is and let the sign reflect predictor convention.

mis <- as.data.table(cbe_df)[is_variant_rep == TRUE][
  CONSEQUENCE == "nonsynonymous" & !is.na(essential)]
mis <- attach_alignment_features(mis)
mis[, essential_lab := ifelse(essential %in% TRUE, "essential", "non-essential")]
mis[, depleted_raw := FDR     < 0.05 & estimate < 0]

## editing-nuisance covariate terms for the `_cov` sensitivity refit
.ec <- attach_editing_covariates(mis); mis <- .ec$d
COV <- .ec$cov

## Wald row for glm(y ~ z); NA row if the fit fails, the term drops out, or the
## outcome is too sparse to fit.
##
NAW <- c(Estimate = NA_real_, `Std. Error` = NA_real_,
         `z value` = NA_real_, `Pr(>|z|)` = NA_real_)
wald_z <- function(y, z) {
  if (sum(y) < 10) return(NAW)
  fit <- tryCatch(stats::glm(y ~ z, family = stats::binomial()),
                  error = function(e) NULL)
  if (is.null(fit)) return(NAW)
  cf <- summary(fit)$coef
  if (!"z" %in% rownames(cf)) return(NAW)
  cf["z", ]
}

## Same Wald row, same outcome, with the editing nuisances as covariate terms.
wald_z_cov <- function(y, z, cov_df) {
  if (sum(y) < 10) return(NAW)
  dat <- cbind(data.frame(y = as.integer(y), z = z), cov_df)
  fit <- tryCatch(stats::glm(stats::as.formula(paste("y ~ z +", paste(COV, collapse = " + "))),
                             data = dat, family = stats::binomial()),
                  error = function(e) NULL)
  if (is.null(fit)) return(NAW)
  cf <- summary(fit)$coef
  if (!"z" %in% rownames(cf)) return(NAW)
  cf["z", ]
}

fit_one <- function(d, predictor) {
  ok <- !is.na(d[[predictor]])
  if (sum(ok) < 100 || sum(d$depleted_raw[ok]) < 10) return(NULL)
  sub <- d[ok]
  z <- as.numeric(scale(sub[[predictor]]))
  cf <- wald_z(sub$depleted_raw, z)                 # PRIMARY: measured callset
  if (is.na(cf[["Estimate"]])) return(NULL)
  ## SENSITIVITY: same outcome, same rows, editing nuisances as covariates
  ca <- wald_z_cov(sub$depleted_raw, z, as.data.frame(sub)[, COV, drop = FALSE])
  tibble::tibble(
    predictor = predictor,
    n         = nrow(sub),
    n_dep     = sum(sub$depleted_raw),
    beta      = cf[["Estimate"]],
    se        = cf[["Std. Error"]],
    z         = cf[["z value"]],
    p         = cf[["Pr(>|z|)"]],
    or_per_sd = exp(cf[["Estimate"]]),
    or_lo     = exp(cf[["Estimate"]] - 1.96 * cf[["Std. Error"]]),
    or_hi     = exp(cf[["Estimate"]] + 1.96 * cf[["Std. Error"]]),
    ## ── sensitivity: same outcome + editing nuisances as covariates ──
    beta_cov      = ca[["Estimate"]],
    se_cov        = ca[["Std. Error"]],
    z_cov         = ca[["z value"]],
    p_cov         = ca[["Pr(>|z|)"]],
    or_per_sd_cov = exp(ca[["Estimate"]]),
    or_lo_cov     = exp(ca[["Estimate"]] - 1.96 * ca[["Std. Error"]]),
    or_hi_cov     = exp(ca[["Estimate"]] + 1.96 * ca[["Std. Error"]]))
}

rows <- list()
for (stratum in c("essential", "non-essential", "pooled")) {
  d <- if (stratum == "pooled") mis else mis[essential_lab == stratum]
  for (p in PREDICTORS) {
    out <- fit_one(d, p)
    if (!is.null(out)) {
      out$stratum <- stratum
      rows[[length(rows) + 1L]] <- out
    }
  }
}
res <- dplyr::bind_rows(rows)
res$p_adj_BH <- stats::p.adjust(res$p,     "BH")
res$p_cov_BH <- stats::p.adjust(res$p_cov, "BH")   # BH companion of the sensitivity fit
res <- res[, c("stratum", "predictor", "n", "n_dep",
               "beta", "se", "z", "p", "p_adj_BH",
               "or_per_sd", "or_lo", "or_hi",
               "beta_cov", "se_cov", "z_cov", "p_cov", "p_cov_BH",
               "or_per_sd_cov", "or_lo_cov", "or_hi_cov")]

cat("=== Logistic enrichment (reported = measured callset): glm(depleted_raw ~ scale(predictor)) per stratum;",
    "`_cov` columns = same fit + editing-nuisance covariates (sensitivity) ===\n")
print(res, n = Inf)
fwrite(res, file.path(OUT, "logistic_betas.csv"))

cat(sprintf("\nsaved to %s/logistic_betas.csv\n", OUT))
