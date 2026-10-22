## How well does each published predictor RANK our depleted nonsynonymous calls
## above the rest? AUROC per predictor x essentiality stratum, with DeLong CIs and
## a paired DeLong test of each predictor against ESM1b.
##
## This is what the main text quotes when it compares predictors to each other.
## The top-quartile rates of 03e cannot do that job: each predictor scores a
## different subset so each has its own base rate (pct_rest spans 5.2% to 8.3% over
## the same nominal variant set), and the cut is ill defined where values tie
## (phyloP's 75th percentile is exactly 20, the score's ceiling here, where a third
## of all variants sit, so ntile() splits the tied block by row order and its Q1 and
## Q2 rates come out identical). AUROC is rank-based and correct under ties.
##
## Outcome: the one callset, depleted := FDR < 0.05 & estimate < 0. Predictors are
## oriented so higher = predicted more damaging, hence AUROC > 0.5 = expected
## direction for all eight. Rows are held fixed at the variants scored by ALL eight
## predictors, so the AUROCs are comparable and the paired test is well defined.
##
## Outputs: results/07_coding_biology/04_predictor_auroc/
##   auroc.csv           predictor x stratum: auc + DeLong 95% CI + Mann-Whitney P
##                       (the P IS the test of AUROC > 0.5, so it replaces the logistic
##                       association P the paragraph used to quote)
##   auroc_vs_esm1b.csv  paired DeLong test of each predictor against ESM1b
## NOT source("analysis/00_setup/load_data.R"). cbe_df is the only session object this
## script touches, and the loader restores (or rebuilds) the entire session cache to
## reach a table that is already on disk. Everything else comes from the scaffolds below.
source("load_frozen.R")
cbe_df <- data.table::copy(cbe_df)
source("_scaffolds/gene_score.R")
source("_scaffolds/alignment_features.R")  # aa_simpson_overall
suppressPackageStartupMessages({ library(data.table); library(pROC) })

OUT <- ms_results("07_coding_biology", "04_predictor_auroc")

## Same eight predictors, labels and deleterious signs as 03e, so the AUROC table
## and the quartile table describe the same objects under the same names.
FEATS <- list(
  list(col = "esm1b_score_min",   lab = "ESM1b",        fam = "Language models",       del = -1),
  list(col = "evo2_delta_score",  lab = "Evo2",         fam = "Language models",       del = -1),
  list(col = "sift_score",        lab = "SIFT",         fam = "Conservation",          del = -1),
  list(col = "provean_score_min", lab = "PROVEAN",      fam = "Conservation",          del = -1),
  list(col = "phylop_score",      lab = "phyloP",       fam = "Conservation",          del = +1),
  list(col = "foldx_ddg",         lab = "FoldX ΔΔG",    fam = "Structural constraint", del = +1),
  list(col = "rsa",               lab = "RSA (burial)", fam = "Structural constraint", del = -1),
  ## Alignment diversity at the variant's own column: an explicit MSA statistic rather
  ## than a model prediction, so it tests whether the alignment carries residue-level
  ## information a protein language model does not already encode. Lower diversity =
  ## more constrained, hence del = -1. aa_simpson_overall (unbiased Gini-Simpson), not
  ## aa_entropy_overall (plug-in Shannon, biased low); see 02h_simpson_vs_entropy.R.
  ## Position-level, like phyloP and burial.
  list(col = "aa_simpson_overall", lab = "alignment diversity",
       fam = "Conservation", del = -1))

mis <- as.data.table(cbe_df)[is_variant_rep == TRUE][
  CONSEQUENCE == "nonsynonymous" & !is.na(essential)]
mis <- attach_alignment_features(mis)
mis[, essential_lab := ifelse(essential %in% TRUE, "essential", "non-essential")]
mis[, depleted_raw  := as.integer(FDR < 0.05 & estimate < 0)]

## oriented copies (higher = more damaging), then keep only complete cases
for (f in FEATS) mis[[paste0(".o_", f$col)]] <- mis[[f$col]] * f$del
mis <- mis[complete.cases(mis[, vapply(FEATS, `[[`, "", "col"), with = FALSE])]

rows <- list(); tests <- list(); curves <- list()
for (stratum in c("essential", "non-essential", "pooled")) {
  d <- if (stratum == "pooled") mis else mis[essential_lab == stratum]
  rocs <- lapply(FEATS, function(f)
    pROC::roc(d$depleted_raw, d[[paste0(".o_", f$col)]], quiet = TRUE, direction = "<"))
  names(rocs) <- vapply(FEATS, `[[`, "", "col")

  rows[[stratum]] <- rbindlist(Map(function(f, r) {
    ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
    ## Mann-Whitney U on the oriented score, split by the callset. This IS the test
    ## of AUROC > 0.5 (U/(n1*n0) = AUC), so the association claim and the AUROC are
    ## one statement rather than an AUROC beside a separate logistic P. One-sided:
    ## the question is whether the predictor beats chance, not whether it differs
    ## from chance in either direction.
    sc <- d[[paste0(".o_", f$col)]]; lb <- d$depleted_raw == 1L
    pv <- suppressWarnings(stats::wilcox.test(sc[lb], sc[!lb],
                                              alternative = "greater")$p.value)
    data.table(stratum = stratum, family = f$fam, label = f$lab, predictor = f$col,
               n = nrow(d), n_dep = sum(d$depleted_raw),
               auc = as.numeric(r$auc), auc_lo = ci[1], auc_hi = ci[3],
               p_mwu = pv)
  }, FEATS, rocs))

  ## The CURVES themselves, for Figure 2C. An AUROC is one number summarising a shape,
  ## and the shape is the thing these predictors differ in: they behave as thresholds,
  ## separating a damaging tail and then going flat, which a single number averages away.
  ##
  ## Thinned to 400 points per curve. A ROC over 31,101 variants has one step per
  ## distinct score and draws identically at 400; storing all of them would be 30 MB of
  ## CSV for a line a quarter of an inch tall.
  curves[[stratum]] <- rbindlist(Map(function(f, r) {
    k <- unique(round(seq(1, length(r$sensitivities), length.out = 400L)))
    data.table(stratum = stratum, label = f$lab, predictor = f$col,
               fpr = 1 - r$specificities[k], tpr = r$sensitivities[k])
  }, FEATS, rocs))

  ## paired DeLong against ESM1b: licenses calling it the strongest of the eight
  tests[[stratum]] <- rbindlist(lapply(setdiff(names(rocs), "esm1b_score_min"), function(cl) {
    tt <- pROC::roc.test(rocs$esm1b_score_min, rocs[[cl]], method = "delong", paired = TRUE)
    data.table(stratum = stratum, predictor = cl,
               auc_esm1b = as.numeric(rocs$esm1b_score_min$auc),
               auc_other = as.numeric(rocs[[cl]]$auc),
               delta_auc = as.numeric(rocs$esm1b_score_min$auc) - as.numeric(rocs[[cl]]$auc),
               z = unname(tt$statistic), p = tt$p.value)
  }))
}

res <- rbindlist(rows); setorder(res, stratum, -auc)
fwrite(rbindlist(curves), file.path(OUT, "roc_curves.csv"))
## BH across the predictors compared within a stratum: the claim is "all P <= x" over
## that set, so the bound should be on the adjusted scale the noncoding AUROCs use.
res[, p_mwu_BH := stats::p.adjust(p_mwu, "BH"), by = stratum]
fwrite(res, file.path(OUT, "auroc.csv"))

tst <- rbindlist(tests)
tst[, p_adj_BH := stats::p.adjust(p, "BH")]
setorder(tst, stratum, -delta_auc)
fwrite(tst, file.path(OUT, "auroc_vs_esm1b.csv"))

cat("=== AUROC for depletion (FDR < 0.05 & estimate < 0), nonsynonymous ===\n")
print(res, nrow = Inf)
cat("\n=== paired DeLong test vs ESM1b ===\n")
print(tst, nrow = Inf)
cat(sprintf("\nsaved: %s/auroc.csv\n", OUT))
