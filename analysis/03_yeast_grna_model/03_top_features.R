## What the deployed guide-functionality model actually keys on.
##
## Top 15 features of the deployed XGBoost model by Gain, each carrying the DIRECTION it
## pushes. Gain is unsigned -- it says a feature matters, not which way -- so the sign
## comes from SHAP: the correlation between a feature's value and its own signed
## contribution. The classifier predicts the NON-FUNCTIONAL class, so a positive
## correlation means higher values of the feature push a guide toward non-functional.
##
## ONE OUTPUT, NOT FIVE. ms_final4 also wrote lr_top_features.csv, overlap_top15.csv,
## xgb_shap_direction.csv and manuscript_features_audit.csv. Every one of them is read by
## nothing -- not figS_guide_model.R, not either Rmd -- so they are gone, and with them
## the elastic-net coefficient table they were built from. The elastic net is a reference
## fit, not the predictor that runs; it stopped being a figure panel on 2026-10-05.
##
## THE SHAP SAMPLE IS DRAWN IN freeze/11, NOT HERE. ms_final4 did
## sort(sample(nrow(features_all), 20000)) under set.seed(1) over all 351,185 rows.
## That cannot be reproduced from a subset -- the same call against a smaller frame
## draws a different set -- so the sampling moved into the freeze and the sampled rows
## travel with the model. Same seed, same rows.
##
## Inputs:
##   data/frozen/guide_efficiency_holdout.qs   (freeze/11)
## Outputs:
##   results/03_yeast_grna_model/03_top_features/xgb_top_features.csv
source("load_frozen.R")

suppressPackageStartupMessages({ library(data.table); library(xgboost) })
setDTthreads(1)

OUT <- ms_results("03_yeast_grna_model", "03_top_features")

F <- ms_frozen("guide_efficiency_holdout.qs")
if (!file.exists(F))
  stop("missing: ", F, "\n  Build it:  Rscript freeze/11_guide_efficiency_holdout.R")
g <- qs2::qs_read(F)

## The booster was fit on an unnamed matrix, so feature_names is passed explicitly or
## xgb.importance() returns positional labels nobody can read.
fnames  <- g$feature_names
xgb_imp <- as.data.table(
  xgboost::xgb.importance(model = g$xgb_model, feature_names = fnames))
xgb_top <- xgb_imp[order(-Gain)][seq_len(15)][
             , .(rank = .I, feature = Feature, Gain, Cover, Frequency)]

cat("\n=== XGB top 15 (by Gain, from the 100%-refit deployment model) ===\n")
print(xgb_top, class = FALSE)

## ---- signed direction via SHAP --------------------------------------------
Xs <- as.matrix(g$shap_X)
sv <- stats::predict(g$xgb_model, Xs, predcontrib = TRUE)
colnames(sv) <- c(fnames, "BIAS")      # predcontrib appends the bias column
sv <- sv[, fnames, drop = FALSE]

shap <- data.table(
  feature  = fnames,
  ## a constant feature, or one the model never splits on, has no direction
  shap_cor = vapply(fnames, function(f) {
    v <- Xs[, f]; z <- sv[, f]
    if (stats::sd(v) == 0 || stats::sd(z) == 0) NA_real_ else stats::cor(v, z)
  }, numeric(1)))
shap[, direction := fcase(
  is.na(shap_cor), "no direction",
  shap_cor > 0,    "predicts non-functional",
  default =        "predicts functional")]

## carry the direction onto the gain table, so the panel's own source is signed
xgb_top[, shap_cor  := shap$shap_cor[match(feature, shap$feature)]]
xgb_top[, direction := shap$direction[match(feature, shap$feature)]]

cat("\n=== XGB top 15, now with SHAP direction ===\n")
print(xgb_top, class = FALSE)

fwrite(xgb_top, file.path(OUT, "xgb_top_features.csv"))
cat(sprintf("\nsaved: %s/xgb_top_features.csv\n", OUT))
