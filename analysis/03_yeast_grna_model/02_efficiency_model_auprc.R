## Manuscript Section: "A yeast-specific model predicts gRNA functionality"
##
## Reports AUPRC for the deployed XGBoost guide-functionality model against its
## elastic-net reference and three published mammalian-trained predictors (Rule Set 3 /
## Rule Set 1 / CRISPRater). All of them are scored on the SAME 10% held-out set carved
## out by R/guide_efficiency_flags.R -- like-for-like: identical guides, identical
## labels, and the deployed model never saw any of them.
##
## AUPRC, NOT AUROC. With a 3.45% positive rate, AUROC flatters every model: the
## no-skill baseline is 0.5 whatever the prevalence, while the AUPRC baseline IS the
## prevalence and so the comparison is against something meaningful. ms_final4 computed
## both and wrote auroc.csv beside this table; **nothing read it** -- not the figure, not
## either Rmd -- and the paper quotes AUPRC. The AUROC half is gone (James, 2026-10-21),
## and with it the one thing in the cached fit that needed res$xgb_all$roc.
##
## THE FILE NAME NOW MATCHES THE OUTPUT. ms_final4 called this 02_efficiency_model_auroc.R
## while writing its live table to 02_efficiency_model_auprc/ -- the output path is a
## stable identifier that manuscript.Rmd and figS_guide_model.R both hardcode, so the
## script was renamed to it rather than the other way round.
##
## NOTE: the manuscript draft still says "logistic regression model"; the deployed
## predictor is XGBoost. Update the manuscript text accordingly.
##
## Inputs:
##   data/frozen/guide_efficiency_holdout.qs   (freeze/11)
## Outputs:
##   results/03_yeast_grna_model/02_efficiency_model_auprc/auprc.csv
source("load_frozen.R")

suppressPackageStartupMessages({ library(data.table); library(PRROC) })
setDTthreads(1)

OUT <- ms_results("03_yeast_grna_model", "02_efficiency_model_auprc")

## The holdout, frozen by freeze/11. ms_final4 read it out of two pipeline caches
## totalling 148 MB -- the whole fitted XGBoost result and a genome-wide score table --
## to use four columns of one and three of the other, for the 10% holdout only. 1.4 MB
## here. See that script for why the two tables are kept separate rather than joined.
F <- ms_frozen("guide_efficiency_holdout.qs")
if (!file.exists(F))
  stop("missing: ", F, "\n  Build it:  Rscript freeze/11_guide_efficiency_holdout.R")
g <- qs2::qs_read(F)

test_df <- g$holdout
cat(sprintf("Held-out test set: %d guides (deployed model NEVER saw these)\n",
            nrow(test_df)))

## --- the published tools, joined on guide ----------------------------------
## Higher score = predicted functional, so the score is negated below to rank
## non-functionality, which is the positive class.
score_cols <- intersect(c("score_rs3", "score_rs1", "score_rater"),
                        names(g$tool_scores))
test_join <- merge(test_df[, .(guide, dropout)],
                   g$tool_scores[, c("guide", score_cols), with = FALSE],
                   by = "guide", all.x = TRUE)

## --- AUPRC -----------------------------------------------------------------
## ROW ORDER MATTERS AND THE TWO HALVES DIFFER. The yeast predictions are vectors in
## HOLDOUT order and only line up with test_df$dropout in that order; test_join is a
## merge() and therefore sorted by guide. Scoring a prediction vector against
## test_join$dropout would pair every guide with someone else's label.
y_test <- test_df$dropout
pr_auc <- function(score, y) {
  ok <- !is.na(score) & !is.na(y)
  if (sum(ok) < 10 || length(unique(y[ok])) < 2) return(NA_real_)
  PRROC::pr.curve(scores.class0 = score[ok][y[ok] == 1],
                  scores.class1 = score[ok][y[ok] == 0])$auc.integral
}
## Both yeast models predict P(non-functional), i.e. the positive class, so the
## score is used as-is. Published tools score predicted functionality, so negate.
auprc_xgb   <- pr_auc(test_df$pred_xgb, y_test)
auprc_lr    <- pr_auc(test_df$pred_lr,  y_test)
auprc_rs3   <- pr_auc(-test_join$score_rs3,   test_join$dropout)
auprc_rs1   <- pr_auc(-test_join$score_rs1,   test_join$dropout)
auprc_rater <- pr_auc(-test_join$score_rater, test_join$dropout)
auprc_base  <- mean(y_test, na.rm = TRUE)   # class prevalence = no-skill AUPRC

cat("\n=== AUPRC (same test set, n=", nrow(test_df), ") ===\n", sep = "")
cat(sprintf("yeast XGB (this paper)   : %.4f  <- DEPLOYED (guide_efficiency_flags.R)\n", auprc_xgb))
cat(sprintf("yeast LR (reference)     : %.4f\n", auprc_lr))
cat(sprintf("Rule Set 3               : %.4f\n", auprc_rs3))
cat(sprintf("Rule Set 1               : %.4f\n", auprc_rs1))
cat(sprintf("CRISPRater               : %.4f\n", auprc_rater))
cat(sprintf("baseline (class prevalence): %.4f\n", auprc_base))

n_feats <- g$n_features
out_pr <- tibble::tibble(
  model      = c("yeast XGB (this paper)", "yeast LR (reference)", "Rule Set 3",
                 "Rule Set 1", "CRISPRater", "baseline (class prevalence)"),
  auprc      = c(auprc_xgb, auprc_lr, auprc_rs3, auprc_rs1, auprc_rater, auprc_base),
  n_test     = nrow(test_df),
  n_features = c(n_feats, n_feats, NA, NA, NA, NA))
data.table::fwrite(out_pr, file.path(OUT, "auprc.csv"))
cat(sprintf("\nsaved: %s/auprc.csv\n", OUT))
