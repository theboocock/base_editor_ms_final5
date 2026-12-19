#!/usr/bin/env Rscript
## freeze/11_guide_efficiency_holdout.R -- the held-out guides behind figS_guide_model.
##
## 03_yeast_grna_model/02_efficiency_model_auprc.R compares the deployed XGBoost
## guide-functionality model against three mammalian-trained predictors on the SAME 10%
## holdout. ms_final4 reached that through two caches in the pipeline repo:
##
##   data/cache/guide_efficiency_model_result.qs   59 MB, the whole fitted result
##   data/cache/crispr_tool_scores.csv             88 MB, RS3/RS1/CRISPRater per guide
##
## 147 MB for one supplementary panel, and almost none of it is read. Of the fitted
## object the script touches four things: the holdout indices, two columns of
## training_df, the two prediction vectors, and ONE INTEGER (ncol(features_all), which is
## reported as n_features). The 435 feature columns themselves, the fitted boosters, the
## threshold scan and lr_coef_df are never opened. res$xgb_all$roc is not opened either:
## AUROC was dropped from this tree (James, 2026-10-21) because nothing reads auroc.csv --
## the paper quotes AUPRC.
## Of the 88 MB score table it needs three columns, for the holdout guides only.
##
## Two tables, not one joined table -- and this is the part to be careful with. The
## consumer works in two different row orders:
##
##   the yeast models use res$xgb_all$pred against training_df$dropout[holdout_idx],
##         i.e. HOLDOUT ORDER -- the prediction vectors mean nothing in any other order.
##   the published tools use test_join$score_rs3 against test_join$dropout, where
##         test_join is a merge() by guide and therefore sorted BY GUIDE.
##
## Pre-joining into one table would silently reorder the predictions relative to
## their labels and move every AUPRC. So the holdout rows are frozen in holdout order and the
## tool scores separately, and 02 does the same merge it always did.
##
## 03_top_features.R ALSO LIVES HERE. It needs the deployed booster (for xgb.importance)
## and a 20,000-row sample of the design matrix (for SHAP). The SAMPLE IS DRAWN HERE,
## with the seed and the true row count the original used, and the sampled rows are what
## travel -- 03 must not resample, because it no longer has the 351,185 rows to sample
## from and sort(sample(nrow(X), 20000)) would draw a different set from a smaller frame.
##
## Output: data/frozen/guide_efficiency_holdout.qs
##   $holdout      35,118 rows in holdout order: guide, dropout, pred_xgb, pred_lr
##   $tool_scores  the score table restricted to those guides
##   $n_features   ncol(res$features_all), reported in auprc.csv
##   $xgb_model    the deployed booster
##   $shap_X       features_all[sort(sample(nrow, 20000))] under set.seed(1)
##   $feature_names colnames(features_all); the booster was fit on an unnamed matrix

suppressPackageStartupMessages({ library(data.table); library(qs2) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## From the manifest build (build/00_guide_efficiency.R) since 2026-11-16, not the
## pipeline cache. $MS_FINAL5_BUILD overrides, as in freeze/01.
## The tool scores too, since 2026-11-17 (make crispr-scores), not 2025_jan's cache.
BUILD <- Sys.getenv("MS_FINAL5_BUILD",
                    file.path(dirname(HERE), "base_editor_manifest", "build", "out"))
f_mod <- file.path(BUILD, "guide_efficiency_model_result.qs")
f_sc  <- file.path(BUILD, "crispr_tool_scores.csv")
for (f in c(f_mod, f_sc)) if (!file.exists(f)) stop("[freeze/11] missing: ", f)

message("[freeze/11] reading the fitted result (59 MB)...")
res <- qs_read(f_mod)
stopifnot(!is.null(res$xgb_all$holdout_idx))

hi <- res$xgb_all$holdout_idx
stopifnot(length(res$xgb_all$pred) == length(hi),
          length(res$lr_all$pred)  == length(hi))

holdout <- data.table(
  guide    = res$training_df$guide[hi],
  dropout  = res$training_df$dropout[hi],
  pred_xgb = as.numeric(res$xgb_all$pred),
  pred_lr  = as.numeric(res$lr_all$pred))

message("[freeze/11] reading the tool scores (88 MB)...")
sc <- fread(f_sc)
score_cols <- intersect(c("score_rs3", "score_rs1", "score_rater"), names(sc))
if (!length(score_cols)) stop("[freeze/11] no score_* column in ", f_sc)
tool_scores <- sc[guide %chin% holdout$guide, c("guide", score_cols), with = FALSE]

## The consumer merges by guide. A duplicate there would multiply holdout rows and move
## every tool AUROC, so it is checked here rather than discovered later.
if (anyDuplicated(tool_scores$guide))
  stop("[freeze/11] crispr_tool_scores.csv has duplicate guides; the merge in 02 would ",
       "multiply rows")

## The SHAP sample, drawn exactly as 03_top_features.R drew it: seed 1, over the FULL
## 351,185 rows, sorted. Reproducing it downstream is impossible once the frame is
## subset, so it is fixed here and carried.
SHAP_N <- 20000L
set.seed(1)
.X   <- res$features_all
.idx <- if (nrow(.X) > SHAP_N) sort(sample(nrow(.X), SHAP_N)) else seq_len(nrow(.X))

obj <- list(holdout       = holdout,
            tool_scores   = tool_scores,
            n_features    = ncol(res$features_all),
            n_train       = nrow(res$training_df),
            xgb_model     = res$xgb_all$model,
            shap_X        = .X[.idx, , drop = FALSE],
            feature_names = colnames(res$features_all))

dst <- file.path(OUT, "guide_efficiency_holdout.qs")
qs_save(obj, dst)

cat(sprintf("[freeze/11] guide_efficiency_holdout.qs  %.1f MB  (from %.0f MB)\n",
            file.size(dst) / 1024^2,
            (file.size(f_mod) + file.size(f_sc)) / 1024^2))
cat(sprintf("[freeze/11] holdout %s of %s guides | tool scores for %s | %d features\n",
            format(nrow(holdout), big.mark = ","), format(obj$n_train, big.mark = ","),
            format(nrow(tool_scores), big.mark = ","), obj$n_features))
cat(sprintf("[freeze/11] dropout prevalence %.4f  (the AUPRC no-skill baseline)\n",
            mean(holdout$dropout, na.rm = TRUE)))
cat(sprintf("[freeze/11] SHAP sample %s x %d rows, seed 1 over %s\n",
            format(nrow(obj$shap_X), big.mark = ","), ncol(obj$shap_X),
            format(nrow(.X), big.mark = ",")))
