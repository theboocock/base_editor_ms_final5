## Is the synonymous-vs-nonsynonymous contrast a co-editing artifact?
##
## This is the claim in the paper most exposed to bystanders: a synonymous focal
## edit accompanied by a co-edited missense change presents as synonymous
## depletion, so apparent synonymous constraint could be borrowed from the
## bystander. Two independent checks, reported side by side:
##
##   1. COVARIATE ADJUSTMENT. Fit the same logistic model with the shared
##      guide-level covariates: activity, in-window edit count, three tiered
##      off-window counts, and two indicators of potential off-target editing.
##      Both models use the same variants.
##   2. RESTRICTION, in two rungs, because they remove different things:
##      Single canonical C  one editable cytosine in the 4-8 window, so no
##        in-window co-edit is possible. The in-window count is constant and
##        drops out. Off-window counts and off-target indicators can still vary.
##      Single editable C   one editable cytosine anywhere in the guide, so no
##        bystander can arise within the guide. The in-window count and
##        off-window counts are constant. Predicted activity and off-target
##        indicators can still vary.
##
## Each rung is reported POOLED and split by essentiality. The pooled fit carries no
## essentiality term, matching 01_class_severity_stats.R so the two tables' pooled
## rows are the same quantity; the strata are there because pooling across them is
## what the composition difference acts on.
##
## Reported statistic in the manuscript body is the Fisher P on the measured
## rates; everything else here feeds the robustness paragraph in the bystander
## supplementary note.
##
## Output: results/05_variant_classes/06_syn_nonsyn_robustness/
##           robustness.csv

source("load_frozen.R")
source("_scaffolds/editing_covariates.R")
suppressPackageStartupMessages(library(data.table))
OUT <- ms_results("05_variant_classes", "06_syn_nonsyn_robustness")

d <- as.data.table(cbe_df)[is_variant_rep == TRUE]
## bystander_total: every editable position the guide could convert. == 1 means the
## focal cytosine is the only one, so no bystander is possible.
.bc <- grep("^bystander_.*_count_", names(d), value = TRUE)
d[, byst_total := rowSums(as.matrix(.SD), na.rm = TRUE), .SDcols = .bc]
## The in-window rung uses bases.edited == 1 rather than a second derived column.
## Summing the four *_count_canonical columns gives EXACTLY bases.edited on this
## callset (checked: the cross-tab is diagonal, 144,643 rows either way), because
## every editable cytosine in the 4-8 window is a programmed edit. It is the same
## restriction 03_shen_median_adjusted.R labels `bases.edited==1`, so the two
## tables describe one subset and cannot drift.

m <- d[CONSEQUENCE %in% c("synonymous", "nonsynonymous") &
       !is.na(estimate) & !is.na(FDR) & !is.na(essential) &
       !is.na(forecast_be_score) & !is.na(bases.edited)]
m[, dep := as.integer(FDR < 0.05 & estimate < 0)]

.ec <- attach_editing_covariates(m)
m <- .ec$d
COV <- .ec$cov

one <- function(x, subset_lab, ess_lab) {
  x <- copy(x)[, cls := relevel(factor(CONSEQUENCE), ref = "synonymous")]
  sy <- x[CONSEQUENCE == "synonymous"]; ns <- x[CONSEQUENCE == "nonsynonymous"]
  ft <- fisher.test(matrix(c(sum(sy$dep), nrow(sy) - sum(sy$dep),
                             sum(ns$dep), nrow(ns) - sum(ns$dep)), nrow = 2))
  ## Drop terms that are constant within this subset.
  keep <- COV[vapply(COV, function(k) isTRUE(stats::sd(x[[k]], na.rm = TRUE) > 1e-9), logical(1))]
  co <- summary(glm(dep ~ cls, x, family = binomial()))$coef["clsnonsynonymous", ]
  cc <- summary(glm(reformulate(c("cls", keep), response = "dep"),
                    x, family = binomial()))$coef["clsnonsynonymous", ]
  data.table(subset = subset_lab, essential = ess_lab,
             n_syn = nrow(sy), n_nonsyn = nrow(ns),
             pct_syn    = round(100 * mean(sy$dep), 2),
             pct_nonsyn = round(100 * mean(ns$dep), 2),
             fisher_p = ft$p.value,
             or = round(exp(co[1]), 2), p = co[4],
             or_cov = round(exp(cc[1]), 2), p_cov = cc[4],
             cov_terms = paste(sub("_z$", "", keep), collapse = "+"))
}

res <- rbindlist(lapply(c(NA, TRUE, FALSE), function(e) {
  lab <- if (is.na(e)) "pooled" else if (e) "essential" else "non-essential"
  s   <- if (is.na(e)) m else m[essential == e]
  rbind(one(s,                       "all guides",         lab),
        one(s[bases.edited == 1],    "single canonical C", lab),
        one(s[byst_total  == 1],     "single editable C",  lab))
}))
fwrite(res, file.path(OUT, "robustness.csv"))
cat("=== synonymous vs nonsynonymous: bystander robustness ===\n"); print(res)
cat(sprintf("\nsingle canonical C: %s of %s variants (%.1f%%)\n",
            format(sum(m$bases.edited == 1), big.mark = ","),
            format(nrow(m), big.mark = ","), 100 * mean(m$bases.edited == 1)))
cat(sprintf("single editable  C: %s of %s variants (%.1f%%)\n",
            format(sum(m$byst_total == 1), big.mark = ","),
            format(nrow(m), big.mark = ","), 100 * mean(m$byst_total == 1)))
cat(sprintf("saved: %s/\n", OUT))
