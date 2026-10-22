## Does the synonymous-vs-nonsynonymous MEDIAN difference survive adjustment?
##
## Companion to 02d, which does this for the mean. The median matters more here:
## Shen et al. 2022 report MEDIAN fitness (0.989 synonymous vs 0.988 nonsynonymous)
## as their central-tendency claim, so a median-to-median comparison meets the claim
## on its own terms. It is also the harder number to attack, because our detection
## floor sits far above theirs and a mean could be argued to be driven by the heavy
## nonsynonymous tail that their own decomposition already reports. A median cannot.
##
## Adjusting a median means quantile regression at tau = 0.5, not OLS: the class
## coefficient is the shift in the conditional median with the editing nuisances held
## fixed. Covariates are the canonical four blocks (predicted activity, in-window
## edit count, tiered off-window burden, off-target load).
##
## Two fits only, unadjusted and fully adjusted -- no nested ladder.
##
## Inference is quantreg's native cluster bootstrap (bsmethod = "wxy", clustered on
## gene), so a handful of strongly affected genes cannot carry the contrast. This is
## the median analogue of the gene-clustered SEs used for the mean in 02d.
##
## CAVEAT, same as 02d: adjusting a CROSS-CLASS contrast for the in-window edit count
## is not a clean control, because the consequence label is assigned as the most
## severe change across all edited bases, so low-edit guides are preferentially
## labelled synonymous. The bases.edited == 1 stratum holds it fixed by construction
## instead, and is the interpretable version of the same control.
##
## Outputs: results/05_variant_classes/03_shen_median_adjusted/
##            median_contrast_by_model.csv   class shift at the median, both strata

source("load_frozen.R")
source("_scaffolds/units.R")  # HOURS_PER_GENERATION, pct_per_gen()
source("_scaffolds/cache.R")  # ms_cache()
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({ library(data.table); library(quantreg) })

OUT   <- ms_results("05_variant_classes", "03_shen_median_adjusted")
## 200 replicates: ample for a 95% percentile interval, and the cost matters here.
## Each replicate is a fresh linear program over up to ~227k rows, so replicate count
## is the binding constraint (500 x 6 fits ran >16 min without finishing).
R_BOOT <- 200L
set.seed(1L)

cb <- as.data.table(cbe_df)[is_variant_rep == TRUE &
                            CONSEQUENCE %chin% c("synonymous", "nonsynonymous") &
                            !is.na(estimate) & !is.na(model_gene_id) &
                            !is.na(forecast_be_score) & !is.na(bases.edited)]
.ec <- attach_editing_covariates(cb); cb <- .ec$d
COV <- .ec$cov
cb[, class := relevel(factor(CONSEQUENCE), ref = "synonymous")]
cat(sprintf("[02e] %d variants, %d genes; covariates: %s\n",
            nrow(cb), uniqueN(cb$model_gene_id), paste(COV, collapse = " + ")))

BLOCKS <- list(unadjusted = character(0), adjusted = COV)

fit_median <- function(d, blocks, lab, stratum) {
  rhs <- if (!length(blocks)) "class" else paste("class", paste(blocks, collapse = " + "), sep = " + ")
  m   <- rq(as.formula(paste("estimate ~", rhs)), tau = 0.5, data = d, method = "fn")
  ## NO bsmethod ARGUMENT, DELIBERATELY. It used to say bsmethod = "wxy", which was a
  ## no-op: boot.rq() begins `if (length(cluster)) bsmethod <- "cluster"`, so supplying
  ## `cluster` overrides whatever was asked for. The fit was always the cluster
  ## bootstrap -- which is the one we want, and the numbers are unchanged -- but the
  ## call named a method it never used. Dropping the argument makes the code say what
  ## quantreg does.
  s   <- summary(m, se = "boot",
                 cluster = as.integer(factor(d$model_gene_id)), R = R_BOOT)
  ct  <- coef(s)["classnonsynonymous", ]
  b <- unname(ct[1]); se <- unname(ct[2])
  ## reference median = the fitted median for synonymous at covariate means, i.e.
  ## the intercept; fold is expressed against it so it is comparable to 02d.
  ref <- unname(coef(m)["(Intercept)"])
  data.table(stratum = stratum, model = lab, n = nrow(d),
             n_genes = uniqueN(d$model_gene_id),
             covariates = if (!length(blocks)) "none" else paste(blocks, collapse = " + "),
             ## % per generation
             diff_pct_gen  = pct_per_gen(b),
             ci_lo_pct_gen = pct_per_gen(b - 1.96 * se),
             ci_hi_pct_gen = pct_per_gen(b + 1.96 * se),
             ref_median_pct_gen = pct_per_gen(ref),
             fold_implied = (ref + b) / ref,
             t = unname(ct[3]), p = unname(ct[4]))
}

STRATA <- list(list("all guides", cb), list("bases.edited==1", cb[bases.edited == 1]))

## CACHED, 2026-10-21. These four fits are 1797 of the tree's ~2400 seconds -- three
## times every other script combined -- and they are 800 full-n weighted linear
## programs over 145k-227k rows. Nothing about them changes when an unrelated script
## is edited, which is most of what happens during a working day.
##
## The key is the CONTENT the fits depend on: the two strata's rows, the covariate
## block definitions, the replicate count, the seed and the clustering variable. Change
## any one and the hash changes and all four refit. A cache that can go stale would be
## worse than no cache -- see _scaffolds/cache.R for why this is not a freeze.
##
## The seed is in the key because set.seed(1L) above governs the bootstrap draws; if it
## moves, the intervals move, and a cache that ignored it would hand back the old ones.
res <- ms_cache(
  key = list(what = "03_shen_median_adjusted/res",
             rows = lapply(STRATA, function(s) s[[2]]),
             blocks = BLOCKS, R_BOOT = R_BOOT, seed = 1L,
             cluster_on = "model_gene_id", tau = 0.5, method = "fn"),
  label = "shen_median_adjusted",
  expr = rbindlist(lapply(STRATA, function(s)
    rbindlist(lapply(names(BLOCKS), function(k) {
      bl <- BLOCKS[[k]]
      ## bases_edited_z is constant on the single-edit stratum
      if (s[[1]] == "bases.edited==1") bl <- setdiff(bl, "bases_edited_z")
      fit_median(s[[2]], bl, k, s[[1]])
    })))))

## observed (unconditional) class medians, so the adjusted shift can be read against
## the descriptive numbers the main text quotes
obs <- rbindlist(lapply(STRATA, function(s) s[[2]][, .(
  stratum = s[[1]],
  median_syn_pct_gen    = pct_per_gen(median(estimate[CONSEQUENCE == "synonymous"])),
  median_nonsyn_pct_gen = pct_per_gen(median(estimate[CONSEQUENCE == "nonsynonymous"])))]))
res <- merge(res, obs, by = "stratum", sort = FALSE)
res[, fold_observed := median_nonsyn_pct_gen / median_syn_pct_gen]
fwrite(res, file.path(OUT, "median_contrast_by_model.csv"))

## THE COVARIATE-BETA BLOCK THAT WAS HERE IS GONE (2026-10-21). Two more rq() fits over
## 227k and 145k rows, with analytic nid standard errors, writing median_covariate_betas.csv
## -- which no Rmd, figure, downstream script or supplementary-table tab ever opened. Its
## own comment called the coefficients "diagnostic only and not reported", and that was
## exactly right. It ran after `res`, so removing it cannot move a reported number.

cat("\n=== MEDIAN contrast: nonsynonymous - synonymous, %/gen (negative = nonsyn worse) ===\n")
print(res[, .(stratum, model, n, diff_pct_gen = round(diff_pct_gen, 4),
              ci_lo = round(ci_lo_pct_gen, 4), ci_hi = round(ci_hi_pct_gen, 4),
              fold = round(fold_implied, 2), p = signif(p, 3))], class = FALSE)
cat("\n=== observed class medians (descriptive) ===\n")
print(unique(res[, .(stratum, median_syn_pct_gen = round(median_syn_pct_gen, 4),
                     median_nonsyn_pct_gen = round(median_nonsyn_pct_gen, 4),
                     fold_observed = round(fold_observed, 2))]), class = FALSE)
cat(sprintf("\nsaved to %s/\n", OUT))
