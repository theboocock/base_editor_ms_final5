## Does any predictor add independent information BEYOND ESM1b?
##
## One two-predictor model per candidate: depleted ~ ESM1b + candidate. This is the
## interpretable form of the question. A single 15-way fit (tried, and kept at
## analysis/_archive/07_coding_biology/02f_full_joint_logistic.R because it
## is the evidence for this design) puts the whole conservation family in together, where
## ESM1b and ESM2 reach VIF > 4.7 and their coefficients trade against each other:
## BLOSUM62 comes out as the second strongest term with its sign inverted relative
## to its (null) marginal effect, which is variance inflation redistributing ESM1b's
## signal rather than independent signal. Pairwise keeps VIF at the level of a single
## correlation, so a surviving coefficient means what it appears to mean.
##
## Reported per candidate:
##   or_marginal  - candidate alone, for reference
##   or_joint     - candidate with ESM1b in the model  <- the independence test
##   attenuation  - 1 - |log OR_joint| / |log OR_marginal|, the share of the
##                  marginal effect that ESM1b explains away
##   r_esm1b      - correlation with ESM1b, so collinearity is visible per row
##
## Outcome is the one callset, depleted_raw := FDR < 0.05 & estimate < 0. Reported
## fits carry no editing covariates; `_cov` repeats with them, per convention.
## Strata fitted separately: ESM1b's own strength differs sharply by essentiality.
##
## Output: results/07_coding_biology/03_independence_vs_esm1b/
##           independence_vs_esm1b.csv
source("load_frozen.R")

source("_scaffolds/editing_covariates.R")
source("_scaffolds/alignment_features.R")  # aa_simpson_overall, n_species_overall
suppressPackageStartupMessages({ library(data.table); library(car); library(pROC) })
OUT <- ms_results("07_coding_biology", "03_independence_vs_esm1b")

## AMINO-ACID-LEVEL predictors only. Gene-level features (gene_esm1b_median,
## gene expression, PPI degree) are deliberately excluded: the claim this backs is
## about what distinguishes one residue from another within a protein, and a
## gene-level covariate is constant across all of a gene's variants, so it answers
## a different question. Excluding them also keeps the BH correction over the set
## of tests the paragraph actually makes.
##
## ESM2 (esm_score_min) is excluded too: at r = 0.88 with ESM1b it is close to the
## same measurement, so its surviving coefficient reflects two near-identical scores
## splitting one signal rather than an independent contribution.
##
## SIFT is `sift_score`, the 0-1 deleteriousness score (lower = more deleterious),
## NOT `sift_median_ic`: that column is the median information content of the
## alignment, a property of alignment depth rather than a prediction about the
## variant. Both have the same 91.5% coverage; the IC column was used here by
## mistake in an earlier version of this script.
##
## phastCons is excluded: it is the same conservation track as phyloP, and its
## residual after ESM1b (odds ratio 1.08, 83% absorbed) is too small to read as
## independent signal while phyloP on the same track is fully absorbed.
##
## SIFT is `sift_score`, the 0-1 deleteriousness score (lower = more deleterious),
## NOT `sift_median_ic`: that column is the median information content of the
## alignment, a property of alignment depth rather than a prediction about the
## variant, and it was used here by mistake in an earlier version.
## ALIGNMENT METRICS (added 2026-08-06). Explicit MSA statistics at the variant's own
## column, not model predictions, so they test directly whether the alignment carries
## residue-level information a protein language model does not already encode.
## The reported diversity metric is aa_simpson_overall, the UNBIASED Gini-Simpson
## estimator, not aa_entropy_overall (plug-in Shannon, biased low by ~(K-1)/2n). They
## are identical marginally (both OR 0.625 per SD) but Simpson keeps more after
## conditioning on ESM1b (34.7% vs 30.3%); see 02h_simpson_vs_entropy.R. Marginally it
## is about as predictive as ESM1b itself (0.607), which is why the question is worth
## asking. Neither metric flattens the depth gradient, because that gradient is real
## signal loss in shallow columns rather than estimator bias.
##
## OVERALL PANEL ONLY (1,106 budding-yeast species).
## NOTE: panel_overall.tsv lists 1,128 species, but 22 of them -- the 21
## non-Saccharomycotina outgroups (S. pombe, Neurospora, Aspergillus, Ustilago,
## Cryptococcus, ...) plus one Hanseniaspora entry -- never enter the orthogroups and
## are absent from every alignment. Quote the alignment contents (1,106, all budding
## yeasts), not the panel manifest. The narrow (10 Saccharomyces
## species) and broad (26 Saccharomycetaceae) panels were run and dropped: `overall`
## beats both marginally (OR 0.453 vs 0.523 narrow / 0.475 broad) and jointly with
## ESM1b (0.810 vs 0.849 / 0.819), at identical attenuation (0.733 / 0.746 / 0.732).
## They are NOT redundant with it -- narrow correlates only r = 0.607 with overall and
## still contributes in a three-way fit (OR 0.932, p = 0.042) -- but that increment is
## a third the size of overall's and would not survive BH here, so one scale is
## reported, per the one-measurement-per-concept rule that also excludes ESM2 and
## phastCons above. Flat attenuation across a 10-to-1,128-species range also rules out
## alignment depth as the source of the independent signal.
##
## All four statistics are kept at the overall scale, not just diversity, because the
## contrast is the result: only the diversity metric replicates in BOTH strata.
## wt_aa_freq and
## mut_aa_freq are essential-only and gap_aa_freq is non-essential-only, which is what
## marks them as unstable rather than independent.
REF  <- "esm1b_score_min"
## Both predictor classes the manuscript benchmarks: five that score the
## SUBSTITUTION (ESM1b is the reference, so four candidates here) and three that
## score the POSITION, where every substitution at a site takes the same value.
## They are fitted together so one BH correction covers all seven -- the question
## ("what survives ESM1b?") is the same for both classes even though what they
## measure is not. Alignment-diversity features stay out; see the 02b header.
CAND <- c("provean_score_min", "sift_score", "evo2_delta_score", "foldx_ddg",
          "phylop_score", "rsa", "aa_simpson_overall")

d <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & CONSEQUENCE == "nonsynonymous" &
  !is.na(estimate) & !is.na(FDR) & !is.na(essential)]
d <- attach_alignment_features(d)
.keep <- !is.na(d[[REF]]); d <- d[.keep]
d[, depleted_raw := as.integer(FDR < 0.05 & estimate < 0)]
.ec <- attach_editing_covariates(d); d <- .ec$d; COV_RHS <- .ec$rhs

one <- function(sub, lab, cand) {
  .ok <- !is.na(sub[[cand]]); s <- copy(sub[.ok])
  if (nrow(s) < 500 || stats::sd(s[[cand]]) == 0) return(NULL)
  ## re-standardise within the rows actually fitted so ORs are per SD of that set.
  ## Vectors are built outside the data.table j-expression: `s[[cand]]` inside one
  ## resolves against the frame's columns, not the table, and errors.
  xv <- as.numeric(scale(s[[cand]])); rv <- as.numeric(scale(s[[REF]]))
  data.table::set(s, j = "x",  value = xv)
  data.table::set(s, j = "rz", value = rv)
  g   <- function(f) summary(stats::glm(stats::as.formula(f), s, family = binomial()))$coef
  m   <- g("depleted_raw ~ x")["x", ]
  j   <- g("depleted_raw ~ rz + x")["x", ]
  jc  <- g(paste("depleted_raw ~ rz + x +", COV_RHS))["x", ]
  data.table(stratum = lab, predictor = cand, n = nrow(s), n_dep = sum(s$depleted_raw),
             r_esm1b = round(stats::cor(s$x, s$rz), 3),
             or_marginal = exp(m[1]), p_marginal = m[4],
             or_joint = exp(j[1]), se_joint = j[2], p_joint = j[4],
             attenuation = round(1 - abs(j[1]) / abs(m[1]), 3),
             or_joint_cov = exp(jc[1]), p_joint_cov = jc[4])
}

res <- rbindlist(c(
  lapply(CAND, function(c_) one(d[essential == TRUE],  "essential",     c_)),
  lapply(CAND, function(c_) one(d[essential == FALSE], "non-essential", c_))))
res[, `:=`(p_joint_BH = stats::p.adjust(p_joint, "BH"),
           p_joint_cov_BH = stats::p.adjust(p_joint_cov, "BH")), by = stratum]
setorder(res, stratum, p_joint)
fwrite(res, file.path(OUT, "independence_vs_esm1b.csv"))

for (s in unique(res$stratum)) {
  cat(sprintf("\n=== %s: independent of ESM1b? ===\n", s))
  print(res[stratum == s, .(predictor, r_esm1b,
                            or_marg = round(or_marginal, 3),
                            or_joint = round(or_joint, 3),
                            attenuated = attenuation,
                            p_BH = signif(p_joint_BH, 2),
                            independent = p_joint_BH < 0.05)])
}
## ── ALL-TOGETHER joint fit ───────────────────────────────────────────────────
## The pairwise fits above ask "does X survive ESM1b?", one candidate at a time.
## This asks the stronger question, "does X survive every other predictor?", by
## fitting all eight in one model. Worth doing here and NOT in the archived
## 02f_full_joint_logistic.R: that script carries fifteen predictors including ESM2
## (VIF 4.7 against ESM1b's 5.3), gene-level covariates and sift_median_ic, so its
## coefficients are variance-inflated and its SIFT column is the wrong one. Restricted
## to the eight the manuscript benchmarks, every VIF is below 2.3 and the fit is
## interpretable. It returns the same verdict as the pairwise pass, which is why the
## prose can state one result rather than two.
##
## SIGN CHECK before reading any p-value here. PROVEAN is the trap: marginally it is
## OR 0.57 (P = 1.4e-230) in the correct direction (lower score = more deleterious),
## but jointly it is 1.02 (P = 0.55) and in the `_cov` fit 1.08 (P = 0.02). The
## adjusted fit therefore "reaches significance" with the coefficient on the WRONG
## side of 1, i.e. variants PROVEAN calls more tolerated depleting more often. That is
## a suppression artifact -- ESM1b and SIFT absorb PROVEAN's signal (VIF 2.2) and the
## residual reverses -- not recovered independent information. A predictor counts as
## independent here only if it clears the threshold AND keeps its expected sign.
ALL8 <- c(REF, CAND)
jd <- d[stats::complete.cases(d[, ..ALL8])]
.zn <- paste0("z_", seq_along(ALL8))
for (i in seq_along(ALL8))
  data.table::set(jd, j = .zn[i], value = as.numeric(scale(jd[[ALL8[i]]])))
jf  <- stats::as.formula(paste("depleted_raw ~", paste(.zn, collapse = " + ")))
jfc <- stats::as.formula(paste("depleted_raw ~", paste(.zn, collapse = " + "), "+", COV_RHS))
## THE MAIN TEXT QUOTES THE WALD P (user, 2026-10-13). `p` is the per-coefficient Wald
## value and feeds p_BH, which is what manuscript.Rmd's jnt() reads.
##
## A drop-one LRT is computed alongside as p_lrt, and is the better-motivated test on
## paper: it asks exactly what the claim asserts -- does this predictor still earn its
## place once the other seven are in the model -- without leaning on the curvature
## approximation at the estimate, which matters when predictors are correlated (VIF to
## 2.8) and PROVEAN is a documented suppression case. It was briefly made primary and
## reverted, for a good reason: the two agree on every call, the quoted bound ceilings
## to the same 0.003 either way, and the whole manuscript rendered with a zero-line
## diff. There is nothing to buy by switching, so the fit keeps the conventional
## statistic and carries the LRT as the check that it did not matter. Anything that
## later moves them apart will show up in the agreement test printed below.
##
## In the covariate-adjusted LRT the scope is the eight predictors only, so the editing
## nuisances stay in BOTH arms of every test and each drop-one stays a clean test of
## its own term net of editing -- the same construction 01d uses.
.lrt_p <- function(fit, terms) {
  a <- stats::drop1(fit, scope = terms, test = "LRT")
  list(p = a[terms, "Pr(>Chi)"], chisq = a[terms, "LRT"], df = a[terms, "Df"])
}

joint <- rbindlist(lapply(c("essential", "non-essential"), function(st) {
  sub <- jd[essential == (st == "essential")]
  m  <- stats::glm(jf,  sub, family = stats::binomial())
  mc <- stats::glm(jfc, sub, family = stats::binomial())
  co <- summary(m)$coef; cc <- summary(mc)$coef
  L  <- .lrt_p(m,  .zn)
  Lc <- .lrt_p(mc, .zn)
  ## EACH PREDICTOR ALONE, ON THIS FIT'S OWN ROWS. The pairwise table
  ## (independence_vs_esm1b.csv) cannot serve as the marginal arm of a figure drawn
  ## against these coefficients: it fits each predictor on its own complete cases
  ## (32,639 to 33,283) while this fit uses the intersection over all eight (31,101),
  ## and it has no ESM1b row at all because ESM1b is its conditioner. Paired against
  ## the joint fit, that row-set difference would read to a viewer as conditioning.
  ## Same `sub`, same z-scaling, so the only thing differing between arms is the model.
  ## the marginal arm gets the same treatment: its LRT is the one-term model against
  ## the intercept, which drop1 on that fit returns directly
  mar <- vapply(.zn, function(z) {
    m1 <- stats::glm(stats::reformulate(z, "depleted_raw"), sub, family = stats::binomial())
    a  <- stats::drop1(m1, test = "LRT")
    c(summary(m1)$coef[z, c(1, 2, 4)], a[z, "Pr(>Chi)"], a[z, "LRT"])
  }, numeric(5))
  ## p / p_cov / p_marginal are WALD and are the reported ones; the p_lrt_* companions
  ## carry the drop-one LRT so the agreement test below has something to compare.
  data.table(stratum = st, predictor = ALL8, n = nrow(sub), n_dep = sum(sub$depleted_raw),
             or_per_sd = exp(co[.zn, 1]), se_per_sd = co[.zn, 2], p = co[.zn, 4],
             p_lrt = L$p, lrt_chisq = L$chisq, lrt_df = L$df,
             vif = round(unname(car::vif(m)), 2),
             or_marginal = exp(mar[1, ]), se_marginal = mar[2, ], p_marginal = mar[3, ],
             p_marginal_lrt = mar[4, ], lrt_chisq_marginal = mar[5, ],
             or_per_sd_cov = exp(cc[.zn, 1]), p_cov = cc[.zn, 4],
             p_cov_lrt = Lc$p, lrt_chisq_cov = Lc$chisq)
}))
## p_BH / p_cov_BH are what manuscript.Rmd's jnt() reads: Wald, BH within stratum. The
## LRT companions are adjusted the same way so the two are comparable at one threshold;
## nothing downstream reads them.
joint[, `:=`(p_BH = stats::p.adjust(p, "BH"),
             p_cov_BH = stats::p.adjust(p_cov, "BH"),
             p_marginal_BH = stats::p.adjust(p_marginal, "BH"),
             p_lrt_BH = stats::p.adjust(p_lrt, "BH"),
             p_cov_lrt_BH = stats::p.adjust(p_cov_lrt, "BH")), by = stratum]
## EXPECTED DIRECTION, ENCODED. The SIGN CHECK above is stated in prose only, which is
## why JNT_KEEP in manuscript.Rmd is a hand-written list: nothing emitted here let a
## reader check it. +1 where a HIGHER raw score means MORE damaging. Marginally all
## eight satisfy this, which is the check that the vector itself is right; in the joint
## fit PROVEAN, SIFT and phyloP do not, and RSA additionally flips in non-essentials.
DMG_UP <- c(esm1b_score_min = -1, provean_score_min = -1, sift_score = -1,
            evo2_delta_score = -1, aa_simpson_overall = -1, rsa = -1,
            foldx_ddg = 1, phylop_score = 1)
stopifnot(all(ALL8 %in% names(DMG_UP)))
joint[, `:=`(dmg_up  = DMG_UP[predictor],
             sign_ok = (or_per_sd > 1) == (DMG_UP[predictor] > 0))]
setorder(joint, stratum, p)
fwrite(joint, file.path(OUT, "joint_all_predictors.csv"))
for (st in unique(joint$stratum)) {
  cat(sprintf("\n=== %s: all eight in one model (Wald reported, LRT alongside) ===\n", st))
  print(joint[stratum == st, .(predictor, or = round(or_per_sd, 2),
                               p_BH = signif(p_BH, 2),
                               lrt_BH = signif(p_lrt_BH, 2),
                               chisq = round(lrt_chisq, 1), vif,
                               independent = p_BH < 0.05 & sign_ok)])
}
## Would the better-motivated test have called anything differently? The two can part
## company exactly where the Wald statistic is least trustworthy, so this is checked on
## every run rather than assumed from the one time it was compared.
flip <- joint[(p_BH < 0.05) != (p_lrt_BH < 0.05)]
if (nrow(flip)) {
  cat("\n!! WALD AND LRT DISAGREE at BH 0.05 -- the reported Wald call is the one in\n",
      "   question, since the LRT does not assume the curvature approximation:\n",
      paste(sprintf("   %s (%s): Wald %.3g, LRT %.3g\n", flip$predictor, flip$stratum,
                    flip$p_BH, flip$p_lrt_BH), collapse = ""), sep = "")
} else {
  cat("\nWald and LRT agree on every call at BH 0.05.\n")
}

## ── Pairwise correlation among the nine predictors ──────────────────────────────
## The manuscript says the predictors are correlated and then fits them jointly; this
## emits the number behind that clause rather than leaving it asserted. Same
## complete-case rows as the joint fit, so the range describes the matrix that fit
## actually saw. ABSOLUTE values: the sign is a per-predictor convention (low =
## damaging for ESM1b and SIFT, high = damaging for FoldX and phyloP), so a signed
## range would mix conventions instead of measuring shared information.
pcor <- rbindlist(lapply(c("essential", "non-essential"), function(st) {
  sub <- jd[essential == (st == "essential")]
  m   <- abs(stats::cor(as.matrix(sub[, ..ALL8]), use = "complete.obs"))
  idx <- which(upper.tri(m), arr.ind = TRUE)
  data.table(stratum = st, n = nrow(sub),
             a = rownames(m)[idx[, 1]], b = colnames(m)[idx[, 2]],
             abs_r = round(m[upper.tri(m)], 3))
}))
setorder(pcor, stratum, -abs_r)
fwrite(pcor, file.path(OUT, "predictor_correlations.csv"))
cat("\n=== pairwise |r| among the nine predictors ===\n")
print(pcor[, .(n_pairs = .N, min = min(abs_r), median = median(abs_r),
               max = max(abs_r)), by = .(stratum, n)], class = FALSE)

## ── Discrimination: the nine together vs ESM1b alone ────────────────────────────
## Same rows, same callset and the same standardized predictors as the coefficient
## table above, so this summarises that fit rather than adding an analysis. Reported
## because a coefficient table says WHICH predictors carry independent signal but not
## HOW MUCH the set adds over the single best one.
##
## Two AUROCs per stratum:
##   auc_*      - fitted and scored on all rows. With 9 parameters and >2,800 events
##                optimism is small, but it is not zero.
##   auc_*_cv   - 5-fold cross-validated with folds split BY GENE. Variants in one
##                gene share that gene's fitness context, so a row-random split would
##                put near-duplicates on both sides of the split and inflate the
##                estimate. Gene->fold assignment is deterministic (position in the
##                unique-gene vector), so the number does not move between runs.
## p_delong is the PAIRED DeLong test of the nine-predictor score against the
## ESM1b-only score: same rows, so the two ROC curves are correlated and the paired
## form is the correct one.
GENE_COL <- if ("GENEID" %in% names(jd)) "GENEID" else "model_gene_id"
K_FOLD   <- 5L
f1 <- stats::as.formula("depleted_raw ~ z_1")   # z_1 is REF = esm1b_score_min
.cv_pred <- function(sub, form) {
  g    <- as.character(sub[[GENE_COL]])
  ug   <- unique(g)
  fold <- stats::setNames(seq_along(ug) %% K_FOLD, ug)[g]
  p    <- rep(NA_real_, nrow(sub))
  for (k in 0:(K_FOLD - 1L)) {
    te <- which(fold == k); tr <- which(fold != k)
    if (!length(te) || !length(tr)) next
    fit   <- stats::glm(form, sub[tr], family = stats::binomial())
    p[te] <- stats::predict(fit, newdata = sub[te], type = "response")
  }
  p
}
joint_auc <- rbindlist(lapply(c("essential", "non-essential"), function(st) {
  sub <- jd[essential == (st == "essential")]
  y   <- as.integer(sub$depleted_raw)
  p9  <- stats::predict(stats::glm(jf, sub, family = stats::binomial()), type = "response")
  p1  <- stats::predict(stats::glm(f1, sub, family = stats::binomial()), type = "response")
  r9  <- pROC::roc(y, p9, quiet = TRUE, direction = "<")
  r1  <- pROC::roc(y, p1, quiet = TRUE, direction = "<")
  dl  <- pROC::roc.test(r9, r1, method = "delong", paired = TRUE)
  c9  <- .cv_pred(sub, jf); c1 <- .cv_pred(sub, f1)
  ok  <- !is.na(c9) & !is.na(c1)
  ci9 <- as.numeric(pROC::ci.auc(r9, method = "delong"))
  data.table(stratum = st, n = nrow(sub), n_dep = sum(y),
             n_genes      = uniqueN(sub[[GENE_COL]]),
             auc_esm1b    = round(as.numeric(r1$auc), 3),
             auc_joint    = round(as.numeric(r9$auc), 3),
             auc_joint_lo = round(ci9[1], 3), auc_joint_hi = round(ci9[3], 3),
             p_delong     = dl$p.value,
             auc_esm1b_cv = round(as.numeric(pROC::roc(y[ok], c1[ok], quiet = TRUE,
                                                       direction = "<")$auc), 3),
             auc_joint_cv = round(as.numeric(pROC::roc(y[ok], c9[ok], quiet = TRUE,
                                                       direction = "<")$auc), 3))
}))
fwrite(joint_auc, file.path(OUT, "joint_auroc.csv"))
cat("\n=== Joint model discrimination (nine predictors vs ESM1b alone) ===\n")
print(joint_auc, class = FALSE)

cat(sprintf("\nsaved: %s/\n", OUT))
