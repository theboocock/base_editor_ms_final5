## ms_final4: the class-balanced gene score, as ONE function.
##
## Extracted 2026-08-28. The estimator had been reimplemented in 09 (the score),
## 12 (permutation null), 13 (validation), 14 (weight sweep) and was about to be
## copied into 07, 05, 08b and the figure script. One definition instead, so a change
## to the estimator cannot apply to some consumers and not others.
##
## THE ESTIMATOR, and why each piece is there:
##
## 1. EQUAL WEIGHT to the nonsynonymous and truncating arms. A gene's ratio of the two
##    reflects how many guides the library happened to tile, not biology. Weighting by
##    variant count makes BEM2 (96 missense vs 11 stops, arms -0.14 and +2.03 %/gen)
##    score +0.09 %/gen at P = 0.36 -- its beneficial truncations invisible.
##
## 2. RANDOM EFFECTS within each arm, tau^2 partially pooled toward the class-wide
##    median. Fixed-effect pooling lets one outlier carry a gene: IPL1's three stops
##    are +3.6, -1.7, +0.1 %/gen and a precision-weighted mean reads +0.9 %/gen at
##    P = 0.003. Unpooled DL tau^2 over-corrects instead, because at n = 2 it is
##    estimated from one degree of freedom: LEU2's two stops (-6.2 and -1.2 %/gen,
##    same sign) get I2 = 96% and the arm's z falls from -6.7 to -1.5, discarding a
##    real result. Shrinking tau^2 toward the class median separates the two cases --
##    LEU2 returns to z = -3.9, IPL1 stays at z = 0.1.
##
## 3. MIN_ARM_N = 2. Equal weights give each arm half the score, so a one-variant arm
##    would decide half the answer from a single observation. URA1 is the case: 25
##    nonsynonymous at -1.6 %/gen and ONE stop at +0.3 %/gen dragged it to -0.7 %/gen
##    and out of significance. Below the threshold the gene is scored on its other arm.
##
## Chosen over the alternatives on three comparative metrics (13_gene_score_validation):
## split-half reproducibility 0.53 vs 0.42 for precision-weighted pooling, essentiality
## AUROC 0.86 vs 0.80, Costanzo deletion-fitness r 0.35 vs 0.24. Equal weighting sits at
## the left edge of a flat plateau running to w = 1 (14_class_weight_sweep), so 0.5 is
## defensible a priori rather than tuned.
##
## KNOWN OPEN ISSUE. The reported z tests the gene effect against ZERO. A permutation
## null that shuffles variant-to-gene assignment within class still puts ~35% of genes
## past |z| > 1.96, because the average coding variant genuinely costs fitness
## (synonymous -0.14, nonsynonymous -0.32, stop -0.83 %/gen) and every gene inherits
## that. The test is therefore "is this gene's average coding variant deleterious",
## not "does this gene differ from a typical gene". Both are legitimate questions; the
## manuscript quotes the first. 12_class_balanced_permutation.R has the calibration.
suppressPackageStartupMessages(library(data.table))

CB_CLASSES        <- c("nonsynonymous", "stop_gained")
CB_MIN_ARM_N      <- 2L
CB_TAU2_PSEUDO_DF <- 3L

#' Per-gene class-balanced score.
#'
#' @param d data.table with GENEID, CONSEQUENCE, estimate, std.error. Callers do their
#'   own row filtering (is_variant_rep, non-missing, covariate availability), because
#'   what belongs in the universe differs between the score, a per-screen split and a
#'   split-half resample.
#' @param arms if TRUE, also return the per-arm estimates, tau^2 and I2.
#' @return data.table: GENEID, gene_effect, se_effect, z, p, n_classes (+ arm columns).
cb_gene_score <- function(d, arms = FALSE, min_arm_n = CB_MIN_ARM_N,
                          pseudo_df = CB_TAU2_PSEUDO_DF) {
  d <- as.data.table(d)
  stopifnot(all(c("GENEID", "CONSEQUENCE", "estimate", "std.error") %in% names(d)))
  d <- d[CONSEQUENCE %chin% CB_CLASSES & !is.na(estimate) &
         !is.na(std.error) & std.error > 0 & !is.na(GENEID)]
  if (!nrow(d)) stop("[cb_gene_score] no usable rows")
  d[, `:=`(w = 1 / std.error^2, se2 = std.error^2)]

  ## per-arm fixed-effect pieces and the per-gene DL tau^2, as by-group sums
  a <- d[, .(n = .N, sw = sum(w), swx = sum(w * estimate), swx2 = sum(w * estimate^2),
             sw2 = sum(w^2)), by = .(GENEID, CONSEQUENCE)][n >= min_arm_n]
  if (!nrow(a)) stop("[cb_gene_score] no arm reached min_arm_n = ", min_arm_n)
  a[, fe := swx / sw]
  a[, Q  := swx2 - swx^2 / sw]
  a[, C  := sw - sw2 / sw]
  a[, tau2_gene := pmax(0, (Q - (n - 1L)) / C)]
  a[, I2 := fifelse(Q > 0, 100 * pmax(0, (Q - (n - 1L)) / Q), 0)]
  ## global tau^2 per class from arms with >= 2 df, then shrink each arm toward it
  gt <- a[n >= 3L, .(tau2_global = stats::median(tau2_gene)), by = CONSEQUENCE]
  a <- merge(a, gt, by = "CONSEQUENCE")
  a[, tau2 := ((n - 1L) * tau2_gene + pseudo_df * tau2_global) /
                ((n - 1L) + pseudo_df)]

  ## random-effects arm estimate under that tau^2
  d2 <- merge(d, a[, .(GENEID, CONSEQUENCE, tau2)], by = c("GENEID", "CONSEQUENCE"))
  arm <- d2[, { ws <- 1 / (se2 + tau2[1])
                .(est = sum(ws * estimate) / sum(ws), se = sqrt(1 / sum(ws))) },
            by = .(GENEID, CONSEQUENCE)]
  arm <- merge(arm, a[, .(GENEID, CONSEQUENCE, n, I2, tau2)],
               by = c("GENEID", "CONSEQUENCE"))

  ## equal weight across the classes PRESENT for that gene
  g <- arm[, .(gene_effect = mean(est), se_effect = sqrt(sum(se^2)) / .N,
               n_classes = .N), by = GENEID]
  g[, z := gene_effect / se_effect]
  g[, p := 2 * stats::pnorm(-abs(z))]
  if (!arms) return(g[])
  w <- dcast(arm, GENEID ~ CONSEQUENCE, value.var = c("n", "est", "se", "I2"))
  merge(g, w, by = "GENEID")[]
}

#' Drop-in replacement for cbe_gene_stat_joint.
#'
#' Returns the class-balanced score under the COLUMN NAMES the joint-FE table used
#' (GENEID, effect, se, t, p, padj, n, alias, essential), so a consumer switches score
#' by changing where its table comes from and nothing else. Added when the gene-level
#' section moved to this score and five scripts had to follow: renaming inside each of
#' them would have been five chances to rename inconsistently.
#'
#' padj is BH across the genes returned, matching how the joint table computed it.
#'
#' @param d variant table; defaults to the standard reported universe.
cb_gene_stat <- function(d = NULL) {
  if (is.null(d)) {
    ## The filter already returns a fresh table, so nothing downstream can reach the
    ## shared cbe_df that load_frozen.R hands out. No copy() needed here.
    d <- cbe_df[is_variant_rep == TRUE & !is.na(forecast_be_score) & !is.na(bases.edited)]
  }
  d <- as.data.table(d)
  g <- cb_gene_score(d, arms = TRUE)
  meta <- d[!is.na(GENEID), .(alias = data.table::first(stats::na.omit(ALIAS)),
                              essential = data.table::first(essential)), by = GENEID]
  g <- merge(g, meta, by = "GENEID", all.x = TRUE)
  g[, `:=`(effect = gene_effect, se = se_effect, t = z,
           n = rowSums(cbind(n_nonsynonymous, n_stop_gained), na.rm = TRUE))]
  g[, padj := stats::p.adjust(p, "BH")]
  setcolorder(g, c("GENEID", "alias", "essential", "n", "effect", "se", "t", "p", "padj"))
  g[]
}
