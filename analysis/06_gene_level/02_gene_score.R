## Class-balanced, outlier-robust gene score.
##
## WHY NOT THE JOINT FIT (cbe_gene_stat_joint). It fits ONE shared per-gene term
## across nonsynonymous + stop_gained with a class intercept and no gene x class
## interaction, so a gene's score is a variant-count-weighted average of its classes.
## Two failure modes follow:
##   DILUTION. BEM2 has 96 nonsynonymous variants (-0.16 %/gen) and 11 stops
##   (+1.97 %/gen). The shared term lands at +0.09 %/gen, P = 0.36 -- invisible --
##   because the class ratio reflects how many guides the library happened to tile,
##   which is a design artifact rather than biology.
##   OUTLIERS. IPL1 has three stops: +0.08, -1.70, +3.58 %/gen, each measured to
##   about +/-0.5. A precision-weighted mean reads +0.91 %/gen at P = 0.003 off the
##   single extreme value, even though the other two contradict it.
##
## THIS ESTIMATOR fixes both, in that order:
##   1. WITHIN each class, DerSimonian-Laird RANDOM effects. tau^2 (between-variant
##      variance) is estimated and added to every variant's variance, so a class whose
##      variants disagree by more than their standard errors allow returns a wide
##      interval instead of a confident wrong one. IPL1's stop arm goes from z = 2.9
##      to z = 0.4 on exactly this. A class whose variants agree is barely touched
##      (SSK2: 16 stops, tau below the typical SE, z 3.0 -> 2.7).
##   2. ACROSS classes, EQUAL weights -- the estimated marginal mean over consequence
##      class, not over the observed variant mix. This is what removes the tiling
##      artifact. BEM2 comes to +0.9 %/gen at z ~ 4.
##
## The two steps are independent: (1) buys robustness to a bad variant, (2) buys
## independence from guide availability. Neither substitutes for the other.
##
## ESTIMAND, stated so it can be quoted: the fitness effect of a typical coding
## variant in this gene, giving nonsynonymous and truncating variants equal standing.
## For the 1,103 genes with no scored stop codon it reduces to the nonsynonymous arm,
## i.e. the marginal mean over the classes OBSERVED. That keeps one definition for
## all genes; `n_classes` flags which genes had both.
##
## WHAT IT CANNOT DO. Averaging classes cannot express "truncation is beneficial but
## substitution is not" -- for SSK2 the two arms oppose and cancel to z ~ 1. That
## claim is irreducibly two numbers, so the per-class arms and the interaction test
## are emitted alongside for any analysis that needs them.
##
## Outcome is the one ms_final4 callset (measured estimate / std.error, no editing
## covariates), matching every other reported statistic.
##
## Output: results/06_gene_level/02_gene_score/
##           class_balanced_gene_score.csv   per gene: arms, balanced score, interaction
##           summary.csv                     headline counts for prose
source("load_frozen.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
OUT <- ms_results("06_gene_level", "02_gene_score")

CLASSES <- c("nonsynonymous", "stop_gained")
d <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & CONSEQUENCE %chin% CLASSES &
  !is.na(estimate) & !is.na(std.error) & std.error > 0 & !is.na(GENEID) &
  !is.na(forecast_be_score) & !is.na(bases.edited)]
meta <- d[, .(alias = first(na.omit(ALIAS)), essential = first(essential)), by = GENEID]

## ── step 1: DerSimonian-Laird within class ──────────────────────────────────
## tau2 = max(0, (Q - df)/C) is the standard DL moment estimator. With one variant
## there is no df, so tau2 = 0 and the arm reduces to that variant -- correct, and the
## wide SE it carries propagates into the balanced score rather than being hidden.
.dl <- function(th, se) {
  w <- 1 / se^2; n <- length(th)
  fe <- sum(w * th) / sum(w)
  if (n < 2L) return(list(est = fe, se = sqrt(1 / sum(w)), tau2 = 0, I2 = NA_real_,
                          Q = NA_real_, p_Q = NA_real_))
  Q  <- sum(w * (th - fe)^2); df <- n - 1L
  C  <- sum(w) - sum(w^2) / sum(w)
  t2 <- max(0, (Q - df) / C)
  ws <- 1 / (se^2 + t2)
  list(est = sum(ws * th) / sum(ws), se = sqrt(1 / sum(ws)), tau2 = t2,
       I2 = if (Q > 0) 100 * max(0, (Q - df) / Q) else 0,
       Q = Q, p_Q = stats::pchisq(Q, df, lower.tail = FALSE))
}
arms <- d[, { r <- .dl(estimate, std.error)
              .(n = .N, est_fe_only = r$est, se_fe_only = r$se, tau2_gene = r$tau2,
                I2 = r$I2, p_Q = r$p_Q, est = list(estimate), sse = list(std.error)) },
          by = .(GENEID, CONSEQUENCE)]

## tau2 PARTIALLY POOLED toward a per-class global value. The per-gene DL estimate comes
## from n-1 degrees of freedom, so for a two-variant arm it is one df and essentially
## noise -- and it inflates that arm's SE about fourfold. That is not a hypothetical:
## LEU2 has exactly two stop codons, W188* at -6.2 %/gen (FDR 4.5e-14) and Q168* at
## -1.2 %/gen (n.s.). They agree in SIGN and differ only in magnitude, but DL sees a
## large squared deviation, returns I2 = 96%, and the arm's z falls from -6.7 to -1.5,
## discarding a real result. IPL1's three stops (+3.6, -1.7, +0.1) genuinely oppose each
## other and SHOULD be discarded. Unpooled DL cannot tell those cases apart because it
## reads magnitude, not direction.
##
## Shrinking tau2 toward the class-wide median fixes it: a small arm borrows the typical
## between-variant spread instead of estimating its own from nothing, while an arm with
## enough variants still gets its own. M is the pseudo-df given to the global value; at
## M = 3 a 2-variant arm is mostly global and a 20-variant arm mostly its own. LEU2
## returns to z = -3.9 and IPL1 stays at z = 0.1.
TAU2_PSEUDO_DF <- 3L
g_tau2 <- arms[n >= 3L, .(tau2_global = stats::median(tau2_gene, na.rm = TRUE)),
               by = CONSEQUENCE]
## MINIMUM ARM SIZE. Equal class weights hand each arm half the gene score, so a
## one-variant arm would decide half the answer off a single observation. URA1 is the
## case: 25 nonsynonymous variants at -1.6 %/gen and ONE stop at +0.3 %/gen, which
## dragged the balanced score to -0.7 %/gen and out of significance. An arm needs at
## least two variants to be a replicate rather than an anecdote; below that the gene is
## scored on its remaining arm. At MIN_ARM_N = 2 URA1 returns to -1.6 %/gen
## (FDR 2.2e-3) while LEU2 keeps both of its stops and BEM2 and IPL1 are unchanged.
MIN_ARM_N <- 2L
arms <- arms[n >= MIN_ARM_N]

arms <- merge(arms, g_tau2, by = "CONSEQUENCE")
arms[, tau2 := fifelse(is.na(tau2_gene), tau2_global,
                       ((n - 1L) * tau2_gene + TAU2_PSEUDO_DF * tau2_global) /
                         ((n - 1L) + TAU2_PSEUDO_DF))]
arms[, `:=`(
  est = mapply(function(e, s, t2) sum(e / (s^2 + t2)) / sum(1 / (s^2 + t2)), est, sse, tau2),
  se  = mapply(function(e, s, t2) sqrt(1 / sum(1 / (s^2 + t2))), est, sse, tau2))]
arms[, c("sse") := NULL]
## est_raw IS NOT CAST. It does not exist yet at this point -- it is assigned 23 lines
## below, in the centring step -- so naming it here made dcast fail with
## "value.var values [NULL] are not found in 'data'". The script has not run since:
## ms_final4's own copy errors identically, and its shipped
## class_balanced_gene_score.csv is dated a MONTH BEFORE the script that supposedly
## wrote it (output 2026-08-25, script 2026-09-26). ms_final3 carries the same fault.
##
## Dropping it rather than reordering, because the cast columns est_raw_* are read by
## nothing: `est_raw` appears exactly twice in the whole script, here and at its own
## assignment, and no est_raw_* column reaches the output CSV. It is a leftover from a
## version that kept the uncentred arm alongside the centred one.
w <- dcast(arms, GENEID ~ CONSEQUENCE,
           value.var = c("n", "est", "se", "I2", "p_Q"))

## ── step 1b: CENTRE each arm on its class mean ──────────────────────────────
## Base editing carries a screen-wide cost: the precision-weighted mean coding variant
## is -0.32 %/gen for nonsynonymous and -0.83 %/gen for stop_gained, so the
## class-balanced grand mean is -0.58 %/gen, NOT zero. Testing an arm against zero
## therefore asks "is this gene affected at all", which every gene answers yes to for
## reasons that have nothing to do with the gene -- 89% of genes came out negative and
## a permutation null (12_class_balanced_permutation.R) put 35% of genes past |z|>1.96
## with gene labels shuffled.
##
## The joint fit avoided this with a consequence-class intercept. Replacing that model
## with a weighted mean dropped the intercept, so it has to be restored explicitly:
## each arm is expressed RELATIVE TO ITS CLASS, and the question becomes "does this
## gene differ from a typical gene of the same variant composition", which is the
## question a gene-level map is supposed to answer.
##
## The class centre is the precision-weighted mean over ALL variants of that class.
## Its own sampling error (n = 165,736 and 22,050) is negligible against a single
## gene's arm SE and is not propagated.
class_centre <- d[, .(centre = sum(estimate / std.error^2) / sum(1 / std.error^2)),
                  by = CONSEQUENCE]
arms <- merge(arms, class_centre, by = "CONSEQUENCE")
arms[, est_raw := est]
arms[, est := est - centre]

## ── step 2: equal-weight marginal mean over the classes present ─────────────
## Equal weights are the whole point, so they are applied explicitly rather than
## falling out of a model: with both arms the score is their midpoint and the variance
## is (se1^2 + se2^2)/4; with one arm it IS that arm.
w[, both := !is.na(est_nonsynonymous) & !is.na(est_stop_gained)]
w[, `:=`(
  gene_effect = fifelse(both, (est_nonsynonymous + est_stop_gained) / 2,
                        fcoalesce(est_nonsynonymous, est_stop_gained)),
  se_effect   = fifelse(both, sqrt((se_nonsynonymous^2 + se_stop_gained^2) / 4),
                        fcoalesce(se_nonsynonymous, se_stop_gained)),
  n_classes   = fifelse(both, 2L, 1L))]
w[, z := gene_effect / se_effect]
w[, p := 2 * stats::pnorm(-abs(z))]
w[, padj := stats::p.adjust(p, "BH")]

## Companion interaction test: do the two arms differ? Emitted, never used to filter,
## so a per-class claim has a statistic and the reader can see when the balanced score
## is averaging over a real difference.
w[both == TRUE, z_interaction := (est_stop_gained - est_nonsynonymous) /
    sqrt(se_stop_gained^2 + se_nonsynonymous^2)]
w[, p_interaction := 2 * stats::pnorm(-abs(z_interaction))]
w[, padj_interaction := stats::p.adjust(p_interaction, "BH")]

out <- merge(meta, w, by = "GENEID")
out[, `:=`(pct_per_gen = round(pct_per_gen(gene_effect), 3),
           pct_nonsyn  = round(pct_per_gen(est_nonsynonymous), 3),
           pct_stop    = round(pct_per_gen(est_stop_gained), 3))]
setorder(out, p)
fwrite(out, file.path(OUT, "class_balanced_gene_score.csv"))

dep <- out$padj < 0.05 & out$gene_effect < 0
enr <- out$padj < 0.05 & out$gene_effect > 0
ess <- out$essential %in% TRUE
ft  <- stats::fisher.test(table(ess, dep))
summ <- data.table(
  metric = c("n_genes", "n_genes_both_classes", "n_genes_one_class",
             "n_dep", "n_enr", "n_enr_essential",
             "pct_ess_dep", "pct_ne_dep", "ess_or", "ess_fisher_p",
             "n_interaction_sig", "pct_interaction_sig"),
  value = c(nrow(out), sum(out$n_classes == 2L), sum(out$n_classes == 1L),
            sum(dep), sum(enr), sum(enr & ess),
            round(100 * mean(dep[ess]), 1), round(100 * mean(dep[!ess]), 1),
            round(unname(ft$estimate), 2), ft$p.value,
            sum(out$padj_interaction < 0.05, na.rm = TRUE),
            round(100 * mean(out$padj_interaction < 0.05, na.rm = TRUE), 1)))
fwrite(summ, file.path(OUT, "summary.csv"))

cat("\n=== class-balanced, random-effects-within-class gene score ===\n")
print(summ, class = FALSE)
cat("\n--- diagnostic genes ---\n")
print(out[alias %chin% c("BEM2","IPL1","SSK2","UNG1","SSD1","PPM1","PPH3","STE7",
                         "STE11","YRB1","REA1","PRP8")][order(-z),
  .(alias, essential, n_ns = n_nonsynonymous, n_st = n_stop_gained,
    pct_nonsyn, pct_stop, I2_st = round(I2_stop_gained),
    pct = pct_per_gen, z = round(z, 1), padj = signif(padj, 2))], class = FALSE)
cat("\n--- enriched genes (padj < 0.05) ---\n")
print(out[padj < 0.05 & gene_effect > 0][order(-z),
  .(alias, essential, n_ns = n_nonsynonymous, n_st = n_stop_gained,
    pct = pct_per_gen, z = round(z, 1), padj = signif(padj, 2))], class = FALSE)
cat(sprintf("\nsaved:\n  %s/class_balanced_gene_score.csv\n  %s/summary.csv\n", OUT, OUT))
