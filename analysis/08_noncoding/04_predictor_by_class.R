## Per-noncoding-class associations for the allele-level sequence predictors.
##
## Motivation: a pooled OR (02_conservation_tfbs_adjusted.R) averages classes where
## a predictor applies with classes where it does not. Evo 2 is negative (more
## disruptive -> more depleted) in all four TRANSCRIBED classes (intron, RNA gene,
## 5' UTR, 3' UTR) and null in the two non-transcribed ones (upstream, downstream),
## so the pooled OR understates it where it works and invents it where it doesn't.
##
## Do NOT read the positive upstream Evo 2 coefficient as a reversal: it is 1.18
## raw (P = 0.01) but 1.10 with the editing covariates entered (P = 0.06), i.e. a
## non-significant wrong-signed estimate. Depletion-by-quintile is U-shaped in the
## flanking classes, so a linear OR there reports whichever tail is heavier.
## Magnitude |evo2_delta| does not rescue upstream either (1.06, P = 0.1).
##
## STRATIFICATION: this fits on the manuscript's own noncoding regions
## (noncoding_subset, the vocabulary 01_noncoding_class_rates quotes rates by), so the
## predictor table and the rate table are cut the same way. It previously pooled the
## whole upstream flank into one class and then re-split it in a separate promoter
## sub-region block under different labels, which meant two stratifications of the
## same variants in one script and neither matching the text.
##
## Camformer was dropped 2026-09-29. It is a promoter-expression CNN rather than a
## per-base constraint score, its |delta| correlates ~0.2 with bases.edited so part of
## what it ranked was editing load, and no prose ever cited it. Its specificity blocks
## went with it: both tested properties (effect stronger near essential genes, predicted
## decrease costlier than increase) already failed on interaction tests in promoter
## sequence.
##
## Callset: dep := FDR < 0.05 & estimate < 0 (the single ms_final4 callset).
## Universe: all noncoding variants, matching 01_noncoding_class_rates / 02_conservation
## (is_variant_rep; the proximal-promoter occupancy window is NO LONGER excluded -- see line 40).
## Each predictor is standardized within class, so ORs are per within-class SD and
## comparable down a column but not across columns.
## Output: results/08_noncoding/04_predictor_by_class/
source("load_frozen.R")

suppressPackageStartupMessages(library(data.table))
source("_scaffolds/editing_covariates.R")   # attach_editing_covariates
OUT <- ms_results("08_noncoding", "04_predictor_by_class")

d <- data.table::copy(cbe_df)[is_variant_rep == TRUE][CONSEQUENCE == "noncoding"]
d <- d[!is.na(estimate) & !is.na(FDR)]
d[, dep := as.integer(FDR < 0.05 & estimate < 0)]
d[, abs_tss := ifelse(is.na(nearest_tss_signed_dist), Inf, abs(nearest_tss_signed_dist))]
## Full noncoding set, including the 0-100 bp promoter-proximal band. That band used to be
## dropped here as a guide-occupancy precaution, which removed 5,764 upstream variants --
## the most-depleted ones (6.8% vs 3.3-4.6%) and the band where phyloP's promoter signal
## actually sits, so every upstream number was computed where the effect had been removed.
## The occupancy caveat is stated in the text instead of being enforced by a filter.
res <- copy(d)

.ec <- attach_editing_covariates(res); res <- .ec$d
COV_RHS <- .ec$rhs

PREDS <- c(`Evo 2`           = "evo2_delta_score",
           phyloP            = "phylop_score",
           phastCons         = "phastcons_score")
## THE PROMOTER IS POOLED AT 0-250, 2026-10-09, to match the rate paragraph. The text
## states promoter rates as "within 250 bp of a transcription start site" against
## "more than 250 bp", so splitting the same variants into 0-100 and 100-250 here made
## the two paragraphs of one section cut the promoter two different ways. AUROC cannot
## be pooled after the fact -- it is a rank statistic, not a rate -- so the pooling has
## to happen before the fit, which is why this is a vocabulary change and not an
## aggregation in the Rmd.
##
## WHAT IS LOST: the distance gradient inside the promoter, which is real and steep in
## essential genes (14.1% depleted at 0-100 bp against 5.9% at 100-250). It is still
## emitted by promoter_gradient.csv; it is simply not the cut this script's predictor
## claims are reported on.
##
## NOT AN OCCUPANCY PRECAUTION. The proximal band used to be treated as suspect on the
## CRISPRi argument (the editor complex sitting on a promoter represses transcription
## whether or not a base is edited). The carbon-source arm settles that directly and
## supersedes it: BE3 is GAL-driven, so in glucose the complex is not being made, and
## promoter 0-100 effects persist there (mean -0.420 %/gen in galactose, -0.258 in
## glucose, r = 0.27; 12_replication/02b by_class.csv). An occupancy effect would go to
## zero with the editor off. The pooling here is about matching the text's promoter
## vocabulary, nothing more.
res[, noncoding_subset := fifelse(
      noncoding_subset %chin% c("promoter_0_250", "promoter_0_100", "promoter_100_250"),
      "promoter_0_250", noncoding_subset)]

## The manuscript's regions. five_prime_UTR_intron (4 variants) cannot be fitted and
## drops out on the n >= 200 guard in .fit, which is how the text treats it too.
CLASSES <- c("promoter_0_250", "upstream_distal",
             "five_prime_UTR", "three_prime_UTR", "downstream",
             "intron", "noncoding_gene")

## PER-BASE PREDICTORS ONLY. phastCons is excluded because it is not a per-base
## measurement in the sense needed here: it is the posterior probability that a base sits
## inside a conserved ELEMENT, so a phylo-HMM smooths it across neighbouring bases and the
## score describes a region rather than the edited nucleotide.
## That leaves two: phyloP and Evo 2. GPN would be the obvious third -- tools/gpn/ is set
## up but has never produced a score table, so there is nothing to join.
AUC_DEL <- c(`Evo 2` = -1, phyloP = +1)

.fit <- function(cl, lab, pred) {
  s <- res[noncoding_subset == cl & !is.na(get(pred))]
  if (nrow(s) < 200L || sum(s$dep) < 15L) return(NULL)
  s[, x := as.numeric(scale(get(pred)))]
  co  <- summary(glm(dep ~ x, s, family = binomial()))$coef["x", ]
  cov <- summary(glm(as.formula(paste("dep ~ x +", COV_RHS)), s,
                     family = binomial()))$coef["x", ]
  data.table(noncoding_subset = cl, predictor = lab, n = nrow(s), n_dep = sum(s$dep),
             OR = exp(co[1]), OR_lo = exp(co[1] - 1.96 * co[2]),
             OR_hi = exp(co[1] + 1.96 * co[2]), p = co[4],
             OR_cov = exp(cov[1]), p_cov = cov[4])
}
tab <- rbindlist(lapply(CLASSES, function(cl)
  rbindlist(lapply(names(PREDS), function(lab) .fit(cl, lab, PREDS[[lab]])))))
tab[, p_BH := p.adjust(p, "BH"), by = predictor]
## BH on the covariate side as well, so the adjusted P is on the same scale as the raw
## one and a comparison between them is not a comparison of two conventions.
tab[, p_cov_BH := p.adjust(p_cov, "BH"), by = predictor]
fwrite(tab, file.path(OUT, "predictor_by_class.csv"))

cat("=== per-class predictor associations (OR per within-class SD) ===\n")
for (lab in names(PREDS)) {
  cat(sprintf("\n-- %s --\n", lab))
  print(tab[predictor == lab, .(noncoding_subset, n, n_dep,
                                OR = round(OR, 2), p = signif(p, 2),
                                OR_cov = round(OR_cov, 2), p_cov = signif(p_cov, 2))])
}

## ── phyloP vs Evo 2 head to head ────────────────────────────────────────────
## Both are DNA-level and both fire in the same two classes, so the question for the
## main text is whether the DNA language model adds anything a phylogenetic rate does
## not. Each is fitted alone and then both together in one model, per class: if Evo 2
## is only re-expressing conservation, its coefficient collapses when phyloP is present.
## Saturation is reported because phyloP is bounded in this build and ties cost a
## continuous predictor real discrimination.
.h2h <- function(cl) {
  s <- res[noncoding_subset == cl & !is.na(evo2_delta_score) & !is.na(phylop_score)]
  if (nrow(s) < 200L || sum(s$dep) < 15L) return(NULL)
  s[, `:=`(e = as.numeric(scale(evo2_delta_score)), p = as.numeric(scale(phylop_score)))]
  g <- function(fm, term) {
    m <- summary(glm(as.formula(fm), s, family = binomial()))$coef
    if (!term %in% rownames(m)) return(c(NA, NA))
    c(exp(m[term, 1]), m[term, 4])
  }
  ea <- g("dep ~ e", "e"); pa <- g("dep ~ p", "p")
  ej <- g("dep ~ e + p", "e"); pj <- g("dep ~ e + p", "p")
  data.table(noncoding_subset = cl, n = nrow(s), n_dep = sum(s$dep),
             evo2_alone_OR = ea[1], evo2_alone_p = ea[2],
             phylop_alone_OR = pa[1], phylop_alone_p = pa[2],
             evo2_joint_OR = ej[1], evo2_joint_p = ej[2],
             phylop_joint_OR = pj[1], phylop_joint_p = pj[2],
             r_evo2_phylop = cor(s$evo2_delta_score, s$phylop_score),
             phylop_pct_at_max = round(100 * mean(s$phylop_score >=
                                                  max(res$phylop_score, na.rm = TRUE) - 1e-9), 1))
}
h2h <- rbindlist(lapply(CLASSES, .h2h))
fwrite(h2h, file.path(OUT, "phylop_vs_evo2.csv"))
cat("\n-- phyloP vs Evo 2, alone and jointly (OR per within-class SD) --\n")
print(h2h[, .(noncoding_subset, n, n_dep,
              evo2 = sprintf("%.2f (P=%.1g)", evo2_alone_OR, evo2_alone_p),
              phylop = sprintf("%.2f (P=%.1g)", phylop_alone_OR, phylop_alone_p),
              evo2_adj = sprintf("%.2f (P=%.1g)", evo2_joint_OR, evo2_joint_p),
              phylop_adj = sprintf("%.2f (P=%.1g)", phylop_joint_OR, phylop_joint_p),
              r = round(r_evo2_phylop, 3), phylop_sat_pct = phylop_pct_at_max)],
      class = FALSE)

## ── AUROC per predictor x class, the main-text currency ─────────────────────
## Parallel to 07_coding_biology/04_predictor_auroc.R: DeLong CIs, scores oriented so
## higher = predicted more disruptive, so AUROC > 0.5 is the expected direction and 0.5 is
## the baseline (random ranking; it does not move with the depletion rate, which matters
## here because that rate runs from 3% to 9% across these classes).
## Orientation: Evo 2 is signed and more negative = more disruptive (del = -1); phyloP,
## phastCons are higher = more disruptive (del = +1).
.auc <- function(cl, lab) {
  pred <- PREDS[[lab]]
  s <- res[noncoding_subset == cl & !is.na(get(pred))]
  if (nrow(s) < 200L || sum(s$dep) < 15L) return(NULL)
  o  <- AUC_DEL[[lab]] * s[[pred]]
  r  <- pROC::roc(s$dep, o, quiet = TRUE, direction = "<")
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  ## Mann-Whitney U on the oriented score, split by the callset: AUROC = U/(n1*n0),
  ## so this IS the test of AUROC > 0.5. Reported rather than a logistic Wald P so
  ## the noncoding benchmark and the coding one (04_predictor_auroc.R) state the
  ## same statistic. One-sided: the question is whether it beats chance.
  w  <- suppressWarnings(stats::wilcox.test(o[s$dep == 1], o[s$dep == 0],
                                            alternative = "greater"))
  data.table(noncoding_subset = cl, predictor = lab, n = nrow(s), n_dep = sum(s$dep),
             auc = as.numeric(r$auc), auc_lo = ci[1], auc_hi = ci[3],
             p_mwu = w$p.value)
}
auc_tab <- rbindlist(lapply(CLASSES, function(cl)
  rbindlist(lapply(names(AUC_DEL), function(lab) .auc(cl, lab)))))
## an AUROC is "informative" only if its CI excludes the 0.5 baseline
auc_tab[, beats_chance := auc_lo > 0.5]
auc_tab[, p_mwu_BH := stats::p.adjust(p_mwu, "BH")]
setorder(auc_tab, predictor, -auc)
fwrite(auc_tab, file.path(OUT, "auroc_by_class.csv"))
cat("\n-- AUROC per predictor x class (DeLong 95% CI; baseline 0.5) --\n")
print(auc_tab[, .(predictor, noncoding_subset, n, n_dep, auc = round(auc, 3),
                  CI = sprintf("%.3f-%.3f", auc_lo, auc_hi),
                  p_mwu = signif(p_mwu_BH, 2), beats_chance)],
      class = FALSE)

## ── are the AUROCs actually distinguishable? ─────────────────────────────────
## phastCons leads in both transcribed classes (0.677 intron, 0.680 RNA genes) but the
## CIs overlap phyloP and Evo 2 heavily at n_dep = 50 and 60, so a ranking cannot be
## asserted from the point estimates. Paired DeLong on the same variants, phastCons as
## reference, plus two descriptive properties that bear on WHY a region-level score might
## win: n_distinct (rank resolution -- ties cost a rank statistic) and neighbour_r, the
## correlation between a variant's score and the mean score of other variants within
## 200 bp, which is high for an HMM element posterior and low for a site-local rate.
.paired <- function(cl) {
  s <- res[noncoding_subset == cl]
  cols <- c(phyloP = "phylop_score", `Evo 2` = "evo2_delta_score")
  s <- s[complete.cases(s[, ..cols])]
  if (nrow(s) < 200L || sum(s$dep) < 15L) return(NULL)
  rocs <- lapply(names(cols), function(lab)
    pROC::roc(s$dep, AUC_DEL[[lab]] * s[[cols[[lab]]]], quiet = TRUE, direction = "<"))
  names(rocs) <- names(cols)
  ## genomic position: cbe_df has no POS column, so parse it out of vcf_id
  ## (chr:pos:ref:alt, a list column -- take the first edited base)
  s[, .pos := as.integer(vapply(vcf_id, function(z) {
    u <- unlist(z)
    if (!length(u)) NA_character_ else strsplit(u[1], ":", fixed = TRUE)[[1]][2]
  }, character(1)))]
  nb <- function(v) {                       # local autocorrelation of the score
    k <- !is.na(s$.pos) & !is.na(s[[v]])
    if (sum(k) < 50L) return(NA_real_)
    o <- order(s$.pos[k]); x <- s[[v]][k][o]; p <- s$.pos[k][o]
    m <- vapply(seq_along(x), function(i) {
      j <- which(abs(p - p[i]) <= 200 & seq_along(p) != i)
      if (!length(j)) NA_real_ else mean(x[j])
    }, numeric(1))
    suppressWarnings(cor(x, m, use = "complete.obs"))
  }
  rbindlist(lapply(setdiff(names(cols), "phyloP"), function(lab) {
    tt <- pROC::roc.test(rocs$phyloP, rocs[[lab]], method = "delong", paired = TRUE)
    data.table(noncoding_subset = cl, reference = "phyloP", predictor = lab,
               n = nrow(s), n_dep = sum(s$dep),
               auc_phylop = as.numeric(rocs$phyloP$auc),
               auc_other = as.numeric(rocs[[lab]]$auc),
               delta_auc = as.numeric(rocs$phyloP$auc) - as.numeric(rocs[[lab]]$auc),
               p_delong = tt$p.value,
               n_distinct_phylop = uniqueN(s$phylop_score),
               n_distinct_other = uniqueN(s[[cols[[lab]]]]),
               neighbour_r_phylop = round(nb("phylop_score"), 3),
               neighbour_r_other = round(nb(cols[[lab]]), 3))
  }))
}
pt <- rbindlist(lapply(c("intron", "noncoding_gene", "five_prime_UTR",
                         "three_prime_UTR", "upstream", "downstream"), .paired))
fwrite(pt, file.path(OUT, "auroc_paired_tests.csv"))
cat("\n-- paired DeLong: phyloP vs Evo 2, same variants --\n")
print(pt[, .(noncoding_subset, predictor, n_dep, auc_phylop = round(auc_phylop, 3),
             auc_other = round(auc_other, 3), delta = round(delta_auc, 3),
             p = signif(p_delong, 3), nd_phylop = n_distinct_phylop,
             nd_oth = n_distinct_other, nbr_phylop = neighbour_r_phylop,
             nbr_oth = neighbour_r_other)], class = FALSE)

## ── rates for the main text: most-disruptive quartile vs the rest ───────────
## The main text reports percentages, not odds ratios, matching the ESM1b coding
## claim (top quartile versus remaining variants, Fisher's exact). Raw callset, no
## covariates -- the adjusted continuous fits above are the note's job.
## Evo 2 is signed and more negative = more disruptive, so its top quartile is the
## LOWER tail.
.quart <- function(cl, pred, lower_tail) {
  s <- res[noncoding_subset == cl & !is.na(get(pred))]
  if (nrow(s) < 200L || sum(s$dep) < 15L) return(NULL)
  cut <- quantile(s[[pred]], if (lower_tail) 0.25 else 0.75, na.rm = TRUE)
  s[, top := if (lower_tail) get(pred) <= cut else get(pred) >= cut]
  ft <- fisher.test(table(factor(s$top, c(TRUE, FALSE)),
                          factor(s$dep == 1, c(TRUE, FALSE))))
  data.table(noncoding_subset = cl, predictor = pred, n = nrow(s),
             pct_top  = 100 * mean(s[top  == TRUE]$dep),
             pct_rest = 100 * mean(s[top  == FALSE]$dep),
             fisher_p = ft$p.value)
}
qr <- rbindlist(
  lapply(c("intron", "noncoding_gene", "five_prime_UTR", "three_prime_UTR"),
         .quart, pred = "evo2_delta_score", lower_tail = TRUE))
fwrite(qr, file.path(OUT, "quartile_rates.csv"))
cat("\n-- most-disruptive quartile vs rest (raw callset) --\n"); print(qr)

## ── why Evo 2 works where it works ──────────────────────────────────────────
## Its effect size tracks how constrained the class is, and the mechanism is
## visible in the score's dynamic range: Evo 2 varies ~4x less in promoter
## sequence than in introns, so it has almost nothing to discriminate on there.
## This is the reason the paragraph assigns Evo 2 to transcribed sequence.
cons <- res[, .(n = .N,
                mean_phylop    = mean(phylop_score,    na.rm = TRUE),
                mean_phastcons = mean(phastcons_score, na.rm = TRUE),
                sd_evo2        = sd(evo2_delta_score,  na.rm = TRUE)),
            by = noncoding_subset][order(-mean_phastcons)]
fwrite(cons, file.path(OUT, "class_constraint.csv"))
cat("\n-- constraint and Evo 2 dynamic range by class --\n"); print(cons)

gv <- function(cl, lab, col) tab[noncoding_subset == cl & predictor == lab][[col]]
## Evo 2 holds in all four TRANSCRIBED classes; quote the weakest of the four.
TRANSCRIBED <- c("intron", "noncoding_gene", "five_prime_UTR", "three_prime_UTR")
.tx <- tab[predictor == "Evo 2" & noncoding_subset %in% TRANSCRIBED]
nums <- rbindlist(c(
  ## quartile rates the main text quotes, one block per class
  lapply(seq_len(nrow(qr)), function(i) data.table(
    metric = paste0("q_", qr$noncoding_subset[i], c("_top", "_rest", "_p")),
    value  = c(sprintf("%.1f", qr$pct_top[i]), sprintf("%.1f", qr$pct_rest[i]),
               format(qr$fisher_p[i], scientific = TRUE)))),
  lapply(c("intron", "noncoding_gene", "five_prime_UTR", "three_prime_UTR"), function(cl)
    data.table(metric = paste0("evo2_", cl, c("_or", "_p", "_p_cov", "_n")),
               value  = c(sprintf("%.2f", gv(cl, "Evo 2", "OR")),
                          format(gv(cl, "Evo 2", "p"), scientific = TRUE),
                          format(gv(cl, "Evo 2", "p_cov"), scientific = TRUE),
                          gv(cl, "Evo 2", "n")))),
  list(data.table(
    metric = c("evo2_tx_or_min", "evo2_tx_or_max", "evo2_tx_p_max",
               "evo2_tx_p_cov_max", "evo2_tx_k"),
    value  = c(sprintf("%.2f", min(.tx$OR)), sprintf("%.2f", max(.tx$OR)),
               format(max(.tx$p), scientific = TRUE),
               format(max(.tx$p_cov), scientific = TRUE), nrow(.tx))))))
fwrite(nums, file.path(OUT, "numbers.csv"))
cat(sprintf("\nsaved: %s/\n", OUT))
