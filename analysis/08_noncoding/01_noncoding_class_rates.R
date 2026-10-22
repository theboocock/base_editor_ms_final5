## Noncoding depletion rates by regulatory class.
##
## WHAT THIS PRODUCES, and it is all the manuscript reads from here:
##   - how often each noncoding class depletes, with the promoter as ONE class at
##     0-250 bp, pooled and split by essentiality
##   - essential versus non-essential within each class, as a Fisher OR with a P
##   - whether each class's depletion scales with editing activity (edrho)
##   - where in an intron the depleted variants sit, relative to the splice junction
##   - conservation at depleted against non-depleted sites, pooled and per class
##
## ONE PROMOTER CLASS, 0-250 bp. Every rate here, in the figures and in the text uses
## that window. The 0-100 / 100-250 distance split is not part of this paper's
## vocabulary and is not emitted anywhere.
##
## Canonical threshold: raw FDR < 0.05, depletion direction.
##
## ms_final4 note: HIT calls, depletion rates, counts and tests reported here are on
## the one callset, dep := FDR < 0.05 & estimate < 0
## (Bonferroni variant: bonf := bonferroni < 0.05 & estimate < 0).
##
## SENSITIVITY (`_cov`): each TEST is refit on the SAME measured outcome with the
## four editing nuisances entered as COVARIATE TERMS —
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts) plus two off-target indicators,
## assembled by ms_final4/_scaffolds/editing_covariates.R. The
## callset is held fixed, so only the genuine TESTS here get a companion: the
## essentiality contrast within each class, the phyloP depleted-vs-not contrast
## (pooled and per subclass), and the intron splice-consensus contrast. Since Fisher
## tables and Wilcoxon tests cannot take covariates, the companions are logistic Wald
## OR/P and are named for that (`OR_cov` / `wald_p_cov`).
##
## Quantities with NO covariate analogue, reported on their own: every plain RATE,
## COUNT and MEDIAN (a percentage cannot take a covariate), every AUROC (a rank
## statistic with no covariate form), and the edit-dependence correlation (edrho)
## plus the editing-activity AUROC, which are mechanistic tests of "does the effect
## scale with editing" and would be nulled by construction if editing activity were
## controlled for.
##
## Inputs:  cbe_df with raw estimate / FDR / bonferroni + the editing covariate
##          sources (forecast_be_score, bases.edited, c_at_*, *_count_outer)
## Outputs: results/08_noncoding/01_noncoding_class_rates/
##            depletion_by_subclass_pooled.csv, depletion_by_subclass_pooled_ess.csv,
##            essentiality_by_subclass_test.csv, edit_dependence_by_subclass.csv,
##            intron_splice_localization.csv, phylop_by_depletion.csv,
##            conservation_by_subclass.csv, numbers.csv
##          ms_final4/plots/08_noncoding/01_noncoding_class_rates/
##            noncoding_class_rates.{pdf,png}
source("load_frozen.R")

source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({library(data.table); library(qs2)})
## read the variant cache directly (only cbe_df is needed here); avoids the full
## load_data session build, which pulls in unrelated rguide loaders.
cbe_df <- data.table::copy(cbe_df)

OUT  <- ms_results("08_noncoding", "01_noncoding_class_rates")
ESS_COL <- c(Essential = "#FC8D62", `Non-essential` = "#66C2A5")

d <- as.data.table(cbe_df)[is_variant_rep == TRUE][CONSEQUENCE == "noncoding" & !is.na(estimate) & !is.na(FDR)]
d[, dep      := FDR < 0.05 & estimate < 0]              # reported (measured callset)
d[, bonf     := bonferroni < 0.05 & estimate < 0]       # reported Bonferroni (genome-wide)
d[, ess_lab := factor(ifelse(essential, "Essential", "Non-essential"),
                      levels = c("Essential", "Non-essential"))]
d[, abs_tss := ifelse(is.na(nearest_tss_signed_dist), Inf, abs(nearest_tss_signed_dist))]

## editing-nuisance covariate terms for the `_cov` sensitivity refits, plus a
## helper returning the Wald OR / CI / P for one binary or continuous predictor on
## the MEASURED depletion indicator with those covariates in the model.
.ec <- attach_editing_covariates(d); d <- .ec$d
COV     <- .ec$cov
COV_RHS <- .ec$rhs
NAW_COV <- list(OR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
wald_cov <- function(dat, predictor, y = "dep") {
  f <- tryCatch(glm(as.formula(sprintf("%s ~ %s + %s", y, predictor, COV_RHS)),
                    data = dat, family = binomial()), error = function(e) NULL)
  if (is.null(f)) return(NAW_COV)
  co <- summary(f)$coef
  nm <- grep(paste0("^", predictor), rownames(co), value = TRUE)[1]
  if (is.na(nm)) return(NAW_COV)
  b <- co[nm, "Estimate"]; s <- co[nm, "Std. Error"]
  list(OR = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), p = co[nm, "Pr(>|z|)"])
}

# edit-dependence helper (single-edit, depletion direction; rho<0 = tracks editing)
# the measured `estimate` only, and no covariate companion: controlling for editing
# activity would null this rho by construction (activity is the predictor here).
edrho <- function(x) {
  x <- x[bases.edited == 1 & !is.na(forecast_be_score) & estimate < 0]
  if (nrow(x) < 30) return(data.table(n = nrow(x), rho = NA_real_, lo = NA_real_,
                                      hi = NA_real_, p = NA_real_))
  ct <- suppressWarnings(cor.test(x$forecast_be_score, x$estimate, method = "spearman"))
  z <- atanh(unname(ct$estimate)); se <- 1 / sqrt(nrow(x) - 3)
  data.table(n = nrow(x), rho = unname(ct$estimate),
             lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se), p = ct$p.value)
}

# does a predictor separate depleted from non-depleted sites within a cell?
# AUROC > 0.5 => higher score (more editing activity, or more conserved) tracks
# depletion; AUROC ~ 0.5 => the predictor is blind to which sites deplete.
auroc_dep <- function(score, pos) {
  ok <- !is.na(score) & !is.na(pos); score <- score[ok]; pos <- as.logical(pos[ok])
  if (length(unique(pos)) < 2L || sum(pos) < 10L) return(NA_real_)
  r <- rank(score)
  (sum(r[pos]) - sum(pos) * (sum(pos) + 1) / 2) / (sum(pos) * sum(!pos))
}

res <- copy(d)

## ── depletion and edit-dependence across ALL noncoding classes ─────────────
## THE PROMOTER IS ONE CLASS, 0-250 bp, and everything beyond it is distal. The two
## 0-100 / 100-250 bands that noncoding_subset carries are pooled here and are not
## emitted: the text quotes one promoter rate, so shipping the bands only made it
## possible to quote a number against a window it was not measured on.
d[, nc_pooled := fifelse(noncoding_class == "upstream" & abs_tss <= 250, "promoter_0_250",
                 fifelse(noncoding_class == "upstream", "upstream_distal",
                         as.character(noncoding_subset)))]
dep_pooled <- d[, .(n = .N, n_dep = sum(dep), pct_dep = round(100 * mean(dep), 2)),
                by = nc_pooled][order(-pct_dep)]
fwrite(dep_pooled, file.path(OUT, "depletion_by_subclass_pooled.csv"))
cat("\n-- depletion by class, promoter pooled at 0-250 bp --\n")
print(dep_pooled, class = FALSE)

## The same pooled classes SPLIT BY ESSENTIALITY, so a pooled rate and its split come
## from one place and at the same classes. This emits the split at the classes the text
## actually lists, and the rows sum to dep_pooled by construction.
dep_pooled_ess <- d[, .(n = .N, n_dep = sum(dep), pct_dep = round(100 * mean(dep), 2)),
                    by = .(nc_pooled, ess_lab)][order(nc_pooled, ess_lab)]
## "all": every noncoding variant, split only by essentiality. The main text quotes this
## rather than the per-class split, so it is emitted rather than summed in the Rmd.
dep_pooled_ess <- rbind(
  d[, .(nc_pooled = "all", n = .N, n_dep = sum(dep),
        pct_dep = round(100 * mean(dep), 2)), by = ess_lab][, .(nc_pooled, ess_lab, n,
                                                                n_dep, pct_dep)],
  dep_pooled_ess)
if (sum(dep_pooled_ess[nc_pooled != "all"]$n) != sum(dep_pooled$n))
  stop("[01] essentiality split does not sum to the pooled class totals")
if (sum(dep_pooled_ess[nc_pooled == "all"]$n) != sum(dep_pooled$n))
  stop("[01] the 'all' rows do not sum to the noncoding total")
fwrite(dep_pooled_ess, file.path(OUT, "depletion_by_subclass_pooled_ess.csv"))
cat("\n-- the same, split by essentiality --\n")
print(dep_pooled_ess, class = FALSE)

## ESSENTIAL vs NON-ESSENTIAL WITHIN EACH POOLED CLASS, as a test rather than two
## percentages side by side. The coding paragraph states essentiality as a Fisher OR
## with a P, so the noncoding paragraph needs the same form or the two cannot be read
## against each other.
##
## BH ACROSS THE CLASSES TESTED, not raw: this is a scan over every pooled class the
## main text lists, so it is a family. The coding contrasts are corrected the same way.
##
## noncoding_gene has NO essential stratum (all 686 variants sit in non-essential loci),
## so it cannot be tested and is dropped rather than returned as NA -- a class with one
## arm is not a failed test, it is a different question.
ess_test <- rbindlist(lapply(setdiff(unique(dep_pooled_ess$nc_pooled), character(0)),
  function(cl) {
    s <- dep_pooled_ess[nc_pooled == cl]
    if (nrow(s) != 2L) return(NULL)                       # needs both arms
    e <- s[ess_lab == "Essential"]; ne <- s[ess_lab == "Non-essential"]
    ft <- fisher.test(matrix(c(e$n_dep, e$n - e$n_dep,
                               ne$n_dep, ne$n - ne$n_dep), nrow = 2))
    data.table(nc_pooled = cl,
               n_ess = e$n, dep_ess = e$n_dep, pct_ess = e$pct_dep,
               n_noness = ne$n, dep_noness = ne$n_dep, pct_noness = ne$pct_dep,
               OR = unname(ft$estimate), ci_lo = ft$conf.int[1], ci_hi = ft$conf.int[2],
               p = ft$p.value)
  }))
## the covariate companion, on the SAME rows, through the script's own wald_cov():
## essentiality as a predictor of depletion with the editing nuisances as terms, so
## this contrast carries the same sensitivity analysis as every other test here.
d[, is_ess := ess_lab == "Essential"]
for (cl in ess_test$nc_pooled) {
  w <- wald_cov(if (cl == "all") d else d[nc_pooled == cl], "is_ess")
  ess_test[nc_pooled == cl, `:=`(OR_cov = w$OR, wald_p_cov = w$p)]
}
ess_test[, `:=`(p_BH = p.adjust(p, "BH"), wald_p_cov_BH = p.adjust(wald_p_cov, "BH"))]
## ORDERED BY THE POOLED RATE, not by P. The main text lists the regions in descending
## pooled depletion and the coding section's essentiality paragraph lists the classes in
## the order its own preceding paragraph used; a table sorted by significance makes the
## prose and its source read in two different sequences for no reason. "all" leads,
## matching the sentence that opens on the whole noncoding set.
ess_test[, .rate := dep_pooled$pct_dep[match(nc_pooled, dep_pooled$nc_pooled)]]
ess_test[nc_pooled == "all", .rate := Inf]
setorder(ess_test, -.rate)
ess_test[, .rate := NULL]
fwrite(ess_test, file.path(OUT, "essentiality_by_subclass_test.csv"))
cat("\n-- essential vs non-essential WITHIN each pooled class (Fisher, BH) --\n")
print(ess_test, class = FALSE)

edep <- d[, edrho(.SD), by = .(noncoding_subset, ess_lab),
          .SDcols = c("bases.edited", "forecast_be_score", "estimate")][!is.na(rho)][order(rho)]
fwrite(edep, file.path(OUT, "edit_dependence_by_subclass.csv"))

## ── where in an intron the depleted variants sit ───────────────────────────
# Depletion spikes only where the edited base lands on the splice consensus (0-2 bp
# from the exon junction) and is at background across the rest of the guide's ~20 bp
# footprint, so it is the position of the edit that matters and not the presence of a
# guide across the junction.
it <- d[noncoding_subset == "intron" & !is.na(nearest_exon_dist)]
it[, exon_bin := cut(abs(nearest_exon_dist), c(-1, 2, 6, 20, Inf),
       labels = c("0-2\n(consensus)", "3-6", "7-20\n(footprint)", ">20\n(deep)"))]
intron_splice <- it[!is.na(exon_bin), .(
  n = .N, n_dep = sum(dep), pct_dep = round(100 * mean(dep), 1),
  med_phylop = round(median(phylop_score, na.rm = TRUE), 2)),
  by = exon_bin][order(exon_bin)]
fwrite(intron_splice, file.path(OUT, "intron_splice_localization.csv"))
it[, at_splice := abs(nearest_exon_dist) <= 2]
sft  <- fisher.test(table(it$at_splice, it$dep))        # reported
sftc <- wald_cov(it, "at_splice")                       # sensitivity (covariates in model)

## ── conservation at depleted against non-depleted sites ───────────────────
phylop <- res[!is.na(phylop_score),
              .(n = .N, median_phylop = round(median(phylop_score), 3)), by = dep]
fwrite(phylop, file.path(OUT, "phylop_by_depletion.csv"))
wp <- suppressWarnings(wilcox.test(phylop_score ~ dep, data = res)$p.value)  # reported
## sensitivity: the same "is phyloP higher at depleted sites?" question as a
## logistic on the same measured indicator with the editing nuisances as covariates
## (a Wilcoxon cannot take a covariate). Predictor standardized so it is per-SD.
res[, phylop_z := as.numeric(scale(phylop_score))]
wpc <- wald_cov(res[!is.na(phylop_z)], "phylop_z")

# conservation per class (depleted vs not) -- robust to class composition, and
# surfaces classes with NO conservation signal (weakest / most confound-prone).
## `p` (+ the medians) = reported Wilcoxon on the measured callset. `wald_p_cov` =
## the same question refit as a logistic on the same measured indicator with the
## editing nuisances as covariates (a Wilcoxon has no covariate form); the medians
## are descriptive and have no companion. NB neither P is a multiple-testing
## correction.
consv <- res[!is.na(phylop_score), .(
  n = .N, n_dep = sum(dep),
  phylop_dep    = round(median(phylop_score[dep]), 3),
  phylop_nondep = round(median(phylop_score[!dep]), 3),
  phastcons_dep = round(median(phastcons_score[dep], na.rm = TRUE), 3),
  p = tryCatch(suppressWarnings(wilcox.test(phylop_score ~ dep)$p.value),
               error = function(e) NA_real_),
  wald_p_cov = wald_cov(.SD, "phylop_z")$p),
  by = noncoding_subset,
  .SDcols = c("dep", "phylop_z", COV)][order(-phylop_dep)]
fwrite(consv, file.path(OUT, "conservation_by_subclass.csv"))
ci <- function(sub) consv[noncoding_subset == sub]

# named exemplar residual hits per class
res[, gene := fcoalesce(model_gene_id, GENEID, nearest_GENEID)]
res[, ali  := vapply(ALIAS, function(x) paste(unlist(x), collapse = "/"), character(1))]
## exemplars come from the REPORTED (measured, Bonferroni) callset, ranked by the
## measured effect size
top_genes <- function(cl) {
  g <- res[noncoding_subset == cl & bonf == TRUE][order(estimate)]
  paste(head(unique(g$ali[g$ali != "" & !is.na(g$ali)]), 3), collapse = ", ")
}

## ── single-source numbers for the manuscript prose ─────────────────────────
## THE nc_* KEYS WERE residual_* UNTIL 2026-10-12. "Residual" meant "what is left after
## excluding a window near the TSS", a step this script no longer takes: the counts are
## over every scored noncoding variant, so the old name described a subset that does
## not exist. nc_n is the one of them the text reads.
er <- function(sub, ess) edep[noncoding_subset == sub & ess_lab == ess]
nums <- data.table(
  metric = c("nc_n", "nc_dep_n", "nc_enr_n",
             "nc_bonf_n",
             "ed_3utr_rho", "ed_3utr_p", "ed_updist_rho", "ed_updist_p",
             "phylop_dep", "phylop_nondep", "phylop_p",
             "intron_phylop_dep", "intron_phylop_nondep", "intron_phylop_p",
             "intron_genes", "futr_genes",
             "intron_onconsensus_pct", "intron_elsewhere_pct", "intron_splice_or",
             "intron_splice_p", "intron_atsplice_frac",
             ## enrichment framing of the SAME 2x2: splice positions are a small share
             ## of intron variants but a large share of the depleted ones. Quoted where
             ## the claim is that depleted variants LOCALISE to splice signals, which is
             ## a statement about where the hits sit rather than about absolute risk.
             "intron_splice_share_all", "intron_splice_fold",
             "intron_consensus_phylop"),
  value = c(## enriched arm of the SAME callset: FDR < 0.05 with the opposite sign.
            ## Reported alongside the depleted count so the paragraph states both
            ## directions rather than implying the screen only detects costs.
            nrow(res), sum(res$dep),
            sum(res$FDR < 0.05 & res$estimate > 0, na.rm = TRUE),
            sum(res$bonf, na.rm = TRUE),
            sprintf("%.3f", er("three_prime_UTR", "Non-essential")$rho),
            format(er("three_prime_UTR", "Non-essential")$p, scientific = TRUE),
            sprintf("%.3f", er("upstream_distal", "Non-essential")$rho),
            format(er("upstream_distal", "Non-essential")$p, scientific = TRUE),
            sprintf("%.3f", phylop[dep == TRUE]$median_phylop),
            sprintf("%.3f", phylop[dep == FALSE]$median_phylop),
            format(wp, scientific = TRUE),
            sprintf("%.2f", ci("intron")$phylop_dep),
            sprintf("%.2f", ci("intron")$phylop_nondep),
            format(ci("intron")$p, scientific = TRUE),
            top_genes("intron"), top_genes("five_prime_UTR"),
            sprintf("%.0f", 100 * mean(it[at_splice == TRUE]$dep)),
            sprintf("%.1f", 100 * mean(it[at_splice == FALSE]$dep)),
            sprintf("%.1f", sft$estimate),
            format(sft$p.value, scientific = TRUE),
            sprintf("%.0f", 100 * sum(it[at_splice == TRUE]$dep) / sum(it$dep)),
            sprintf("%.1f", 100 * mean(it$at_splice)),
            sprintf("%.1f", (sum(it[at_splice == TRUE]$dep) / sum(it$dep)) /
                              mean(it$at_splice)),
            sprintf("%.1f", intron_splice[exon_bin == "0-2\n(consensus)"]$med_phylop)))

## ── sensitivity rows: the same TESTS refit on the SAME measured callset with the
## editing nuisances as covariate terms, appended as `<metric>_cov` rows so every
## existing metric key is untouched. Only the genuine tests qualify: the phyloP
## depleted-vs-not contrast (pooled and intron) and the intron splice-consensus
## contrast. Deliberately absent (no covariate analogue): every rate / count / median
## / fraction, every AUROC, and the edit-dependence rho's.
nums_cov <- data.table(
  metric = c("phylop_p_cov", "intron_phylop_p_cov",
             "intron_splice_or_cov", "intron_splice_p_cov"),
  value = c(format(wpc$p, scientific = TRUE),
            format(ci("intron")$wald_p_cov, scientific = TRUE),
            sprintf("%.1f", sftc$OR),
            format(sftc$p, scientific = TRUE)))
nums <- rbind(nums, nums_cov)
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("\n=== manuscript numbers (reported = measured callset; *_cov = editing covariates) ===\n")
print(nums)

## The two-panel figure that stood here is gone. analysis/ computes and figures/
## draws; it went only to plots/, which the manuscript never reads.
