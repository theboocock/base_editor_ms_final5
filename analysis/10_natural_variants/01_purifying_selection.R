## Manuscript Section: "Screen effects recapitulate purifying selection in
## natural populations."
##
## Two results:
##   1. Purifying selection as PRESENT-vs-ABSENT: variants at screen-depleted
##      positions are less likely to segregate in the ~3,000-strain panel.
##      Per-class logistic (present * essential); beta = log-OR for being
##      screen-depleted given the variant is present. beta < 0 = purifying
##      selection. (mirrors talk slide_09.)
##   2. The signal is present/absent, NOT frequency: among natural missense,
##      MAF does not track screen effect (Spearman ~0), and even sequence
##      predictors (ESM1b/SIFT) track MAF only weakly -- the panel is rare-
##      variant-dominated with little dynamic range.
##
## Canonical threshold: raw FDR < 0.05, depletion direction.
##
## Inputs:  cbe_df (from 00_setup/load_data.R); R/fit_joint_logistic.R
## Outputs: results/10_natural_variants/01_purifying_selection/
##            present_vs_absent_betas.csv, maf_vs_effect_missense.csv,
##            predictor_vs_maf.csv, natural_selection_numbers.csv
##          ms_final4/plots/10_natural_variants/01_purifying_selection/
##            purifying_selection.{pdf,png}

## Every REPORTED quantity here is on the one callset,
## dep_raw := FDR < 0.05 & estimate < 0, and MAF correlations use `estimate`.
##
## SENSITIVITY (`_cov`): each TEST is refit on the SAME measured outcome with the
## four editing nuisances entered as COVARIATE TERMS —
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts, .attach_tiered_burden_z). Because a
## correlation and a Wilcoxon cannot take covariates, their companions are a LINEAR
## MODEL of the measured `estimate` and a logistic Wald respectively, named for
## what they are. No companion exists where there is no covariate analogue: the
## present/absent depletion RATES and the natural-variant COUNTS.
source("load_frozen.R")
source("_scaffolds/gene_score.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})

OUT  <- ms_results("10_natural_variants", "01_purifying_selection")
ESS_COL <- c(Essential = "#FC8D62", `Non-essential` = "#66C2A5")

## variant-level: one representative guide per focal edit (gEdit) via the
## effect-independent flag (see R/mark_variant_representative.R).
d <- as.data.table(cbe_df)[is_variant_rep == TRUE][!is.na(estimate) & !is.na(FDR)]

## PREMATURE STOPS ARE IN, 2026-10-12. They were filtered out here with no comment at
## all, which left this analysis covering three classes while the gradient analysis
## beside it covered four, for no stated reason.
##
## THE ESSENTIAL CELL IS THIN AND THE FIGURE SAYS SO. This test conditions on a variant
## SEGREGATING and then asks how often the screen depletes it, so its power is set by
## how many of a class nature carries, and for stops in essential genes that is 21. The
## denominators are drawn on the panel precisely so that cell reads as a small sample
## rather than as a null. The rarity is not a defect in the measurement, it is the
## selection this section is about: a stop in an essential gene is close to lethal, so
## almost none survive to be sampled.
.ptc_present <- d[CONSEQUENCE == "stop_gained" & bases.edited == 1 & !is.na(MAF)]
n_ptc_present_ess <- .ptc_present[essential %in% TRUE, .N]
n_ptc_present_ne  <- .ptc_present[!(essential %in% TRUE), .N]

d <- d[CONSEQUENCE %in% c("stop_gained", "nonsynonymous", "synonymous", "noncoding")]
d[, dep_raw := FDR < 0.05 & estimate < 0]   # reported
d[, present  := !is.na(MAF)]

## REPORTED STRATUM = single-focal-edit variants (bases.edited == 1).
##
## `present` is defined by the focal edit carrying a panel MAF, so on multi-base
## guides it is true whenever ONE of the edited bases matches a segregating SNP
## while the co-edited bases do not: the screen then measured a haplotype nature
## never carried and we label it "present" (the CNS1 failure mode). That makes
## `present` mechanically correlated with how many bases a guide edits -- more
## edited bases, more chances one of them matches -- and edit burden independently
## raises depletion. The two together bias the present-vs-absent contrast upward,
## toward and past the null:
##
##   essential missense   all guides  OR 0.75 (P 1e-09)   be==1  OR 0.48 (P 9e-12)
##   non-ess.  missense   all guides  OR 0.99 (P 0.73 )   be==1  OR 0.74 (P 8e-07)
##   non-ess.  noncoding  all guides  OR 1.21 (P 3e-04)   be==1  OR 0.94 (P 0.47 )
##
## The all-guides non-essential missense null and the REVERSED noncoding result
## (present depleted MORE often than absent, the opposite of purifying selection)
## are both artefacts of that confound: conditioning on bases.edited + off-window
## burden collapses the noncoding OR from 1.21 to 1.02. Restricting to single-base
## edits fixes the EXPOSURE rather than adjusting the outcome, which is the right
## repair when the confound is in how the exposure is defined.
##
## Mean bases.edited, present vs absent: essential missense 1.88 vs 1.46;
## noncoding 1.65 vs 1.34 (49% vs 70% single-base).
##
## all_guides is retained as the sensitivity stratum. Prose reads single_focal_edit.
d[, focal := bases.edited == 1 & !is.na(bases.edited)]
STRATA <- c(single_focal_edit = TRUE, all_guides = FALSE)  # TRUE = require focal
## editing-nuisance covariate terms for the `_cov` sensitivity refits
.ec <- attach_editing_covariates(d); d <- .ec$d
COV     <- .ec$cov
COV_RHS <- .ec$rhs
class_label   <- c(stop_gained = "premature stop", nonsynonymous = "missense",
                   synonymous = "synonymous", noncoding = "noncoding")
n_isolates    <- round(max(d$AN, na.rm = TRUE) / 2)
n_in_population <- sum(d$present)   # screened variants segregating in the panel
## The same count restricted to the REPORTED stratum. The prose leads with the
## single-focal-edit set, so it needs that set's own denominator: quoting the
## single-focal significant count against the all-guides denominator would understate
## the rate roughly twofold.
n_in_population_focal <- sum(d$present & d$focal)

## ── 1. present-vs-absent purifying selection (per class x essentiality) ─────
beta_by_essential <- function(fit) {
  co <- summary(fit)$coef; V <- vcov(fit); it <- "present:essentialTRUE"
  ne <- data.table(essential_lab = "Non-essential",
                   beta = co["present", "Estimate"], se = co["present", "Std. Error"])
  es <- if (it %in% rownames(co))
    data.table(essential_lab = "Essential",
               beta = co["present", "Estimate"] + co[it, "Estimate"],
               se   = sqrt(V["present", "present"] + V[it, it] + 2 * V["present", it]))
  else NULL
  rbind(ne, es)
}
## The SAME contrast ignoring essentiality, as a third stratum beside the two. Not a
## sum of the other two: it is its own fit, so a class whose two strata point the same
## way gains the power of both, which is the cell to read when a stratum is thin.
beta_pooled <- function(fit) {
  co <- summary(fit)$coef
  data.table(essential_lab = "All", beta = co["present", "Estimate"],
             se = co["present", "Std. Error"])
}
res <- rbindlist(lapply(names(STRATA), function(st) rbindlist(lapply(names(class_label), function(cls) {
  dd <- copy(d[CONSEQUENCE == cls]); if (STRATA[[st]]) dd <- dd[focal == TRUE]
  dd[, present := as.integer(present)]
  ## PRIMARY: plain logistic on the measured callset. SENSITIVITY: the identical
  ## model on the SAME measured callset with the editing nuisances added as
  ## covariate terms, carried alongside as beta_cov / se_cov / z_cov / p_cov.
  r <- rbind(
    beta_pooled(glm(dep_raw ~ present, data = dd, family = binomial())),
    beta_by_essential(glm(dep_raw ~ present * essential, data = dd, family = binomial())))
  a <- rbind(
    beta_pooled(glm(as.formula(paste("dep_raw ~ present +", COV_RHS)),
                    data = dd, family = binomial())),
    beta_by_essential(glm(as.formula(paste("dep_raw ~ present * essential +", COV_RHS)),
                          data = dd, family = binomial())))
  setnames(a, c("beta", "se"), c("beta_cov", "se_cov"))
  cbind(data.table(stratum = st, class = class_label[cls]),
        merge(r, a, by = "essential_lab", sort = FALSE))
}))))
res[, `:=`(z = beta / se, lo = beta - 1.96 * se, hi = beta + 1.96 * se)]
res[, p := 2 * pnorm(-abs(z))]
res[, `:=`(z_cov = beta_cov / se_cov, p_cov = 2 * pnorm(-abs(beta_cov / se_cov)))]
res[, class := factor(class, levels = c("premature stop", "missense", "noncoding",
                                        "synonymous"))]
res[, essential_lab := factor(essential_lab, levels = c("All", "Essential",
                                                        "Non-essential"))]

## BENJAMINI-HOCHBERG ACROSS THE FAMILY, which is the six class x essentiality cells
## WITHIN a stratum. Six tests are asked of the same question -- does the screen's
## depletion rate differ between the variants nature carries and the ones it does not --
## and four of them exist to be null, so the raw P on any one of them is not the thing to
## report. Adjusted within stratum, not across: single_focal_edit is the reported arm and
## all_guides is a documented sensitivity, so pooling them would let a stratum nobody
## quotes move the numbers that are quoted.
##
## EIGHT STRATIFIED CELLS AND FOUR POOLED ONES, corrected as two families rather than
## one. The pooled cell for a class is a refit of the same rows the two stratified cells
## use, so putting all twelve in one family would correct each class's evidence against
## a restatement of itself and inflate every q for nothing. Within each family the tests
## are distinct.
res[, .pooled := essential_lab == "All"]
res[, q := p.adjust(p, method = "BH"), by = .(stratum, .pooled)]
res[, q_cov := p.adjust(p_cov, method = "BH"), by = .(stratum, .pooled)]
res[, .pooled := NULL]
fwrite(res, file.path(OUT, "present_vs_absent_betas.csv"))
cat("\n== present-vs-absent log-OR for screen depletion ==\n"); print(res)

## Interpretable companion: the depletion RATE (percent) among variants present
## in the panel vs absent, per class x essentiality. Purifying selection =
## present (naturally segregating) variants are depleted LESS often than absent
## ones. This is the percentage form the manuscript prose reports (measured
## callset; a rate has no covariate companion — the inferential statement is the
## logistic above).
## n_dep_present / n_dep_absent are emitted beside the rates so a reader of this table,
## and the panel drawn from it, has the numerator. The panel used to reconstruct it by
## multiplying the rounded percentage back out against the denominator.
## `by` is a CHARACTER VECTOR, not a .() call: .() is parsed in the data.table's own
## frame, so passing it as a function argument fails with "could not find function .".
.cells <- function(x, bycols) {
  r <- x[, .(dep_present   = round(100 * mean(dep_raw[present]), 1),
             dep_absent    = round(100 * mean(dep_raw[!present]), 1),
             n_dep_present = sum(dep_raw & present),
             n_dep_absent  = sum(dep_raw & !present),
             n_present     = sum(present),
             n_absent      = sum(!present)), by = bycols]
  setnames(r, ".cls", "class")
  if (".ess" %in% names(r)) setnames(r, ".ess", "essential_lab")
  r[]
}
pct_pa <- rbindlist(lapply(names(STRATA), function(st) {
  dd <- copy(if (STRATA[[st]]) d[focal == TRUE] else d)
  dd[, .cls := unname(class_label[CONSEQUENCE])]
  dd[, .ess := ifelse(essential %in% TRUE, "Essential", "Non-essential")]
  rbind(cbind(stratum = st, .cells(dd, ".cls")[, essential_lab := "All"][]),
        cbind(stratum = st, .cells(dd, c(".cls", ".ess"))),
        use.names = TRUE)
}))
fwrite(pct_pa, file.path(OUT, "present_absent_rates.csv"))
cat("\n== present-vs-absent depletion RATE (%) ==\n"); print(pct_pa)

## ── 2. MAF does not track screen effect (missense) ─────────────────────────
m <- d[CONSEQUENCE == "nonsynonymous" & !is.na(MAF)]
sp <- function(x, y) { ok <- !is.na(x) & !is.na(y)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  data.table(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok)) }
## rho / p = Spearman of the measured effect vs MAF (reported). SENSITIVITY: a
## correlation has no covariate form, so the companion is a LINEAR MODEL of the
## measured `estimate` on MAF plus the editing covariates; partial_r_cov is the
## partial correlation implied by that t.
lm_cov <- function(dd) {
  ok <- !is.na(dd$estimate) & !is.na(dd$MAF)
  if (sum(ok) < 30) return(data.table(lm_beta_cov = NA_real_, partial_r_cov = NA_real_,
                                      p_lm_cov = NA_real_))
  f <- stats::lm(as.formula(paste("estimate ~ MAF +", COV_RHS)), data = dd[ok])
  co <- summary(f)$coef["MAF", ]
  data.table(lm_beta_cov = co[1],
             partial_r_cov = co[3] / sqrt(co[3]^2 + stats::df.residual(f)),
             p_lm_cov = co[4])
}
maf_tab <- rbind(
  cbind(stratum = "all",       sp(m$estimate, m$MAF),                     lm_cov(m)),
  cbind(stratum = "essential", sp(m[essential == TRUE]$estimate,  m[essential == TRUE]$MAF),
                               lm_cov(m[essential == TRUE])),
  cbind(stratum = "non-ess",   sp(m[essential == FALSE]$estimate, m[essential == FALSE]$MAF),
                               lm_cov(m[essential == FALSE])))
fwrite(maf_tab, file.path(OUT, "maf_vs_effect_missense.csv"))

maf_wilcox <- suppressWarnings(wilcox.test(MAF ~ dep_raw, data = m)$p.value)
## SENSITIVITY for the same "does MAF differ between depleted and not" question:
## a logistic on the SAME measured indicator with MAF and the editing covariates.
m[, maf_z := as.numeric(scale(MAF))]
maf_wald_cov <- summary(glm(as.formula(paste("dep_raw ~ maf_z +", COV_RHS)),
                            data = m, family = binomial()))$coef["maf_z", ]
maf_spectrum <- m[, .(median_MAF = round(median(MAF), 4),
                      pct_singleton = round(100 * mean(AC == 1), 1)),
                  by = .(depleted = dep_raw)]
fwrite(maf_spectrum, file.path(OUT, "maf_spectrum_missense.csv"))

## predictor-vs-MAF benchmark: does ANY deleteriousness measure track MAF here?
## All on the reported effect; the covariate form of the screen-effect row is the lm
## in maf_vs_effect_missense.csv above.
pv <- data.table(
  predictor = c("screen effect", "ESM1b", "SIFT"),
  col = c("estimate", "esm1b_score_min", "sift_score"))
pv <- pv[col %in% names(m)]
pvr <- rbindlist(lapply(seq_len(nrow(pv)), function(i) cbind(pv[i, .(predictor)], sp(m[[pv$col[i]]], m$MAF))))
fwrite(pvr, file.path(OUT, "predictor_vs_maf.csv"))
cat("\n== predictor vs MAF (natural missense) ==\n"); print(pvr)

## ── candidate causal natural-variant set ──────────────────────────────────
## segregating variants that are significantly depleted: candidate causal
## standing alleles with direct experimental evidence of a fitness cost
## (FDR < 0.05, depletion direction). Not restricted by edit multiplicity.
dc <- as.data.table(cbe_df)[is_variant_rep == TRUE]
causal <- dc[!is.na(MAF) & !is.na(FDR) & FDR < 0.05 & estimate < 0]
n_causal       <- nrow(causal)                                 # full scale (depleted)
n_causal_focal <- sum(causal$bases.edited == 1, na.rm = TRUE)  # single-focal-edit subset
n_causal_bonf  <- n_causal   # Bonferroni tier retired under FDR-everywhere; kept = FDR count
# enriched (beneficial) segregating variants -- the far rarer opposite tail
n_enriched     <- nrow(dc[!is.na(MAF) & !is.na(FDR) & FDR < 0.05 & estimate > 0])
# totals reporting both directions, for all sig and the single-focal-edit subset
sig_nat        <- dc[!is.na(MAF) & !is.na(FDR) & FDR < 0.05]
n_sig_total    <- nrow(sig_nat)                                        # depleted + enriched
n_focal_sig    <- sum(sig_nat$bases.edited == 1, na.rm = TRUE)         # single-focal-edit total
n_enriched_focal <- sum(sig_nat$bases.edited == 1 & sig_nat$estimate > 0, na.rm = TRUE)
## (no covariate companion for a count)
fwrite(causal[, .(gUID, model_gene_id, CONSEQUENCE, estimate, FDR,
                  MAF, AC, essential)][order(FDR)],
       file.path(OUT, "candidate_causal_variants.csv"))
cat(sprintf("\ncandidate causal natural variants: %d (%d Bonferroni)\n", n_causal, n_causal_bonf))
cat("by class:\n"); print(table(causal$CONSEQUENCE))

## ── the set the prose counts, shipped as a supplementary table ─────────────
## NOT candidate_causal_variants.csv above. That file is the all-guides stratum and
## depleted only; the sentence counts the single-focal-edit stratum in BOTH directions
## (n_focal_sig = n_causal_focal depleted + n_enriched_focal enriched), so a reader
## sent to the file above would find neither the count nor the enriched variants.
##
## ONE EDITED BASE MEANS ONE CHANGED CODON, which is what makes the residue columns
## safe here. Elsewhere in this tree REFAA/VARAA are concatenations across a multi-codon
## span and PROTEINLOC is a range, so pairing them positionally mislabels the variant;
## restricted to bases.edited == 1 each list holds a single element and the pairing is
## exact.
.g1 <- function(x) { x <- unlist(x); if (!length(x)) NA else x[1] }
sig_focal <- sig_nat[bases.edited == 1]
sig_focal[, aa_pos := vapply(PROTEINLOC,
                             function(x) suppressWarnings(as.integer(.g1(x))), integer(1))]
## HOMOZYGOTE COUNT, from the population call set rather than from AC. AC counts alleles
## and this panel is not all haploid, so a variant at AC 40 carried only as heterozygotes
## and one carried by 20 homozygous isolates are the same number there and different
## facts.
## FROM THE FROZEN TABLE, not from 08_clean_edit_validation_targets.R. That script
## shelled out to bcftools against the 26 GB population VCF to dump
## zygosity_all_population.tsv; freeze/05 now does that dump once, restricted to the
## variants the screen can reach, and its own header says "after this runs, nothing here
## needs it". 08 and 09_candidate_summary are gone from this tree -- every other table
## they wrote was read by nothing.
##
## AC_Hom, NOT the frozen n_hom. The frozen table carries both: AC_Hom counts ALLELES in
## homozygotes and n_hom halves it to an ISOLATE count. This block has always used the
## allele count, so it keeps doing so and the published numbers do not move.
zk <- unique(data.table::copy(population_zygosity), by = "vcf_id")[
        , .(vcf_id, n_het = AC_Het, n_hom = AC_Hom)]
## vcf_id is a LIST column upstream (one element per edited base); bases.edited == 1 here,
## so taking the first element is the whole of it and makes the column joinable.
sig_focal[, vcf_id := vapply(vcf_id, function(x) as.character(x)[1], character(1))]
sig_focal <- merge(sig_focal, zk, by = "vcf_id", all.x = TRUE)

## THE SUBCLASS THE MANUSCRIPT USES. cbe_df splits the promoter at 100 bp; the noncoding
## section states one promoter class, 0-250 bp (08_noncoding/02_noncoding_rates_and_loci.R
## pools them for the same reason), so a table printing promoter_0_100 beside the text's
## "within 250 bp" names a class the reader has not been given.
sig_focal[, nc_class := fifelse(noncoding_subset %chin% c("promoter_0_250", "promoter_0_100", "promoter_100_250"),
                                "promoter_0_250", as.character(noncoding_subset))]

## NO RESIDUE CHANGE FOR A SYNONYMOUS VARIANT. REFAA and VARAA are equal there by
## definition, so printing "L to L" states the definition rather than the variant. The
## codon position is kept: it locates the edit in the protein, which is still a fact
## about the row.
sig_focal[CONSEQUENCE == "synonymous", `:=`(REFAA_out = NA_character_,
                                            VARAA_out = NA_character_)]
sig_focal[CONSEQUENCE != "synonymous", `:=`(REFAA_out = as.character(REFAA),
                                            VARAA_out = as.character(VARAA))]

fwrite(sig_focal[, .(ALIAS, model_gene_id, vcf_id, CONSEQUENCE,
                     REFAA = REFAA_out, aa_pos, VARAA = VARAA_out,
                     noncoding_subset = nc_class, esm1b_score_min,
                     estimate, std.error, FDR, MAF, AC, n_het, n_hom,
                     essential)][order(FDR)],
       file.path(OUT, "significant_natural_variants.csv"))
cat(sprintf("significant single-focal-edit natural variants: %d (%d depleted, %d enriched)\n",
            nrow(sig_focal), sum(sig_focal$estimate < 0), sum(sig_focal$estimate > 0)))

## ── single-source numbers for prose ────────────────────────────────────────
## Accessors default to the REPORTED stratum (single-focal-edit); pass
## st = "all_guides" for the sensitivity value.
rr <- function(cl, ess, st = "single_focal_edit")
  res[stratum == st & class == cl & essential_lab == ess]
other_absz <- max(abs(res[stratum == "single_focal_edit" &
                          class %in% c("synonymous", "noncoding")]$z))
g <- function(x) sprintf("%.3f", x)
nums <- data.table(
  metric = c("n_isolates", "n_in_population", "n_in_population_focal",
             "miss_ess_beta", "miss_ess_z", "miss_ne_beta", "miss_ne_z", "other_max_absz",
             "maf_rho_all", "maf_p_all", "maf_rho_ess",
             "maf_wilcox_p", "median_maf", "pct_singleton",
             "esm1b_maf_rho", "sift_maf_rho",
             "n_causal", "n_causal_focal", "n_causal_bonf", "n_enriched",
             "n_sig_total", "n_focal_sig", "n_enriched_focal"),
  value = c(n_isolates, n_in_population, n_in_population_focal,
            g(rr("missense","Essential")$beta), sprintf("%.1f", rr("missense","Essential")$z),
            g(rr("missense","Non-essential")$beta), sprintf("%.1f", rr("missense","Non-essential")$z),
            sprintf("%.1f", other_absz),
            g(maf_tab[stratum=="all"]$rho), format(maf_tab[stratum=="all"]$p, scientific = FALSE, digits = 2),
            g(maf_tab[stratum=="essential"]$rho),
            format(maf_wilcox, scientific = FALSE, digits = 2),
            sprintf("%.3f", maf_spectrum[1]$median_MAF),
            sprintf("%.0f", mean(maf_spectrum$pct_singleton)),
            g(pvr[predictor=="ESM1b"]$rho), g(pvr[predictor=="SIFT"]$rho),
            n_causal, n_causal_focal, n_causal_bonf, n_enriched,
            n_sig_total, n_focal_sig, n_enriched_focal))
## interpretable present-vs-absent depletion RATES (%) + P, for the prose
pa <- function(cl, ess, st = "single_focal_edit")
  pct_pa[stratum == st & class == cl & essential_lab == ess]
pp <- function(x) format(x, scientific = TRUE, digits = 2)
## ALL THREE classes get explicit rows. Previously only missense was surfaced and
## synonymous + noncoding were collapsed into the single `other_max_absz`, which is
## why the reversed all-guides noncoding result (present depleted MORE often than
## absent, the opposite of purifying selection) never reached review: the one number
## the summary kept was the artefact, and no accessor in the Rmd read it.
## `_n_present` is emitted alongside each rate because the denominators are what decide
## whether a cell carries any inference, and a percentage on its own hides them.
PFX  <- c(`premature stop` = "ptc", missense = "miss", synonymous = "syn",
          noncoding = "nc")
ESSX <- c(All = "all", Essential = "ess", `Non-essential` = "ne")
nums <- rbind(nums, rbindlist(lapply(names(PFX), function(cl)
  rbindlist(lapply(names(ESSX), function(ess) data.table(
    metric = paste0(PFX[[cl]], "_", ESSX[[ess]],
                    c("_dep_present", "_dep_absent", "_n_present", "_p", "_q")),
    value  = c(sprintf("%.1f", pa(cl, ess)$dep_present),
               sprintf("%.1f", pa(cl, ess)$dep_absent),
               as.character(pa(cl, ess)$n_present),
               pp(rr(cl, ess)$p),
               pp(rr(cl, ess)$q))))))))
## The premature-stop counts the prose quotes as the reason that class is not in the
## test above. No rate, no P and no q: there is no fit for stops, by design, and
## emitting a rate beside these counts would invite one to be quoted.
nums <- rbind(nums, data.table(
  metric = c("ptc_present_ess", "ptc_present_ne", "ptc_present_total"),
  value  = as.character(c(n_ptc_present_ess, n_ptc_present_ne,
                          n_ptc_present_ess + n_ptc_present_ne))))
## SENSITIVITY rows (`_cov`): the same TESTS on the same measured callset with the
## editing nuisances as covariate terms. Reported prose reads the un-suffixed rows.
## No `_cov` row exists for the rates or the counts (no covariate analogue).
## ALL-GUIDES sensitivity: the same rates and tests without the single-focal-edit
## restriction. These are the numbers the section reported before 2026-08-04; they
## are retained so the effect of the restriction is auditable, and are NOT quoted.
nums <- rbind(nums, data.table(
  metric = c("miss_ess_dep_present_allguides", "miss_ess_dep_absent_allguides",
             "miss_ess_p_allguides", "miss_ne_dep_present_allguides",
             "miss_ne_dep_absent_allguides", "miss_ne_p_allguides"),
  value  = c(sprintf("%.1f", pa("missense","Essential","all_guides")$dep_present),
             sprintf("%.1f", pa("missense","Essential","all_guides")$dep_absent),
             pp(rr("missense","Essential","all_guides")$p),
             sprintf("%.1f", pa("missense","Non-essential","all_guides")$dep_present),
             sprintf("%.1f", pa("missense","Non-essential","all_guides")$dep_absent),
             pp(rr("missense","Non-essential","all_guides")$p))))
nums <- rbind(nums, data.table(
  metric = c("miss_ess_p_cov", "miss_ne_p_cov",
             ## present-vs-absent as ODDS RATIOS, measured and adjusted, so the
             ## bystander note can quote the pair the way it does for every other
             ## section. The prose reports these as rates; exp(beta) is the same fit.
             "miss_ess_or", "miss_ess_or_cov", "miss_ne_or", "miss_ne_or_cov",
             ## the four null strata, adjusted: the main text collapses them into one
             ## "all P > 0.05" clause, so the note needs each one to show it survives.
             "syn_ess_p_cov", "syn_ne_p_cov", "nc_ess_p_cov", "nc_ne_p_cov",
             "maf_partial_r_cov", "maf_lm_p_cov", "maf_wald_p_cov"),
  value  = c(pp(rr("missense","Essential")$p_cov),
             pp(rr("missense","Non-essential")$p_cov),
             g(exp(rr("missense","Essential")$beta)),
             g(exp(rr("missense","Essential")$beta_cov)),
             g(exp(rr("missense","Non-essential")$beta)),
             g(exp(rr("missense","Non-essential")$beta_cov)),
             pp(rr("synonymous","Essential")$p_cov),
             pp(rr("synonymous","Non-essential")$p_cov),
             pp(rr("noncoding","Essential")$p_cov),
             pp(rr("noncoding","Non-essential")$p_cov),
             g(maf_tab[stratum=="all"]$partial_r_cov),
             format(maf_tab[stratum=="all"]$p_lm_cov, scientific = FALSE, digits = 2),
             format(maf_wald_cov[4], scientific = FALSE, digits = 2))))
fwrite(nums, file.path(OUT, "natural_selection_numbers.csv"))
cat("\n== manuscript numbers ==\n"); print(nums)
cat(sprintf("\nsaved results to %s\n", OUT))
