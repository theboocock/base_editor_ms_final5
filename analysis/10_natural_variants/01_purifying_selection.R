## Manuscript Section: "Screen effects recapitulate purifying selection in
## natural populations."
##
## Purifying selection as PRESENT-vs-ABSENT: variants at screen-depleted
## positions are less likely to segregate in the ~3,000-strain panel.
## Per-class logistic (present * essential); beta = log-OR for being
## screen-depleted given the variant is present. beta < 0 = purifying
## selection. (mirrors talk slide_09.)
##
## Canonical threshold: raw FDR < 0.05, depletion direction.
##
## Inputs:  cbe_df (from 00_setup/load_data.R); yeastedit
## Outputs: results/10_natural_variants/01_purifying_selection/
##            present_vs_absent_betas.csv, natural_selection_numbers.csv

## Every REPORTED quantity here is on the one callset,
## dep_raw := FDR < 0.05 & estimate < 0.
##
## SENSITIVITY (`_cov`): each TEST is refit on the SAME measured outcome with the
## four editing nuisances entered as COVARIATE TERMS —
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts, yeastedit::attach_tiered_burden_z).
## No companion exists for the natural-variant COUNTS (no covariate analogue).
source("load_frozen.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})

OUT  <- ms_results("10_natural_variants", "01_purifying_selection")

## variant-level: one representative guide per focal edit (gEdit) via the
## effect-independent flag (see R/mark_variant_representative.R).
d <- as.data.table(cbe_df)[is_variant_rep == TRUE][!is.na(estimate) & !is.na(FDR)]

## PREMATURE STOPS ARE IN, 2026-10-12. They were filtered out here with no comment at
## all, which left this analysis covering three classes while the gradient analysis
## beside it covered four, for no stated reason.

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
COV_RHS <- .ec$rhs
class_label   <- c(stop_gained = "premature stop", nonsynonymous = "missense",
                   synonymous = "synonymous", noncoding = "noncoding")
n_isolates    <- round(max(d$AN, na.rm = TRUE) / 2)
## Screened variants segregating in the panel, in the REPORTED stratum. The prose leads
## with the single-focal-edit set, so it needs that set's own denominator: quoting the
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

## ── candidate causal natural-variant set ──────────────────────────────────
## segregating variants that are significantly depleted: candidate causal
## standing alleles with direct experimental evidence of a fitness cost
## (FDR < 0.05, depletion direction). Not restricted by edit multiplicity.
dc <- as.data.table(cbe_df)[is_variant_rep == TRUE]
causal <- dc[!is.na(MAF) & !is.na(FDR) & FDR < 0.05 & estimate < 0]
n_causal_focal <- sum(causal$bases.edited == 1, na.rm = TRUE)  # single-focal-edit subset
# enriched (beneficial) segregating variants -- the far rarer opposite tail
n_enriched     <- nrow(dc[!is.na(MAF) & !is.na(FDR) & FDR < 0.05 & estimate > 0])
# totals reporting both directions, for all sig and the single-focal-edit subset
sig_nat        <- dc[!is.na(MAF) & !is.na(FDR) & FDR < 0.05]
n_focal_sig    <- sum(sig_nat$bases.edited == 1, na.rm = TRUE)         # single-focal-edit total
n_enriched_focal <- sum(sig_nat$bases.edited == 1 & sig_nat$estimate > 0, na.rm = TRUE)
## (no covariate companion for a count)
fwrite(causal[, .(gUID, model_gene_id, CONSEQUENCE, estimate, FDR,
                  MAF, AC, essential)][order(FDR)],
       file.path(OUT, "candidate_causal_variants.csv"))
cat(sprintf("\ncandidate causal natural variants: %d\n", nrow(causal)))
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
g <- function(x) sprintf("%.3f", x)
nums <- data.table(
  metric = c("n_isolates", "n_in_population_focal",
             "n_causal_focal", "n_enriched",
             "n_focal_sig", "n_enriched_focal"),
  value = as.character(c(n_isolates, n_in_population_focal,
            n_causal_focal, n_enriched,
            n_focal_sig, n_enriched_focal)))
nums <- rbind(nums, data.table(
  ## present-vs-absent as ODDS RATIOS, measured and adjusted, so the
  ## bystander note can quote the pair the way it does for every other
  ## section. exp(beta) is the present_vs_absent_betas.csv fit.
  metric = c("miss_ess_or", "miss_ess_or_cov", "miss_ne_or", "miss_ne_or_cov"),
  value  = c(g(exp(rr("missense","Essential")$beta)),
             g(exp(rr("missense","Essential")$beta_cov)),
             g(exp(rr("missense","Non-essential")$beta)),
             g(exp(rr("missense","Non-essential")$beta_cov)))))
fwrite(nums, file.path(OUT, "natural_selection_numbers.csv"))
cat("\n== manuscript numbers ==\n"); print(nums)
cat(sprintf("\nsaved results to %s\n", OUT))
