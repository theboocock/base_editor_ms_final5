## Noncoding depletion by regulatory subclass.
## The REPORTED rate (`pct`) and the REPORTED subclass test are on the one callset,
## depleted_raw := FDR < 0.05 & estimate < 0. The reported subclass effect is a PLAIN
## drop-one LRT net of essentiality.
##
## SENSITIVITY (`_cov`): the SAME drop-one LRT on the SAME outcome with the three
## editing nuisances entered as COVARIATE TERMS —
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts, .attach_tiered_burden_z), carried in
## BOTH arms so the test stays a clean drop-one test of subclass net of editing.
## The rate itself has no covariate companion (a percentage has no covariate form).
##
## Regulatory subclasses only (functional RNAs are scored at the locus level in
## 02_noncoding_rates_and_loci.R).
## Output: results/08_noncoding/03_subclass_rate_adjustment/
##         ms_final4/figures_final/supplementary/figS_noncoding_subclass.png

## NOT source("analysis/00_setup/load_data.R"). This script reads cbe_df.qs directly,
## four times, and calls nothing the session loader provides -- ms_results()/ms_plots()
## come from output_paths.R, pct_per_gen() from units.R, attach_editing_covariates() from
## editing_covariates.R, and lrt_one() is defined below. Sourcing the loader restored (or
## rebuilt) the entire session cache to reach a table it then read from disk anyway.
source("load_frozen.R")
source("_scaffolds/units.R")  # HOURS_PER_GENERATION, pct_per_gen()
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({ library(data.table) })
OUT_R <- ms_results("08_noncoding", "03_subclass_rate_adjustment")

## THE PROMOTER IS ONE CLASS, 0-250 bp, 2026-10-09, for the reason given in
## 02_noncoding_rates_and_loci.R: the essentiality sentence quotes "promoters 10.9%
## versus 5.0%", and four promoter bars (14.1 / 5.9 essential, 5.4 / 4.4 non-essential)
## show neither of those numbers. promoter_gradient.csv keeps the distance split.
REG <- c("promoter_0_250", "five_prime_UTR", "intron",
         "three_prime_UTR", "downstream", "upstream_distal")
POOL_PROMOTER <- c("promoter_0_250", "promoter_0_100", "promoter_100_250")
lab <- c(promoter_0_250 = "promoter ≤250 bp",
         upstream_distal = "upstream distal", five_prime_UTR = "5′ UTR",
         three_prime_UTR = "3′ UTR", intron = "intron", downstream = "downstream")

## read the variant cache directly so a run_all session cannot hand this script a
## modified cbe_df global.
d <- data.table::copy(cbe_df)[is_variant_rep == TRUE &
       CONSEQUENCE == "noncoding" & !is.na(essential)]
## pool the two promoter bands BEFORE the REG filter, so the universe is unchanged and
## only the cut moves -- filtering on REG first would drop both bands as unrecognised
d[, noncoding_subset := fifelse(noncoding_subset %chin% POOL_PROMOTER,
                                "promoter_0_250", noncoding_subset)]
d <- d[noncoding_subset %in% REG]
d[, depleted_raw := as.integer(FDR < 0.05 & estimate < 0)]   # reported
d[, ess := as.integer(essential %in% TRUE)]

## editing-nuisance covariate terms for the `_cov` sensitivity LRT
.ec <- attach_editing_covariates(d); d <- .ec$d
COV_RHS <- .ec$rhs

## % depleted per subclass × essentiality on the MEASURED callset (reported)
res <- d[, .(n = .N, n_dep = sum(depleted_raw),
             pct = round(100 * mean(depleted_raw), 2)),
         by = .(noncoding_subset, essential)]
## EXACT BINOMIAL (Clopper-Pearson), not a normal approximation: several subclasses are
## small and sit near zero, where a symmetric interval runs below zero and would draw a
## whisker into negative variants. Same choice, and the same reason, as the ADE1 panel.
res[, c("lo", "hi") := {
  ci <- mapply(function(x, nn) binom.test(x, nn)$conf.int, n_dep, n)
  .(100 * ci[1, ], 100 * ci[2, ])
}]
res[, label := lab[noncoding_subset]]
res[, ess_lab := factor(ifelse(essential, "Essential", "Non-essential"),
                        levels = c("Essential", "Non-essential"))]
ord <- res[essential == TRUE][order(-pct), label]
res[, label := factor(label, levels = rev(ord))]
setorder(res, ess_lab, -pct)
fwrite(res[, .(subclass = noncoding_subset, essential, label, n, n_dep, pct,
               lo = round(lo, 2), hi = round(hi, 2))],
       file.path(OUT_R, "subclass_adjusted_rates.csv"))
cat("=== noncoding subclass % depleted (measured callset), by essentiality ===\n")
print(res[, .(label, ess_lab, n, pct)])

## ---- each noncoding class against NONSYNONYMOUS in the same essentiality stratum ----
## The rates above say which classes deplete most; they do not say whether any of them
## reaches the rate of a variant that changes the protein. That is the comparison the
## noncoding section is really making, and it needs the coding reference measured on the
## SAME callset and the SAME per-variant filter, which is why the reference is recomputed
## here from the cache rather than read from a table another script wrote.
##
## WITHIN STRATUM, NEVER ACROSS. An essential promoter compared against non-essential
## missense would confound the two things the panel separates. Each class is therefore
## tested against missense of its own essentiality.
##
## BH ACROSS ALL TWELVE CELLS (six classes x two strata), one family: it is one question
## asked twelve times, and four of the twelve are expected to sit below the reference.
.ref <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & CONSEQUENCE == "nonsynonymous" & !is.na(essential) &
  !is.na(estimate) & !is.na(FDR)]
.ref[, depleted_raw := as.integer(FDR < 0.05 & estimate < 0)]
refc <- .ref[, .(ref_n = .N, ref_dep = sum(depleted_raw)), by = .(essential)]

## COVARIATE COMPANION, Wald form. The reported statistic is Fisher's exact, which
## cannot take covariates, so the companion is the one the Methods prescribes for that
## case: the same outcome on the same contrast plus the editing block, read by its Wald
## test. It matters more here than for most of these companions, because promoters and
## coding sequence differ systematically in cytosine density -- the two arms of this
## contrast differ in editing burden by construction, which is precisely what the block
## absorbs.
##
## COVARIATES ARE ATTACHED TO THE STACKED ROWS, not inherited from either arm. The
## standardisation and the zero-variance drop must be computed on the rows actually
## fitted; reusing `d`'s COV_RHS would standardise the noncoding arm against itself and
## leave the coding arm on a different scale.
.vs_cov <- function(cls, e) {
  a <- d[noncoding_subset == cls & ess == e]
  b <- .ref[essential %in% (e == 1L)]
  keep <- intersect(names(a), names(b))
  st <- rbind(a[, ..keep], b[, ..keep])
  st[, is_class := rep(c(1L, 0L), c(nrow(a), nrow(b)))]
  ec <- attach_editing_covariates(st)
  f  <- glm(stats::as.formula(paste("depleted_raw ~ is_class +", ec$rhs)),
            ec$d, family = binomial())
  co <- summary(f)$coefficients
  if (!"is_class" %in% rownames(co)) return(list(or = NA_real_, p = NA_real_))
  list(or = exp(co["is_class", "Estimate"]), p = co["is_class", "Pr(>|z|)"])
}

vsm <- rbindlist(lapply(seq_len(nrow(res)), function(i) {
  r  <- res[i]; rf <- refc[essential == r$essential]
  ft <- fisher.test(matrix(c(r$n_dep, r$n - r$n_dep,
                             rf$ref_dep, rf$ref_n - rf$ref_dep), nrow = 2))
  cv <- .vs_cov(r$noncoding_subset, as.integer(isTRUE(r$essential)))
  data.table(subclass = r$noncoding_subset, label = as.character(r$label),
             essential = r$essential, n = r$n, n_dep = r$n_dep, pct = r$pct,
             ref_n = rf$ref_n, ref_dep = rf$ref_dep,
             ref_pct = round(100 * rf$ref_dep / rf$ref_n, 2),
             or = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2],
             p = ft$p.value, or_cov = cv$or, wald_p_cov = cv$p)
}))
vsm[, q := p.adjust(p, "BH")]
## BH over the same twelve cells for the companion, so reported and adjusted are
## corrected over identical families and can be read side by side.
vsm[, wald_q_cov := p.adjust(wald_p_cov, "BH")]
setorder(vsm, -essential, -or)
fwrite(vsm[, .(subclass, label, essential, n, n_dep, pct, ref_n, ref_dep, ref_pct,
               or = round(or, 3), lo = round(lo, 3), hi = round(hi, 3), p, q,
               or_cov = round(or_cov, 3), wald_p_cov, wald_q_cov)],
       file.path(OUT_R, "subclass_vs_nonsynonymous.csv"))
cat("\n=== noncoding class vs nonsynonymous, within essentiality stratum ===\n")
print(vsm[, .(label, essential, pct, ref_pct, or = round(or, 2),
              ci = sprintf("%.2f-%.2f", lo, hi), q = signif(q, 2))])

## ── Variants inside noncoding RNA genes ─────────────────────────────────────
## REG above lists only categories defined RELATIVE TO A PROTEIN-CODING GENE, so
## variants inside RNA genes (tRNA, snoRNA, snRNA, ncRNA) fall outside every
## subclass and were absent from the table. They are reported here as their own
## row so the noncoding section can state their variant-level rate; the
## locus-level treatment of these genes is separate
## (10_natural_variants/03_noncoding_gene_scores.R).
##
## NOT split by essentiality, deliberately. `essential` is a host-gene annotation
## and an RNA locus has no host gene, so all of these rows carry the FALSE
## default rather than a measured value — RPR1 (RNase P) is essential yet sits in
## that group. Splitting would report a default as a finding.
rg <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & CONSEQUENCE == "noncoding" &
  noncoding_subset == "noncoding_gene" & !is.na(estimate) & !is.na(FDR)]
rg[, depleted_raw := as.integer(FDR < 0.05 & estimate < 0)]
reg_pool <- d[, .(n = .N, n_dep = sum(depleted_raw))]         # the REG categories
rg_ft <- fisher.test(matrix(c(sum(rg$depleted_raw), nrow(rg) - sum(rg$depleted_raw),
                              reg_pool$n_dep, reg_pool$n - reg_pool$n_dep), nrow = 2))
rna <- data.table(n = nrow(rg), n_loci = uniqueN(rg$model_gene_id),
                  n_dep = sum(rg$depleted_raw),
                  pct = round(100 * mean(rg$depleted_raw), 2),
                  pct_regulatory = round(100 * reg_pool$n_dep / reg_pool$n, 2),
                  or_vs_regulatory = round(unname(rg_ft$estimate), 2),
                  fisher_p = rg_ft$p.value)
fwrite(rna, file.path(OUT_R, "rna_gene_rate.csv"))
cat("\n=== variants in noncoding RNA genes (essentiality undefined) ===\n"); print(rna)

## ── within RNA genes: are the depleted variants the conserved ones? ─────────
## Essentiality cannot be used to split RNA genes. The `essential` flag comes from the
## ORF deletion collection, so it is FALSE for all 686 RNA-gene variants -- including
## RPR1, NME1 and SCR1, which are essential. Splitting on it would compare against an
## empty class. phyloP is measured per base for these loci and is the available axis.
## Reported two ways: the mean shift (uses all the data, no cut) and the top-quartile
## contrast (the rate currency the rest of the section uses).
rgp <- rg[!is.na(phylop_score)]
rq  <- quantile(rgp$phylop_score, 0.75)
rgp[, top_cons := phylop_score >= rq]
cons_ft <- fisher.test(table(factor(rgp$top_cons, c(TRUE, FALSE)),
                             factor(rgp$depleted_raw == 1, c(TRUE, FALSE))))
## conf.int gives the Hodges-Lehmann shift, which is the reported form: it is cut-free and
## carries a CI, unlike the quartile contrast. MEANS ARE NOT USED here -- phyloP in RNA
## genes has a long conserved tail (mean 5.4 vs 3.2 for depleted vs not, but medians only
## 1.8 vs 1.5), so a difference in means overstates the typical shift about two-fold.
cons_w  <- suppressWarnings(wilcox.test(rgp[depleted_raw == 1]$phylop_score,
                                        rgp[depleted_raw == 0]$phylop_score,
                                        conf.int = TRUE))
## Conservation against effect MAGNITUDE, on every variant and independent of the callset:
## a different claim from "which variants were called", so it does not restate the AUROC.
## Pearson is the reported form (size_r); Spearman is kept alongside because phyloP has a
## long conserved tail, so the two can differ and the rank version is the robustness check.
## r is scale-invariant, so correlating |estimate| and |%/gen| gives the same coefficient.
cons_pe <- suppressWarnings(cor.test(rgp$phylop_score, abs(rgp$estimate)))
cons_sp <- suppressWarnings(cor.test(rgp$phylop_score, abs(rgp$estimate),
                                     method = "spearman"))
rna_cons <- data.table(
  n = nrow(rgp), n_dep = sum(rgp$depleted_raw),
  phylop_cut_q75      = round(unname(rq), 3),
  n_top               = rgp[top_cons == TRUE, .N],
  dep_top             = rgp[top_cons == TRUE, sum(depleted_raw)],
  pct_top             = round(100 * rgp[top_cons == TRUE, mean(depleted_raw)], 2),
  n_rest              = rgp[top_cons == FALSE, .N],
  dep_rest            = rgp[top_cons == FALSE, sum(depleted_raw)],
  pct_rest            = round(100 * rgp[top_cons == FALSE, mean(depleted_raw)], 2),
  or                  = round(unname(cons_ft$estimate), 2),
  fisher_p            = cons_ft$p.value,
  mean_phylop_dep     = round(rgp[depleted_raw == 1, mean(phylop_score)], 2),
  mean_phylop_nondep  = round(rgp[depleted_raw == 0, mean(phylop_score)], 2),
  median_phylop_dep    = round(rgp[depleted_raw == 1, median(phylop_score)], 2),
  median_phylop_nondep = round(rgp[depleted_raw == 0, median(phylop_score)], 2),
  hl_shift            = round(unname(cons_w$estimate), 2),
  hl_lo               = round(cons_w$conf.int[1], 2),
  hl_hi               = round(cons_w$conf.int[2], 2),
  mwu_p               = cons_w$p.value,
  size_r              = round(unname(cons_pe$estimate), 3),
  size_r_lo           = round(cons_pe$conf.int[1], 3),
  size_r_hi           = round(cons_pe$conf.int[2], 3),
  size_r_p            = cons_pe$p.value,
  size_rho            = round(unname(cons_sp$estimate), 3),
  size_p              = cons_sp$p.value)
fwrite(rna_cons, file.path(OUT_R, "rna_gene_conservation.csv"))
cat("\n=== within RNA genes: depleted vs conservation ===\n"); print(rna_cons)

## ── tRNA copy number, VARIANT level ─────────────────────────────────────────
## Why the RNA-gene rate is as high as it is, in the same currency as the rest of the
## section. Only tRNAs carry a copy number, so the redundancy contrast is testable
## within that class: a uniquely encoded tRNA has no paralogous locus to buffer
## disruption, a member of a multicopy family does. Variant level throughout -- the
## locus-level version of this contrast lives in
## 10_natural_variants/03_noncoding_gene_scores.R and is NOT what the prose quotes.
.rt <- fread(file.path(ms_results("10_natural_variants", "03_noncoding_gene_scores"),
                       "noncoding_gene_scores.csv"),
             select = c("model_gene_id", "rtype", "genomic_copies"))
rgt <- merge(rg, .rt, by = "model_gene_id", all.x = TRUE)[rtype == "tRNA" &
                                                          !is.na(genomic_copies)]
rgt[, single := genomic_copies == 1L]
trv_ft <- fisher.test(table(factor(rgt$single, c(TRUE, FALSE)),
                            factor(rgt$depleted_raw == 1L, c(TRUE, FALSE))))
trv <- data.table(
  n_single      = rgt[single %in% TRUE, .N],
  dep_single    = rgt[single %in% TRUE & depleted_raw == 1L, .N],
  pct_single    = round(100 * mean(rgt[single %in% TRUE]$depleted_raw), 1),
  n_multi       = rgt[single %in% FALSE, .N],
  dep_multi     = rgt[single %in% FALSE & depleted_raw == 1L, .N],
  pct_multi     = round(100 * mean(rgt[single %in% FALSE]$depleted_raw), 1),
  or            = round(unname(trv_ft$estimate), 1),
  fisher_p      = trv_ft$p.value)
fwrite(trv, file.path(OUT_R, "trna_copy_number_variant.csv"))
cat("\n=== tRNA variants: single-copy vs redundant multicopy (variant level) ===\n")
print(trv, class = FALSE)

## ── named single-variant examples ───────────────────────────────────────────
## VARIANT level, one row per variant, effect and FDR from the same row. These are
## individual edits, so they are NOT taken from the locus table's best_var_effect:
## that script aggregates variants into a locus score, and quoting one of its
## columns beside a single-variant claim mixes the two units. The RNA name comes
## from the GFF, which is an annotation rather than an aggregate.
suppressPackageStartupMessages({ library(rtracklayer) })
## The SGD reference, vendored by freeze/02 into data/external/.
GFF  <- ms_external("sgd_R64-5-1_20240529", "saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz")
feat <- { g <- import.gff3(GFF)
          g[g$type %in% c("snoRNA","snoRNA_gene","snRNA","snRNA_gene","tRNA",
                          "tRNA_gene","ncRNA","ncRNA_gene","telomerase_RNA",
                          "telomerase_RNA_gene","rRNA","rRNA_gene")] }
ids <- as.character(feat$ID); nm <- as.character(feat$Name)
gn  <- if (!is.null(feat$gene)) as.character(feat$gene) else rep(NA_character_, length(feat))
lut <- unique(data.table(mgid = c(ids, nm, gn),
                         rtype = rep(sub("_gene$", "", as.character(feat$type)), 3),
                         name  = rep(ifelse(!is.na(gn), gn, ifelse(!is.na(nm), nm, ids)), 3)
                         )[!is.na(mgid)], by = "mgid")
## ── does the RNA locus overlap a protein-coding CDS? ────────────────────────
## A variant inside an antisense lncRNA that spans a coding gene is annotated to the
## lncRNA, because the RNA feature is what it falls inside. Two of the strongest examples
## here are exactly that: YNCB0008W is the GAL10-ncRNA (antisense to GAL10, overlapping
## GAL1) and YNCP0002W is the GAL4 lncRNA. Under galactose selection their depletion is
## most parsimoniously the GAL gene or its promoter being hit, not the lncRNA, so the flag
## is carried per locus and these are excluded from the figure.
.ovl <- local({
  ## CDS from the SAME GFF import, not a TxDb: this script has no txdb object, and using
  ## one would risk a different coordinate source than `feat`.
  cdsg <- { g <- import.gff3(GFF); g[g$type == "CDS"] }
  ## ignore.strand IS THE POINT: these lncRNAs are ANTISENSE to their coding gene, so a
  ## strand-aware overlap (the GRanges default) misses exactly the cases being screened
  ## for. YNCP0002W (+) vs GAL4 (-) overlap in coordinates and not in strand; with the
  ## default it came back clean.
  hit  <- GenomicRanges::countOverlaps(feat, cdsg, ignore.strand = TRUE) > 0
  ## key on the SAME three attributes as `lut` (ID, Name, gene). Keying on only two left
  ## YNCP0002W unmatched, and the NA-to-FALSE fill below then reported the GAL4 lncRNA as
  ## not overlapping a CDS -- a missing match presenting as a negative result.
  unique(data.table(mgid = c(ids, nm, gn), overlaps_cds = rep(hit, 3))[!is.na(mgid)],
         by = "mgid")
})
lut <- merge(lut, .ovl, by = "mgid", all.x = TRUE)
if (anyNA(lut$overlaps_cds))
  stop(sprintf("[03] %d RNA loci have no CDS-overlap determination: %s",
               sum(is.na(lut$overlaps_cds)),
               paste(head(lut[is.na(overlaps_cds), mgid], 5), collapse = ", ")))

ex <- merge(rg[depleted_raw == 1], lut, by.x = "model_gene_id", by.y = "mgid", all.x = TRUE)
## z is carried so the prose can report the statistic behind the FDR: the callset's
## test is a two-sided z on estimate/std.error, and `statistic` IS that z (verified
## equal to estimate/std.error on cbe_df). Without it the Rmd can only name the test.
ex <- ex[order(estimate), .(rna = name, rtype, overlaps_cds,
                            pct_gen = round(-pct_per_gen(estimate), 1),
                            z = round(statistic, 1),
                            FDR = FDR, bases_edited = bases.edited)]
fwrite(ex, file.path(OUT_R, "rna_gene_top_variants.csv"))

## Moved below `ex` on 2026-09-22: the threshold is now derived from the named RNA
## variants in `ex`, so this block must run after that table is built.
## ── reference scale: depleted premature stops in essential genes ────────────
## The RNA-gene paragraph claims its largest single-variant effects exceed nearly all
## depleted PTCs in essential genes, which is the strongest coding class there is. That
## needs the PTC distribution itself, not just its rate, so it is emitted here beside
## the RNA effects it is compared against.
ptc <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & CONSEQUENCE == "stop_gained" & essential %in% TRUE &
  !is.na(estimate) & !is.na(FDR) & FDR < 0.05 & estimate < 0]
## "exceeded nearly all" is a tail claim and a median cannot carry it, so the threshold
## is the SMALLEST of the three RNA variants the text names, derived from the same table
## the text quotes rather than typed in. It was hardcoded at 17.9 until 2026-09-22, which
## silently went stale when the callset moved the named effects.
NAMED   <- c("SCR1", "CDC65", "SNR128")
thr_pct <- min(vapply(NAMED, function(r) ex[rna == r][1]$pct_gen, numeric(1)))
ptc_pct <- abs(pct_per_gen(ptc$estimate))
ptc_ref <- data.table(
  n            = nrow(ptc),
  median_pct   = round(abs(median(pct_per_gen(ptc$estimate))), 1),
  q25_pct      = round(abs(quantile(pct_per_gen(ptc$estimate), 0.75)), 1),
  q75_pct      = round(abs(quantile(pct_per_gen(ptc$estimate), 0.25)), 1),
  max_pct      = round(max(ptc_pct), 1),
  ## how many depleted essential stops beat the weakest of the three named RNA variants
  thr_pct      = round(thr_pct, 1),
  n_above      = sum(ptc_pct > thr_pct),
  pct_above    = round(100 * mean(ptc_pct > thr_pct), 2),
  pct_below    = round(100 * mean(ptc_pct <= thr_pct), 1))
fwrite(ptc_ref, file.path(OUT_R, "essential_ptc_reference.csv"))
## the 2,361 effects themselves, not just their summary. Figure 2C draws this class as a
## DISTRIBUTION beside the noncoding one, and a box built from stored quartiles cannot
## show the outliers -- which is the half of the comparison that carries the claim.
fwrite(data.table(pct_gen = round(ptc_pct, 2)),
       file.path(OUT_R, "essential_ptc_effects.csv"))
cat("\n=== depleted premature stops in essential genes (reference scale) ===\n")
print(ptc_ref, class = FALSE)

## rate with and without the coding-overlapping loci, so the text can quote either
rg2 <- merge(rg, lut[, .(model_gene_id = mgid, overlaps_cds)],
             by = "model_gene_id", all.x = TRUE)
rg2[is.na(overlaps_cds), overlaps_cds := FALSE]
rna_ovl <- rg2[, .(loci = uniqueN(model_gene_id), n = .N, n_dep = sum(depleted_raw),
                   pct = round(100 * mean(depleted_raw), 2)), by = overlaps_cds]
fwrite(rna_ovl, file.path(OUT_R, "rna_gene_coding_overlap.csv"))
cat("\n=== RNA-gene variants: loci overlapping a CDS vs not ===\n")
print(rna_ovl, class = FALSE)
cat("\n=== strongest single variants in RNA genes ===\n"); print(head(ex, 8))

## ── benchmark for those examples: what does losing an essential PROTEIN cost? ──
## The named RNA variants are only interpretable against a yardstick, and the
## natural one is a premature stop in an essential gene, i.e. loss of the protein.
## Distribution over the DEPLETED essential stops (the callset), in %/gen.
##
## Quote the RANGE, not just the mean. The three named RNA variants (17.9 to 23.8
## %/gen) all sit ABOVE the 97.5th percentile of this distribution while staying
## under its maximum, so "comparable to a premature stop" understates them: they
## reach the upper tail of what losing an essential protein costs. A mean-only
## comparison invites the reader to check 23.8 against 5.5 and see a 4x gap.
##
## All guides, matching the named examples, which are not single-edit (SCR1 has 2
## edited bases, CDC65 4). The bases.edited == 1 subset gives 5.2 (1.8-11.2) and
## changes nothing.
ptc <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & CONSEQUENCE == "stop_gained" & essential %in% TRUE &
  FDR < 0.05 & estimate < 0 & !is.na(estimate)]
pv  <- -pct_per_gen(ptc$estimate)                  # positive = % growth reduction
ptcb <- data.table(n = nrow(ptc),
                   mean_pct_gen   = round(mean(pv), 1),
                   median_pct_gen = round(median(pv), 1),
                   p2_5           = round(unname(quantile(pv, 0.025)), 1),
                   p97_5          = round(unname(quantile(pv, 0.975)), 1),
                   ## full range is what the text quotes. Note the lower bound is set
                   ## by the assay, not by biology: these are the DEPLETED stops, so
                   ## the smallest is the detection limit (~1.2-1.7 %/gen), not the
                   ## mildest possible truncation. The claim rests on the upper bound.
                   min_pct_gen    = round(min(pv), 1),
                   max_pct_gen    = round(max(pv), 1),
                   ## where the strongest RNA variant falls in this distribution. A
                   ## count, not a percentile: at n = 2,361 the percentile rounds to
                   ## 100 and would read as "nothing exceeds it".
                   top_rna_pct_gen = max(ex$pct_gen),
                   n_ptc_above_top_rna = sum(pv > max(ex$pct_gen)))
fwrite(ptcb, file.path(OUT_R, "essential_ptc_benchmark.csv"))
cat("\n=== benchmark: depleted premature stops in essential genes (%/gen) ===\n")
print(ptcb, class = FALSE)

## subclass effect net of essentiality (drop-one LRT on the measured callset).
## `cov = TRUE` repeats the identical LRT with the editing nuisances entered as
## covariate terms in BOTH arms (sensitivity).
lrt_one <- function(cov = FALSE) {
  ex <- if (cov) paste("+", COV_RHS) else ""
  f_full <- glm(as.formula(paste("depleted_raw ~ factor(noncoding_subset) + ess", ex)), d, family = binomial())
  f_cov  <- glm(as.formula(paste("depleted_raw ~ ess", ex)),                            d, family = binomial())
  anova(f_cov, f_full, test = "LRT")
}
lrt  <- lrt_one(cov = FALSE)
lrta <- lrt_one(cov = TRUE)
sm <- data.table(metric = c("subclass_lrt_chisq", "subclass_lrt_df", "subclass_lrt_p", "n",
                            "subclass_lrt_chisq_cov", "subclass_lrt_df_cov",
                            "subclass_lrt_p_cov"),
                 value  = c(round(lrt[["Deviance"]][2], 1), lrt[["Df"]][2],
                            signif(lrt[["Pr(>Chi)"]][2], 3), nrow(d),
                            round(lrta[["Deviance"]][2], 1), lrta[["Df"]][2],
                            signif(lrta[["Pr(>Chi)"]][2], 3)))
fwrite(sm, file.path(OUT_R, "subclass_adjustment_test.csv"))
cat("\n=== subclass effect (drop-one LRT, measured callset; *_cov = editing covariates) ===\n"); print(sm)
## The subclass figure that stood here is gone. analysis/ computes and figures/ draws,
## and it wrote figS_noncoding_subclass.png -- a key absent from supp_figs in
## manuscript.Rmd, so nothing ever included it.
cat(sprintf("saved: %s/\n", OUT_R))
