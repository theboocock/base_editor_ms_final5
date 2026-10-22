## Supplementary figure N1 for the noncoding section: depletion rate by
## regulatory subclass (observed and at a common editing level) and locus-level
## constraint on the classes protein-sequence predictors cannot score.
##
## Panels:
##   A  observed depletion rate by subclass x essentiality
##   B  the SAME callset with the editing nuisances entered as COVARIATE TERMS: the
##      rate each subclass x essentiality cell is predicted to show at a common
##      (mean) editing activity, edit count and tiered off-window burden. The
##      callset is never recalled. The promoter window stays elevated because its
##      signal is base-editor occupancy, not activity (double-null, supp note 7)
##   C  functional-RNA loci: locus-level effect vs significance (03_noncoding_gene_scores)
##
## (Intron-hosting loci were dropped: the locus-level signal leans on a few
## splice-disrupting edits in essential genes and borderline hits; the intron
## story lives in the splice-consensus mechanism, supp note 7.)
##
## Output: results/08_noncoding/02_noncoding_rates_and_loci/
##           noncoding_subclass_rates_pooled.csv  per-subclass depletion rate
##           noncoding_subclass_effects.csv       per-variant effects, same subclasses
##
## The three-panel SVG/PDF/PNG this script used to draw is gone: figure 2 panel A is
## built by figures/main/panels/fig2A_depletion_rates.R from the two CSVs above, and
## nothing read the standalone render.
source("load_frozen.R")

suppressPackageStartupMessages({
  library(data.table)
})
source("_scaffolds/units.R")   # pct_per_gen()
source("R/fit_joint_logistic.R")          # .attach_tiered_burden_z
RES  <- ms_results("08_noncoding", "02_noncoding_rates_and_loci")

ess_cols <- c(Essential = "#FC8D62", `Non-essential` = "#66C2A5")
## THE PROMOTER IS ONE CLASS, 0-250 bp, 2026-10-09. The text states promoter rates as
## "within 250 bp of a transcription start site" against "more than 250 bp", so two bars
## at 6.8% and 4.6% put a figure on the page where the sentence's 5.8% appears nowhere.
## The variants are the same either way; only the cut moves. The 0-100 / 100-250 gradient
## is still emitted by 01's promoter_gradient.csv if it is ever wanted as its own panel.
sub_levels <- c("promoter_0_250", "five_prime_UTR", "intron",
                "noncoding_gene", "three_prime_UTR", "downstream", "upstream_distal")
POOL_PROMOTER <- c("promoter_0_250", "promoter_0_100", "promoter_100_250")
sub_lab <- c(promoter_0_250 = "promoter 0-250 bp",
             five_prime_UTR = "5' UTR", intron = "intron", noncoding_gene = "noncoding RNA",
             three_prime_UTR = "3' UTR", downstream = "downstream", upstream_distal = "upstream distal")

## ── rate panels: observed + at a common editing level, from cbe_df ─────────
cbe <- data.table::copy(cbe_df)
d <- cbe[is_variant_rep == TRUE & CONSEQUENCE == "noncoding" &
         !is.na(estimate) & !is.na(FDR)]
## pooled BEFORE the subset filter: sub_levels is both the filter and the factor levels,
## so renaming after it would keep the two bands and then drop them as unrecognised
d[, noncoding_subset := fifelse(noncoding_subset %chin% POOL_PROMOTER,
                                "promoter_0_250", noncoding_subset)]
d <- d[noncoding_subset %in% sub_levels]
d[, depleted := as.integer(FDR < 0.05 & estimate < 0)]
d[, ess_lab := factor(ifelse(essential, "Essential", "Non-essential"),
                      levels = c("Essential", "Non-essential"))]
d[, sub := factor(noncoding_subset, levels = sub_levels)]

## control: non-targeting rguide depletion rate (the raw false-positive floor), the one
## row of the old per-essentiality panels that survives into the pooled table below.
##
## THE PER-ESSENTIALITY PANELS ARE GONE WITH THE FIGURE. They fed nothing else: the
## observed-rate table (unadj), the covariate-adjusted refit (dadj/adj) and the shared
## x layout (lay) existed only to draw panels A and B of the standalone render. The
## adjusted rates the supplement reports come from 03_subclass_rate_adjustment.R, which
## fits the same model and writes subclass_adjusted_rates.csv.
## THE CONTROL ROW IS READ, NOT RECOMPUTED (2026-10-21). This derived it from
## rguide_df, and so did abstract_numbers.R, which is how the same 24-of-980 reached
## fig2A from here and fig1C from there by two separate code paths. It now comes from
## 05_variant_classes/01_class_severity_stats.R, the script that computes depletion
## rates, which carries it and its Clopper-Pearson interval as a row of its rate table.
## rg itself stays: the control's per-variant EFFECT SIZES below (ctrl_eff) are this
## script's own business and are computed nowhere else. Only the RATE is read.
rg <- data.table::copy(rguide_df)[!is.na(estimate) & !is.na(FDR)]
.ctl <- data.table::fread(
  "results/05_variant_classes/01_class_severity_stats/adjusted_class_essential_rates.csv")[class == "rguide_control"]
stopifnot(nrow(.ctl) == 1L)
## rate from the COUNTS, not from .ctl$raw_pct, which the source table rounds to 2 dp.
## The counts are exact there; the rate is derived here at full precision, so this file
## is unchanged to the digit from when the script computed the whole thing itself.
ctrl <- data.table(block = "Control", sub = "control",
                   rate = 100 * .ctl$n_dep / .ctl$n,
                   lo = .ctl$lo, hi = .ctl$hi, n = .ctl$n, n_dep = .ctl$n_dep)



## ── pooled rates, no essentiality split ────────────────────────────────────
## For Figure 2B. Essentiality is a gene-level SGD flag on protein-coding genes, so an
## RNA locus carries none and every ncRNA variant falls into the non-essential column of
## the tables above -- which reads as a claim about those loci the annotation never made.
## Pooling the two strata removes the false claim and leaves one rate per subclass, with
## the RNA genes as a single category alongside the regulatory windows.
pooled <- d[, {
  b <- binom.test(sum(depleted), .N)
  .(n = .N, n_dep = sum(depleted), rate = 100 * mean(depleted),
    lo = 100 * b$conf.int[1], hi = 100 * b$conf.int[2])
}, by = .(sub = as.character(sub))]
pooled[, label := ifelse(sub == "noncoding_gene", "noncoding RNA gene", sub_lab[sub])]
pooled <- rbind(pooled[order(-rate), .(label, n, n_dep, rate, lo, hi)],
                ctrl[, .(label = "non-targeting", n, n_dep, rate, lo, hi)])
fwrite(pooled, file.path(RES, "noncoding_subclass_rates_pooled.csv"))

## ── per-variant EFFECT SIZES for the same subclasses ────────────────────────
## Figure 3A reports how OFTEN each subclass depletes; a rate says nothing about how
## much. This writes the matching magnitudes so the two panels can sit on one category
## axis: EVERY variant, as per cent per generation, positive = growth reduction, with the
## depletion call carried alongside.
##
## Every variant, not just the depleted ones. Restricting to depleted draws a
## distribution whose left edge is the detection limit, so every class looks similar and
## the reader cannot see the thing that actually differs between classes: what fraction
## of the class is anywhere near zero. The depleted flag is kept so the panel can show
## both the whole distribution and the part that passed the callset.
## BOTH DIRECTIONS. The callset is two-sided and the enriched half was being dropped on
## the floor here: a variant that significantly INCREASES growth is as much a call as one
## that decreases it, and in the regulatory windows there are hundreds of them. Carried as
## its own flag so the panel can colour the two directions apart.
eff <- d[, .(label = ifelse(as.character(sub) == "noncoding_gene",
                            "noncoding RNA gene", sub_lab[as.character(sub)]),
             pct = -pct_per_gen(estimate), depleted = depleted == 1L,
             enriched = FDR < 0.05 & estimate > 0)]
ctrl_eff <- rg[, .(label = "non-targeting", pct = -pct_per_gen(estimate),
                   depleted = FDR < 0.05 & estimate < 0,
                   enriched = FDR < 0.05 & estimate > 0)]
## ESSENTIAL PREMATURE STOPS as one more class. They were the yardstick this figure drew
## as a band behind the noncoding columns; a column is read directly instead of across.
## Computed HERE, from the same cbe_df and the same rule, so it is like-for-like: every
## variant, not only the depleted ones, which is what the noncoding columns show. Drawing
## a depleted-only benchmark beside all-variant columns would have made the coding class
## look uniformly severe for a reason that is entirely selection.
ptc <- cbe[is_variant_rep == TRUE & CONSEQUENCE == "stop_gained" & essential %in% TRUE &
             !is.na(estimate) & !is.na(FDR),
           .(label = "essential premature stop", pct = -pct_per_gen(estimate),
             depleted = FDR < 0.05 & estimate < 0,
             enriched = FDR < 0.05 & estimate > 0)]
eff <- rbind(eff, ctrl_eff, ptc)
fwrite(eff, file.path(RES, "noncoding_subclass_effects.csv"))

## and its rate, appended to the pooled table so the panel can order and label it with
## the rest
pb <- binom.test(ptc[, sum(depleted)], nrow(ptc))
pooled <- rbind(pooled,
                data.table(label = "essential premature stop", n = nrow(ptc),
                           n_dep = ptc[, sum(depleted)],
                           rate = 100 * ptc[, mean(depleted)],
                           lo = 100 * pb$conf.int[1], hi = 100 * pb$conf.int[2]))
setorder(pooled, -rate)
## control last whatever its rate
pooled <- rbind(pooled[label != "non-targeting"], pooled[label == "non-targeting"])
fwrite(pooled, file.path(RES, "noncoding_subclass_rates_pooled.csv"))
message(sprintf("[effects] %d noncoding variants over %d subclasses (+%d non-targeting)",
                nrow(eff) - nrow(ctrl_eff), uniqueN(eff$label) - 1L, nrow(ctrl_eff)))
print(eff[, .(n = .N, n_dep = sum(depleted), n_enr = sum(enriched),
              median = round(median(pct), 2),
              p95 = round(quantile(pct, .95), 2), max = round(max(pct), 2)),
          by = label][order(-p95)])
