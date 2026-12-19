## Manuscript Section: "A yeast-specific model predicts gRNA functionality"
##
## Reports the depletion-experiment headline numbers (genome-targeting guides
## only; rguide controls feature solely in the enrichment OR):
##   - 98.6% of targeting guides (n=351,111) quantified in Cas9 depletion exp
##   - 96.4% (n=338,555) of quantified targeting guides depleted (Z < -3)
##   - depletion enrichment: targeting vs non-targeting rguide (OR=24.9)
##   - 343,460 retained = 338,555 empirical (Z<-3) + 4,905 model-predicted
##   - main BE3 screen recovery: 98.6% (n=338,670) of retained guides
##
## Inputs: guide_depletion, guide_universe, manifest (load_frozen.R)
##         (all loaded by 00_setup/load_data.R)
##         data/frozen/guide_tally_summary.csv (the per-guide barcode census)
## Outputs: results/03_yeast_grna_model/01_recovery_and_depletion/
##            recovery_and_depletion.csv
source("load_frozen.R")
## dplyr is attached explicitly: ms_final4 got %>% from devtools::load_all()
## via analysis/00_setup/load_data.R, which this tree does not have.
suppressPackageStartupMessages({ library(dplyr) })


OUT <- ms_results("03_yeast_grna_model", "01_recovery_and_depletion")

stopifnot(exists("guide_depletion"), exists("guide_universe"), exists("manifest"))
## guide_universe IS the unwrapped table. ms_final4 held it inside a list as
## cbe_full_export$df; freeze/01 stores the frame itself.
## NOTE: `screen_stats` is a build-time local in analysis/00_setup/load_data.R
## (line 48) and is NOT in the canonical session cache. Rederive the BE3
## recovery directly from `guide_universe$estimate` (the column joined from
## screen_stats during cache build).

## --- Randomer controls excluded from every count --------------------------
## Randomers (n=75, chr == "rndmer") are genome-targeting controls, but too
## small a class to analyse; every library / recovery count uses the
## randomer-excluded library so the numbers match the platform sentence and
## abstract_numbers library_total (356,251 targeting + 993 rguide = 357,244).
randomer_guides <- guide_universe %>%
  dplyr::filter(chr == "rndmer" | CONSEQUENCE == "randomer") %>%
  dplyr::distinct(guide) %>% dplyr::pull(guide)
targeting_guides <- setdiff(manifest$targeting_guides, randomer_guides)
ZCLIP <- -30   # x-axis cut in figure S3A; keep in step with XLO in figS_guide_model.R
gd  <- dplyr::filter(guide_depletion, !guide %in% randomer_guides)  # targeting + rguide (for the OR)
gdt <- dplyr::filter(gd, !is_rguide)                                # genome-targeting only

## --- Cas9-depletion experiment quantification + depletion -----------------
## All counts are genome-targeting only; the non-targeting rguides feature
## solely in the enrichment OR below.
n_design     <- length(targeting_guides)
n_quant      <- nrow(gdt)
pct_quant    <- 100 * n_quant / n_design

n_depleted   <- sum(gdt$good_guide)
pct_depleted <- 100 * n_depleted / n_quant

## OR direction: targeting (is_rguide = FALSE) is the "case"; depleted is
## the "outcome". Manuscript reports OR ~24.9 — i.e. depletion is enriched
## among targeting guides. This is the only place the rguide controls are
## used; run it on the targeting + rguide set (gd).
ft_target <- fisher.test(table(
  is_targeting = !gd$is_rguide,
  depleted     = gd$good_guide))

## Non-targeting rguide controls recovered/quantified (the OR denominator).
n_rguide_quant <- sum(gd$is_rguide, na.rm = TRUE)

## --- Functional-guide set retained for downstream --------------------------
## Downstream retention filters on guide_is_efficient = coalesce(good_guide,
## guide_predicted_efficient): empirical Z<-3 depletion where a guide was
## quantified in this screen, else the model's efficiency prediction. Split
## the retained set into those two routes for the manuscript.
tg_flags <- guide_universe %>%
  dplyr::filter(guide %in% targeting_guides) %>%
  dplyr::group_by(guide) %>%
  dplyr::summarise(good_guide = dplyr::first(good_guide),
                   pred = dplyr::first(guide_predicted_efficient),
                   eff  = dplyr::first(guide_is_efficient), .groups = "drop")
n_functional         <- sum(tg_flags$eff %in% TRUE)
n_retained_empirical <- sum(tg_flags$eff %in% TRUE & tg_flags$good_guide %in% TRUE)
n_retained_model     <- sum(tg_flags$eff %in% TRUE &
                            is.na(tg_flags$good_guide) & tg_flags$pred %in% TRUE)

## --- Main BE3 screen recovery of functional guides -------------------------
## cbe_df is filtered to guide_is_efficient ∧ has-estimate, and excludes
## rguides (those live in rguide_df). Its unique-guide count is the recovered
## set (a subset of the n_functional retained above).
n_recovered   <- length(unique(cbe_df$guide))
pct_recovered <- 100 * n_recovered / n_functional

cat("=== quantification + depletion (Cas9 expt) ===\n")
cat(sprintf("Quantified %.1f%% of library (n=%s of %s designed).\n",
            pct_quant, format(n_quant, big.mark = ","),
            format(n_design, big.mark = ",")))
cat(sprintf("%.1f%% (n=%s) of quantified guides depleted (Z < -3).\n",
            pct_depleted, format(n_depleted, big.mark = ",")))
cat(sprintf("Depletion enrichment among targeting guides: OR=%.2f, Fisher P=%.2e\n",
            ft_target$estimate, ft_target$p.value))

cat("\n=== functional set + main-screen recovery ===\n")
cat(sprintf("Functional guides retained: n=%s (%s empirical Z<-3 + %s model-predicted)\n",
            format(n_functional, big.mark = ","),
            format(n_retained_empirical, big.mark = ","),
            format(n_retained_model, big.mark = ",")))
cat(sprintf("Main BE3 screen recovered: %.1f%% (n=%s of functional)\n",
            pct_recovered, format(n_recovered, big.mark = ",")))

## --- Barcoded-lineage census --------------------------------------------
## The body sentence used to say "approximately 10^7 distinct barcoded lineages"
## and "approximately 28 lineages per guide", the second computed in the Rmd as
## 1e7 / n_targeting_guides -- a round number divided by a real one. METHODS
## carried the median and IQR as typed literals. All four come from the same
## frozen per-guide tally that figure S4B is drawn from, so they are counted
## here instead. Randomers are excluded, as everywhere else in this script.
tally <- data.table::fread(ms_frozen("guide_tally_summary.csv"))
tally <- tally[!tally$guide %in% randomer_guides, ]
n_lineage_guides <- nrow(tally)
n_lineages       <- sum(tally$n_barcodes)
bq               <- stats::quantile(tally$n_barcodes, c(0.25, 0.75), names = FALSE)
cat(sprintf("Barcoded lineages: %s across %s guides (mean %.2f, median %d, IQR %d-%d)\n",
            format(n_lineages, big.mark = ","), format(n_lineage_guides, big.mark = ","),
            mean(tally$n_barcodes), stats::median(tally$n_barcodes), bq[1], bq[2]))

out_tbl <- tibble::tibble(
  ## n_designed and n_recovered_BE3_screen went unread; the prose quotes the two
  ## percentages built from them.
  metric = c("n_quantified","pct_quantified",
             "n_depleted_Z3","pct_depleted_Z3",
             "OR_targeting_vs_rguide","Fisher_P_targeting_vs_rguide",
             "n_rguide_quantified",
             "n_functional_retained","n_retained_empirical","n_retained_model",
             "pct_recovered_BE3_screen",
             ## Guides past the x-axis cut in figure S3A. The figure computes the same
             ## counts to draw the panel but writes nothing, and its caption has to state
             ## them -- so they are emitted HERE, where the analysis belongs, rather than
             ## typed into the caption. ZCLIP must match XLO in figures/supp/
             ## figS_guide_model.R; if one moves, the caption stops describing the panel.
             "n_zclip_targeting","n_zclip_control",
             "n_lineage_guides","n_lineages_total","mean_lineages_per_guide",
             "median_lineages_per_guide","iqr_lineages_lo","iqr_lineages_hi"),
  value  = c(n_quant, round(pct_quant, 2),
             n_depleted, round(pct_depleted, 2),
             round(ft_target$estimate, 3), ft_target$p.value,
             n_rguide_quant,
             n_functional, n_retained_empirical, n_retained_model,
             round(pct_recovered, 2),
             sum(!gd$is_rguide & gd$statistic < ZCLIP, na.rm = TRUE),
             sum(gd$is_rguide  & gd$statistic < ZCLIP, na.rm = TRUE),
             n_lineage_guides, n_lineages, round(mean(tally$n_barcodes), 2),
             stats::median(tally$n_barcodes), bq[1], bq[2]))
data.table::fwrite(out_tbl, file.path(OUT, "recovery_and_depletion.csv"))
cat(sprintf("\nsaved: %s/recovery_and_depletion.csv\n", OUT))
