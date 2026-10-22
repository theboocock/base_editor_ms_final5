## Manuscript Section: "Thousands of base edits affect fitness across the
## yeast genome"
##
## Reports the headline manuscript counts.
##
## ----------------------------------------------------------------------
## Post-Mundlak refactor (2026-06-04): canonical = raw FDR.
## Mundlak retired due to per-variant artifacts (9.7% sign flips, 58% of
## essential PTC variants in sensitive-or-high tier, see
## R/_archive/README_mundlak_adjustment.md). Cross-class confounder
## control now lives in the per-claim joint logistic models
## (R/fit_joint_logistic.R), not in a residualized variant-level column.
## ----------------------------------------------------------------------
##
## Threshold: FDR < 0.05.
##
## Inputs: cbe_df with raw estimate / FDR (from 00_setup/load_data.R)
## Outputs: results/04_fitness_genomewide/01_overall_sig_counts/
##            sig_summary.csv  - all variants + depleted + enriched
source("load_frozen.R")

source("_scaffolds/sig_summary.R")

OUT <- ms_results("04_fitness_genomewide", "01_overall_sig_counts")

cbe_use <- cbe_df[cbe_df$is_variant_rep & !is.na(cbe_df$estimate) & !is.na(cbe_df$FDR), ]

raw_all <- sig_summary(cbe_use, label = "all variants",
                       column = "FDR", direction = NULL)
raw_dep <- sig_summary(cbe_use, label = "depleted (estimate < 0)",
                       column = "FDR", direction = "depleted")
raw_enr <- sig_summary(cbe_use, label = "enriched (estimate > 0)",
                       column = "FDR", direction = "enriched")

## Also report Bonferroni-canonical counts (the stricter threshold the
## manuscript uses for variant-level claims). Same column "FDR" key in
## sig_summary doesn't accept bonferroni directly; compute inline.
n_use <- sum(!is.na(cbe_use$bonferroni))
bonf_all <- tibble::tibble(
  label = "all variants (Bonferroni < 0.05)",
  n     = n_use, alpha = 0.05, column = "bonferroni", direction = "any",
  n_sig = sum(cbe_use$bonferroni < 0.05, na.rm = TRUE))
bonf_all$frac_sig <- bonf_all$n_sig / bonf_all$n
bonf_dep <- tibble::tibble(
  label = "depleted (Bonferroni < 0.05 & estimate < 0)",
  n     = n_use, alpha = 0.05, column = "bonferroni", direction = "depleted",
  n_sig = sum(cbe_use$bonferroni < 0.05 & cbe_use$estimate < 0, na.rm = TRUE))
bonf_dep$frac_sig <- bonf_dep$n_sig / bonf_dep$n
bonf_enr <- tibble::tibble(
  label = "enriched (Bonferroni < 0.05 & estimate > 0)",
  n     = n_use, alpha = 0.05, column = "bonferroni", direction = "enriched",
  n_sig = sum(cbe_use$bonferroni < 0.05 & cbe_use$estimate > 0, na.rm = TRUE))
bonf_enr$frac_sig <- bonf_enr$n_sig / bonf_enr$n

cat("\n=== Bonferroni < 0.05 counts (variant-level canonical) ===\n")
cat(sprintf("  all:      %s  (%.3f%%)\n",
            format(bonf_all$n_sig, big.mark = ","), 100 * bonf_all$frac_sig))
cat(sprintf("  depleted: %s  (%.3f%%)\n",
            format(bonf_dep$n_sig, big.mark = ","), 100 * bonf_dep$frac_sig))
cat(sprintf("  enriched: %s  (%.3f%%)\n",
            format(bonf_enr$n_sig, big.mark = ","), 100 * bonf_enr$frac_sig))

out_tbl <- dplyr::bind_rows(raw_all, raw_dep, raw_enr,
                             bonf_all, bonf_dep, bonf_enr)
data.table::fwrite(out_tbl, file.path(OUT, "sig_summary.csv"))
cat(sprintf("\nsaved: %s/sig_summary.csv\n", OUT))
