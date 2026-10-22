#!/usr/bin/env Rscript
# ms_final/abstract_numbers.R
#
# Source-of-truth script for every numeric claim in the manuscript ABSTRACT.
#
# SCOPE NOTE. There is ONE callset: FDR < 0.05 with direction from sign(estimate).
# Every count and percentage here uses it. Editing confounds are controlled by
# entering them as covariates in each statistical test (see the `_cov` companions
# in the analysis scripts), never by residualising the per-variant effect.
#
# Inputs:  cbe_df with raw estimate / FDR / bonferroni +
#          results/02_screen_design/01_library_composition/
#          library_composition.csv
#
# Output:
#   - results/abstract_numbers/abstract_numbers.csv  (machine-readable)
#   - results/abstract_numbers/abstract_numbers.txt  (human-readable)
#
# Usage: Rscript ms_final/abstract_numbers.R
#
# Threshold: FDR < 0.05 (swap FDR -> bonferroni for the stricter
# variant-level top-hits threshold).
source("load_frozen.R")

suppressPackageStartupMessages({
  library(data.table); library(readr)
})


OUT_DIR <- file.path("results", "abstract_numbers")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Library composition -------------------------------------------------
lib <- readr::read_csv(
  "results/02_screen_design/01_library_composition/library_composition.csv",
  show_col_types = FALSE
)
n_targeting <- lib$count[lib$metric == "targeting_guides"]
n_library   <- lib$count[lib$metric == "library_total"]
cat(sprintf("[library]  targeting guides: %s   library total (incl. controls): %s\n",
            format(n_targeting, big.mark = ","),
            format(n_library,   big.mark = ",")))

# ---- 2. Raw variant calls --------------------------------------------------
dt <- as.data.table(cbe_df)[is_variant_rep == TRUE][!is.na(estimate) & !is.na(FDR)]

dt[, depleted := FDR < 0.05 & estimate < 0]
dt[, enriched := FDR < 0.05 & estimate > 0]
dt[, sig_any  := FDR < 0.05]

# Class buckets matching abstract framing
dt[, class := fcase(
  CONSEQUENCE == "stop_gained",   "PTC",
  CONSEQUENCE == "nonsynonymous", "nonsynonymous",
  CONSEQUENCE == "synonymous",    "synonymous",
  default = "noncoding"
)]

# ---- 3. Per-class x essential breakdown ------------------------------------
tab <- dt[, .(
  n         = .N,
  n_dep_fdr = sum(depleted, na.rm = TRUE)
), by = .(class, essential)][order(class, essential)]
tab[, frac_dep := n_dep_fdr / n]

cat("\n[per-class x essential, raw FDR < 0.05 depleted]\n")
print(tab)

# ---- 3b. Per-class callset for the VARIANT-CLASS section + Fig 1C -----------
# Row set = the four targeting classes with complete editing covariates, which is
# the set every per-class rate in the manuscript is computed over.
TARGET_CLASSES <- c("nonsynonymous", "stop_gained", "synonymous", "noncoding")
adj <- as.data.table(cbe_df)[is_variant_rep == TRUE & CONSEQUENCE %in% TARGET_CLASSES &
                     !is.na(forecast_be_score) & !is.na(bases.edited) &
                     !is.na(essential) & !is.na(estimate) & !is.na(FDR)]
adj[, class := fcase(
  CONSEQUENCE == "stop_gained",   "PTC",
  CONSEQUENCE == "nonsynonymous", "nonsynonymous",
  CONSEQUENCE == "synonymous",    "synonymous",
  default = "noncoding")]
adj[, depleted_raw := FDR < 0.05 & estimate < 0]
tab_rep <- adj[, .(n = .N, n_dep_fdr = sum(depleted_raw, na.rm = TRUE)),
               by = .(class, essential)][order(class, essential)]
tab_rep[, frac_dep := n_dep_fdr / n]
cat("\n[per-class x essential, FDR < 0.05 depleted]\n")
print(tab_rep)

abstract_rates <- tab_rep[, .(
  class, essential,
  rate_pct = sprintf("%.1f%%", 100 * frac_dep),
  n_dep    = n_dep_fdr,
  n_total  = n
)]

# Non-targeting rguide control floor (the grey control bar in Fig 1C): the same
# variant-level FDR<0.05 depletion rate, on control guides that install no edit.
# essential = NA (controls have no gene context); appended as an extra row so
# the Fig 1C paragraph can anchor the synonymous rate against the assay null.
#
# Controls install no edit, so they have no editing covariates and no
# covariate-adjusted counterpart. The class-vs-control comparison in the Rmd is
# therefore reported on measured rates alone, by construction not by choice.
rg <- as.data.table(rguide_df)[!is.na(estimate) & !is.na(FDR)]
abstract_rates <- rbind(abstract_rates, data.table(
  class     = "rguide_control",
  essential = NA,
  rate_pct  = sprintf("%.1f%%", 100 * mean(rg$FDR < 0.05 & rg$estimate < 0)),
  n_dep     = sum(rg$FDR < 0.05 & rg$estimate < 0),
  n_total   = nrow(rg)))

readr::write_csv(abstract_rates, file.path(OUT_DIR, "per_class_rates.csv"))

# ---- 4. Genome-wide totals (FDR < 0.05) -------------------------------------
# Same row set as the per-class rates above, so the totals and the per-class cells
# are one arithmetic system: summing n_dep over the cells reproduces n_depleted.
adj[, `:=`(enriched_raw = FDR < 0.05 & estimate > 0,
           sig_any_raw  = FDR < 0.05)]
n_scored   <- nrow(adj)
n_depleted <- sum(adj$depleted_raw, na.rm = TRUE)
n_enriched <- sum(adj$enriched_raw, na.rm = TRUE)
n_sig_any  <- sum(adj$sig_any_raw,  na.rm = TRUE)

frac_depleted   <- n_depleted / n_scored
frac_enriched   <- n_enriched / n_scored
frac_sig_any    <- n_sig_any  / n_scored

# ---- 4b. Guide-level totals (NO dedup) -------------------------------------
# The abstract reports guide-level counts (every scored guide, not collapsed to
# one representative per point mutation); the is_variant_rep deduplication is a
# variant-level analysis convention, introduced in Results, not the abstract.
gt <- as.data.table(cbe_df)[!is.na(estimate) & !is.na(FDR)]
n_guides_scored   <- nrow(gt)
n_guides_sig      <- gt[FDR < 0.05, .N]
n_guides_depleted <- gt[FDR < 0.05 & estimate < 0, .N]
n_guides_enriched <- gt[FDR < 0.05 & estimate > 0, .N]
frac_guides_sig   <- n_guides_sig / n_guides_scored

# Noncoding all-cells total (measured callset)
n_noncoding_dep <- sum(tab_rep[class == "noncoding", n_dep_fdr])
n_noncoding     <- sum(tab_rep[class == "noncoding", n])

cat(sprintf("\n[genome-wide]  scored = %s\n", format(n_scored, big.mark = ",")))
cat(sprintf("               significant (any direction, FDR<0.05) = %s (%.2f%%)\n",
            format(n_sig_any,  big.mark = ","), 100 * frac_sig_any))
cat(sprintf("               depleted = %s (%.2f%%)   enriched = %s (%.2f%%)\n",
            format(n_depleted, big.mark = ","), 100 * frac_depleted,
            format(n_enriched, big.mark = ","), 100 * frac_enriched))
cat(sprintf("[noncoding]    n = %s   depleted = %s\n",
            format(n_noncoding,     big.mark = ","),
            format(n_noncoding_dep, big.mark = ",")))

# ---- 5. Write a citation-ready summary -------------------------------------
sink(file.path(OUT_DIR, "abstract_numbers.txt"))
on.exit(while (sink.number() > 0) sink(), add = TRUE)  # never leak a sink
cat("Abstract source-of-truth numbers (measured callset, FDR < 0.05)\n")
cat("==============================================================\n\n")
cat(sprintf("Library guides (targeting):         %s\n",
            format(n_targeting, big.mark = ",")))
cat(sprintf("Library total (incl. controls):     %s\n\n",
            format(n_library, big.mark = ",")))
cat(sprintf("Scored variants:                    %s\n",
            format(n_scored, big.mark = ",")))
cat(sprintf("Significant at FDR < 0.05 (any):    %s (%.2f%%)\n",
            format(n_sig_any, big.mark = ","),
            100 * frac_sig_any))
cat(sprintf("  depleted (loss of fitness):       %s (%.1f%% of sig)\n",
            format(n_depleted, big.mark = ","),
            100 * n_depleted / n_sig_any))
cat(sprintf("  enriched (gain of fitness):       %s (%.1f%% of sig)\n\n",
            format(n_enriched, big.mark = ","),
            100 * n_enriched / n_sig_any))
cat("Per-class essential-gene rates:\n")
ess_rows <- tab_rep[essential == TRUE]
for (i in seq_len(nrow(ess_rows))) {
  cat(sprintf("  %-15s essential:  %.1f%%  (%s / %s)\n",
              ess_rows$class[i],
              100 * ess_rows$frac_dep[i],
              format(ess_rows$n_dep_fdr[i], big.mark = ","),
              format(ess_rows$n[i],         big.mark = ",")))
}
cat("\nPer-class non-essential-gene rates (for floor framing):\n")
ne_rows <- tab_rep[essential == FALSE]
for (i in seq_len(nrow(ne_rows))) {
  cat(sprintf("  %-15s non-essential: %.1f%%  (%s / %s)\n",
              ne_rows$class[i],
              100 * ne_rows$frac_dep[i],
              format(ne_rows$n_dep_fdr[i], big.mark = ","),
              format(ne_rows$n[i],         big.mark = ",")))
}
cat(sprintf("\nNoncoding (essential + non-essential) depleted total: %s\n",
            format(n_noncoding_dep, big.mark = ",")))
cat("\n--- Numbers still requiring re-derivation against raw pipeline ---\n")
## Natural-variant clause is now computed variant-level in
## 10_natural_variants/01_purifying_selection.R (n_in_population / n_sig_total /
## n_enriched, read into the abstract via nnat[]); no longer hardcoded here.
cat("ClinVar pathogenic > benign           -> _TODO_human_orthologs/\n")
cat("Base-editor modifier gene-level       -> _TODO_be_modifiers/\n")
sink()

readr::write_csv(
  data.frame(
    metric = c("n_targeting_guides", "n_library_total",
               "n_guides_scored", "n_guides_sig_fdr05", "frac_guides_sig_fdr05",
               "n_guides_depleted_fdr05", "n_guides_enriched_fdr05",
               "n_scored",
               "n_sig_any_fdr05", "frac_sig_any_fdr05",
               "n_depleted_fdr05", "frac_depleted_fdr05",
               "n_enriched_fdr05", "frac_enriched_fdr05",
               "n_noncoding_total", "n_noncoding_depleted_fdr05"),
    value  = c(n_targeting, n_library,
               n_guides_scored, n_guides_sig, frac_guides_sig,
               n_guides_depleted, n_guides_enriched,
               n_scored,
               n_sig_any, frac_sig_any,
               n_depleted, frac_depleted,
               n_enriched, frac_enriched,
               n_noncoding, n_noncoding_dep)
  ),
  file.path(OUT_DIR, "abstract_numbers.csv")
)

message("\nWrote:")
message("  ", file.path(OUT_DIR, "abstract_numbers.txt"))
message("  ", file.path(OUT_DIR, "abstract_numbers.csv"))
message("  ", file.path(OUT_DIR, "per_class_rates.csv"))
