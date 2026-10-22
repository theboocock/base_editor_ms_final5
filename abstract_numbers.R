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

# ---- 2. Per-class rates: READ, DO NOT RECOMPUTE ----------------------------
# This script used to derive all of this from cbe_df itself, which made it a second,
# parallel computation of numbers that analysis scripts already produce. They agreed
# to the digit, so nothing was ever wrong -- but two code paths to one number is the
# drift this tree keeps getting bitten by, and it is why 06_gene_level/01 carries a
# comment about staying consistent with the DFE paragraph. There is one path now.
#
# WHAT WENT, AND WHERE IT LIVES:
#   per-class x essential rates   -> 05_variant_classes/01_class_severity_stats
#   genome-wide FDR<0.05 totals   -> 04_fitness_genomewide/01_overall_sig_counts
#   non-targeting control rate    -> 05_variant_classes/01 (as a row of the same table)
# A console-only block also went with it: `dt`/`tab` loaded cbe_df, aggregated, and
# print()ed, feeding nothing that is written.
#
# WHAT STAYS THIS SCRIPT'S OWN: the guide-level counts in section 4b. They are taken
# over every scored guide with NO is_variant_rep dedup, because the abstract reports
# guide counts and that dedup is a variant-level convention introduced in Results.
# Nothing else in the tree computes them.
RATES <- data.table::fread(
  "results/05_variant_classes/01_class_severity_stats/adjusted_class_essential_rates.csv")
stopifnot(nrow(RATES) == 9L)

.cls <- RATES[class != "rguide_control"]
.cls[, `:=`(class     = fifelse(class == "stop_gained", "PTC", class),
            essential = essential == "essential")]
setorder(.cls, class, essential)
abstract_rates <- .cls[, .(class, essential,
                           rate_pct = sprintf("%.1f%%", 100 * n_dep / n),
                           n_dep, n_total = n)]

# Non-targeting rguide control floor (the grey control bar in Fig 1C): the same
# variant-level FDR<0.05 depletion rate, on control guides that install no edit.
# essential = NA (controls have no gene context); appended as an extra row so
# the Fig 1C paragraph can anchor the synonymous rate against the assay null.
#
# Controls install no edit, so they have no editing covariates and no
# covariate-adjusted counterpart. The class-vs-control comparison in the Rmd is
# therefore reported on measured rates alone, by construction not by choice.
# READ, DO NOT RECOMPUTE (2026-10-21). This derived the rate from rguide_df itself
# until now, and so did 08_noncoding/02_noncoding_rates_and_loci.R -- one number, two
# code paths, feeding two different main figures (fig1C from here, fig2A from there).
# It now comes from 05_variant_classes/01_class_severity_stats.R, which is the script
# that computes depletion rates, and which carries it as an ordinary row of its rate
# table. Nothing stops the two from agreeing any more; there is only one of them.
.ctl <- data.table::fread("results/05_variant_classes/01_class_severity_stats/adjusted_class_essential_rates.csv")[class == "rguide_control"]
stopifnot(nrow(.ctl) == 1L)
abstract_rates <- rbind(abstract_rates, data.table(
  class     = "rguide_control",
  essential = NA,
  ## from the COUNTS, not from .ctl$raw_pct. raw_pct is already rounded to 2 dp, and
  ## rounding that again to 1 dp turns 24/980 = 2.44897959 into "2.5%" by way of 2.45.
  ## The counts are exact in the source table, so the one-decimal string is derived
  ## from them and the printed value is unchanged.
  rate_pct  = sprintf("%.1f%%", 100 * .ctl$n_dep / .ctl$n),
  n_dep     = .ctl$n_dep,
  n_total   = .ctl$n))

readr::write_csv(abstract_rates, file.path(OUT_DIR, "per_class_rates.csv"))

# ---- 4. Genome-wide totals (FDR < 0.05): READ ------------------------------
# Same row set as the per-class cells above, so summing n_dep over the cells still
# reproduces n_depleted -- 04_fitness_genomewide/01 computes over exactly those rows.
SIG <- data.table::fread(
  "results/04_fitness_genomewide/01_overall_sig_counts/sig_summary.csv")
.s <- function(dir) SIG[column == "FDR" & direction == dir][1]
n_scored   <- .s("any")$n
n_sig_any  <- .s("any")$n_sig
n_depleted <- .s("depleted")$n_sig
n_enriched <- .s("enriched")$n_sig
## fractions from the COUNTS, not from sig_summary.csv's frac_sig column. fwrite
## writes it at ~15 significant digits, so reading it back loses the last digit of the
## double -- 0.05838339368672214 came back as 0.0583833936867221. The counts are exact
## integers in that file; dividing here reproduces the original bit for bit. The rule
## that keeps coming up: single-source the counts, derive the rates.
frac_depleted <- n_depleted / n_scored
frac_enriched <- n_enriched / n_scored
frac_sig_any  <- n_sig_any  / n_scored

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
n_noncoding_dep <- sum(abstract_rates[class == "noncoding", n_dep])
n_noncoding     <- sum(abstract_rates[class == "noncoding", n_total])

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
ess_rows <- abstract_rates[essential == TRUE]
for (i in seq_len(nrow(ess_rows))) {
  cat(sprintf("  %-15s essential:  %.1f%%  (%s / %s)\n",
              ess_rows$class[i],
              100 * ess_rows$n_dep[i] / ess_rows$n_total[i],
              format(ess_rows$n_dep[i],   big.mark = ","),
              format(ess_rows$n_total[i], big.mark = ",")))
}
cat("\nPer-class non-essential-gene rates (for floor framing):\n")
ne_rows <- abstract_rates[essential == FALSE]
for (i in seq_len(nrow(ne_rows))) {
  cat(sprintf("  %-15s non-essential: %.1f%%  (%s / %s)\n",
              ne_rows$class[i],
              100 * ne_rows$n_dep[i] / ne_rows$n_total[i],
              format(ne_rows$n_dep[i],   big.mark = ","),
              format(ne_rows$n_total[i], big.mark = ",")))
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
