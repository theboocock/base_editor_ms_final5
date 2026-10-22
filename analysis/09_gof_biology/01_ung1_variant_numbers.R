## UNG1 variant-level numbers for the base-editor-modifier section.
##
## The section rests on variant-level evidence rather than the gene-level score:
## UNG1's gene effect is positive but sits just outside the genome-wide BH cut
## (raw P ~= 0.012, padj ~= 0.052), whereas six of its coding variants clear
## FDR < 0.05 individually and the strongest is among the largest enrichments in
## the screen.
##
## Also emitted, because it constrains the mechanism: the strongest enriched
## variant is a MISSENSE that exceeds every premature stop several-fold, and the
## earliest stop (codon 2) is not significant. Simple loss of function does not
## account for that on its own, so the numbers are reported rather than summarised
## as "truncations strongest", which is true of the mean and false of the maximum.
##
## Output: results/09_gof_biology/01_ung1_variant_numbers/
##           enriched_variants.csv, numbers.csv
source("load_frozen.R")

source("_scaffolds/units.R")  # HOURS_PER_GENERATION, pct_per_gen()
suppressPackageStartupMessages(library(data.table))
OUT <- ms_results("09_gof_biology", "01_ung1_variant_numbers")

UNG1 <- "YML021C"
d <- as.data.table(cbe_df)[is_variant_rep == TRUE]
u <- d[model_gene_id == UNG1 & CONSEQUENCE %in% c("nonsynonymous", "stop_gained") &
       !is.na(estimate) & !is.na(std.error) & std.error > 0 & !is.na(FDR)]
u[, aa      := vapply(gene_aa_id, function(x)
                 if (length(x) && !is.na(x[1])) x[1] else NA_character_, character(1))]
u[, pct_gen := round(pct_per_gen(estimate), 2)]          # s per generation, as a percentage
u[, enr     := FDR < 0.05 & estimate > 0]

enr <- u[enr == TRUE][order(-estimate)]
fwrite(enr[, .(aa, CONSEQUENCE, bases.edited, pct_gen,
               estimate = signif(estimate, 3), FDR = signif(FDR, 3))],
       file.path(OUT, "enriched_variants.csv"))

top      <- enr[1]
top_stop <- enr[CONSEQUENCE == "stop_gained"][1]
w <- 1 / u$std.error^2
nums <- data.table(
  metric = c("n_coding", "n_enriched", "n_enriched_stop", "n_enriched_missense",
             "n_depleted", "protein_len_aa",
             "top_aa", "top_consequence", "top_pct_gen", "top_fdr", "top_bases_edited",
             "top_stop_aa", "top_stop_pct_gen",
             "top_over_top_stop", "wmean_stop_pct_gen", "wmean_missense_pct_gen"),
  value  = c(nrow(u), nrow(enr), nrow(enr[CONSEQUENCE == "stop_gained"]),
             nrow(enr[CONSEQUENCE == "nonsynonymous"]),
             sum(u$FDR < 0.05 & u$estimate < 0, na.rm = TRUE),
             as.character(unique(u$protein_length_codons)[1]),
             top$aa, top$CONSEQUENCE, sprintf("%.2f", top$pct_gen),
             signif(top$FDR, 3), top$bases.edited,
             top_stop$aa, sprintf("%.2f", top_stop$pct_gen),
             sprintf("%.1f", top$estimate / top_stop$estimate),
             sprintf("%.2f", pct_per_gen(weighted.mean(u[CONSEQUENCE == "stop_gained"]$estimate,
                                                 w[u$CONSEQUENCE == "stop_gained"]))),
             sprintf("%.2f", pct_per_gen(weighted.mean(u[CONSEQUENCE == "nonsynonymous"]$estimate,
                                                 w[u$CONSEQUENCE == "nonsynonymous"])))))
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("=== UNG1 enriched variants ===\n"); print(enr[, .(aa, CONSEQUENCE, pct_gen, FDR)])
cat("\n=== numbers ===\n"); print(nums)
cat(sprintf("saved: %s/\n", OUT))
