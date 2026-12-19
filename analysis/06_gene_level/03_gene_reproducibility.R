## Gene-level reproducibility across the two independent CBE screens.
## The screen was performed twice (screen_121725, screen_042326). We recompute
## the joint-FE gene effect INDEPENDENTLY on each screen's per-guide estimates
## and correlate them, to show gene-level aggregation is reproducible (and much
## tighter than the noisier variant level). Feeds Figure 2A (per-replicate
## scatter, GAL / UNG1 overlaid) and a live reproducibility statistic.
## Output: results/06_gene_level/03_gene_reproducibility/
source("load_frozen.R")
suppressPackageStartupMessages({library(data.table)})
## devtools::load_all() was here, guarded on compute_gene_level_joint. The comment
## below records that this script switched away from that function on 2026-08-28,
## so the guard had nothing left to load. No package is needed.
source("_scaffolds/class_balanced_score.R")
OUT <- ms_results("06_gene_level", "03_gene_reproducibility")

d <- data.table::copy(cbe_df)

## Class-balanced gene effect on one screen's (estimate, std.error) pair.
## Switched from compute_gene_level_joint 2026-08-28 so the reproducibility panel
## reports the same estimator as the section it illustrates. The scaffold takes
## whatever rows it is given, so a per-screen split needs only the column swap.
gene_effect_one_screen <- function(est_col, se_col) {
  dd <- copy(d)[is_variant_rep == TRUE]
  dd[, `:=`(estimate = get(est_col), std.error = get(se_col))]
  cb_gene_stat(dd)[, .(GENEID, alias, essential, n, effect, z = t)]
}
g1 <- gene_effect_one_screen("estimate_screen_121725", "std.error_screen_121725")
g2 <- gene_effect_one_screen("estimate_screen_042326", "std.error_screen_042326")

m <- merge(g1, g2, by = c("GENEID", "alias", "essential"), suffixes = c("_1", "_2"))
m <- m[is.finite(effect_1) & is.finite(effect_2) & is.finite(z_1) & is.finite(z_2)]
setnames(m, c("effect_1", "effect_2", "z_1", "z_2"),
         c("effect_screen1", "effect_screen2", "z_screen1", "z_screen2"))
fwrite(m, file.path(OUT, "gene_effect_per_screen.csv"))

## variant-level cross-screen correlation (the baseline gene-level beats):
## per-variant representative estimate correlated across the two screens.
v <- d[is_variant_rep == TRUE &
       is.finite(estimate_screen_121725) & is.finite(estimate_screen_042326)]
variant_n <- nrow(v)
.vp <- cor.test(v$estimate_screen_121725, v$estimate_screen_042326)
variant_pearson   <- unname(.vp$estimate)
variant_pearson_p <- .vp$p.value
variant_spearman <- cor(v$estimate_screen_121725, v$estimate_screen_042326,
                        method = "spearman")

## wide single row: unsuffixed = effect metric (manuscript reads these); *_z = z
stats <- data.table(
  n_genes            = nrow(m),
  pearson_r          = cor(m$effect_screen1, m$effect_screen2),
  pearson_p          = cor.test(m$effect_screen1, m$effect_screen2)$p.value,
  spearman_rho       = cor(m$effect_screen1, m$effect_screen2, method = "spearman"),
  sign_concordance   = mean(sign(m$effect_screen1) == sign(m$effect_screen2)),
  pearson_r_z        = cor(m$z_screen1, m$z_screen2),
  spearman_rho_z     = cor(m$z_screen1, m$z_screen2, method = "spearman"),
  sign_concordance_z = mean(sign(m$z_screen1) == sign(m$z_screen2)),
  variant_n          = variant_n,
  variant_pearson_r  = variant_pearson,
  variant_pearson_p  = variant_pearson_p,
  variant_spearman_rho = variant_spearman)
fwrite(stats, file.path(OUT, "gene_reproducibility_stats.csv"))
cat("== gene-level reproducibility across the two screens ==\n"); print(stats)
