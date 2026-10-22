## Manuscript Section: "The fitness effects of stop codons in essential
## genes validate our genome-wide base editor screen"
##
## Reports the manuscript-cited validation numbers in one script:
##   1. essential-PTC counts + OR vs all-other-variants for sig depletion
##   2. cross-screen Spearman with Schubert 2022 (`T24h_log2fc` via `olga_guides`)
##   3. independent-guide concordance for essential PTC / all PTC / all variants
##
## All three sections are on the MEASURED per-guide effect (`estimate`) with the ONE
## callset (FDR < 0.05, direction from sign(estimate)). Section 2 additionally
## carries a `_cov` sensitivity that adds the editing nuisances as covariate terms
## to a linear model of that same measured effect.
##
## Inputs: cbe_df.qs;
##         results/abstract_numbers/per_class_rates.csv
##         (written by abstract_numbers.R, which must run first)
## Outputs: results/06_gene_level/01_ptc_essential_validation/
##            essential_ptc_counts.csv
##            schubert_correlation.csv
##            guide_guide_concordance.csv
source("load_frozen.R")

source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({library(data.table)})

OUT <- ms_results("06_gene_level", "01_ptc_essential_validation")

## Per-guide table, one row per guide keyed by gUID. Every guide is kept (no
## is_variant_rep collapse): the concordance in section 3 needs the non-
## representative replicate guides.
cbe_g <- data.table::copy(cbe_df)
## editing-nuisance covariate terms for the `_cov` sensitivity model in section 2
.ec <- attach_editing_covariates(cbe_g); cbe_g <- .ec$d
COV     <- .ec$cov
COV_RHS <- .ec$rhs

## --- 1. Essential PTC sig counts -------------------------------------------
## SINGLE SOURCE: per-class significant-depletion counts come from the one
## canonical per-class table written by abstract_numbers.R (run before this
## script). Deriving the PTC counts from that table -- rather than recomputing
## them here -- keeps these validation ORs consistent with the DFE hierarchy
## paragraph, which reads the same per_class_rates.csv.
pcr <- data.table::fread(
  "results/abstract_numbers/per_class_rates.csv")  # class, essential, rate_pct, n_dep, n_total
mk <- function(lbl, n_dep, n_total)
  tibble::tibble(label = lbl, n = n_total, alpha = 0.05,
                 column = "FDR", direction = "depleted",
                 n_sig = n_dep, frac_sig = n_dep / n_total)

ess  <- pcr[class == "PTC" & essential == TRUE]
ness <- pcr[class == "PTC" & essential == FALSE]
s_ess  <- mk("essential PTC guides",     ess$n_dep,  ess$n_total)
## "all other variants" = the full scored universe minus essential PTC.
s_oth  <- mk("all other variants",
             sum(pcr$n_dep) - ess$n_dep, sum(pcr$n_total) - ess$n_total)
## Non-essential PTC guides -- for the direct PTC essential-vs-non-essential
## contrast (sharper than "all other variants" which mixes classes).
s_ness <- mk("non-essential PTC guides", ness$n_dep, ness$n_total)

## OR for sig depletion: essential PTC vs all other variants
tab <- matrix(c(s_ess$n_sig, s_ess$n - s_ess$n_sig,
                s_oth$n_sig, s_oth$n - s_oth$n_sig),
              nrow = 2, byrow = TRUE,
              dimnames = list(c("essential PTC", "other"),
                              c("sig_depleted", "not")))
or <- epitools::oddsratio(tab, method = "wald")
or_est <- or$measure[2, "estimate"]
or_lo  <- or$measure[2, "lower"]
or_hi  <- or$measure[2, "upper"]
or_p   <- or$p.value[2, "fisher.exact"]
cat(sprintf("\nEssential PTC vs other — OR = %.2f (95%% CI %.2f-%.2f), Fisher P = %.2g\n",
            or_est, or_lo, or_hi, or_p))

## Direct contrast: essential PTC vs non-essential PTC.
tab_pp <- matrix(c(s_ess$n_sig,  s_ess$n  - s_ess$n_sig,
                   s_ness$n_sig, s_ness$n - s_ness$n_sig),
                 nrow = 2, byrow = TRUE,
                 dimnames = list(c("essential PTC", "non-essential PTC"),
                                 c("sig_depleted", "not")))
or_pp <- epitools::oddsratio(tab_pp, method = "wald")
or_pp_est <- or_pp$measure[2, "estimate"]
or_pp_lo  <- or_pp$measure[2, "lower"]
or_pp_hi  <- or_pp$measure[2, "upper"]
or_pp_p   <- or_pp$p.value[2, "fisher.exact"]
cat(sprintf("Essential PTC vs non-essential PTC — OR = %.2f (95%% CI %.2f-%.2f), Fisher P = %.2g\n",
            or_pp_est, or_pp_lo, or_pp_hi, or_pp_p))

data.table::fwrite(
  dplyr::bind_rows(s_ess, s_oth, s_ness) |>
    dplyr::mutate(or_essPTC_vs_other     = c(or_est,    NA, NA),
                  or_ci_lo                = c(or_lo,    NA, NA),
                  or_ci_hi                = c(or_hi,    NA, NA),
                  fisher_p                = c(or_p,     NA, NA),
                  or_essPTC_vs_nessPTC    = c(or_pp_est, NA, NA),
                  or_pp_ci_lo             = c(or_pp_lo,  NA, NA),
                  or_pp_ci_hi             = c(or_pp_hi,  NA, NA),
                  fisher_pp_p             = c(or_pp_p,   NA, NA)),
  file.path(OUT, "essential_ptc_counts.csv"))

## --- 2. Cross-screen correlation with Schubert 2022 (T24h_log2fc) ----------
## Load Schubert 2022 supplementary data directly -- there is no live R/
## loader for this file at the moment. Source: eLife 79525 Fig 2 data 2.
## Vendored published data (Schubert et al. 2022, eLife 79525, fig. 2 source data 2).
schubert_xlsx <- ms_external("schubert_2022", "elife-79525-fig2-data2-v1.xlsx")
stopifnot(file.exists(schubert_xlsx))
olga_ptc <- as.data.table(readxl::read_xlsx(schubert_xlsx, sheet = "Sheet1"))[set == "eStops"]
## Emitted on BOTH scales, on the MEASURED per-guide effect. The manuscript quotes
## the RAW PEARSON: this is the third of three reproducibility/accuracy pillars and
## the other two report Pearson on the raw effect, so the external comparison has to
## match or the three are not on a common footing.
##
## SENSITIVITY (`_cov`): a correlation has no covariate form, so the companion is a
## LINEAR MODEL of the MEASURED per-guide effect on T24h_log2fc plus the editing
## nuisances (activity, edit count, tiered off-window burden), over the same guides.
## It replaces the former residualised-effect companions, which correlated a
## pre-adjusted effect instead of adding the nuisances to the model.
sg <- unique(cbe_g, by = "guide")[, c("guide", "estimate", COV), with = FALSE]
cor_df <- merge(sg, olga_ptc[, .(guide, T24h_log2fc)], by = "guide")
cor_df <- cor_df[!is.na(estimate) & !is.na(T24h_log2fc)]
cc <- function(x, y, m) cor.test(x, y, method = m)
p_raw <- cc(cor_df$estimate, cor_df$T24h_log2fc, "pearson")
s_raw <- cc(cor_df$estimate, cor_df$T24h_log2fc, "spearman")
.lf <- lm(as.formula(paste("estimate ~ T24h_log2fc +", COV_RHS)), data = cor_df)
.lc <- summary(.lf)$coef["T24h_log2fc", ]
.pr <- .lc[3] / sqrt(.lc[3]^2 + stats::df.residual(.lf))
cat(sprintf(paste0("\n[Schubert 2022 cross-screen] n=%d\n",
                   "  Pearson  raw r   = %.3f (p = %.2g)\n",
                   "  Spearman raw rho = %.3f (p = %.2g)\n",
                   "  [sensitivity] lm(estimate ~ T24h + editing covariates): partial r = %.3f (p = %.2g)\n"),
            nrow(cor_df), p_raw$estimate, p_raw$p.value,
            s_raw$estimate, s_raw$p.value, .pr, .lc[4]))
data.table::fwrite(
  tibble::tibble(n = nrow(cor_df),
                 pearson_raw   = unname(p_raw$estimate), pearson_raw_p  = p_raw$p.value,
                 spearman_raw  = unname(s_raw$estimate), spearman_raw_p = s_raw$p.value,
                 lm_beta_cov   = unname(.lc[1]), partial_r_cov = unname(.pr),
                 p_lm_cov      = unname(.lc[4])),
  file.path(OUT, "schubert_correlation.csv"))

## --- 3. Independent-guide concordance ---------------------------------------
## Guides targeting the same focal edit (gEdit) are technical replicates; their
## agreement on the measured effect measures guide-independence of the screen.
## Three nested strata: essential PTCs (strongest signal), all PTC, all variants.
concord_for <- function(label, sub) {
  s <- sub[, .(gEdit, guide, estimate)]
  pairs <- merge(s, s, by = "gEdit", allow.cartesian = TRUE,
                 suffixes = c(".1", ".2"))[guide.1 < guide.2]
  if (!nrow(pairs)) return(NULL)
  ct <- cor.test(pairs$estimate.1, pairs$estimate.2, method = "spearman")
  cat(sprintf("\n[independent-guide concordance: %s]\n", label))
  cat(sprintf("  variants with >=2 guides: %d   pairs: %d\n",
              uniqueN(pairs$gEdit), nrow(pairs)))
  cat(sprintf("  Spearman rho = %.3f   p = %.2g\n", ct$estimate, ct$p.value))
  data.table(scope = label, n_variants = uniqueN(pairs$gEdit), n_pairs = nrow(pairs),
             spearman_rho = unname(ct$estimate), p = ct$p.value)
}
ge2 <- function(d) {
  d <- d[!is.na(gEdit)]
  d[gEdit %in% d[, .(n = uniqueN(guide)), by = gEdit][n >= 2, gEdit]]
}

ptc_ess <- ge2(cbe_g[CONSEQUENCE == "stop_gained" & essential %in% TRUE])
ptc_all <- ge2(cbe_g[CONSEQUENCE == "stop_gained"])
all_var <- ge2(cbe_g)

concord_tbl <- rbindlist(list(
  concord_for("essential PTC",   ptc_ess),
  concord_for("all PTC",         ptc_all),
  concord_for("all variants",    all_var)))
data.table::fwrite(concord_tbl, file.path(OUT, "guide_guide_concordance.csv"))

cat(sprintf("\nsaved to %s/\n", OUT))
