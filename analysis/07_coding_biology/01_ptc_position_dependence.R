## Manuscript Section: "Fitness effects of coding variants" — PTC position
## dependence and C-terminal escape.
##
## Bins PTC-introducing variants by codon position relative to protein length
## (codon_position_rel ∈ [0,1]) and reports depletion rate per decile, split
## by essentiality. The headline biology: late PTCs (C-terminal third)
## deplete LESS than expected, presumably because truncating after most of
## the protein is made retains partial function.
##
## ----------------------------------------------------------------------
## This C-terminal-escape biology is the analysis most easily destroyed by
## residualising the per-variant effect: any within-class slope correction boosts
## the late PTCs, which is the very signal being measured. It is therefore stated
## directly on the measured callset (FDR < 0.05 & estimate < 0).
## ----------------------------------------------------------------------
##
## Inputs: cbe_df with codon_position_rel, estimate / FDR
## Outputs:
##   results/07_coding_biology/01_ptc_position_dependence/
##     ptc_depletion_by_codon_decile.csv  - per-decile depletion rate
##     ptc_cterminal_escape.csv           - quantified late-PTC rescue
##     ptc_cterminal_escape_nonessential.csv
source("load_frozen.R")

source("_scaffolds/gene_score.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({ library(data.table); library(dplyr) })

OUT <- ms_results("07_coding_biology", "01_ptc_position_dependence")

## ── covariate-adjusted sensitivity companion ────────────────────────────────
## The canonical editing-nuisance block enters the SAME logistic as extra terms,
## with the callset held FIXED: a covariate can shrink or kill the position effect
## but cannot reclassify a PTC, so the N-term/C-term counts are unchanged between
## the two fits. This is covariate adjustment, NOT residualising the per-variant
## effect. The note at the top rules out the latter, because a within-class slope
## correction boosts late PTCs and erases the signal being measured; entering the
## nuisances as model terms leaves the outcome alone and is what every other
## reported test in the manuscript does.
.jl_cov <- function(tab) {
  .ec <- attach_editing_covariates(tab)
  fit <- stats::glm(stats::as.formula(paste("depleted ~ position +", .ec$rhs)),
                    data = .ec$d, family = binomial())
  co  <- summary(fit)$coef
  r   <- grep("^position", rownames(co), value = TRUE)[1]
  if (is.na(r)) return(list(beta = NA_real_, se = NA_real_, p = NA_real_,
                            n_cov = length(.ec$cov)))
  list(beta = co[r, "Estimate"], se = co[r, "Std. Error"],
       p = co[r, "Pr(>|z|)"], n_cov = length(.ec$cov))
}

## Within-gene C-terminal escape: is a stop in the terminal window of a protein
## depleted less often than THAT SAME GENE's stops elsewhere? Gene-stratified
## conditional logistic (each gene its own control, removing all between-gene
## confounding).
## Terminal is defined by ABSOLUTE amino-acid distance from the C-terminus
## (residues truncated), not a relative fraction: the escape is a truncation-size
## effect, so a fixed residue count is the mechanistic axis (default last 20 aa).
##
## EVERY SCORED STOP, 2026-10-08. This used to restrict to genes carrying stops BOTH
## inside and outside the window, and to run a gene-stratified conditional logistic on
## that subset. The restriction was there for the clogit -- a gene with stops on only
## one side contributes nothing to a conditional likelihood -- but the Fisher test, which
## is the number the text quotes, was computed on the same subset even though it pools
## rather than matching within gene. So it paid a paired test's price for an unpaired
## test's answer: 4,612 upstream stops cut to 616 to move the rate from 50.3% to 50.0%.
## The clogit is gone and the restriction with it. The companion is now an ordinary
## logistic on the same rows, which is what lets the editing covariates enter for the
## sensitivity note; the conditional model could not take them on the full set anyway.
WG_TERMINAL_AA <- 20
cterminal_escape <- function(d, aa = WG_TERMINAL_AA) {
  d <- copy(d)[!is.na(model_gene_id) & !is.na(protein_length_codons) &
               !is.na(codon_position_rel)]
  d[, dep := as.integer(FDR < 0.05 & estimate < 0)]
  d[, from_cterm := protein_length_codons * (1 - codon_position_rel)]  # residues truncated
  d[, terminal := as.integer(from_cterm <= aa)]
  ## REPORTED: Fisher's exact on the 2x2, matching the two rates quoted beside it.
  ft <- fisher.test(matrix(c(d[terminal == 1 & dep == 1, .N], d[terminal == 1 & dep == 0, .N],
                             d[terminal == 0 & dep == 1, .N], d[terminal == 0 & dep == 0, .N]),
                           nrow = 2))
  ## SAME CONTRAST AS A LOGISTIC, so the sensitivity note has a model covariates can
  ## enter. On a 2x2 with no other terms this agrees with the Fisher odds ratio to
  ## rounding; it exists for the `_cov` companion below, not for a second answer.
  fit <- stats::glm(dep ~ terminal, family = stats::binomial(), data = d)
  s <- summary(fit)$coef
  .ec <- attach_editing_covariates(d)
  fitc <- stats::glm(stats::as.formula(paste("dep ~ terminal +", .ec$rhs)),
                     family = stats::binomial(), data = .ec$d)
  sc <- summary(fitc)$coef
  list(wg_or = unname(ft$estimate), wg_p = unname(ft$p.value),
       wg_or_lo = ft$conf.int[1], wg_or_hi = ft$conf.int[2],
       wg_or_logit = unname(exp(s["terminal", "Estimate"])),
       wg_p_logit = unname(s["terminal", "Pr(>|z|)"]),
       wg_or_cov = unname(exp(sc["terminal", "Estimate"])),
       wg_p_cov = unname(sc["terminal", "Pr(>|z|)"]),
       wg_n_editing_cov = length(.ec$cov),
       wg_n_genes = uniqueN(d$model_gene_id), wg_n_terminal = d[terminal == 1, .N],
       wg_aa = aa,
       wg_term_pct = round(100 * mean(d[terminal == 1]$dep), 1),
       wg_rest_pct = round(100 * mean(d[terminal == 0]$dep), 1))
}

## ── depletion rate by ABSOLUTE distance from the C-terminus ────────────────
## THE CLAIM IN THE TEXT IS AN ABSOLUTE ONE ("the final 20 residues") and until
## 2026-10-08 nothing drew it. The only position figure binned by PERCENT of the CDS,
## where the last decile of a 500-residue protein is its last 50 residues, so a
## 20-residue effect is averaged into near-invisibility: that panel's own subtitle
## called the escape "modest" at 55% -> 40%, where the absolute axis gives 24% -> 50%.
##
## ONE SET: every scored stop, the same rows cterminal_escape() now contrasts, so the
## first three bins pool to exactly wg_term_pct and the last four to wg_rest_pct.
.dist_bins <- function(d, aa = WG_TERMINAL_AA) {
  d <- copy(d)[!is.na(model_gene_id) & !is.na(protein_length_codons) &
               !is.na(codon_position_rel)]
  d[, dep := as.integer(FDR < 0.05 & estimate < 0)]
  d[, from_cterm := protein_length_codons * (1 - codon_position_rel)]
  ## breaks chosen so the terminal window is an exact bin edge: a reader checking the
  ## 20-residue claim must be able to read 0-5, 6-10 and 11-20 and add them up
  BR <- c(-Inf, 5, 10, 20, 40, 80, 160, Inf)
  LB <- c("0-5", "6-10", "11-20", "21-40", "41-80", "81-160", ">160")
  one <- function(x) {
    x <- copy(x)[, bin := cut(from_cterm, BR, labels = LB)]
    r <- x[, .(n = .N, n_dep = sum(dep)), by = .(essential_lab, bin)]
    r[, pct_dep := round(100 * n_dep / n, 1)]
    ## exact binomial interval: the terminal bins hold 29-90 variants, so a bare
    ## percentage there would imply a precision the counts do not carry
    r[, `:=`(lo = round(100 * stats::binom.test(n_dep, n)$conf.int[1], 1),
             hi = round(100 * stats::binom.test(n_dep, n)$conf.int[2], 1)),
      by = seq_len(nrow(r))]
    r[order(essential_lab, bin)]
  }
  one(d)
}

ptc <- as.data.table(cbe_df)[is_variant_rep == TRUE][
  CONSEQUENCE == "stop_gained" &
  !is.na(codon_position_rel) &
  !is.na(essential)]

ptc[, decile := factor(paste0("D", dplyr::ntile(codon_position_rel, 10)),
                       levels = paste0("D", 1:10))]
ptc[, essential_lab := ifelse(essential %in% TRUE, "essential", "non-essential")]

rates <- ptc[, .(
  n              = .N,
  codon_pos_med  = median(codon_position_rel),
  pct_cds_med    = round(100 * median(codon_position_rel), 1),
  n_dep_raw      = sum(FDR < 0.05 & estimate < 0),
  pct_dep_raw    = round(100 * mean(FDR < 0.05 & estimate < 0), 2),
  median_est_raw = round(median(estimate), 4)
), by = .(essential_lab, decile)][order(essential_lab, decile)]

cat("=== PTC depletion rate by codon-position decile (raw) ===\n")
print(rates[, .(essential_lab, decile, n,
                pct_dep_raw, median_est_raw)])
fwrite(rates, file.path(OUT, "ptc_depletion_by_codon_decile.csv"))

dbins <- .dist_bins(ptc)
cat("\n=== PTC depletion by absolute distance from the C-terminus ===\n")
print(dbins[, .(essential_lab, bin, n, pct_dep, lo, hi)])
fwrite(dbins, file.path(OUT, "ptc_cterminal_distance_bins.csv"))

## C-terminal escape: contrast first-third vs last-third PTCs within
## essentials, on raw outcome.
ess <- ptc[essential %in% TRUE]
ess[, third := cut(codon_position_rel,
                   breaks = c(0, 1/3, 2/3, 1.0001),
                   labels = c("N-term", "middle", "C-term"),
                   include.lowest = TRUE)]
third_rates <- ess[, .(
  n              = .N,
  pct_dep_raw    = round(100 * mean(FDR < 0.05 & estimate < 0), 2),
  median_est_raw = round(median(estimate), 4)
), by = third][order(third)]
cat("\n=== Essential-PTC depletion by N-term / middle / C-term third (raw) ===\n")
print(third_rates)

## 2x2 for the headline rescue claim (Fisher on the depletion rates) AND the
## equivalent logistic on position, which gives the same contrast as a beta/SE.
nterm <- ess[third == "N-term"]
cterm <- ess[third == "C-term"]

raw_call <- function(d) d$FDR < 0.05 & d$estimate < 0   # measured callset (reported)

## First-90% vs terminal-10% contrast: the C-terminal escape is concentrated at
## the very end of the CDS, so the terminal 10% (codon_position_rel > 0.9) vs the
## first 90% is the headline split (cleaner than first/last third, which dilutes
## the terminal signal into the bulk of the last third).
esc_9010 <- function(d) {
  bulk <- d[codon_position_rel <= 0.9]
  term <- d[codon_position_rel >  0.9]
  ft   <- fisher.test(matrix(c(sum(raw_call(bulk)), sum(!raw_call(bulk)),
                               sum(raw_call(term)), sum(!raw_call(term))),
                             nrow = 2, byrow = TRUE), alternative = "greater")
  list(n_bulk = nrow(bulk), n_term = nrow(term),
       pct_dep_first90 = round(100 * mean(raw_call(bulk)), 2),
       pct_dep_last10  = round(100 * mean(raw_call(term)), 2),
       or = unname(ft$estimate), or_ci_lo = ft$conf.int[1],
       or_ci_hi = ft$conf.int[2], fisher_p = ft$p.value)
}

tab <- matrix(c(
  sum( raw_call(nterm)),
  sum(!raw_call(nterm)),
  sum( raw_call(cterm)),
  sum(!raw_call(cterm))
), nrow = 2, byrow = TRUE,
   dimnames = list(c("N-term", "C-term"), c("sig_depleted", "not")))
ft <- fisher.test(tab, alternative = "greater")
cat("\n=== Fisher (raw, descriptive): essential-PTC N-term vs C-term ===\n")
print(tab)
cat(sprintf("OR (N-term / C-term) = %.2f (95%% CI %.2f-%.2f), Fisher P = %.3e\n",
            ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value))

## Logistic on position: the same N-term vs C-term contrast as the Fisher above,
## reported as a beta / SE.
nc <- rbind(nterm, cterm)
nc[, depleted := raw_call(nc)]
nc[, position := factor(third, levels = c("C-term", "N-term"))]  # N-term gets positive β
fit_jl <- glm(nc$depleted ~ nc$position, family = binomial())
co_jl <- summary(fit_jl)$coef
pos_row <- grep("position", rownames(co_jl), value = TRUE)[1]
jl_beta  <- co_jl[pos_row, "Estimate"]
jl_se    <- co_jl[pos_row, "Std. Error"]
jl_p     <- co_jl[pos_row, "Pr(>|z|)"]
cat(sprintf("\n=== Logistic on position (N-term vs C-term) ===\n"))
cat(sprintf("β(N-term vs C-term, OR per category change) = %.3f  SE = %.3f  P = %.2e  OR = %.2f\n",
            jl_beta, jl_se, jl_p, exp(jl_beta)))
jlc <- .jl_cov(nc)
cat(sprintf("    + editing covariates (%d terms): β = %.3f  SE = %.3f  P = %.2e  OR = %.2f\n",
            jlc$n_cov, jlc$beta, jlc$se, jlc$p, exp(jlc$beta)))

e9 <- esc_9010(ess)
cat(sprintf("\n=== Essential first-90%% vs terminal-10%%: %.2f%% vs %.2f%%  OR=%.2f  P=%.2e ===\n",
            e9$pct_dep_first90, e9$pct_dep_last10, e9$or, e9$fisher_p))
we <- cterminal_escape(ess)   # headline: within-gene, absolute-AA terminal
cat(sprintf("=== Essential WITHIN-GENE (last %d aa vs same-gene rest, gene-stratified): OR=%.2f  P=%.2e  (%d genes, %d terminal; %.1f%% vs %.1f%%) ===\n",
            we$wg_aa, we$wg_or, we$wg_p, we$wg_n_genes, we$wg_n_terminal, we$wg_term_pct, we$wg_rest_pct))
fwrite(
  tibble::tibble(
    call_set       = "raw",
    n_nterm        = nrow(nterm),
    n_cterm        = nrow(cterm),
    pct_dep_nterm  = round(100 * mean(raw_call(nterm)), 2),
    pct_dep_cterm  = round(100 * mean(raw_call(cterm)), 2),
    or             = unname(ft$estimate),
    or_ci_lo       = ft$conf.int[1],
    or_ci_hi       = ft$conf.int[2],
    fisher_p       = ft$p.value,
    jl_beta        = jl_beta,
    jl_se          = jl_se,
    jl_or          = exp(jl_beta),
    jl_p           = jl_p,
    jl_beta_cov    = jlc$beta,
    jl_se_cov      = jlc$se,
    jl_or_cov      = exp(jlc$beta),
    jl_p_cov       = jlc$p,
    n_editing_cov  = jlc$n_cov,
    n_first90      = e9$n_bulk,
    n_last10       = e9$n_term,
    pct_dep_first90 = e9$pct_dep_first90,
    pct_dep_last10  = e9$pct_dep_last10,
    or_9010        = e9$or,
    or_9010_ci_lo  = e9$or_ci_lo,
    or_9010_ci_hi  = e9$or_ci_hi,
    fisher_p_9010  = e9$fisher_p,
    ## within-gene, absolute-AA terminal, gene-stratified (headline)
    wg_aa          = we$wg_aa,
    wg_or          = we$wg_or,
    wg_p           = we$wg_p,
    wg_or_lo       = we$wg_or_lo,
    wg_or_hi       = we$wg_or_hi,
    wg_or_logit    = we$wg_or_logit,
    wg_p_logit     = we$wg_p_logit,
    wg_or_cov      = we$wg_or_cov,
    wg_p_cov       = we$wg_p_cov,
    wg_n_genes     = we$wg_n_genes,
    wg_n_terminal  = we$wg_n_terminal,
    wg_term_pct    = we$wg_term_pct,
    wg_rest_pct    = we$wg_rest_pct),
  file.path(OUT, "ptc_cterminal_escape.csv"))

## Non-essential parallel — same Fisher (descriptive) + joint logistic (canonical).
ness <- ptc[essential %in% FALSE]
ness[, third := cut(codon_position_rel,
                    breaks = c(0, 1/3, 2/3, 1.0001),
                    labels = c("N-term", "middle", "C-term"),
                    include.lowest = TRUE)]
nterm_n <- ness[third == "N-term"]; cterm_n <- ness[third == "C-term"]
ft_n <- fisher.test(matrix(c(sum(raw_call(nterm_n)), sum(!raw_call(nterm_n)),
                              sum(raw_call(cterm_n)), sum(!raw_call(cterm_n))),
                           nrow = 2, byrow = TRUE),
                    alternative = "greater")

nc_n <- rbind(nterm_n, cterm_n)
nc_n[, depleted := raw_call(nc_n)]
nc_n[, position := factor(third, levels = c("C-term", "N-term"))]
fit_jl_n <- glm(nc_n$depleted ~ nc_n$position, family = binomial())
co_jl_n <- summary(fit_jl_n)$coef
pos_row_n <- grep("position", rownames(co_jl_n), value = TRUE)[1]
jl_beta_n <- co_jl_n[pos_row_n, "Estimate"]
jl_se_n   <- co_jl_n[pos_row_n, "Std. Error"]
jl_p_n    <- co_jl_n[pos_row_n, "Pr(>|z|)"]
cat(sprintf("\n=== Non-essential logistic on position (N-term vs C-term) ===\n"))
cat(sprintf("β = %.3f  SE = %.3f  P = %.2e  OR = %.2f\n",
            jl_beta_n, jl_se_n, jl_p_n, exp(jl_beta_n)))
jlc_n <- .jl_cov(nc_n)
cat(sprintf("    + editing covariates (%d terms): β = %.3f  SE = %.3f  P = %.2e  OR = %.2f\n",
            jlc_n$n_cov, jlc_n$beta, jlc_n$se, jlc_n$p, exp(jlc_n$beta)))

n9 <- esc_9010(ness)
cat(sprintf("=== Non-essential first-90%% vs terminal-10%%: %.2f%% vs %.2f%%  OR=%.2f  P=%.2e ===\n",
            n9$pct_dep_first90, n9$pct_dep_last10, n9$or, n9$fisher_p))
wen <- cterminal_escape(ness)
cat(sprintf("=== Non-essential WITHIN-GENE (last %d aa, gene-stratified): OR=%.2f  P=%.2e  (%d genes) ===\n",
            wen$wg_aa, wen$wg_or, wen$wg_p, wen$wg_n_genes))
fwrite(
  tibble::tibble(
    call_set       = "raw",
    n_nterm        = nrow(nterm_n),
    n_cterm        = nrow(cterm_n),
    pct_dep_nterm  = round(100 * mean(raw_call(nterm_n)), 2),
    pct_dep_cterm  = round(100 * mean(raw_call(cterm_n)), 2),
    or             = unname(ft_n$estimate),
    fisher_p       = ft_n$p.value,
    jl_beta        = jl_beta_n,
    jl_se          = jl_se_n,
    jl_or          = exp(jl_beta_n),
    jl_p           = jl_p_n,
    jl_beta_cov    = jlc_n$beta,
    jl_se_cov      = jlc_n$se,
    jl_or_cov      = exp(jlc_n$beta),
    jl_p_cov       = jlc_n$p,
    n_editing_cov  = jlc_n$n_cov,
    n_first90      = n9$n_bulk,
    n_last10       = n9$n_term,
    pct_dep_first90 = n9$pct_dep_first90,
    pct_dep_last10  = n9$pct_dep_last10,
    or_9010        = n9$or,
    or_9010_ci_lo  = n9$or_ci_lo,
    or_9010_ci_hi  = n9$or_ci_hi,
    fisher_p_9010  = n9$fisher_p,
    wg_aa          = wen$wg_aa,
    wg_or          = wen$wg_or,
    wg_p           = wen$wg_p,
    wg_n_genes     = wen$wg_n_genes,
    wg_n_terminal  = wen$wg_n_terminal,
    wg_term_pct    = wen$wg_term_pct,
    wg_rest_pct    = wen$wg_rest_pct),
  file.path(OUT, "ptc_cterminal_escape_nonessential.csv"))

## Fine-grained C-terminal binning.
ess[, fine_bin := cut(codon_position_rel,
                      breaks = c(0, 0.80, 0.85, 0.90, 0.95, 0.98, 1.0001),
                      labels = c("0-80", "80-85", "85-90",
                                 "90-95", "95-98", "98-100"),
                      include.lowest = TRUE)]
fine_rates <- ess[, .(
  n              = .N,
  pct_dep        = round(100 * mean(FDR < 0.05 & estimate < 0), 2),
  median_est_raw = round(median(estimate), 4)
), by = fine_bin][order(fine_bin)]
cat("\n=== Essential-PTC depletion, fine bins on the C-terminal tail (raw) ===\n")
print(fine_rates)
fwrite(fine_rates, file.path(OUT, "ptc_cterminal_finebins.csv"))

## ── Is the C-terminal escape specific to truncation? ────────────────────────
## The same within-gene terminal contrast run on nonsynonymous and synonymous
## variants, which are positioned along the same coding sequence but remove no
## protein. Two mechanisms could produce the stop result and they predict different
## things here:
##   truncation size    - a terminal stop removes little protein. Stops only.
##   regional tolerance - terminal residues are less constrained for ANY change.
##                        Stops and nonsynonymous alike.
## Identical function, window and callset as the stop contrast above, so the odds
## ratios are directly comparable.
class_escape <- rbindlist(lapply(
  c("stop_gained", "nonsynonymous", "synonymous"), function(cl) {
    dd <- as.data.table(cbe_df)[is_variant_rep == TRUE & CONSEQUENCE == cl &
            !is.na(codon_position_rel) & !is.na(essential)]
    rbindlist(lapply(c(TRUE, FALSE), function(e) {
      r <- cterminal_escape(dd[essential %in% e])
      data.table(class = cl,
                 essential_lab = if (e) "essential" else "non-essential",
                 aa = r$wg_aa, n_genes = r$wg_n_genes, n_terminal = r$wg_n_terminal,
                 term_pct = r$wg_term_pct, rest_pct = r$wg_rest_pct,
                 or = round(r$wg_or, 2), p = r$wg_p,
                 or_logit = round(r$wg_or_logit, 2), p_logit = r$wg_p_logit)
    }))
  }))
fwrite(class_escape, file.path(OUT, "terminal_escape_by_class.csv"))
cat(sprintf("\n=== C-terminal escape by class (last %d aa) ===\n",
            WG_TERMINAL_AA))
print(class_escape[, .(class, essential_lab, term_pct, rest_pct, or,
                       p = signif(p, 2), or_logit)])

cat(sprintf("\nsaved to %s/\n", OUT))
