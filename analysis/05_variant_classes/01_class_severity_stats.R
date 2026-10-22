## Severity + essentiality statistics for the Fig 1C paragraph. Every REPORTED
## statistic is a plain logistic on the one callset,
## depleted_raw := FDR < 0.05 & estimate < 0.
## One statistic per claim (NOT pairwise):
##   severity     = omnibus LRT for consequence class (depleted ~ class)
##   essentiality = drop-one LRT for essentiality
##   interaction  = class × essential LRT (do the two compound?)
##
## SENSITIVITY (`_cov`): the SAME model suite on the SAME measured outcome, with
## the four editing nuisances entered as COVARIATE TERMS —
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts) plus two off-target indicators,
## assembled by ms_final4/_scaffolds/editing_covariates.R. The
## covariates are carried in BOTH arms of every LRT, so each test stays a clean
## drop-one test of its own term net of editing. The callset is never recalled.
##
## The `pct_cov` column is the class × essential rate PREDICTED by the
## covariate-augmented model at the covariate mean. Same fixed callset, editing
## held at a common value — this is the display companion the figures sibling plots.
## Outputs: results/05_variant_classes/01_class_severity_stats/
##            summary.csv
##            syn_vs_nonsyn_adjusted.csv           (filenames kept; they carry
##            adjusted_class_essential_rates.csv    both p_* and p_*_cov)

suppressPackageStartupMessages({ library(data.table) })
source("load_frozen.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
OUT <- ms_results("05_variant_classes", "01_class_severity_stats")

CLASSES <- c("nonsynonymous", "stop_gained", "synonymous", "noncoding")
d   <- copy(cbe_df)[is_variant_rep == TRUE]
d   <- d[CONSEQUENCE %in% CLASSES & !is.na(essential)]

d[, depleted_raw := as.integer(FDR < 0.05 & estimate < 0)]
d[, class := relevel(factor(CONSEQUENCE), ref = "synonymous")]
d[, ess   := as.integer(essential %in% TRUE)]

## editing-nuisance covariate terms for the `_cov` sensitivity refits
.ec <- attach_editing_covariates(d); d <- .ec$d
COV     <- .ec$cov
COV_RHS <- .ec$rhs
.plus   <- function(rhs, cov) if (cov) paste(rhs, "+", COV_RHS) else rhs

## The full model suite on the measured outcome. Called twice: once plain
## (reported) and once with the editing covariates in every arm (sensitivity), so
## the sensitivity analysis is the same arithmetic rather than a separate argument.
suite <- function(cov = FALSE) {
  y     <- "depleted_raw"
  f_int <- glm(reformulate(.plus("class * ess", cov), y), d, family = binomial())
  f_add <- glm(reformulate(.plus("class + ess", cov), y), d, family = binomial())
  lrt   <- anova(f_add, f_int, test = "LRT")
  sev   <- anova(glm(reformulate(.plus("ess",   cov), y), d, family = binomial()), f_add, test = "LRT")
  essl  <- anova(glm(reformulate(.plus("class", cov), y), d, family = binomial()), f_add, test = "LRT")
  w     <- summary(f_add)$coef["ess", ]
  list(int_chisq = lrt[["Deviance"]][2], int_df = lrt[["Df"]][2], int_p = lrt[["Pr(>Chi)"]][2],
       sev_chisq = sev[["Deviance"]][2], sev_df = sev[["Df"]][2], sev_p = sev[["Pr(>Chi)"]][2],
       ess_chisq = essl[["Deviance"]][2], ess_df = essl[["Df"]][2], ess_p = essl[["Pr(>Chi)"]][2],
       ess_or = exp(w[1]), ess_wald_p = w[4], fit_int = f_int)
}
R <- suite(cov = FALSE)   # reported
A <- suite(cov = TRUE)    # sensitivity: editing nuisances as covariate terms

## ── adjacent-class contrasts, raw and covariate-adjusted ─────────────────────
## The body claims an ORDERING, not just that class matters, and tests it rung by rung
## with Fisher on the pooled counts. The severity LRT above is the omnibus version and
## cannot stand in for that: it says the four classes differ somewhere. So each rung gets
## its own logistic on the two classes involved, pooled across essentiality to match the
## Fisher it accompanies, fitted with and without the editing covariates.
ORDER <- c("stop_gained", "nonsynonymous", "noncoding", "synonymous")
.rung <- function(hi, lo, cov) {
  s2 <- d[CONSEQUENCE %chin% c(hi, lo)]
  s2[, cl2 := factor(CONSEQUENCE, levels = c(lo, hi))]     # lo is the reference
  f  <- glm(reformulate(.plus("cl2", cov), "depleted_raw"), s2, family = binomial())
  co <- summary(f)$coef[paste0("cl2", hi), ]
  ## unname inside: c(or = exp(co[1])) inherits the coef name and yields "or.Estimate",
  ## so the lookup by "or" returns NA.
  c(or = unname(exp(co[1])), p = unname(co[4]), n = nrow(s2))
}
adj <- rbindlist(lapply(seq_len(length(ORDER) - 1L), function(i) {
  hi <- ORDER[i]; lo <- ORDER[i + 1L]
  r <- .rung(hi, lo, FALSE); a2 <- .rung(hi, lo, TRUE)
  data.table(step = paste(hi, "vs", lo), n = unname(r["n"]),
             or = unname(r["or"]), p = unname(r["p"]),
             or_cov = unname(a2["or"]), p_cov = unname(a2["p"]))
}))
fwrite(adj, file.path(OUT, "adjacent_class_contrasts.csv"))
cat("\n=== adjacent-class contrasts (pooled), raw and covariate-adjusted ===\n")
print(adj[, .(step, n, or = round(or, 2), p = signif(p, 3),
              or_cov = round(or_cov, 2), p_cov = signif(p_cov, 3))], class = FALSE)

## class × essentiality depletion rates (Fig 1C): the MEASURED rate is reported.
## pct_cov = the same rate predicted by the covariate-augmented class × essential
## model at the covariate mean (all standardized covariates 0), i.e. editing held
## at a common value on the SAME callset.
## n_dep comes from the data, NOT from round(n * raw_pct / 100). Reconstructing it
## from a percentage already rounded to 2 dp moves counts by one or two -- 2104 for
## 2103, 3014 for 3015 -- which is exactly the kind of silent drift this table exists
## to prevent.
rate_rows <- d[, .(raw_pct = round(100 * mean(depleted_raw), 2),
                   n = .N, n_dep = sum(depleted_raw)),
               by = .(class = as.character(CONSEQUENCE),
                      essential = ifelse(ess == 1L, "essential", "non-essential"))]
.grid <- unique(d[, .(class, ess)])
for (cc in COV) .grid[[cc]] <- 0
.grid[, `:=`(class_chr = as.character(class),
             essential = ifelse(ess == 1L, "essential", "non-essential"),
             pct_cov = round(100 * predict(A$fit_int, .grid, type = "response"), 2))]
rate_rows <- merge(rate_rows, .grid[, .(class = class_chr, essential, pct_cov)],
                   by = c("class", "essential"), all.x = TRUE)

## per-class essential-vs-non-essential Wald test, measured callset + `_cov` refit
ess_test <- rbindlist(lapply(CLASSES, function(cl) {
  dc <- d[CONSEQUENCE == cl]
  co  <- summary(glm(depleted_raw ~ ess, dc, family = binomial()))$coef["ess", ]
  coa <- summary(glm(reformulate(.plus("ess", TRUE), "depleted_raw"), dc,
                     family = binomial()))$coef["ess", ]
  data.table(class = cl,
             or_ess     = round(exp(co[1]),  2), p_ess     = signif(co[4],  3),
             or_ess_cov = round(exp(coa[1]), 2), p_ess_cov = signif(coa[4], 3))
}))
rate_rows <- merge(rate_rows, ess_test, by = "class", all.x = TRUE)

## THE NON-TARGETING CONTROL ROW LIVES HERE, 2026-10-21, because this is the script
## that computes depletion rates. It was computed TWICE before: abstract_numbers.R
## derived it for per_class_rates.csv (as a rounded STRING, "2.4%", no interval) and
## 08_noncoding/02_noncoding_rates_and_loci.R derived it again for its pooled table
## (numeric, with a Clopper-Pearson interval). One number, two code paths, two main
## figures -- fig1C took the first and fig2A the second. Both now read this row.
##
## n_dep and the interval are emitted for EVERY row, not just the control, so a reader
## that wants the counts behind a rate does not have to go to a different table for it.
## The covariate columns are NA for the control: there is no class x essentiality model
## for guides that target nothing, and filling them would invent a fit.
rg <- as.data.table(rguide_df)[!is.na(estimate) & !is.na(FDR)]
.rgd <- sum(rg$FDR < 0.05 & rg$estimate < 0); .rgn <- nrow(rg)
.rgb <- binom.test(.rgd, .rgn)$conf.int
rate_rows <- rbind(rate_rows,
  data.table(class = "rguide_control", essential = NA_character_,
             raw_pct = round(100 * .rgd / .rgn, 2), n = .rgn, pct_cov = NA_real_,
             or_ess = NA_real_, p_ess = NA_real_, or_ess_cov = NA_real_,
             p_ess_cov = NA_real_, n_dep = .rgd), fill = TRUE)
rate_rows[, `:=`(lo = NA_real_, hi = NA_real_)]
rate_rows[class == "rguide_control", `:=`(lo = 100 * .rgb[1], hi = 100 * .rgb[2])]
fwrite(rate_rows, file.path(OUT, "adjusted_class_essential_rates.csv"))

## synonymous-vs-nonsynonymous depletion contrast within each essentiality
## stratum (reference = synonymous), measured callset + `_cov` refit.
## "pooled" is added because the body quotes the contrast pooled across essentiality
## (the 2.2-fold, 5.6% vs 2.5%); the two strata alone leave that number without a
## companion.
syn_nsy <- rbindlist(lapply(c(TRUE, FALSE, NA), function(e) {
  dc <- if (is.na(e)) d[CONSEQUENCE %in% c("synonymous", "nonsynonymous")]
        else d[ess == as.integer(e) & CONSEQUENCE %in% c("synonymous", "nonsynonymous")]
  dc[, cls2 := relevel(droplevels(factor(CONSEQUENCE)), ref = "synonymous")]
  g <- function(cov) summary(glm(reformulate(.plus("cls2", cov), "depleted_raw"), dc,
                              family = binomial()))$coef["cls2nonsynonymous", ]
  co <- g(FALSE); coa <- g(TRUE)
  data.table(essential = if (is.na(e)) "pooled" else ifelse(e, "essential", "non-essential"),
             n = nrow(dc),
             or_nsy_vs_syn     = round(exp(co[1]),  2), p_raw = signif(co[4],  3),
             or_nsy_vs_syn_cov = round(exp(coa[1]), 2), p_cov = signif(coa[4], 3))
}))
fwrite(syn_nsy, file.path(OUT, "syn_vs_nonsyn_adjusted.csv"))
cat("\n=== synonymous vs nonsynonymous (reported = p_raw; p_cov = sensitivity) ===\n"); print(syn_nsy)
cat("\n=== class × essentiality depletion rates (Fig 1C) ===\n"); print(rate_rows)

sm <- data.table(
  metric = c("interaction_chisq", "interaction_df", "interaction_p",
             "severity_lrt_chisq", "severity_lrt_df", "severity_lrt_p",
             "essential_lrt_chisq", "essential_lrt_df", "essential_lrt_p",
             "essential_or", "essential_wald_p",
             "interaction_p_cov", "severity_lrt_p_cov", "essential_lrt_p_cov",
             "essential_or_cov", "essential_wald_p_cov",
             "n_variants"),
  value  = c(round(R$int_chisq, 1), R$int_df, signif(R$int_p, 3),
             round(R$sev_chisq, 1), R$sev_df, signif(R$sev_p, 3),
             round(R$ess_chisq, 1), R$ess_df, signif(R$ess_p, 3),
             round(R$ess_or, 2), signif(R$ess_wald_p, 3),
             signif(A$int_p, 3), signif(A$sev_p, 3), signif(A$ess_p, 3),
             round(A$ess_or, 2), signif(A$ess_wald_p, 3),
             nrow(d)))
fwrite(sm, file.path(OUT, "summary.csv"))
cat("=== Fig 1C severity + essentiality stats (reported = measured callset;",
    "*_cov = editing nuisances as covariates) ===\n")
print(sm, class = FALSE)
