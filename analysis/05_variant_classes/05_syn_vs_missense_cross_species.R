## Synonymous vs missense selection, split by gene essentiality (BOTH strata).
## Ported from presentations/yeast26/scripts/slide_shen_three_panel.R with two
## changes requested for the manuscript:
##   - depletion called at FDR < 0.05 (slide used nominal p < 0.05)
##   - reported for essential AND non-essential genes (slide was non-essential only)
##
## Panel A (Fig 1D): % depleted (FDR<0.05 & estimate<0), synonymous vs missense.
## Panel B (Fig 1E): % depleted split by whether the ALT allele is observed in
##   another Saccharomyces species (mut_nt_freq_narrow > 0, narrow sensu-stricto
##   tree) vs absent from all of them; Wilcoxon on fitness estimate obs-vs-unobs
##   (little cross-species constraint on synonymous, strong on missense).
##
## Variant-level: one representative guide per focal edit (gEdit) via the
## baked-in effect-independent flag (see R/mark_variant_representative.R).
## Output: results/05_variant_classes/05_syn_vs_missense_cross_species/

## Every REPORTED rate and test is on the one callset,
## depleted_raw := FDR < 0.05 & estimate < 0, and the cross-species Wilcoxon runs
## on the measured effect `estimate` (so `wilcox_p_estimate` means what its name
## says).
##
## SENSITIVITY (`_cov`): each TEST is refit on the SAME outcome with the three
## editing nuisances entered as COVARIATE TERMS —
##   scale(forecast_be_score) + scale(bases.edited)
##   + burden_high_z + burden_other_z + burden_outer_z
## (tiered off-window editable-cytosine counts) plus two off-target indicators,
## assembled by ms_final4/_scaffolds/editing_covariates.R. The
## callset is held fixed, so:
##   * a Fisher table cannot take a covariate, so its companion is a Wald OR/P
##     from a logistic and is named for that (`or_cov` / `wald_p_cov`);
##   * a Wilcoxon cannot take a covariate either, so its companion is a LINEAR
##     MODEL of the measured `estimate` on observed-vs-absent plus the covariates
##     (`lm_beta_cov` / `p_lm_cov`).
##
## Column naming: every statistic here is suffixed `_raw` or `_cov`, so which fit a
## number came from is readable at the call site and nothing defaults to the
## adjusted version. `_raw` is the reported per-unit log-OR on the measured callset;
## `_cov` is the covariate-augmented sensitivity companion. Renamed 2026-08-03 from
## cross_species_adjusted_betas.csv, whose name implied its unsuffixed `beta`/`p`
## were adjusted when they were the raw fit.
suppressPackageStartupMessages({library(data.table)})
source("load_frozen.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
OUT <- ms_results("05_variant_classes", "05_syn_vs_missense_cross_species")

d   <- copy(cbe_df)
d <- d[is_variant_rep == TRUE &
       CONSEQUENCE %in% c("synonymous", "nonsynonymous")]
d[, class := c(synonymous = "synonymous", nonsynonymous = "missense")[CONSEQUENCE]]
d[, ess   := ifelse(essential %in% TRUE, "essential", "non-essential")]
d[, depleted_raw := FDR < 0.05 & estimate < 0]   # reported

## editing-nuisance covariate terms for the `_cov` sensitivity refits
.ec <- attach_editing_covariates(d); d <- .ec$d
COV     <- .ec$cov
COV_RHS <- .ec$rhs

## ── Panel A (Fig 1D): deleterious fraction, syn vs missense, per stratum ──────
rateA <- d[, .(n = .N, n_dep = sum(depleted_raw), pct_dep = round(100 * mean(depleted_raw), 2)),
           by = .(ess, class)]
## Pooled across essentiality (ess = "all"). The manuscript reports the syn-vs-nonsyn
## rate contrast pooled, matching the median comparison in 02c/02e, which is also
## pooled; splitting one and not the other would be a mismatch. The per-stratum rows
## above remain for the essentiality section and Fig 2C.
rateA <- rbind(rateA,
               d[, .(ess = "all", n = .N, n_dep = sum(depleted_raw),
                     pct_dep = round(100 * mean(depleted_raw), 2)), by = class])
fisherA <- rbindlist(lapply(c(sort(unique(d$ess)), "all"), function(e) {
  dc <- if (e == "all") copy(d) else d[ess == e]
  f  <- fisher.test(table(factor(dc$class, c("synonymous", "missense")), dc$depleted_raw))
  ## same contrast, same outcome, editing nuisances as covariates
  dc[, cls2 := relevel(factor(class, c("synonymous", "missense")), ref = "synonymous")]
  ca <- summary(glm(as.formula(paste("depleted_raw ~ cls2 +", COV_RHS)),
                    data = dc, family = binomial()))$coef["cls2missense", ]
  data.table(ess = e, or = unname(f$estimate), p = f$p.value,
             or_cov = exp(unname(ca[1])), wald_p_cov = unname(ca[4]))
}))
fwrite(rateA[order(ess, class)],   file.path(OUT, "deleterious_rates.csv"))
fwrite(fisherA[order(ess)],        file.path(OUT, "deleterious_syn_vs_missense_tests.csv"))

## ── Panel D (Fig 3D): cross-species allele conservation, PER-CLASS metric ────
## missense   -> variant AMINO ACID observed across species (mut_aa_freq_narrow);
##               defined for all bases.edited, so no single-edit restriction.
## synonymous -> variant NUCLEOTIDE observed (mut_nt_freq_narrow); the AA is
##               unchanged so AA-level is uninformative, and nt lookup is defined
##               only for single-nucleotide edits (bases.edited==1) for now.
d[, xsp_freq := fcase(CONSEQUENCE == "nonsynonymous", mut_aa_freq_narrow,
                      CONSEQUENCE == "synonymous",    mut_nt_freq_narrow,
                      default = NA_real_)]
b <- d[!is.na(xsp_freq)]
b[, observed := ifelse(xsp_freq > 0, "observed", "unobserved")]
rateB <- b[, .(n = .N, n_dep = sum(depleted_raw), pct_dep = round(100 * mean(depleted_raw), 2)),
           by = .(ess, class, observed)]
## REPORTED: Wilcoxon on the MEASURED effect + Fisher on the measured callset.
## SENSITIVITY (`_cov`): the same two contrasts on the same measured quantities
## with the editing nuisances as covariate terms — a linear model of `estimate`
## for the Wilcoxon, a logistic Wald for the Fisher.
testB <- rbindlist(lapply(split(seq_len(nrow(b)), b[, .(ess, class)], drop = TRUE), function(i) {
  bc <- b[i]
  o  <- bc$estimate[bc$observed == "observed"]; u <- bc$estimate[bc$observed == "unobserved"]
  wp <- if (length(o) > 1 && length(u) > 1) wilcox.test(o, u)$p.value else NA_real_
  ft <- fisher.test(table(factor(bc$observed, c("observed", "unobserved")), bc$depleted_raw))
  ## lm on `estimate` is oriented observed-vs-unobserved (lm_beta_cov > 0 =
  ## observed alleles less depleted). The logistic uses the UNOBSERVED indicator so
  ## or_rate_cov carries the same orientation as the Fisher `or_rate` above
  ## (fisher.test on the observed/unobserved x depleted table returns
  ## odds(dep | unobserved) / odds(dep | observed)).
  bc[, `:=`(obs_i = as.integer(observed == "observed"),
            unobs_i = as.integer(observed == "unobserved"))]
  lc <- summary(lm(as.formula(paste("estimate ~ obs_i +", COV_RHS)), data = bc))$coef["obs_i", ]
  gc <- summary(glm(as.formula(paste("depleted_raw ~ unobs_i +", COV_RHS)),
                    data = bc, family = binomial()))$coef["unobs_i", ]
  data.table(ess = bc$ess[1], class = bc$class[1],
             n_obs = length(o), n_unobs = length(u),
             wilcox_p_estimate = wp, fisher_p_rate = ft$p.value, or_rate = unname(ft$estimate),
             lm_beta_cov = unname(lc[1]), p_lm_cov = unname(lc[4]),
             or_rate_cov = exp(unname(gc[1])), wald_p_rate_cov = unname(gc[4]))
}))
fwrite(rateB[order(ess, class, observed)], file.path(OUT, "cross_species_rates.csv"))
fwrite(testB[order(ess, class)],           file.path(OUT, "cross_species_tests.csv"))

## ── cross-species constraint: PER-UNIT (observed vs absent) ──────────────────
## Report the per-unit log-OR of "variant observed in another Saccharomyces sp."
## (NOT per-SD: the fraction observed differs by class, so per-SD betas are not
## comparable across classes). beta < 0 = observed (evolutionarily tolerated)
## alleles are LESS screen-depleted = cross-species constraint. We also test
## whether missense constraint EXCEEDS synonymous via an observed x class
## interaction, per essentiality stratum.
## REPORTED = plain logistic on the measured callset; `_cov` columns = the same
## logistic on the same measured outcome with the editing nuisances added as
## covariate terms (sensitivity).
b[, obs := as.integer(xsp_freq > 0)]
b[, cls := relevel(factor(fifelse(CONSEQUENCE == "nonsynonymous", "missense", "synonymous")),
                   ref = "synonymous")]

## per-class, per-stratum per-unit observed-vs-absent effect
.obs_by_ess <- function(fit) {
  co <- summary(fit)$coef; V <- vcov(fit); it <- "obs:essentialTRUE"
  es <- data.table(essential_lab = "Essential",
                   beta = co["obs", "Estimate"] + co[it, "Estimate"],
                   se = sqrt(V["obs", "obs"] + V[it, it] + 2 * V["obs", it]))
  ne <- data.table(essential_lab = "Non-essential",
                   beta = co["obs", "Estimate"], se = co["obs", "Std. Error"])
  rbind(es, ne)
}
.xsp_betas <- function(cov = FALSE) {
  rhs <- if (cov) paste("obs * essential +", COV_RHS) else "obs * essential"
  x <- rbindlist(lapply(c("missense", "synonymous"), function(cl) {
    fit <- glm(as.formula(paste("depleted_raw ~", rhs)), data = b[cls == cl],
               family = binomial())
    cbind(data.table(class = cl), .obs_by_ess(fit))
  }))
  x[, `:=`(z = beta / se, p = 2 * pnorm(-abs(beta / se)))][]
}
adj <- .xsp_betas(cov = FALSE)                                      # reported
sens <- .xsp_betas(cov = TRUE)                                      # sensitivity
setnames(adj,  c("beta", "se", "z", "p"), c("beta_raw", "se_raw", "z_raw", "p_raw"))
setnames(sens, c("beta", "se", "z", "p"), c("beta_cov", "se_cov", "z_cov", "p_cov"))
adj <- merge(adj, sens, by = c("class", "essential_lab"), all.x = TRUE)
fwrite(adj[order(class, essential_lab)], file.path(OUT, "cross_species_betas.csv"))

## missense-vs-synonymous cross-species contrast (observed x class interaction)
inter <- rbindlist(lapply(c(TRUE, FALSE), function(e) {
  cf <- function(cov) {
    rhs <- if (cov) paste("obs * cls +", COV_RHS) else "obs * cls"
    summary(glm(as.formula(paste("depleted_raw ~", rhs)),
                data = b[essential == e], family = binomial()))$coef
  }
  co <- cf(FALSE); ca <- cf(TRUE)
  ## `_raw` / `_cov` suffixes throughout, same convention as cross_species_betas.csv:
  ## nothing is unsuffixed, so no column silently reads as the adjusted one.
  data.table(essential_lab = ifelse(e, "Essential", "Non-essential"),
             syn_obs_beta_raw = co["obs", "Estimate"], syn_obs_p_raw = co["obs", "Pr(>|z|)"],
             miss_vs_syn_beta_raw = co["obs:clsmissense", "Estimate"],
             miss_vs_syn_p_raw = co["obs:clsmissense", "Pr(>|z|)"],
             ## ── sensitivity: same interaction + editing-nuisance covariates ──
             syn_obs_beta_cov = ca["obs", "Estimate"], syn_obs_p_cov = ca["obs", "Pr(>|z|)"],
             miss_vs_syn_beta_cov = ca["obs:clsmissense", "Estimate"],
             miss_vs_syn_p_cov = ca["obs:clsmissense", "Pr(>|z|)"])
}))
fwrite(inter, file.path(OUT, "cross_species_interaction.csv"))

## ── SAME-UNIT control: both classes on the NUCLEOTIDE metric ─────────────────
## The tests above score missense at the AMINO ACID level and synonymous at the
## NUCLEOTIDE level, each being the informative unit for its own class. That makes
## the missense-vs-synonymous interaction a comparison between two different
## questions, so a stronger missense effect could reflect the unit rather than the
## biology: "this amino acid is seen elsewhere" is a more permissive condition than
## "this exact base is seen elsewhere", since another species can encode the same
## residue with a different codon.
##
## This block repeats the whole thing with BOTH classes scored on
## mut_nt_freq_narrow, so the interaction compares like with like. The
## bases.edited == 1 restriction is not a chosen filter: mut_nt_freq_narrow is only
## populated for single-nucleotide edits, so it is the domain of the measurement
## (88,162 missense and 54,113 synonymous variants qualify).
nt <- d[bases.edited == 1 & !is.na(mut_nt_freq_narrow)]
nt[, `:=`(obs = as.integer(mut_nt_freq_narrow > 0),
          cls = relevel(factor(fifelse(CONSEQUENCE == "nonsynonymous",
                                       "missense", "synonymous")), ref = "synonymous"))]
nt[, observed := ifelse(obs == 1, "observed", "unobserved")]

nt_rates <- nt[, .(n = .N, n_dep = sum(depleted_raw),
                   pct_dep = round(100 * mean(depleted_raw), 2)),
               by = .(ess, class, observed)][order(ess, class, observed)]
nt_tests <- rbindlist(lapply(split(seq_len(nrow(nt)), nt[, .(ess, class)], drop = TRUE),
  function(i) {
    bc <- nt[i]
    ft <- fisher.test(table(factor(bc$observed, c("observed", "unobserved")), bc$depleted_raw))
    data.table(ess = bc$ess[1], class = bc$class[1],
               n_obs = sum(bc$obs), n_unobs = sum(1L - bc$obs),
               pct_obs = round(100 * mean(bc[obs == 1]$depleted_raw), 2),
               pct_unobs = round(100 * mean(bc[obs == 0]$depleted_raw), 2),
               or_rate = unname(ft$estimate), fisher_p_rate = ft$p.value)
  }))
nt_inter <- rbindlist(lapply(c(TRUE, FALSE), function(e) {
  co <- summary(glm(depleted_raw ~ obs * cls, data = nt[essential == e],
                    family = binomial()))$coef
  data.table(essential_lab = ifelse(e, "Essential", "Non-essential"),
             syn_obs_beta = co["obs", "Estimate"], syn_obs_p = co["obs", "Pr(>|z|)"],
             miss_vs_syn_beta = co["obs:clsmissense", "Estimate"],
             miss_vs_syn_p = co["obs:clsmissense", "Pr(>|z|)"])
}))
fwrite(nt_rates, file.path(OUT, "cross_species_nt_rates.csv"))
fwrite(nt_tests, file.path(OUT, "cross_species_nt_tests.csv"))
fwrite(nt_inter, file.path(OUT, "cross_species_nt_interaction.csv"))
cat("\n== SAME-UNIT (nucleotide) control, both classes, single-edit variants ==\n")
print(nt_tests[order(ess, class)])
cat("\n-- missense vs synonymous interaction, nucleotide unit --\n"); print(nt_inter)

## ── UNIT vs SAMPLE: the two schemes on one row set, with and without covariates ─
## The AA-unit tests above run on all bases.edited while the nucleotide-unit tests
## are single-edit only, so the two differ in row set AND in unit. Holding the rows
## fixed at bases.edited == 1 isolates the unit choice: the synonymous arm is
## IDENTICAL under both schemes (synonymous has no AA metric — the residue does not
## change), so any difference between schemes is entirely the missense unit.
##
## scheme "per_class" : missense on AA  (mut_aa_freq_narrow), synonymous on nt
## scheme "same_nt"   : missense on nt  (mut_nt_freq_narrow), synonymous on nt
## Reported = plain logistic on the measured callset; `_cov` = same fit with the
## editing nuisances added.
se1 <- d[bases.edited == 1]
schemes <- list(per_class = "aa", same_nt = "nt")
unit_cmp <- rbindlist(lapply(names(schemes), function(sc) {
  u <- schemes[[sc]]
  x <- copy(se1)
  x[, xfreq := fcase(
       CONSEQUENCE == "nonsynonymous" & u == "aa", mut_aa_freq_narrow,
       CONSEQUENCE == "nonsynonymous" & u == "nt", mut_nt_freq_narrow,
       CONSEQUENCE == "synonymous",                mut_nt_freq_narrow,
       default = NA_real_)]
  x <- x[!is.na(xfreq)]
  x[, `:=`(obs = as.integer(xfreq > 0),
           cls = relevel(factor(fifelse(CONSEQUENCE == "nonsynonymous",
                                        "missense", "synonymous")), ref = "synonymous"))]
  per <- rbindlist(lapply(split(seq_len(nrow(x)), x[, .(ess, cls)], drop = TRUE), function(i) {
    bc <- x[i]
    g  <- function(rhs) summary(glm(as.formula(paste("depleted_raw ~", rhs)), bc,
                                    family = binomial()))$coef["obs", ]
    co <- g("obs"); cc <- g(paste("obs +", COV_RHS))
    data.table(scheme = sc, unit = ifelse(bc$cls[1] == "missense", u, "nt"),
               ess = bc$ess[1], class = as.character(bc$cls[1]),
               n = nrow(bc), n_obs = sum(bc$obs),
               pct_obs   = round(100 * mean(bc[obs == 1]$depleted_raw), 2),
               pct_unobs = round(100 * mean(bc[obs == 0]$depleted_raw), 2),
               or = exp(co[1]), p = co[4], or_cov = exp(cc[1]), p_cov = cc[4])
  }))
  it <- rbindlist(lapply(c(TRUE, FALSE), function(e) {
    g <- function(rhs) summary(glm(as.formula(paste("depleted_raw ~", rhs)),
                                   x[essential == e], family = binomial()))$coef
    co <- g("obs * cls"); cc <- g(paste("obs * cls +", COV_RHS))
    data.table(scheme = sc, ess = ifelse(e, "essential", "non-essential"),
               class = "miss_vs_syn", unit = u, n = x[essential == e, .N],
               or = exp(co["obs:clsmissense", 1]), p = co["obs:clsmissense", 4],
               or_cov = exp(cc["obs:clsmissense", 1]), p_cov = cc["obs:clsmissense", 4])
  }), fill = TRUE)
  rbind(per, it, fill = TRUE)
}))
fwrite(unit_cmp, file.path(OUT, "cross_species_unit_comparison.csv"))
cat("\n== UNIT COMPARISON on single-edit variants only (row set held fixed) ==\n")
print(unit_cmp[, .(scheme, ess, class, unit, n, pct_obs, pct_unobs,
                   or = round(or, 2), p = signif(p, 2),
                   or_cov = round(or_cov, 2), p_cov = signif(p_cov, 2))])
cat("\n== per-unit observed-vs-absent, measured callset (log-OR); `_cov` = sensitivity ==\n")
print(adj[order(class, essential_lab)])
cat("\n== missense-vs-synonymous interaction (measured callset; `_cov` = sensitivity) ==\n"); print(inter)

cat("\n== Panel A: % depleted (FDR<0.05) syn vs missense ==\n"); print(rateA[order(ess, class)])
print(fisherA[order(ess)])
cat("\n== Panel B: % depleted by cross-species ALT-allele presence ==\n"); print(rateB[order(ess, class, observed)])
print(testB[order(ess, class)])
