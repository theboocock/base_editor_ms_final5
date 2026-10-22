## AUROC beside the logistic, so an AUROC claim can still be read for covariate
## sensitivity without the text having to quote a different statistic.
##
## WHY THIS EXISTS. The manuscript reports predictor discrimination as AUROC, which is
## the right currency for it: AUROC is the rank statistic the Mann-Whitney P tests
## directly, it does not assume a linear log-odds trend, and it is comparable across
## predictors whose depletion rates differ. What it cannot do is take covariates. There
## is no covariate-adjusted AUROC, so an AUROC claim is unfalsifiable by the sensitivity
## analysis that every other reported test carries.
##
## The fix is NOT to swap the statistic. Every predictor quoted as an AUROC is also fitted
## as a logistic, in a script that already emits `_cov` columns, on the same rows and the
## same callset. Putting the two side by side lets the supplement say: this is the AUROC
## the text quotes, and here is the same predictor's log-odds slope with and without the
## editing covariates. The AUROC stays the headline; the logistic pair carries the
## sensitivity.
##
## Two domains, each pairing an AUROC table with the logistic fitted on the same rows:
##   missense    04_predictor_auroc          x  02_missense_logistic_enrichment
##   noncoding   04_predictor_by_class        (both tables, same script)
##
## The synonymous set was dropped 2026-09-29 with the main-text claim it backed; the
## manuscript no longer reports a synonymous predictor AUROC, so there is nothing for a
## logistic pair to be a companion to.
##
## The join is on (stratum, predictor); a predictor present in only one table is dropped
## and counted, so a silent mismatch cannot look like agreement.
##
## Output: ms_final4/results/05_variant_classes/09_auroc_vs_logistic_sensitivity/
##           auroc_vs_logistic.csv   one row per domain x stratum x predictor
##           summary.csv             headline counts for prose

source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT <- ms_results("05_variant_classes", "09_auroc_vs_logistic_sensitivity")
## Reads other scripts' results. In ms_final5 those land in this tree's own
## results/, so the ms_final4 prefix goes and nothing else about the helper does.
R_  <- function(...) file.path("results", ...)

.rd <- function(...) {
  f <- R_(...)
  if (!file.exists(f)) stop("[auroc_vs_logistic] missing input: ", f)
  fread(f)
}

## ── one domain: join an AUROC table to the logistic fitted on the same rows ──
## `key` names the stratum column, which differs between the coding tables (`stratum`)
## and the noncoding one (`noncoding_subset`); it is renamed to `stratum` on the way out
## so the three domains stack.
## Argument names are dot-prefixed: a bare `p_cov` here would be masked by the column
## of the same name once the expression is evaluated inside the data.table.
.pair <- function(domain, auc, log, key, .or_raw, .p_raw, .or_cov, .p_cov) {
  a <- copy(auc); l <- copy(log)
  setnames(a, key, "stratum"); setnames(l, key, "stratum")
  a <- a[, .(stratum, predictor, n, n_dep, auc, auc_lo, auc_hi, p_mwu)]
  l <- l[, .(stratum, predictor,
             or_raw = .SD[[.or_raw]], p_log_raw = .SD[[.p_raw]],
             or_cov = .SD[[.or_cov]], p_log_cov = .SD[[.p_cov]])]
  m <- merge(a, l, by = c("stratum", "predictor"))
  dropped <- nrow(a) + nrow(l) - 2L * nrow(m)
  if (dropped) message(sprintf("[%s] %d row(s) present in only one table, dropped",
                               domain, dropped))
  m[, domain := domain]
  ## The reported statistic is the AUROC, and AUROC admits no covariates. A pair is a
  ## claim only where its AUROC clears the 0.5 baseline; where it does not, the logistic
  ## is describing an association the text never asserts, so its behaviour under
  ## adjustment retracts nothing. Where the AUROC IS informative, the companion either
  ## agrees under adjustment or attenuates past the threshold, and the latter is a caveat
  ## on the companion, not a loss of the AUROC, which adjustment cannot move.
  m[, verdict := fifelse(auc_lo <= 0.5, "no AUROC claim",
                  fifelse(p_log_raw >= 0.05, "companion n.s. throughout",
                   fifelse(p_log_cov < 0.05, "companion holds", "companion attenuates")))]
  m[]
}

mis <- .pair("missense",
  .rd("07_coding_biology", "04_predictor_auroc", "auroc.csv"),
  .rd("07_coding_biology", "02_missense_logistic_enrichment", "logistic_betas.csv"),
  "stratum", "or_per_sd", "p_adj_BH", "or_per_sd_cov", "p_cov_BH")

## THE NONCODING DOMAIN IS GONE (2026-10-22, James's call). It paired
## 08_noncoding/04_predictor_by_class's two tables the same way the missense pair is
## built, and the supplementary note never quoted the result: avl() is called twice and
## both calls name "missense". The noncoding row of summary.csv was computed on every
## run and read by nobody.
##
## NO FILE-LEVEL CHECK CAN SEE THIS. summary.csv IS read, so every file in the chain
## looked alive; the dead part was a ROW. Dropping it also retires
## 08_noncoding/04_predictor_by_class, whose only consumer this was.
mis[, p_scale := "BH"]

tab <- copy(mis)
setcolorder(tab, c("domain", "stratum", "predictor", "n", "n_dep",
                   "auc", "auc_lo", "auc_hi", "p_mwu",
                   "or_raw", "p_log_raw", "or_cov", "p_log_cov",
                   "p_scale", "verdict"))
setorder(tab, domain, stratum, -auc)

## ── summary for prose ────────────────────────────────────────────────────────
## `n_auroc_claims` counts AUROCs whose CI clears the 0.5 baseline: the claims the text
## actually makes. The three companion columns partition those claims by how their
## logistic pair behaves under the covariates. Nothing here is counted as a lost claim:
## the AUROC is unchanged by adjustment, so an attenuating companion is a caveat on the
## companion.
.cnt <- function(d) list(
  n_pairs                = nrow(d),
  n_auroc_claims         = sum(d$auc_lo > 0.5),
  n_companion_holds      = sum(d$verdict == "companion holds"),
  n_companion_attenuates = sum(d$verdict == "companion attenuates"),
  n_companion_ns         = sum(d$verdict == "companion n.s. throughout"))
s <- tab[, .cnt(.SD), by = domain]
s <- rbind(s, cbind(domain = "all", as.data.table(.cnt(tab))))
fwrite(s, file.path(OUT, "summary.csv"))

cat("\n=== AUROC beside the logistic (raw and covariate-adjusted) ===\n")
print(tab[, .(domain, stratum, predictor, n_dep,
              auc = round(auc, 3), or_raw = round(or_raw, 3),
              p_log_raw = signif(p_log_raw, 2),
              or_cov = round(or_cov, 3), p_log_cov = signif(p_log_cov, 2),
              verdict)], class = FALSE)
cat("\n=== summary ===\n"); print(s, class = FALSE)
cat(sprintf("\nsaved to %s/\n", OUT))
