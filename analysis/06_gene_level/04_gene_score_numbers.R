## Single-source numbers for the gene-level section, on the CLASS-BALANCED score.
##
## The section previously quoted the joint fixed-effect score (cbe_gene_stat_joint).
## (13_gene_score_validation.R established this; it is not part of this tree.)
## criteria that do not define it, so the prose moves to the balanced score and this
## script produces every number that prose needs, from one place.
##
## THE CALLSET IS TESTED AGAINST ZERO, NOT AGAINST THE PERMUTATION NULL.
## (12_class_balanced_permutation.R tested this; its padj_perm was never printed and
## consequence class, which PRESERVES the class-wide mean (-0.57 %/gen). A gene's
## expected score under that null is therefore the class-balanced grand mean, so the
## test it performs is "is this gene worse than a typical gene?" -- a relative claim
## that cannot support "these genes are required for growth". Its 35% nominal rate is
## not a false-positive rate (16_gene_score_null_choice.R showed the permuted null mean
## z is -1.564 and that centring each round on its own mean drops the nominal rate to
## 5.5% (4.6% after also scaling by the null SD of 1.045). The whole 35% was location.
##
## The against-zero test is therefore the right one AND it is calibrated. The internal
## check is the same estimator built from SYNONYMOUS variants only (same genes, same
## tiling, same SE construction, true per-gene effect ~0): it calls 2 of 5,443 genes at
## BH < 0.05, i.e. ~0.1% of the real callset. So the reported callset is the analytic
## against-zero one, with the permutation kept alongside as the relative-question
## comparison and the 1.045 dispersion correction as a robustness line.
##
## Emits, in numbers.csv:
##   coverage        genes scored, and how many had both arms
##   callset         depleted / enriched against zero, plus the SE-corrected and
##                   relative-to-typical-gene comparisons and the synonymous null
##   essentiality    depletion rate by essentiality on the reported callset
##   reproducibility balanced score computed independently per screen, then correlated
##   enriched        the enriched genes, named, plus UNG1's own numbers
##   robustness      class-weight sweep range over which performance is flat
##
## Inputs:  06_gene_level/02_gene_score/class_balanced_gene_score.csv
##          data/cache/cbe_df.qs   (per-screen refit + Costanzo columns)
## Output:  results/06_gene_level/04_gene_score_numbers/numbers.csv
source("load_frozen.R")

source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
OUT <- ms_results("06_gene_level", "04_gene_score_numbers")

GL  <- function(s) ms_results("06_gene_level", s)
bal <- fread(file.path(GL("02_gene_score"), "class_balanced_gene_score.csv"))

N <- list()
add <- function(group, metric, value) N[[length(N) + 1L]] <<-
  data.table(group = group, metric = metric, value = as.numeric(value))


## ── the eight metrics this file exists for ─────────────────────────────────
## numbers.csv used to carry 60 metrics across seven groups. EIGHT are printed:
##   n_genes  n_dep  n_enriched  fisher_p  pct_dep_essential  pct_dep_non_essential
##   pearson_r  pearson_p
## Everything else -- the whole costanzo group (17), robustness (9), the enriched
## extras, the SE-corrected and permutation callsets -- reached no sentence, caption
## or table, and went with the scripts that fed them.
##
## padj IS THE ANALYTIC BH VALUE. The old callset block merged in padj_analytic from
## 12_class_balanced_permutation. That column is identical to 09's own padj (checked
## over all 5,919 genes, max |difference| 1.0e-15), because both are
## p.adjust(2 * pnorm(-abs(z)), "BH") on the same z. The permutation that script ran
## produced padj_perm and a calibration table, neither of which is printed -- so the
## script is gone and the value comes straight off the gene score.
add("coverage",     "n_genes",     nrow(bal))
add("callset",      "n_dep",       bal[padj < 0.05 & gene_effect < 0, .N])

enr <- bal[padj < 0.05 & gene_effect > 0]
add("enriched",     "n_enriched",  nrow(enr))

## ── essentiality, on the reported (against-zero) callset ────────────────────
e  <- bal[!is.na(essential)]
e[, dep := padj < 0.05 & gene_effect < 0]
ct <- e[, .(n = .N, dep = sum(dep)), by = essential]
f  <- stats::fisher.test(matrix(c(ct[essential == TRUE,  dep], ct[essential == TRUE,  n - dep],
                                  ct[essential == FALSE, dep], ct[essential == FALSE, n - dep]),
                                nrow = 2))
add("essentiality", "pct_dep_essential",     100 * ct[essential == TRUE,  dep / n])
add("essentiality", "pct_dep_non_essential", 100 * ct[essential == FALSE, dep / n])
add("essentiality", "fisher_p", f$p.value)

## ── reproducibility: the same estimator, run on each screen separately ──────
## Not the split-half in 13 (which splits variants within the pooled data). This is
## the between-culture question the section actually asks, so it has to recompute the
## balanced score from each screen's own refit.
MIN_ARM_N <- 2L; TAU2_PSEUDO_DF <- 3L
balanced_score <- function(dt) {          # dt: GENEID, CONSEQUENCE, x, se
  a <- dt[!is.na(x) & !is.na(se) & se > 0]
  a[, `:=`(w = 1 / se^2, se2 = se^2)]
  s1 <- a[, .(n = .N, sw = sum(w), swx = sum(w * x), swx2 = sum(w * x^2),
              sw2 = sum(w^2)), by = .(GENEID, CONSEQUENCE)][n >= MIN_ARM_N]
  s1[, Q := swx2 - swx^2 / sw][, C := sw - sw2 / sw]
  s1[, t2_gene := pmax(0, (Q - (n - 1L)) / C)]
  gt <- s1[n >= 3L, .(t2_glob = stats::median(t2_gene)), by = CONSEQUENCE]
  s1 <- merge(s1, gt, by = "CONSEQUENCE")
  s1[, t2 := ((n - 1L) * t2_gene + TAU2_PSEUDO_DF * t2_glob) / ((n - 1L) + TAU2_PSEUDO_DF)]
  a2 <- merge(a, s1[, .(GENEID, CONSEQUENCE, t2)], by = c("GENEID", "CONSEQUENCE"))
  arm <- a2[, { ws <- 1 / (se2 + t2[1])
                .(est = sum(ws * x) / sum(ws), se = sqrt(1 / sum(ws))) },
            by = .(GENEID, CONSEQUENCE)]
  arm[, .(eff = mean(est), se = sqrt(sum(se^2)) / .N, k = .N), by = GENEID]
}
d <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & CONSEQUENCE %chin% c("nonsynonymous", "stop_gained") &
  !is.na(GENEID) & !is.na(forecast_be_score) & !is.na(bases.edited)]
s1 <- balanced_score(d[, .(GENEID, CONSEQUENCE, x = estimate_screen_121725,
                           se = std.error_screen_121725)])
s2 <- balanced_score(d[, .(GENEID, CONSEQUENCE, x = estimate_screen_042326,
                           se = std.error_screen_042326)])
rp <- merge(s1[, .(GENEID, e1 = eff)], s2[, .(GENEID, e2 = eff)], by = "GENEID")
ct_r <- cor.test(rp$e1, rp$e2)
add("reproducibility", "n_genes_repro", nrow(rp))
add("reproducibility", "pearson_r", unname(ct_r$estimate))
add("reproducibility", "pearson_p", ct_r$p.value)


out <- rbindlist(N)
## The Rmd reads this file as setNames(value, metric), so a duplicated metric name
## resolves to whichever row comes last and the prose silently prints the wrong number.
## (It did: costanzo "n" was overwritten by enriched "n", rendering n = 12 for a
## correlation on 3,448 genes.) Fail here instead.
if (anyDuplicated(out$metric))
  stop("[15] duplicated metric name(s): ",
       paste(unique(out$metric[duplicated(out$metric)]), collapse = ", "))
fwrite(out, file.path(OUT, "numbers.csv"))
print(out, class = FALSE, nrows = 100)
cat(sprintf("\nsaved: %s/numbers.csv\n", OUT))
