## Orthogonal replication: the same variants re-made by CRISPR-HDR.
##
## Every other validation in this manuscript re-measures base-edited variants, so all of
## them share base editing's confounds: the edit lands somewhere in a 5-nt window, a
## guide can co-edit neighbouring cytosines, and only a fraction of cells are edited.
## Those cannot be argued away with more base-editing data. A coupled CRISPR-HDR array
## installs the intended substitution from a repair template with no editing window and
## no bystanders, so it tests ATTRIBUTION -- whether the phenotype belongs to the variant
## we say it does -- rather than reproducibility.
##
## Design and analysis live in a separate project (coupled_CRISPR_redesign_2026): a
## 1,000-oligo array over 306 guides and 143 genes, of which one bucket re-makes variants
## from this screen, each paired with a synonymous control at the same cut site. This
## script only imports its summary tables so ms_final4 does not read another repo at
## knit time. Set COUPLED_DIR to re-import from a different checkout.
##
## READ THE INTERNAL-RELIABILITY NUMBER BEFORE THE AGREEMENT NUMBER. A cross-method
## correlation cannot exceed what each method achieves against itself. The HDR arm's own
## two time windows agree at r = 0.527, so the BE-vs-HDR r of 0.492 is essentially at
## the HDR arm's own repeatability: the two methods agree about as well as the HDR data
## can agree with anything. Quoting 0.49 as "moderate" without that ceiling understates
## the result.
##
## Output: results/12_replication/03_coupled_crispr/
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
OUT <- ms_results("12_replication", "03_coupled_crispr")

CD <- Sys.getenv("COUPLED_DIR",
  file.path(.MS5_ROOT, "data", "external", "coupled_crispr"))
SRC <- file.path(CD, "results", "be_replication")
if (!dir.exists(SRC))
  stop("coupled CRISPR results not found at ", SRC,
       "\nset COUPLED_DIR to the project checkout")

## copy the summary tables in verbatim, so the frozen inputs are auditable
## FOUR FILES, NOT SEVEN. ms_final4 copied three more and none of them is read, here or
## anywhere else: agreement_by_window.csv and arbiter_predictor_correlations.csv are read
## by nothing at all, and replication_by_tranche.csv is OVERWRITTEN below (the tranche
## bookkeeping fix) before it is read back, so the imported copy never survives to be
## used. What remains is what this script or a figure actually opens.
files <- c("agreement.csv", "cch_internal_windows.csv", "discrepancy_vs_covariates.csv",
           ## per-variant pair, for the Figure 1E scatter. be_est and delta are both
           ## per-HOUR ln rates on the same time base (both arms fit over 0-96 h), so
           ## pct_per_gen() applies to each.
           "cch_vs_be_per_variant.csv")
for (f in files) file.copy(file.path(SRC, f), file.path(OUT, f), overwrite = TRUE)

## THE UPSTREAM PNGs ARE NOT IMPORTED. ms_final4 copied two of that project's own
## renders in beside the tables. Nothing reads them: this tree draws its own panels from
## cch_vs_be_per_variant.csv (figS_hdr_rates.R, figS_volcano_scatter.R), which is the
## only way the figure and the table can be guaranteed to agree.

## ── bookkeeping fix: put the 6 boundary variants in the tranche their effect says ──
## be_tranche IS an effect-size cut on be_est -- sorted by effect the upstream labels form
## contiguous blocks -- but 6 of 109 sit one block off, every one on a block boundary
## (SGF29 V201I, COP1 W25*;V26I, HTA2 A42V;Q43*, PRP42 W313*, YDL196W R106Q;V107I,
## ILS1 S459F; COP1 and HTA2 are tied at the same be_est and were split between blocks).
## Half of the six are multi-base edits against 16% of the rest and they carry more BE
## guides, so the upstream label looks to have been assigned on a per-variant aggregate
## over n_be_guides while be_est reports one guide. Reassigning by rank keeps the tranche
## sizes the upstream chose and makes the label agree with the effect it is named for,
## which Figure 1D needs: there the fill sits at the variant's x position, so a label that
## disagrees with the effect contradicts the panel.
##
## The upstream label is kept as be_tranche_upstream. Recomputing the two summary tables
## from the per-variant file reproduces the shipped ones EXACTLY on the upstream labels
## (all 8 columns of replication_by_tranche, all 4 of replication_criteria_by_tranche),
## which is what licenses regenerating them here rather than copying them in.
TR_LV <- c("marginal", "weak", "moderate", "strong", "top10")
pv <- fread(file.path(OUT, "cch_vs_be_per_variant.csv"))

## ---- ONE ROW PER VARIANT -------------------------------------------------------
## The upstream array can carry more than one repair oligo for the same edit at the same
## cut site, and it does once: COP1 W25*;V26I is oligos 135:709 and 135:711, same gUID,
## same BE estimate, two independent HDR measurements. Left in, that variant enters the
## correlation twice with its BE value fixed, which is a double weight on one point and
## makes "109 variants" a count of oligos rather than of variants.
##
## KEPT ON THE STRONGEST RESULT (user, 2026-10-13): smallest q, then smallest se.delta,
## then eoligo so the choice is deterministic rather than row-order dependent. The two
## COP1 rows are 0.0068 and 0.0178 on q and all but tied on precision, 0.0124 against
## 0.0123.
##
## NOTE FOR ANYONE REVISITING THIS. Selecting the more significant of two measurements of
## one variant is, in general, selection on the outcome, and it biases the agreement
## statistics computed below upward. It is tolerable here only because it applies to a
## single variant out of 108: the whole decision moves Pearson r in the third decimal.
## If the array ever carries duplicate oligos at scale, switch the key to se.delta.
.key <- c("GENEID", "aa")
.ndup <- nrow(pv) - uniqueN(pv, by = .key)
if (.ndup) {
  setorderv(pv, c(.key, "q", "se.delta", "eoligo"))
  .dropped <- pv[, .SD[-1], by = .key]
  pv <- unique(pv, by = .key)
  cat(sprintf("[03] %d duplicate variant row(s) dropped, %d distinct variants remain\n",
              .ndup, nrow(pv)))
  print(.dropped[, .(gene, aa, eoligo, se.delta, q)], class = FALSE)
}

pv[, be_tranche_upstream := be_tranche]
setorder(pv, -be_est)
.tn <- pv[, .N, by = be_tranche_upstream][match(TR_LV, be_tranche_upstream), N]
if (anyNA(.tn) || sum(.tn) != nrow(pv)) stop("[03] unexpected be_tranche levels upstream")
pv[, be_tranche := rep(TR_LV, times = .tn)]
.moved <- pv[be_tranche != be_tranche_upstream]
cat(sprintf("[03] tranche reassigned for %d of %d remade variants\n", nrow(.moved), nrow(pv)))
if (nrow(.moved)) print(.moved[, .(gene, aa, pct_gen = round(100 * be_per_gen, 2),
                                   from = be_tranche_upstream, to = be_tranche,
                                   n_be_guides)], class = FALSE)
fwrite(pv, file.path(OUT, "cch_vs_be_per_variant.csv"))

.f <- function(x) factor(x, levels = TR_LV)
fwrite(pv[, .(n = .N,
              BE_mean_per_gen = round(mean(be_per_gen), 3),
              BE_mean_est     = round(mean(be_est), 5),
              CCH_mean_delta  = round(mean(delta), 4),
              CCH_replicated  = sum(cch_rep),
              pct             = round(100 * mean(cch_rep), 1),
              same_sign       = sum(sign(delta) == sign(be_est)),
              median_k_ref    = as.numeric(median(k.ref))),
           by = .(be_tranche = .f(be_tranche))][order(be_tranche)],
       file.path(OUT, "replication_by_tranche.csv"))
## EACH TRANCHE'S EFFECT RANGE IS EMITTED, because the prose names the bins ("the
## marginal-effect bin", "the three strongest-effect bins") and a reader cannot tell
## what those are from a bin's name. The cut is on the screen's own effect, so the
## bounds belong in the same table as the replication rates and cannot drift from them.
## pct columns are %/gen, via _scaffolds/units.R -- be_per_gen is a FRACTION per
## generation, so it is x100 here and not pct_per_gen(), which takes the per-hour rate.
fwrite(pv[, .(n = .N,
              pct_nominal   = round(100 * mean(p < 0.05 & sign(delta) == sign(be_est)), 1),
              pct_q         = round(100 * mean(q < 0.05 & sign(delta) == sign(be_est)), 1),
              pct_same_sign = round(100 * mean(sign(delta) == sign(be_est)), 1),
              pct_gen_worst = round(100 * min(be_per_gen), 1),
              pct_gen_best  = round(100 * max(be_per_gen), 1)),
           by = .(be_tranche = .f(be_tranche))][order(be_tranche)],
       file.path(OUT, "replication_criteria_by_tranche.csv"))

## agreement.csv is a metric/value long table whose metric labels contain commas, so it
## arrives with the label split across fields; match on a prefix rather than equality.
ag <- fread(file.path(OUT, "agreement.csv"), header = TRUE)
setnames(ag, 1:2, c("metric", "value"))
gv <- function(pat) as.numeric(ag$value[grep(pat, ag$metric, fixed = TRUE)][1])

tr <- fread(file.path(OUT, "replication_by_tranche.csv"))
iw <- fread(file.path(OUT, "cch_internal_windows.csv"), header = TRUE)
setnames(iw, 1:2, c("metric", "value"))
dc <- fread(file.path(OUT, "discrepancy_vs_covariates.csv"))

## P for the reported Pearson r. agreement.csv carries the coefficient but not its
## P, and the manuscript quotes one, so it is recomputed here on the joined per-variant
## table rather than typed into the prose.
.pv <- fread(file.path(OUT, "cch_vs_be_per_variant.csv"))
.pv <- .pv[is.finite(delta) & is.finite(be_est)]
.ct <- suppressWarnings(cor.test(.pv$delta, .pv$be_est))

nums <- data.table(
  ## NO SPEARMAN. The manuscript reports the Pearson correlation only, and the Methods
  ## sentence that once promised "Pearson and Spearman" was corrected on 2026-10-13, so
  ## rho was left emitted with no reader and nothing describing it.
  metric = c("n_joined", "r", "pct_sign_concordance", "n_replicated",
             "n_replicated_also_be_sig", "ols_slope",
             "n_top_tranche", "n_top_replicated", "pct_top_replicated",
             "cch_internal_r", "cch_internal_pct_sign",
             "r_discrepancy_vs_efficiency", "p_discrepancy_vs_efficiency",
             "r_p", "r_n"),
  ## RECOMPUTED ON THE DEDUPED TABLE, not read from the upstream agreement.csv, which
  ## was computed before COP1's duplicate row was removed and so reports 109. Verified
  ## 2026-10-13 that recomputing on the UNdeduped 109 reproduces upstream exactly
  ## (r 0.4920, sign concordance 93.6, 58 replicated; Spearman 0.5140 against a rounded
  ## 0.513), which is what licenses computing them here, as the tranche table already is.
  ## `OLS slope` stays upstream: it is not quoted in the manuscript and not
  ## reconstructible from this file alone. `of which BE-significant` IS recomputed,
  ## because leaving it upstream made it 58 against a recomputed total of 57, which is
  ## impossible. Every variant here is BE-significant by construction -- the set is the
  ## depleted callset -- so it necessarily equals n_replicated; it is kept as a
  ## consistency check rather than deleted.
  value = c(nrow(.pv), .ct$estimate,
            100 * mean(sign(.pv$delta) == sign(.pv$be_est)), sum(.pv$cch_rep),
            sum(.pv$cch_rep & .pv$be_hit), gv("OLS slope"),
            tr[be_tranche == "top10", n], tr[be_tranche == "top10", CCH_replicated],
            tr[be_tranche == "top10", pct],
            as.numeric(iw$value[grep("Pearson r", iw$metric, fixed = TRUE)][1]),
            as.numeric(iw$value[grep("sign concordance", iw$metric, fixed = TRUE)][1]),
            dc[covariate == "fbe", r], dc[covariate == "fbe", p.value],
            .ct$p.value, nrow(.pv)))
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("=== orthogonal CRISPR-HDR replication of the base-editing callset ===\n")
print(nums, class = FALSE)
cat("\n=== replication by base-editing call strength ===\n"); print(tr, class = FALSE)
cat(sprintf("\nsaved: %s/\n", OUT))
