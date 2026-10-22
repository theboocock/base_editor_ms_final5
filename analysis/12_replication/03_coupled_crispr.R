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

## ONE FILE IS IMPORTED. The upstream project also ships agreement.csv,
## cch_internal_windows.csv, discrepancy_vs_covariates.csv, replication_by_tranche.csv,
## agreement_by_window.csv and arbiter_predictor_correlations.csv. None of them reaches
## the manuscript or a figure, and the first three were only being restated as rows of
## numbers.csv that nothing quoted. agreement.csv was worse than unread: it is computed
## before COP1's duplicate row is dropped, so it reports 109 joined variants and 58
## replicated against this tree's 108 and 57, and a public tree should not ship two
## tables that answer the same question differently.
##
## What is left is the per-variant pair behind the Figure 1E scatter. be_est and delta
## are both per-HOUR ln rates on the same time base (both arms fit over 0-96 h), so
## pct_per_gen() applies to each.
files <- c("cch_vs_be_per_variant.csv")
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

## The Pearson r and its P, both recomputed on the deduped per-variant table.
.pv <- fread(file.path(OUT, "cch_vs_be_per_variant.csv"))
.pv <- .pv[is.finite(delta) & is.finite(be_est)]
.ct <- suppressWarnings(cor.test(.pv$delta, .pv$be_est))

## EVERY VARIANT HERE IS BE-SIGNIFICANT BY CONSTRUCTION -- the set is the depleted
## callset -- so "replicated and also BE-significant" must equal n_replicated. That was
## emitted as a row to be eyeballed; leaving the upstream value in place had made it 58
## against a recomputed total of 57, which is impossible. An identity worth checking is
## worth asserting, so it is asserted here and no longer written out.
stopifnot(sum(.pv$cch_rep & .pv$be_hit) == sum(.pv$cch_rep))

nums <- data.table(
  ## FIVE ROWS, BECAUSE THE SECTION QUOTES FIVE. This emitted fifteen. The top-tranche
  ## trio is quoted from replication_criteria_by_tranche.csv instead, via cctv(); cch_internal_r
  ## and cch_internal_pct_sign restate cch_internal_windows.csv; the two discrepancy
  ## correlations restate discrepancy_vs_covariates.csv; r_n repeats n_joined; and
  ## ols_slope was already documented here as not quoted in the manuscript. All four of
  ## those tables sit in this directory, so nothing became unreachable.
  ##
  ## NO SPEARMAN. The manuscript reports the Pearson correlation only, and the Methods
  ## sentence that once promised "Pearson and Spearman" was corrected on 2026-10-13.
  metric = c("n_joined", "r", "pct_sign_concordance", "n_replicated", "r_p"),
  ## On the DEDUPED table: 108 variants, after COP1's duplicate row is dropped.
  value = c(nrow(.pv), .ct$estimate,
            100 * mean(sign(.pv$delta) == sign(.pv$be_est)), sum(.pv$cch_rep),
            .ct$p.value))
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("=== orthogonal CRISPR-HDR replication of the base-editing callset ===\n")
print(nums, class = FALSE)
cat("\n=== replication criteria by base-editing call strength ===\n")
print(fread(file.path(OUT, "replication_criteria_by_tranche.csv")), class = FALSE)
cat(sprintf("\nsaved: %s/\n", OUT))
