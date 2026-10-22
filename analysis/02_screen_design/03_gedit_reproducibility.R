## Manuscript Section: "Genome-wide base editor screen design"
##
## Two deliverables keyed on gEdit (the focal edit identifier; genomic
## position + focal edited base):
##
##   1. REPRODUCIBILITY. 9% of focal edits are independently hit by >=2
##      guides. Those guides are technical replicates of the same edit,
##      so their concordance measures guide-independence of the screen.
##      Reported overall, per consequence, and for the stop_gained n
##      essential positive-control subset.
##
##   2. UNIQUE-EDIT COUNTS. Reporting counts per guide double-counts
##      heavily tiled edits. We collapse to one row per gEdit and report
##      edit-level depleting counts. The representative guide per edit is
##      chosen by an EFFECT-INDEPENDENT lexicographic rule: fewest
##      bases.edited (least bystander -> effect attributable to the focal
##      variant), then highest forecast_be_score (most active -> edit most
##      likely made -> least null-attenuation), then smallest std.error
##      (most precise). None of the three looks at the measured estimate,
##      so the reported estimate/FDR carries no winner's-curse bias.
##      Best-|z| selection is emitted alongside as a sensitivity check.
##
## forecast_be_score is used only to SELECT among guides that all target
## the same variant (no variant is ever dropped), NOT as a FILTER: a guide
## that reached significance demonstrably edited, and predicted activity
## must never drop a variant or override observed signal.
##
## Inputs:  cbe_df.qs
## Outputs: results/02_screen_design/03_gedit_reproducibility/
source("load_frozen.R")


suppressMessages(library(data.table))
OUT <- ms_results("02_screen_design", "03_gedit_reproducibility")

## Concordance is on the MEASURED per-guide effect (estimate) and its z
## (statistic), with hit fractions from the one callset (FDR < 0.05). These
## pillars establish that the MEASUREMENT replicates, so they are stated on the
## measurement itself, before any modelling. Note also that within a replicate
## pair there is essentially no editing nuisance to control for: guides producing
## the same focal edit share window composition, and the median within-pair
## difference is 0 off-window editable Cs and 0 bases.edited.
d_all <- data.table::copy(cbe_df)
d <- d_all[!is.na(gEdit) & !is.na(std.error) & std.error > 0 &
           !is.na(statistic)]

## ----------------------------------------------------------------------
## 1. Reproducibility across same-edit guide replicates
## ----------------------------------------------------------------------
dup <- d[, if (uniqueN(guide) > 1) .SD, by = gEdit,
         .SDcols = c("guide", "estimate", "statistic", "FDR",
                     "CONSEQUENCE", "GENEID", "essential")]

## all within-edit guide pairs (guide_1 < guide_2 to avoid dup / self)
pairs <- merge(dup, dup, by = "gEdit", allow.cartesian = TRUE,
               suffixes = c("_1", "_2"))[guide_1 < guide_2]

## Columns are named for what they actually contain: the effect correlations are on
## `estimate`, the z correlation on `statistic`, and the hit fractions on the one
## callset (FDR < 0.05). The `_raw` suffix is kept because the manuscript and the
## downstream figure scripts read these column names.
conc <- function(p) data.table(
  n_pairs               = nrow(p),
  pearson_raw           = cor(p$estimate_1, p$estimate_2),
  pearson_raw_p         = cor.test(p$estimate_1, p$estimate_2)$p.value,
  spearman_raw          = cor(p$estimate_1, p$estimate_2, method = "spearman"),
  spearman_z_raw        = cor(p$statistic_1, p$statistic_2, method = "spearman"),
  frac_same_sign_raw    = mean(sign(p$estimate_1) == sign(p$estimate_2)),
  frac_both_fdr05       = mean(p$FDR_1 < 0.05 & p$FDR_2 < 0.05),
  frac_either_fdr05     = mean(p$FDR_1 < 0.05 | p$FDR_2 < 0.05)
)

overall <- cbind(scope = "all_pairs",
                 n_replicated_edits = uniqueN(dup$gEdit),
                 median_guides_per_edit = median(dup[, .N, by = gEdit]$N),
                 conc(pairs))

## conditional on signal: pairs where at least one replicate is a hit.
## The all-pairs number is deflated by the many truly-neutral edits, where
## replicates correlate only noise around zero (sign-agreement ~chance);
## this stratum reports concordance where there is an effect to reproduce.
signal_pairs <- pairs[FDR_1 < 0.05 | FDR_2 < 0.05]
signal <- cbind(scope = "either_hit_fdr05",
                n_replicated_edits = uniqueN(signal_pairs$gEdit),
                median_guides_per_edit = NA_real_,
                conc(signal_pairs))

## stop_gained n essential positive control
se_pairs <- pairs[CONSEQUENCE_1 == "stop_gained" & CONSEQUENCE_2 == "stop_gained" &
                  essential_1 == TRUE & essential_2 == TRUE]
stop_ess <- cbind(scope = "stop_gained_essential",
                  n_replicated_edits = uniqueN(se_pairs$gEdit),
                  median_guides_per_edit = NA_real_,
                  conc(se_pairs))

## per-consequence (same-consequence pairs only)
by_cons <- pairs[CONSEQUENCE_1 == CONSEQUENCE_2,
                 cbind(n_replicated_edits = uniqueN(gEdit),
                       median_guides_per_edit = NA_real_, conc(.SD)),
                 by = .(scope = CONSEQUENCE_1)][order(-n_pairs)]

reproducibility <- rbind(overall, signal, stop_ess, by_cons, fill = TRUE)
fwrite(reproducibility, file.path(OUT, "reproducibility_summary.csv"))

## ----------------------------------------------------------------------
## 1b. Cross-screen replication: the SAME guide, two independent screens
## ----------------------------------------------------------------------
## Strictest technical-replication pillar and the cleanest of the three: identical
## guide, identical programmed variant, two independently executed screens
## (_screen_121725 and _screen_042326), so guide context is held exactly fixed and
## only experimental noise separates the two measurements.
##
## No editing control here, deliberately. For a fixed guide the editing covariates
## (activity, bases.edited, burden) are IDENTICAL across the two screens, so there
## is nothing for them to explain: they cannot separate the two measurements.
cs <- d_all[!is.na(estimate_screen_121725) & !is.na(estimate_screen_042326)]
cs_conc <- function(x, lab) data.table(
  scope          = lab,
  n_guides       = nrow(x),
  pearson        = cor(x$estimate_screen_121725, x$estimate_screen_042326),
  pearson_p      = cor.test(x$estimate_screen_121725, x$estimate_screen_042326)$p.value,
  spearman       = cor(x$estimate_screen_121725, x$estimate_screen_042326,
                       method = "spearman"),
  frac_same_sign = mean(sign(x$estimate_screen_121725) ==
                        sign(x$estimate_screen_042326)))
cross <- rbind(
  cs_conc(cs, "all_guides"),
  rbindlist(lapply(sort(unique(na.omit(cs$CONSEQUENCE))),
                   function(cl) cs_conc(cs[CONSEQUENCE == cl], cl))))
fwrite(cross, file.path(OUT, "cross_screen_concordance.csv"))
## Per-guide pairs, for the main-figure cross-screen panel (Fig. 1C). The summary
## above gives only r; the panel needs the points.
fwrite(cs[, .(guide, estimate_screen_121725, estimate_screen_042326, CONSEQUENCE)],
       file.path(OUT, "cross_screen_pairs.csv"))
cat("\n=== cross-screen replication (same guide, two screens) ===\n"); print(cross)
fwrite(pairs[, .(gEdit, guide_1, guide_2, estimate_1, estimate_2,
                 statistic_1, statistic_2,
                 CONSEQUENCE = CONSEQUENCE_1)],
       file.path(OUT, "replicate_pairs.csv"))

## ----------------------------------------------------------------------
## 2. Unique-edit counts (one representative row per gEdit)
## ----------------------------------------------------------------------
## effect-independent selection: fewest bases.edited, then highest
## forecast_be_score activity, then smallest std.error
d[, .be  := fifelse(is.na(bases.edited),      Inf,  as.numeric(bases.edited))]
d[, .act := fifelse(is.na(forecast_be_score), -Inf, forecast_be_score)]
setorder(d, gEdit, .be, -.act, std.error)
rep_tbl <- unique(d, by = "gEdit")          # first row per gEdit = the rule
rep_tbl[, c(".be", ".act") := NULL]

## sensitivity: best-|z| selection
d[, .absz := abs(statistic)]
setorder(d, gEdit, -.absz)
bestz <- unique(d, by = "gEdit")
d[, c(".absz") := NULL]

dep_edit  <- rep_tbl[FDR < 0.05 & estimate < 0]
dep_guide <- d[FDR < 0.05 & estimate < 0]

count_summary <- data.table(
  n_guides                     = nrow(d),
  n_unique_edits               = nrow(rep_tbl),
  n_depleting_guide_rows       = nrow(dep_guide),
  n_depleting_unique_edits     = nrow(dep_edit),
  guide_vs_edit_inflation      = nrow(dep_guide) / uniqueN(dep_guide$gEdit),
  ## agreement of the two selection rules on the depleting call
  frac_rep_matches_bestz_guide = mean(rep_tbl$guide == bestz[match(rep_tbl$gEdit, gEdit)]$guide),
  frac_dep_call_agree          =
    mean((rep_tbl$FDR < 0.05 & rep_tbl$estimate < 0) ==
         (bestz[match(rep_tbl$gEdit, gEdit)]$FDR < 0.05 &
          bestz[match(rep_tbl$gEdit, gEdit)]$estimate < 0))
)
fwrite(count_summary, file.path(OUT, "unique_edit_count_summary.csv"))

by_cons_counts <- rep_tbl[, .(
  n_unique_edits           = .N,
  n_depleting_unique_edits = sum(FDR < 0.05 & estimate < 0)
), by = .(CONSEQUENCE)][order(-n_unique_edits)]
fwrite(by_cons_counts, file.path(OUT, "unique_edit_counts_by_consequence.csv"))

## the canonical one-row-per-edit reporting table
fwrite(rep_tbl[, .(gEdit, guide, GENEID, CONSEQUENCE, essential,
                   bases.edited, forecast_be_score,
                   estimate, std.error, statistic, FDR)],
       file.path(OUT, "per_edit_representative.csv"))

cat("Wrote to", OUT, "\n\n")
cat("Reproducibility (all replicate pairs):\n")
print(reproducibility[scope %in% c("all_pairs", "either_hit_fdr05", "stop_gained_essential")])
cat("\nCounts:\n"); print(count_summary)
