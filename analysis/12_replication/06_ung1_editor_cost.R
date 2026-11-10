## The wet-lab measurements behind the UNG1 section, imported so the prose reads them
## instead of carrying them as typed constants.
##
## LIVES IN 12_replication, not 01_modular_platform. The analysis tree is organised by
## manuscript section, but plate-reader imports are the exception and sit together here
## regardless of which section they serve -- 04_scr1_validation supports the noncoding
## section and 05_arrayed_validation_pooled the screen-validation one, and both are here.
## 01_modular_platform is the wetlab-optimisation section, which this is not.
##
## (A) ADE1 RED/WHITE. A guide programming a premature stop in ADE1 turns a colony red
##     when the edit lands. Counted on plates for UNG1 and ung1D, in galactose (editor
##     induced) and glucose (editor off). The glucose rows are the built-in negative
##     control and are carried through rather than dropped: the red fraction collapses
##     below 1% in both genotypes without induction, which is what makes the galactose
##     contrast attributable to editing rather than to the genotype.
##
##     Source: data/wetlab/ung1_ade2_red_white.csv (colony counts from plate images).
##
## (B) EDITOR-ONLY GROWTH COST. BE3 expressed with no gRNA, against the unedited parent
##     3323, from the sep21 plate in plate_reader_analyses (override with PLATE_DIR).
##
##     NOTE ON PROVENANCE. Earlier drafts quoted this cost as -10.1% per generation
##     (95% CI -14.1 to -6.1, P = 5.8e-4). No experiment in that project produces those
##     values: sep21 is the only BE3-vs-parent measurement and it gives a similar point
##     estimate with a much wider interval and a weaker P. This script emits what sep21
##     measured. If -10.1 came from an experiment outside that project, import that one
##     instead -- but do not reinstate the figures as constants.
##
## (C) DOES LOSING UNG1 RELIEVE THAT COST? BE3 against ung1D-BE3, both carrying the
##     editor and no gRNA, grown in galactose (editor induced) and glucose (editor off).
##     The glucose arm is the control that makes the galactose contrast attributable to
##     editing rather than to the deletion: if ung1D simply grew faster, it would do so
##     in both. This is the measurement the UNG1 paragraph carried as "(XXX)".
##
##     Source: plate_reader_analyses results/ung1_vs_be3 (override with PLATE_DIR).
##
## Output: results/12_replication/06_ung1_editor_cost/
##           numbers.csv, ade1_red_white.csv, ung1_vs_be3_wells.csv
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
OUT <- ms_results("12_replication", "06_ung1_editor_cost")

## ---- (A) ADE1 red/white --------------------------------------------------------
## Derived from the plate-quant colony classification, one row per colony, rather than
## from a hand-entered summary. plate-quant segments colour-blind (colonies found by
## lightness, described by colour only afterwards), measures each colony against its own
## plate's agar (da = a*colony - a*agar), and sets ONE red/white cut from the POOLED
## uninduced glucose colonies at mean + k*SD, k = 3, applied to both genotypes.
##
## The cut was previously taken per genotype. It is pooled because the genotype is the
## variable under test, so the classification rule must not move with it. On this image
## set the change is immaterial: the two glucose control plates differ by 0.09 a* units
## (P = 0.13), and the two schemes give 88.50/17.18 against 88.64/17.08.
##
## REPLACES data/wetlab/ung1_ade2_red_white.csv, which was an earlier run over a
## different image set (IMG_6906-6909 against 496_*/UNG1_*) and gave 80.8% / 11.3% on
## different colony totals (777 and 1122 against 748 and 978). That file is kept but is
## no longer read.
##
## THE THRESHOLD MATTERS. plate-quant's own sensitivity table over k:
##     k              2.0    3.0    4.0    5.0
##     WT    gal    95.19  88.50  75.00  55.61
##     ung1d gal    49.59  17.18   2.76   0.20
## The direction is robust across all of them; the fold change runs 2x to 277x. Quote the
## direction freely, quote a fold change only with k stated.
## Frozen by freeze/08: the three columns of the 28 in the imaging export that this
## script uses, one colony per row, so the Clopper-Pearson intervals below are still
## computed here rather than inherited.
f <- ms_frozen("ung1_ko_colonies.csv")
if (!file.exists(f)) stop("[06] missing ", f, "\n  Build it:  Rscript freeze/08_plate_imaging.R")
cls <- fread(f)
stopifnot(all(c("genotype", "carbon", "is_red") %in% names(cls)))
rw <- cls[, .(red = sum(is_red %in% c(TRUE, "True")),
              total = .N), by = .(genotype, carbon)]
rw[, white := total - red]
rw[, red_pct := round(100 * red / total, 2)]
## Exact (Clopper-Pearson) interval on each red fraction. Binomial rather than a
## standard error: glucose is 2/1070 and 3/1154, where a symmetric interval runs
## below zero and the panel would draw a whisker into negative colonies.
rw[, c("red_lo_pct", "red_hi_pct") :=
     as.list(round(100 * stats::binom.test(red, total)$conf.int[1:2], 2)),
   by = .(genotype, carbon)]
fwrite(rw, file.path(OUT, "ade1_red_white.csv"))

g <- function(gt, cb) rw[genotype == gt & carbon == cb][1]
wt_gal <- g("WT", "galactose"); ko_gal <- g("ung1d", "galactose")
wt_glu <- g("WT", "glucose");   ko_glu <- g("ung1d", "glucose")
for (r in list(wt_gal, ko_gal, wt_glu, ko_glu))
  if (!nrow(r)) stop("[06] ade1 table is missing a genotype x carbon cell")

ft_gal <- fisher.test(matrix(c(wt_gal$red, wt_gal$white, ko_gal$red, ko_gal$white), nrow = 2))
ft_glu <- fisher.test(matrix(c(wt_glu$red, wt_glu$white, ko_glu$red, ko_glu$white), nrow = 2))

## ---- (B) editor-only growth cost ------------------------------------------------
## The cytosine base editor against a Cas9 control carrying no deaminase, six wells each,
## IN GALACTOSE so the editor is induced. Cas9 controls for the nuclease, the plasmid and
## the expression burden, so what is left is the deaminase -- which is the activity the
## Ung1 argument below turns on.
##
## This replaces be_validation_sep21's BE3 - 3323 (-10.7%). That contrast is against the
## unedited parent, so it carries the whole construct rather than the deaminase, and more
## seriously sep21 is a GLUCOSE plate (the medium is not on the export; config.yml infers
## it from the control's growth matching the sep16 glucose plate), so the GAL-driven editor
## was repressed and it cannot speak to the cost of EXPRESSING the editor. The galactose
## version of that same contrast, be_validation_sep23, is +1.4% and not significant.
##
## THE BE3-vs-Cas EDITOR-COST BLOCK IS GONE (2026-10-22). It read
## data/external/plate_reader/results/cbe_control_gal/stats_contrasts.csv, which is not
## among the plate runs vendored into this tree, so file.exists() was always FALSE: the
## script printed "plate results not found" and carried on, emitting no be3_cost_* rows
## and never writing be3_cost_wells.csv. Nothing read either. The submitted draft makes
## the editor-cost point qualitatively ("consistent with Ung1 contributing to the growth
## cost of BE3 expression") and quotes no number for it. If that number is ever wanted,
## vendor cbe_control_gal and restore this from git -- do not re-add a branch that
## degrades to silence when its input is missing.
##
## Read in the plate's own units -- growth_vs_control_pct, 100*(mu/mu_control - 1). The Rmd
## converts to the screen's per-generation scale with ucg() (x ln2); s_per_gen_pct in the
## plate's well_metrics.csv is the same quantity if you want it without the conversion.
PD  <- Sys.getenv("PLATE_DIR",
  file.path(.MS5_ROOT, "data", "external", "plate_reader"))
## ---- (C) does losing UNG1 relieve the editor cost? -------------------------------
## The contrast is ung1D-BE3 minus BE3 WITHIN each carbon source, so the pair of rows is
## the result and the glucose row is the control. Carried through rather than refitted,
## as in (B) and in 05_arrayed_validation_pooled.
UVB <- file.path(PD, "results", "ung1_vs_be3")
uvb <- if (file.exists(file.path(UVB, "stats_contrasts.csv"))) {
  ct <- fread(file.path(UVB, "stats_contrasts.csv"))
  r  <- ct[metric == "growth_vs_control_pct" & contrast == "ung1del_BE3 - BE3"]
  if (nrow(r) != 2L)
    stop("[10] expected one ung1del_BE3 - BE3 contrast per carbon source, got ", nrow(r))
  setkey(r, condition); r
} else {
  message("[10] no ung1_vs_be3 results at ", UVB, " -- rescue values omitted")
  NULL
}
## per-well values behind those two contrasts, so a panel can draw the measurements
## rather than a summary of them. Same reason 08 emits wells.csv.
if (!is.null(uvb)) {
  wm <- file.path(UVB, "well_metrics.csv")
  if (file.exists(wm)) {
    ww <- fread(wm)[excluded == FALSE & strain != "blank" & !is.na(growth_vs_control_pct)]
    ## Re-expressed against BE3 WITHIN each carbon source, because BE3 is the comparator
    ## the contrast is computed against -- the plate's own reference is a third strain and
    ## leaves both arms offset from zero, so the gap the P refers to is a distance between
    ## two clouds rather than a distance from the axis. Centred on the BE3 MEAN, so
    ## ung1D's mean of rate_vs_be3 equals the emmeans contrast exactly and the panel
    ## cannot drift from the number annotated on it.
    ww[, rate_vs_be3 := growth_vs_control_pct -
         mean(growth_vs_control_pct[strain == "BE3"]), by = condition]
    fwrite(ww[, .(strain, condition, well, mu_max,
                  rate = growth_vs_control_pct, rate_vs_be3)],
           file.path(OUT, "ung1_vs_be3_wells.csv"))
  }
}
uv <- function(cond, col) if (is.null(uvb)) NA_real_ else uvb[cond][[col]][1]

## per-well values behind (B), so the editor cost can be drawn as measurements rather
## than as one bar and an interval.
##
## FROM cbe_control_gal, THE PLATE THE CONTRAST IS COMPUTED ON. This block used to read
## be_validation_sep21, which is a different experiment (strains 3323 and BE3, glucose
## only): the wells on disk did not belong to the number beside them, so a panel drawing
## them annotated a contrast it was not showing.
##
## Strain labels on this plate carry the carbon source (Cas_gal, CBE_glu); the condition
## is already its own column, so they are reduced to the editor. ABE is dropped: it is a
## third arm of the same plate answering a question this figure does not ask.
num <- rbind(
  data.table(metric = c("ade1_wt_gal_red_pct", "ade1_ko_gal_red_pct",
                        "ade1_gal_fisher_p", "ade1_glu_fisher_p"),
             value  = c(wt_gal$red_pct, ko_gal$red_pct,
                        ft_gal$p.value, ft_glu$p.value)),
  if (!is.null(uvb)) data.table(
    metric = c("ung1_gal_pct", "ung1_gal_p", "ung1_glu_pct", "ung1_glu_p"),
    value  = c(round(uv("galactose", "estimate"), 2), uv("galactose", "p_adj"),
               round(uv("glucose", "estimate"), 2), uv("glucose", "p_adj"))))
fwrite(num, file.path(OUT, "numbers.csv"))

cat("\n=== ADE1 red/white ===\n"); print(rw[, .(genotype, carbon, red, total, red_pct)], class = FALSE)
cat(sprintf("\n  galactose (editor ON) : %.1f%% vs %.1f%% red, %.1fx, Fisher P = %.3g\n",
            wt_gal$red_pct, ko_gal$red_pct, wt_gal$red_pct / ko_gal$red_pct, ft_gal$p.value))
cat(sprintf("  glucose  (editor OFF) : %.2f%% vs %.2f%% red, Fisher P = %.3g\n",
            wt_glu$red_pct, ko_glu$red_pct, ft_glu$p.value))
if (!is.null(uvb))
  cat(sprintf("\n=== ung1D-BE3 vs BE3, no gRNA ===\n  galactose (editor ON) : %+.2f%%/gen [%.2f, %.2f], P = %.3g\n  glucose  (editor OFF) : %+.2f%%/gen [%.2f, %.2f], P = %.3g\n",
              uv("galactose", "estimate"), uv("galactose", "lower_cl"),
              uv("galactose", "upper_cl"), uv("galactose", "p_adj"),
              uv("glucose", "estimate"), uv("glucose", "lower_cl"),
              uv("glucose", "upper_cl"), uv("glucose", "p_adj")))
cat(sprintf("\nsaved %s\n", OUT))
