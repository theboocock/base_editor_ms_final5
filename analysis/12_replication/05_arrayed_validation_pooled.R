## Arrayed plate-reader validation, pooled across runs.
##
## 04_arrayed_validation.R imports ONE run (be_validation_aug24, 15 strains). A later run
## (be_validation_sep19) covers the five panel guides that run missed: APC11_2, IPL1_2,
## SCR_1, SCR_2 and YRB1_2. Together they cover the whole 20-guide panel.
##
## POOLING IS ONLY VALID BECAUSE THE CONTROLS MATCH. aug24 reports each strain against its
## own plate control; sep19 reports each strain against 3323, which is the same control
## strain and, critically, also carries the base editor. A comparison against a plain
## editor-free parent would carry the editor's own growth cost (about 10% in be_validation
## _sep21) and would make every guide look depleted. If a future run uses a different
## comparator, it CANNOT be added here without renormalising first.
##
## Genotyped-isolate runs (sep13/sep16 *_by_genotype) are deliberately excluded: they
## measure confirmed genotypes rather than guide-level cultures, and are not the same
## experiment as the two runs pooled here.
##
## Screen effects are pulled live from cbe_df, keyed on the panel spacer, so the comparison
## cannot drift from the callset.
##
## Output: results/12_replication/05_arrayed_validation_pooled/
source("load_frozen.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT <- ms_results("12_replication", "05_arrayed_validation_pooled")
PD  <- Sys.getenv("PLATE_DIR",
  file.path(.MS5_ROOT, "data", "external", "plate_reader"))
RUN <- function(r, f) file.path(PD, "results", r, f)

## ---- run 1: aug24, emmeans-style contrasts against GG203-1 ----
## Reads stats_contrasts.csv, NOT screen_vs_plate.csv. The per-clone file gave a mean
## across clones and an interval spanning them (min lower, max upper), which is a SPREAD
## across transformants, not a confidence interval on an effect -- so aug24 and sep19
## bars meant different things and could not be drawn on one panel. The plate project
## refit aug24 the way sep19 is fitted (2026-09-27): wells pooled inside a Welch test
## rather than averaged first, BH adjustment, no plate adjustment, and the comparator
## GG203-1 carries the base editor plus a blank plasmid, as 3323 does for sep19.
a <- fread(RUN("be_validation_aug24", "stats_contrasts.csv"))
## GROWTH RATE ONLY. ms_final4 also pulled auc_vs_control_pct through to an `auc`
## column. plate_reader_analyses no longer emits that metric, and nothing read the
## column: the manuscript reaches plate_vs_screen_pooled.csv through .plsv with
## col = "rate" or "p_raw" only.
a <- a[metric == "growth_vs_control_pct" & grepl(" - GG203-1$", contrast)]
a[, label := sub(" - GG203-1$", "", contrast)]
a <- a[label != "GG203-2"]                        # the failed control clone, not a variant
aug <- dcast(a, label ~ metric, value.var = "estimate")
setnames(aug, "growth_vs_control_pct", "rate", skip_absent = TRUE)
## p_raw and p_adj carried through, not recomputed -- the same thing 04_scr1_validation
## does for its two strains, so a figure that puts a P on this panel quotes the plate
## project's own test rather than a second one fitted here. p_adj is BH across every
## contrast on the plate (aug24 ran Holm from 2026-09-27 to 2026-10-12 and is back on BH);
## both are emitted so the caption can say which it is drawing.
.aci <- a[metric == "growth_vs_control_pct", .(label, lo = lower_cl, hi = upper_cl,
                                               n_clone = n1, p_raw, p_adj)]
aug <- merge(aug, .aci, by = "label")
aug[, run := "aug24"]

## ---- run 2: sep19, contrasts against 3323 ----
s <- fread(RUN("be_validation_sep19", "stats_contrasts.csv"))
s <- s[metric == "growth_vs_control_pct" & grepl(" - 3323$", contrast)]
s[, label := sub(" - 3323$", "", contrast)]
s[label == "APC11", label := "APC11_2"]          # sep19 shortens the panel label
sep <- dcast(s, label ~ metric, value.var = "estimate")
setnames(sep, "growth_vs_control_pct", "rate", skip_absent = TRUE)
.sci <- s[metric == "growth_vs_control_pct", .(label, lo = lower_cl, hi = upper_cl,
                                               n_clone = n1, p_raw, p_adj)]
sep <- merge(sep, .sci, by = "label")
sep[, run := "sep19"]

plate <- rbind(aug, sep[, names(aug), with = FALSE])
if (anyDuplicated(plate$label))
  stop("[08] a guide appears in more than one run: ",
       paste(plate$label[duplicated(plate$label)], collapse = ", "))

## ---- screen effect, live from the callset, keyed on the panel spacer ----
PANEL <- fread("analysis/11_validation_panel/validation_panel.tsv", sep = "\t",
               colClasses = "character")
d <- data.table::copy(cbe_df)[!is.na(estimate)]
## The screen side now carries its STANDARD ERROR as well as its point estimate. A
## figure drawing the screen estimate beside a distribution of plate wells was drawing
## it as a bare rule, which reads as a fixed reference when it is itself a measurement
## with uncertainty -- and at these effect sizes the screen interval is not narrow.
## The row is chosen by which.min(estimate) as before, and the SE taken from the SAME
## row so the point and its interval cannot come from different guides.
sc <- d[guide %chin% PANEL$guide,
        .(screen_pct = pct_per_gen(estimate[which.min(estimate)]),
          screen_se  = pct_per_gen(std.error[which.min(estimate)]),
          screen_fdr = FDR[which.min(estimate)]), by = guide]
sc[, `:=`(screen_lo = screen_pct - 1.96 * screen_se,
          screen_hi = screen_pct + 1.96 * screen_se)]
sc <- merge(PANEL[, .(label, guide)], sc, by = "guide")[, !"guide"]

m <- merge(plate, sc, by = "label", all.x = TRUE)
if (m[is.na(screen_pct), .N])
  stop("[08] no screen estimate for: ", paste(m[is.na(screen_pct), label], collapse = ", "))
m[, agree := sign(rate) == sign(screen_pct)]
setorder(m, screen_pct)

## ---- statistics, per run and pooled ----
stat <- function(dt, tag) {
  sp <- suppressWarnings(cor.test(dt$screen_pct, dt$rate, method = "spearman"))
  pe <- cor.test(dt$screen_pct, dt$rate, method = "pearson")
  data.table(set = tag, n = nrow(dt),
             agree_n = sum(dt$agree), agree_pct = round(100 * mean(dt$agree), 1),
             spearman = round(unname(sp$estimate), 3), spearman_p = signif(sp$p.value, 3),
             pearson  = round(unname(pe$estimate), 3), pearson_p  = signif(pe$p.value, 3))
}
tab <- rbindlist(list(stat(m[run == "aug24"], "aug24 only"),
                      stat(m[run == "sep19"], "sep19 only"),
                      stat(m, "pooled")))

## ---- per-well values behind the aug24 contrasts ----
## The summary above is one row per strain. A figure that wants to show the ACTUAL
## measurements needs the wells, and a panel may not compute them itself, so they are
## emitted here. growth_vs_control_pct is taken from the plate project rather than
## recomputed: it is the same column the contrasts above are fitted on, so a per-well
## panel and the strain-level interval cannot disagree about what was measured.
##
## BOTH RUNS. This used to be aug24 only, on the stated grounds that "sep19's results
## folder carries no well_metrics.csv". It does -- with the same growth_vs_control_pct
## column -- so the note was stale and the consequence was that D327N, APC11_2, YRB1_2
## and the two SCR guides had no well-level data any figure could draw, while their
## summary contrasts sat in the table above looking complete.
##
## EACH RUN AGAINST ITS OWN CONTROL, which is what makes pooling them legitimate:
## aug24 reports against GG203-1 and sep19 against 3323, both editor-plus-blank-plasmid
## strains, so a well's value means the same thing in either run. The control's OWN
## wells are kept and labelled, because a panel that shows a variant's wells without
## the control's has no yardstick for them.
##
## GG203-2 IS DROPPED as a control. It is the plate-2 copy of the same unedited strain
## and it grew badly (-36 to -45 %/gen); the plate project's own config already
## excludes it as a reference. Kept out here too rather than left for a panel to
## rediscover.
.wells <- function(run, dir, ctrl) {
  wm <- RUN(dir, "well_metrics.csv")
  if (!file.exists(wm)) { message("[08] no well_metrics.csv for ", run); return(NULL) }
  w <- fread(wm)[excluded == FALSE & !is.na(growth_vs_control_pct)]
  ## the two runs name the display column differently -- aug24 `label`, sep19
  ## `screen_label` -- so the column is resolved rather than assumed. Getting this
  ## wrong is how the sep19 wells would silently come back empty.
  lc <- if ("label" %chin% names(w)) "label" else "screen_label"
  w[, .lab := as.character(get(lc))]
  ## the control's own wells carry no contrast against themselves in some exports;
  ## keep them either way and name them, since they are the comparison
  w[, is_control := strain %chin% ctrl]
  w <- w[is_control == TRUE | (!is.na(.lab) & .lab != "")]
  w[is_control == TRUE, .lab := paste0(strain, " (control)")]
  w[, .(run, label = .lab,
        clone = if ("clone" %chin% names(w)) clone else NA_integer_,
        well, plate, is_control,
        mu_max, rate = growth_vs_control_pct, auc = auc_vs_control_pct)]
}
ww <- rbindlist(list(.wells("aug24", "be_validation_aug24", "GG203-1"),
                     .wells("sep19", "be_validation_sep19", "3323")), fill = TRUE)
ww <- ww[label != "GG203-2 (control)"]
if (nrow(ww)) {
  fwrite(ww, file.path(OUT, "wells.csv"))
  cat(sprintf("wrote wells.csv: %d wells, %d strains, runs %s\n", nrow(ww),
              uniqueN(ww$label), paste(sort(unique(ww$run)), collapse = "+")))
  print(ww[, .(wells = .N), by = .(run, label)][order(run, -wells)], class = FALSE)
} else message("[08] no wells written")

fwrite(m,   file.path(OUT, "plate_vs_screen_pooled.csv"))
fwrite(tab, file.path(OUT, "correlations.csv"))


## numbers.csv, in the shape .repnum() expects, so the manuscript can read this pooled
## set the same way it read the single-run one. Keys mirror 04_arrayed_validation's where
## they mean the same thing; the unit here is a STRAIN (one guide, clones collapsed), not
## a clone, because clone-level counting lets one strain vote several times -- CYR1 has
## three clones and THS1's two disagree in sign.
## Sign agreement is the loose criterion; REPLICATED additionally requires the plate
## arm's own 95% interval to exclude zero, which is what the HDR panel demands and what
## Figure 1D marks with a filled triangle. Four guides (BSP1, POL31, PPM1, UNG1) agree in
## direction on intervals that span zero, so the two counts differ by exactly those.
m[, replicated := (lo > 0 | hi < 0) & sign(rate) == sign(screen_pct)]
.pooled <- tab[set == "pooled"]
fwrite(data.table(
  metric = c("n_strains", "n_concordant", "pct_sign_rate", "n_replicated",
             "rho_rate", "rho_rate_p", "r_rate", "r_rate_p",
             "n_enriched_confirmed", "n_runs"),
  value  = c(.pooled$n, .pooled$agree_n, .pooled$agree_pct, sum(m$replicated),
             .pooled$spearman, .pooled$spearman_p, .pooled$pearson, .pooled$pearson_p,
             ## enriched premature stops, derived from the panel's own consequence
             ## call rather than hardcoded, so it cannot drift from the callset
             { .vp <- fread(file.path(ms_results("11_validation_panel",
                                                 "01_guide_estimates"),
                                      "validation_guide_estimates.csv"))
               .st <- .vp[CONSEQUENCE == "stop_gained" & estimate > 0, label]
               m[label %chin% .st & screen_pct > 0, .N] },
             uniqueN(m$run))),
  file.path(OUT, "numbers.csv"))
cat("\nwrote numbers.csv for the manuscript\n")

cat("\n================ per guide ================\n")
print(m[, .(label, run, screen_pct = round(screen_pct, 2), rate = round(rate, 1),
            agree)], class = FALSE)
cat("\n================ correlations ================\n"); print(tab, class = FALSE)
cat(sprintf("\nsaved to %s\n", OUT))
