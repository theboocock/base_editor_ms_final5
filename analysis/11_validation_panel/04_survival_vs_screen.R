## Does arrayed editing survival track the growth effect the pooled screen measured?
##
## Survival (galactose colonies / glucose colonies, from 03_editing_survival.R) is a
## LETHALITY readout on a single culture. The screen's `estimate` is a competitive
## growth-rate difference. They are different measurements of the same variant, so the
## question is rank agreement, not agreement in units: Spearman is the headline and
## Pearson is reported only as a secondary number on a relationship that is not linear.
##
## Per-guide summarisation. A spacer with several editable cytosines installs several
## variants, and a culture dies if ANY installed variant is lethal, so the guide-level
## predictor of survival is the MOST depleting variant the spacer can make, not a mean
## and not the variant-representative row. `worst_pct` is that minimum. `rep_pct` (the
## is_variant_rep row) is carried alongside and the correlation is recomputed on it, so
## the choice is visible rather than buried.
##
## Two known data problems are handled as SENSITIVITY analyses, not silently fixed:
##   - the SCR_1 / SCR_2 identity exchange is already APPLIED upstream in 04, so the
##     sensitivity here runs the other way: the fit is recomputed on the labels as
##     originally pasted, to show what the correction is worth.
##   - CYR1 was plated twice. The two plates are POOLED at the count level in 04
##     (1/134 and 0/128 become 1/262), so one row arrives here and there is nothing to
##     average: a repeat plate of one guide is a repeat measurement, not a second culture.
## The headline number is the one with every culture as reported.
##
## Output: results/11_validation_panel/04_survival_vs_screen/
source("load_frozen.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT  <- ms_results("11_validation_panel", "04_survival_vs_screen")
HERE <- "analysis/11_validation_panel"

surv <- fread(file.path(ms_results("11_validation_panel", "03_editing_survival"),
                        "editing_survival.csv"))
surv <- surv[label != "Control"]
PANEL <- fread(file.path(HERE, "validation_panel.tsv"), sep = "\t", colClasses = "character")
PANEL[, panel_order := as.integer(panel_order)]

## ---- per-guide screen summary ----
d <- data.table::copy(cbe_df)
absent <- PANEL[!guide %chin% d$guide]
if (nrow(absent)) stop("[05] spacer(s) absent from cbe_df: ", paste(absent$label, collapse = ", "))

g1 <- function(x) { x <- unlist(x); if (!length(x)) NA_character_ else as.character(x[1]) }
sc <- d[guide %chin% PANEL$guide & !is.na(estimate),
        .(n_variants   = .N,
          worst_est    = min(estimate),
          worst_fdr    = FDR[which.min(estimate)],
          ## the z behind worst_fdr, so the prose can quote the statistic and not
          ## merely name the test (`statistic` == estimate/std.error on cbe_df)
          worst_z      = statistic[which.min(estimate)],
          worst_conseq = CONSEQUENCE[which.min(estimate)],
          rep_est      = if (any(is_variant_rep)) estimate[is_variant_rep][1] else NA_real_,
          any_sig_dep  = any(FDR < 0.05 & estimate < 0)),
        by = guide]
sc[, worst_pct := pct_per_gen(worst_est)]
sc[, rep_pct   := pct_per_gen(rep_est)]

m <- merge(surv, PANEL[, .(label, guide, panel_order)], by = c("label", "panel_order"))
m <- merge(m, sc, by = "guide")
if (nrow(m) != nrow(surv))
  stop("[05] lost rows joining survival to the screen: ", nrow(surv), " -> ", nrow(m))

## ---- correlations ----
cors <- function(dt, tag, xcol = "worst_pct") {
  x <- dt[[xcol]]; y <- dt$survival
  ok <- complete.cases(x, y)   # rep_pct is NA where no row is the variant representative
  x <- x[ok]; y <- y[ok]
  sp <- suppressWarnings(cor.test(x, y, method = "spearman"))
  pe <- cor.test(x, y, method = "pearson")
  data.table(analysis = tag, predictor = xcol, n = sum(ok), n_dropped = sum(!ok),
             spearman_rho = round(unname(sp$estimate), 3),
             spearman_p = signif(sp$p.value, 3),
             pearson_r = round(unname(pe$estimate), 3),
             pearson_p = signif(pe$p.value, 3))
}

## sensitivity 1: undo the SCR identity exchange, i.e. the labels exactly as pasted
m_swap <- copy(m)
sw <- m_swap$label %chin% c("SCR_1", "SCR_2")
m_swap[sw, survival := rev(survival)]

if (anyDuplicated(m$label))
  stop("[05] a guide arrives more than once; 04 should have pooled its plates")

tab <- rbindlist(list(
  cors(m,      "SCR identity corrected (headline)"),
  cors(m,      "SCR identity corrected", "rep_pct"),
  cors(m_swap, "SCR labels as originally pasted")), fill = TRUE)

## ---- does survival separate the variants the screen called depleted? ----
m[, screen_call := fifelse(any_sig_dep, "significantly depleted", "not depleted")]
wt <- wilcox.test(survival ~ screen_call, data = m)
sep <- data.table(
  comparison = "survival, screen-depleted vs not",
  n_depleted = m[screen_call == "significantly depleted", .N],
  n_other    = m[screen_call == "not depleted", .N],
  median_depleted = round(m[screen_call == "significantly depleted", median(survival)], 3),
  median_other    = round(m[screen_call == "not depleted", median(survival)], 3),
  mann_whitney_p  = signif(wt$p.value, 3))

out <- m[order(worst_pct), .(panel_order, label, category, n_variants,
                             worst_conseq, worst_pct = round(worst_pct, 2),
                             worst_fdr = signif(worst_fdr, 3),
                             worst_z = round(worst_z, 1),
                             rep_pct = round(rep_pct, 2), screen_call,
                             survival, ci_lo, ci_hi, fdr_binom, fdr_quasi, call_quasi, flag)]
fwrite(out, file.path(OUT, "survival_vs_screen.csv"))
fwrite(tab, file.path(OUT, "correlations.csv"))
fwrite(sep, file.path(OUT, "separation_test.csv"))
cat("\n================ per guide ================\n"); print(out, class = FALSE)
cat("\n================ correlations ================\n"); print(tab, class = FALSE)
cat("\n================ separation ================\n"); print(sep, class = FALSE)
cat(sprintf("\nsaved to %s\n", OUT))
