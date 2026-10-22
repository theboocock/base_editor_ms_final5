## Supplementary figure — guide targeting, measured and then modelled.
## Backs Supplementary Note "model".
##   A: the empirical targeting test — guide-depletion Wald z for targeting
##      guides vs non-targeting (rguide) controls, with the z < -3 call marked.
##   B: held-out AUPRC — deployed XGB, LR reference, external predictors, baseline.
##   C: top sequence features of the deployed model, by gain, shaded by SHAP direction.
##   D: composition of the retained guide set — measured vs model-added.
##
## THE ORDER IS THE ARGUMENT. Guide function here is MEASURED first and modelled
## only second: a Cas9 guide-depletion screen run on the same array tells us
## directly which spacers cut, and the sequence model exists only to fill the gap
## for the guides that screen could not quantify. The figure used to open on the
## model's AUPRC, which reads as though the model were the evidence. A is the
## evidence; B and C describe the stand-in; D says how little of the final set the
## stand-in actually supplies (1.4%).
##
## A reads guide_depletion.qs directly rather than a summary CSV, because it draws
## a 352k-guide distribution and no analysis script emits one; the cache is small
## and the read is a couple of seconds. The summary numbers printed on A and D
## still come from the results table, so the panel and the text cannot disagree.
##
## COLOUR, one meaning per hue across the figure:
##   #CA0020  measured depletion (DIR_COL["depleted"] in figures/_setup.R) — A's
##            targeting guides, D's empirically depleted segment
##   #7BAFD4  the sequence model — B's deployed XGB bar, D's model-added segment,
##            and in C the features it reads as predicting a guide will FAIL
##   #A6D854  in C only, the features it reads as predicting a guide will WORK
##   grey65   non-targeting controls (CLASS_COL["non-targeting"])
## Output: figures_final/supplementary/figS_guide_model.png

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("load_frozen.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
setDTthreads(1)
FIG <- file.path("figures_final", "supplementary")
M   <- function(x) ms_results("03_yeast_grna_model", x)

ACCENT <- "#7BAFD4"   # the sequence model
MEASRD <- "#CA0020"   # measured depletion
CTRL   <- "grey65"    # non-targeting controls
th <- theme_classic(base_size = 9) +
  theme(legend.position = "top",
        legend.margin = margin(1, 1, 1, 1),
        legend.box.margin = margin(0, 0, -5, 0),
        legend.text = element_text(size = 8),
        axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        plot.margin = margin(4, 6, 4, 10))

auprc <- fread(file.path(M("02_efficiency_model_auprc"), "auprc.csv"))
## The DEPLOYED model's importances. The elastic-net companion's coefficients were
## panel C until 2026-10-05; it is a reference fit, not the predictor that runs, so a
## panel of its coefficients described a model the paper does not use. Gain is unsigned,
## so this table also carries `shap_cor`/`direction` (2026-10-15) and the panel is
## shaded by them, which keeps importance and direction inside one model.
feat  <- fread(file.path(M("03_top_features"), "xgb_top_features.csv"))
rec   <- fread(file.path(M("01_recovery_and_depletion"), "recovery_and_depletion.csv"))
rv    <- function(k) rec[metric == k]$value

## ── Panel A: the empirical targeting test ──────────────────────────────────
## Randomers are dropped exactly as 01_recovery_and_depletion.R drops them, so the
## n on this panel is the n in the table: 75 genome-targeting control spacers that
## are too small a class to analyse and would otherwise sit in the targeting arm.
## They have to come out of the raw table here because guide_depletion.qs carries
## them inside is_targeting_guide.
gd  <- data.table::copy(guide_depletion)
## The randomer guide list, frozen by freeze/06. ms_final4 read three columns out of
## data/121725_BE/CBE_variant_statistic.csv to recompute it; the result is 75 names.
rnd <- qs2::qs_read("data/frozen/randomer_guides.qs")
gd  <- gd[!guide %chin% rnd & !is.na(statistic)]
gd[, grp := factor(fifelse(is_rguide, "non-targeting control", "targeting"),
                   levels = c("targeting", "non-targeting control"))]

n_tg   <- gd[grp == "targeting", .N]
n_ctrl <- gd[grp != "targeting", .N]
pct_tg <- rv("pct_depleted_Z3")
pct_ct <- 100 * gd[grp != "targeting", mean(statistic < -3)]
or_tg  <- rv("OR_targeting_vs_rguide")

## Density, not counts: the two arms differ 350-fold in n, so a count histogram
## would draw the control arm as a flat line. The x axis is squished at -30
## because the targeting tail runs to z = -590 and a full-range axis puts every
## guide that matters in one pixel column; the squished bin is labelled so the
## clipping is not mistaken for the shape.
##
## The control arm is ALSO shifted left — half of it falls past the cut — and the
## panel says so rather than showing only the targeting percentage. That is not a
## failure of the control: the cut is a per-guide Wald test against a shared size
## factor, so a drifting library depletes a non-targeting spacer too. The
## discrimination is in how far past the cut each arm goes, which is what the odds
## ratio measures and what the shapes here show.
## TRUNCATED, NOT SQUISHED. Piling everything below XLO into the edge bin drew a spike
## there that reads as a real mode. The axis is cut instead and the guides beyond it are
## counted in the legend, so the clipping is a stated number rather than a shape.
XLO <- -30
n_clip <- gd[statistic < XLO, .N, by = grp]
.clip  <- function(g) { v <- n_clip[grp == g]$N; if (!length(v)) 0L else v }
gd[, grp := factor(grp, levels = levels(grp),
                   labels = vapply(levels(grp), function(g) {
                     k <- .clip(g)
                     ## kept short: the full phrasing ran off the panel edge
                     if (k == 0L) g else sprintf("%s (%s < %d)", g,
                                                 format(k, big.mark = ","), XLO)
                   }, character(1)))]
p_A <- ggplot(gd[statistic >= XLO],
              aes(statistic, after_stat(density), fill = grp, colour = grp)) +
  geom_density(alpha = 0.45, linewidth = 0.4, adjust = 1.1) +
  geom_vline(xintercept = -3, linetype = 2, colour = "grey25", linewidth = 0.4) +
  annotate("text", x = -3, y = Inf, hjust = -0.08, vjust = 1.4, size = 2.5,
           colour = "grey25", label = "z = -3") +
  annotate("text", x = XLO, y = Inf, hjust = 0, vjust = 3.3, size = 2.5,
           label = sprintf("%.1f%% of targeting guides past the cut\n(n = %s)",
                           pct_tg, format(n_tg, big.mark = ",")),
           colour = MEASRD, lineheight = 0.95) +
  annotate("text", x = XLO, y = Inf, hjust = 0, vjust = 6.1, size = 2.5,
           label = sprintf("%.1f%% of controls (n = %s)\nOR = %.1f", pct_ct,
                           format(n_ctrl, big.mark = ","), or_tg),
           colour = "grey35", lineheight = 0.95) +
  scale_fill_manual(values = setNames(c(MEASRD, CTRL), levels(gd$grp)), name = NULL) +
  scale_colour_manual(values = setNames(c(MEASRD, CTRL), levels(gd$grp)), guide = "none") +
  scale_x_continuous(limits = c(XLO, NA), breaks = c(XLO, -20, -10, -3, 5)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(x = "guide-depletion z", y = "density") + th +
  theme(legend.text = element_text(size = 7.5), legend.key.size = unit(0.32, "cm"))

## ── Panel B: held-out AUPRC (deployed model vs external tools) ─────────────
## The deployed predictor is the XGB refit (R/guide_efficiency_flags.R sets
## lr_nonfunctional_prob from xgb_all$model — the `lr_` prefix is a misnomer), so
## XGB is highlighted as ours and the external tools are grey.
## The elastic-net row is dropped: it is a companion fit on the same features, not a
## candidate predictor, and listing it beside the external tools implies it was in
## contention. The comparison that matters is the deployed model against the tools a
## reader would otherwise reach for.
pb <- copy(auprc)[!grepl("LR", model)]
pb[, ours := grepl("XGB", model)]
pb[, model := factor(model, levels = model[order(auprc)])]
p_B <- ggplot(pb, aes(model, auprc, fill = ours)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = sprintf("%.3f", auprc)), hjust = -0.12, size = 2.6) +
  scale_fill_manual(values = c(`TRUE` = ACCENT, `FALSE` = "grey72"), guide = "none") +
  scale_y_continuous(limits = c(0, max(pb$auprc) * 1.30), expand = expansion(mult = c(0, 0))) +
  coord_flip() +
  labs(x = NULL, y = "held-out AUPRC") + th

## ── Panel C: what the deployed model leans on ──────────────────────────────
## Gain is unsigned, so the bars are shaded by the SHAP direction of the same
## feature in the SAME fitted model (03_top_features.R writes `direction` from the
## correlation between a feature's value and its own SHAP contribution). This
## replaces the elastic-net companion as the direction source: on dinuc_TT, the
## top feature here, the companion's sign was the opposite one, and it held that
## coefficient in only 3 of 5 folds.
## Both shades are the sequence-model blue, because the whole panel IS the
## sequence model; direction is all the shade encodes.
fc <- head(feat[order(-Gain)], 15L)
fc[, feature := factor(feature, levels = rev(feature))]
fc[, dir := factor(direction,
                   levels = c("predicts non-functional", "predicts functional"))]
stopifnot(!anyNA(fc$dir))
p_C <- ggplot(fc, aes(feature, Gain, fill = dir)) +
  geom_col(width = 0.72) +
  coord_flip() +
  ## Two HUES, not two tints of one: direction is categorical, and a light/dark ramp
  ## of the same blue reads as "more of something". #A6D854 is the Set2 slot nothing
  ## else in the manuscript claims (ESS_COL and CLASS_COL hold #FC8D62 / #66C2A5,
  ## NCRNA_COL holds #E5C494), so it carries no meaning a reader brings with them.
  ## The shared verb lives in the TITLE, so the legend reads as one sentence:
  ## "higher value predicts: non-functional / functional". Untitled, the two keys
  ## said "predicts non-functional" with nothing naming what does the predicting,
  ## which reads as a model output rather than the direction of a feature.
  scale_fill_manual(values = c(`predicts non-functional` = ACCENT,
                               `predicts functional`     = "#A6D854"),
                    labels = c("non-functional", "functional"),
                    name   = "higher value predicts") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = NULL, y = "gain (gradient-boosted model)") +
  ## stacked, not side by side: the two labels laid end to end are wider than the
  ## panel and the second one was cut off at "predicts functio"
  th + theme(legend.text = element_text(size = 7.5),
             legend.title = element_text(size = 7.5),
             legend.key.size = unit(0.3, "cm"),
             legend.direction = "vertical")

## ── Panel D: what the retained set is actually made of ─────────────────────
## One bar, because the comparison is a share of one set and two bars side by side
## would invite reading them as two populations. The model-added sliver is 1.4% and
## is SUPPOSED to look like a sliver — the panel's job is to show that the sequence
## model is a patch over the guides the depletion screen could not quantify, not a
## second source of truth. It is called out with a leader rather than enlarged.
n_emp <- rv("n_retained_empirical"); n_mod <- rv("n_retained_model")
n_tot <- rv("n_functional_retained")
stopifnot(n_emp + n_mod == n_tot)
comp <- data.table(
  route = factor(c("measured: depleted at z < -3", "added by sequence model"),
                 levels = c("measured: depleted at z < -3", "added by sequence model")),
  n = c(n_emp, n_mod))
p_D <- ggplot(comp, aes(x = 1, y = n, fill = route)) +
  geom_col(width = 0.38, colour = "white", linewidth = 0.4,
           position = position_stack(reverse = TRUE)) +
  ## count inside the long segment; the sliver gets a leader out to clear air
  annotate("text", x = 1, y = n_emp / 2, label = format(n_emp, big.mark = ","),
           colour = "white", size = 3, fontface = "bold") +
  annotate("segment", x = 1.21, xend = 1.26, y = n_emp + n_mod / 2,
           yend = n_emp + n_mod / 2, linewidth = 0.3, colour = "grey30") +
  annotate("text", x = 1.29, y = n_emp + n_mod / 2, hjust = 1, vjust = 0, size = 2.6,
           label = sprintf("%s (%.1f%%)", format(n_mod, big.mark = ","),
                           100 * n_mod / n_tot)) +
  annotate("text", x = 0.74, y = 0, hjust = 0, size = 2.6, colour = "grey25",
           label = sprintf("%s guides retained", format(n_tot, big.mark = ","))) +
  scale_fill_manual(values = c(`measured: depleted at z < -3` = MEASRD,
                               `added by sequence model` = ACCENT), name = NULL) +
  scale_y_continuous(labels = function(x) format(x / 1000, big.mark = ","),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_x_continuous(limits = c(0.68, 1.42), breaks = NULL) +
  coord_flip() +
  labs(x = NULL, y = "guides (thousands)") +
  th + theme(legend.position = "top", axis.line.y = element_blank(),
             legend.direction = "vertical", legend.key.size = unit(0.3, "cm"))

for (nm in c("A", "B", "C", "D")) {
  p <- get(paste0("p_", nm))
  d <- switch(nm, A = c(3.7, 3.0), B = c(3.7, 2.8), C = c(3.6, 3.8), D = c(3.6, 2.6))
}

## PANEL D DROPPED 2026-10-05: it split the retained set into 338,555 measured and
## 4,905 model-added. Both numbers are in the text, and at 1.4% the model-added segment
## is a sliver the reader cannot measure off the bar. Its code is kept above.
fig <- cowplot::plot_grid(p_A, p_B, p_C, nrow = 1,
                          labels = c("A", "B", "C"),
                          label_size = 12, label_fontface = "bold",
                          rel_widths = c(1.15, 1, 1))
ggsave(file.path(FIG, "figS_guide_model.png"), fig, width = 11.0, height = 3.6,
       dpi = 300, device = ragg::agg_png)
cat(sprintf("saved guide-model supp figure to %s/figS_guide_model.png\n", FIG))
