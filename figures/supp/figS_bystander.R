## Supplementary figure for note 3 (bystander and edit-burden contamination).
## One composite that backs the note's quantitative claims:
##   A: predicted editing efficiency by variant class. Efficiency is NOT balanced
##      across classes, and the imbalance runs in the same direction as the
##      depletion ranking, so it has to be shown rather than assumed away.
##      Because low efficiency attenuates a measured effect toward zero, the
##      low-efficiency classes are biased toward UNDER-calling depletion; this is
##      why activity is carried as a covariate in every sensitivity refit.
##   B: essential-stop depletion by predicted editing-activity quartile — activity
##      is the editing-competence readout (source 07_activity_burden_decomposition
##      quartile_rates). Essential stops are lethal at the focal edit, so depletion
##      tracks whether the guide edited at all.
## The position-tier odds ratios are reported in the note text, not a panel.
##
## The former panel A (per-class depletion at a burden-free reference, from
## 06_class_comparison) was dropped: it was cited nowhere, and it plotted a
## counterfactual rate computed by zeroing the burden, which is the kind of
## adjusted rate ms_final4 does not report.
## Output: the manuscript-numbered bystander figure in figures_final/supplementary/.

source("load_frozen.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })

th <- theme_classic(base_size = 10) +
  theme(axis.text = element_text(colour = "black"),
        plot.title = element_text(face = "bold", size = 11))
## consequence palette, consistent with Figure 2 (Set2 family)
cpal <- c(nonsynonymous = "#FC8D62", synonymous = "#E78AC3",
          noncoding = "#66C2A5", stop_gained = "#8DA0CB")
clab <- c(stop_gained = "premature\nstop", nonsynonymous = "nonsyn-\nonymous",
          noncoding = "noncoding", synonymous = "synonymous")

## ── Panel A: predicted editing efficiency by variant class ──────────────────
CLS <- c("stop_gained", "nonsynonymous", "noncoding", "synonymous")
eff <- data.table::copy(cbe_df)[
  is_variant_rep == TRUE & !is.na(estimate) & !is.na(forecast_be_score) &
  CONSEQUENCE %in% CLS]
eff[, cls := factor(CONSEQUENCE, levels = CLS)]

p_A <- ggplot(eff, aes(cls, forecast_be_score, fill = CONSEQUENCE)) +
  geom_violin(scale = "width", width = 0.85, linewidth = 0.25, colour = "grey30") +
  geom_boxplot(width = 0.13, outlier.shape = NA, linewidth = 0.3, fill = "white") +
  scale_fill_manual(values = cpal, guide = "none") +
  scale_x_discrete(labels = clab) +
  labs(x = NULL, y = "predicted editing efficiency",
       title = "Editing efficiency by class") +
  th

## ── Panel B: essential-stop depletion by editing-activity quartile ───────────
q <- fread("results/05_variant_classes/07_activity_burden_decomposition/quartile_rates.csv")
q[, pct := 100 * dep_rate]
p_B <- ggplot(q, aes(q, pct)) +
  geom_col(fill = "#3182BD", width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), vjust = -0.4, size = 3) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.08))) +
  ## No panel title (user, 2026-12-16). The caption names what each panel shows, and the
  ## axes carry the rest; a title repeated both.
  labs(x = "predicted editing-activity quartile", y = "% depleted") +
  th

## ── Panel C: measured fitness footprint of an editable C, by position ───────
## MOVED HERE 2026-10-05 from 06_offwindow_editing.R, which was deleted. That figure's
## other two panels were BE-Hive (a BE4/mouse-ES model) shown as absolute conversion
## rates; BE-Hive is used nowhere else in the manuscript and its rates do not transfer
## to BE3 in yeast, only its positional shape. This panel is the one the note actually
## cites and it is measured here, not predicted.
##
## Off-window positions only. The scan runs on single-edit guides, so positions 4-8 are
## conditioned on (they hold the focal edit) and their bars are not comparable with the
## off-window ones — plotting them invites reading an in-window cytosine as protective.
## The shaded band marks the excluded window.
##
## Tier names are the display ones. The model columns are high/other/outer; prose and
## figures say high/medium/low, so the fcase below renames for the legend only.
TIER_COL <- c(high = "#8DA0CB", medium = "#66C2A5", low = "grey65")
TIER_LVL <- c("high", "medium", "low")
win <- annotate("rect", xmin = 3.5, xmax = 8.5, ymin = -Inf, ymax = Inf,
                fill = "#FC8D62", alpha = 0.12)
pp <- fread("results/05_variant_classes/08_bystander_position_justification/per_position_correlations.csv")
pp <- pp[consequence_class == "synonymous" & position %between% c(1, 20) &
         !position %between% c(4, 8)]
pp[, tier := fcase(tier == "high", "high", tier == "other", "medium",
                   default = "low")]
p_C <- ggplot(pp, aes(position, spearman)) + win +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_col(aes(fill = factor(tier, levels = TIER_LVL)), width = 0.78) +
  scale_fill_manual(values = TIER_COL, name = NULL,
                    limits = c("high", "medium", "low")) +
  scale_x_continuous(breaks = c(1, 4, 8, 10, 12, 16, 20)) +
  labs(x = "protospacer position", y = "correlation with measured effect",
       subtitle = "negative = more depleted") +
  th + theme(plot.subtitle = element_text(size = 8.5, colour = "grey30"),
             legend.position = "top", legend.key.size = unit(0.35, "cm"))

## Panel a dropped (user, 2026-12-16): the per-class efficiency violins. Its code is kept
## above, like the earlier dropped panel. It was the only panel of this figure whose claim
## -- that predicted efficiency is not balanced across classes -- appeared nowhere in the
## manuscript except its own caption, so a reader met a result with no argument attached
## to it. What it was really there to support, that low efficiency attenuates effects
## toward zero and so biases the low-efficiency classes toward UNDER-calling depletion, is
## an argument the note makes in prose and does not need a panel for.
## The two that remain are the two the note actually cites, and they move up a letter:
## the activity-quartile panel is now A and the off-window footprint is now B. Every
## `fig. S9B` in the text means this A, and every `fig. S9C` means this B.
fig <- plot_grid(p_B, p_C, labels = c("A", "B"), label_size = 13, nrow = 1,
                 rel_widths = c(1, 1.1))
ggsave(supp_figure_path("bystander"), fig, create.dir = TRUE, width = 7.8, height = 3.4,
       dpi = 300, device = ragg::agg_png)
