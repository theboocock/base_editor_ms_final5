## Fig. S<effectdist> — distribution of measured fitness effects by variant class.
##
## Companion to the main-text depletion-rate contrast (Fig. 2A). The rate contrast
## only reads the significant tail, which is the part of the comparison a competing
## claim disputes; this shows the WHOLE distribution, so the shift is visible at
## every quantile rather than at one threshold. Non-targeting controls are the
## neutral reference, which also places each class relative to no effect.
##
## Drawn from a pre-computed quantile grid (02_class_effect_distribution.R) so the
## curves cannot drift from the medians quoted in the text.
## Output: the manuscript-numbered effect_distribution figure in figures_final/supplementary/.

source("load_frozen.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({library(data.table); library(ggplot2)})

SRC  <- "results/05_variant_classes/02_class_effect_distribution"
ec   <- fread(file.path(SRC, "effect_ecdf_by_class.csv"))
## The medians beside the panel come from 03's unadjusted median regression, which is
## what the manuscript sentence quotes. They used to come from 02's median_contrast.csv
## (identical values) and that file is gone: 02 now emits only the grid above.
medc <- fread("results/05_variant_classes/03_shen_median_adjusted/median_contrast_by_model.csv")

cpal <- c(nonsynonymous = "#FC8D62", synonymous = "#E78AC3",
          `non-targeting control` = "grey45")
ec[, class := factor(class, levels = names(cpal))]

th <- theme_classic(base_size = 9) +
  theme(legend.position = "top", legend.text = element_text(size = 8),
        axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5))

## No subtitle. It carried the two medians and the fold CI on one line, which did not
## fit the 5.2 in panel and was clipped, and it stated medians the figure draws no
## interval for: the stored contrast has CIs on the DIFFERENCE and the FOLD, not on
## either class median, so there is nothing to put an error bar on. The medians and the
## fold with its CI are quoted in the text, and the points below mark where each curve
## crosses 0.5. The numbers still print to the console log.
mk <- function(d) {
  ggplot(d, aes(pct_gen, p, colour = class)) +
    geom_vline(xintercept = 0, linetype = 3, colour = "grey60", linewidth = 0.4) +
    geom_line(linewidth = 0.8) +
    geom_point(data = d[p == 0.5], size = 1.8, show.legend = FALSE) +
    scale_colour_manual(values = cpal, name = NULL) +
    scale_x_continuous(limits = c(-1.5, 0.5)) +
    labs(x = "fitness effect (%/generation)",
         y = "cumulative fraction of variants") +
    th
}
## Medians and the fold, with the cluster-bootstrap CI on the DIFFERENCE. It was a CI
## on the FOLD before, which only 02's bootstrap produced; 03 reports its interval on
## the difference in %/gen, so that is what this prints. The line goes to the console
## and not into the panel, so nothing drawn changes with it.
.m <- function(s) medc[medc$stratum == s & medc$model == "unadjusted", ][1, ]
sub_all <- sprintf(
  "all guides: medians %.2f (nonsyn) vs %.2f (syn) %%/gen, %.1fx (difference %.2f, 95%% CI %.2f-%.2f)",
  .m("all guides")$median_nonsyn_pct_gen, .m("all guides")$median_syn_pct_gen,
  .m("all guides")$fold_observed, .m("all guides")$diff_pct_gen,
  .m("all guides")$ci_lo_pct_gen, .m("all guides")$ci_hi_pct_gen)

p <- mk(ec)
ggsave(supp_figure_path("effectdist"), p, create.dir = TRUE, width = 5.2,
       height = 4.4, dpi = 300, bg = "white")
cat(sub_all, "\n")
