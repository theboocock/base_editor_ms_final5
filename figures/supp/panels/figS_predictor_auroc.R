## Supplementary — nine predictors of depletion, as AUROC with DeLong intervals, essential
## against non-essential genes.
##
## Ported from analysis/07_coding_biology/04_combined_figure.R (panel pB), which the
## Figure 2 rebuild displaced. The coding paragraphs cite it twice (manuscript.Rmd lines
## 1881 and 1887), so it needs a home in a main figure.
##
## AUROC, NOT A RATE DIFFERENCE. Several of these predictors saturate -- phyloP's top
## quartile is a single tied value -- so a top-versus-rest rate comparison measures where
## the bin edge fell as much as it measures the predictor. AUROC is rank-based and does
## not care.
##
## SHAPE SEPARATES what is scored per SUBSTITUTION from what is scored per POSITION. A
## position-level predictor cannot distinguish two different substitutions at the same
## residue, so it is competing with one hand tied, and the distinction is the text's.
##
## Reads:  results/07_coding_biology/04_predictor_auroc/auroc.csv
## Returns: a ggplot. Writes nothing.

AUROC_MADE_BY <- "analysis/07_coding_biology/04_predictor_auroc.R"
## scored per substitution; everything else is a property of the position
SUBST_LEVEL <- c("SIFT", "PROVEAN", "ESM1b", "Evo2", "FoldX ΔΔG")

figS_predictor_auroc <- function() {
  au <- ms_read(file.path(ms_results("07_coding_biology", "04_predictor_auroc"),
                          "auroc.csv"), AUROC_MADE_BY)
  au <- au[stratum %chin% c("essential", "non-essential")]
  au[, strat := factor(stratum, levels = c("essential", "non-essential"))]
  au[, level := fifelse(label %chin% SUBST_LEVEL, "substitution-level", "position-level")]
  ## match the prose
  au[label == "Evo2", label := "Evo 2"]
  au[label == "alignment diversity", label := "amino-acid diversity"]
  ## ranked by the essential stratum, which is the one the text walks
  au[, label := factor(label, levels = au[strat == "essential"][order(auc), label])]
  ## METHOD BAND, matching the one over panels B and C. Across the figure the strip names
  ## the test and the x title names the statistic, so a reader can tell at a glance that
  ## A and B/C are different tests of the same eight predictors rather than the same test
  ## drawn twice. AUROC is the Mann-Whitney U statistic rescaled, so this is the test the
  ## x axis reports, not a second one.
  au[, grp := "Mann-Whitney U test"]

  ggplot(au, aes(auc, label, colour = strat, shape = level)) +
    geom_vline(xintercept = 0.5, linetype = 2, colour = "grey55", linewidth = 0.3) +
    geom_linerange(aes(xmin = auc_lo, xmax = auc_hi),
                   position = position_dodge(width = 0.55), linewidth = 0.4) +
    geom_point(position = position_dodge(width = 0.55), size = 1.5) +
    scale_colour_manual(values = ESS_COL, name = NULL) +
    scale_shape_manual(values = c(`substitution-level` = 16, `position-level` = 17),
                       name = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 15)),
           shape  = guide_legend(order = 2, override.aes = list(colour = "grey35"))) +
    facet_wrap(~ grp) +
    labs(x = "AUROC (0.5 = random)", y = NULL) +
    theme_fig(8) +
    ## legends BELOW: at nine rows there is no interior space that does not sit on top of
    ## an interval
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 7.5),
          ## same faint row rules as B and C, so the three read as one grid of
          ## predictors rather than one panel without them and two with
          panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
          legend.position = "bottom", legend.box = "vertical",
          legend.box.spacing = unit(0.5, "mm"), legend.spacing.y = unit(-1, "mm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(8, "pt"), legend.text = element_text(size = 6.5))
}
