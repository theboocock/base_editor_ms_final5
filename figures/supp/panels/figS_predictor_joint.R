## Supplementary panels — the eight predictors as odds ratios, each alone and then all
## eight in one model.
##
## ONE FUNCTION, TWO PANELS. figS_predictor_or("marginal") and figS_predictor_or("joint")
## differ only in which column they draw, so they cannot drift apart in scaling,
## orientation, colour or row order. They also SHARE AN X RANGE, computed over both fits,
## which is the whole point of drawing them as a pair: the shrinkage from one to the
## other is read by eye across the two panels, and it is not readable if each panel
## rescales to its own data.
##
## WHY NOT COMPARE AGAINST PANEL A INSTEAD. A gives the same predictors one at a time as
## AUROC, which answers the same question in a different currency: AUROC is a rank
## statistic, a log odds ratio per SD is an effect size, and no reader can convert one to
## the other by eye. The marginal panel is what makes the joint panel legible, because it
## is in the same units on the same axis.
##
## SIGNED AND ORIENTED, NOT |log OR|, and this is why these are figures and not a table.
## Multiplying by dmg_up puts "predicted more damaging" to the right for every predictor,
## whichever way its own score runs. Fitted alone all sixteen rows are then positive,
## which is the check that the direction vector is right. In the joint fit three of the
## eight land on the WRONG side of zero in essential genes (PROVEAN, phyloP, SIFT) and
## four in non-essential (those plus RSA) -- the suppression the emitting script's SIGN
## CHECK header describes, where ESM1b absorbs a collinear predictor's signal at VIF 2.3
## and the residual points backwards. PROVEAN still clears BH at 0.016, so a reader going
## by the P alone would call it independent. On an absolute axis |log 1.079| = 0.08 would
## draw on the same side as the genuine survivors and the reversal would be invisible.
##
## COLOUR IS ESS_COL AND THE POINTS DODGE, both taken from panel A rather than chosen
## here, so one colour means one thing across the whole figure and a reader who has
## learnt A's legend does not have to learn another.
##
## Reads:  results/07_coding_biology/03_independence_vs_esm1b/joint_all_predictors.csv
##           8 predictors x 2 strata; or_marginal and or_per_sd are fitted on the SAME
##           rows (the pairwise table cannot supply the marginal arm -- see that script)
## Returns: a ggplot. Writes nothing.

figS_predictor_or <- function(which = c("marginal", "joint")) {
  which <- match.arg(which)
  R <- file.path(.MS5_ROOT, "results", "07_coding_biology", "03_independence_vs_esm1b")
  made_by <- "analysis/07_coding_biology/03_independence_vs_esm1b.R"
  d <- ms_read(file.path(R, "joint_all_predictors.csv"), made_by)

  LAB <- c(esm1b_score_min = "ESM1b", foldx_ddg = "FoldX ΔΔG",
           rsa = "RSA (burial)", aa_simpson_overall = "amino-acid diversity",
           evo2_delta_score = "Evo 2", provean_score_min = "PROVEAN",
           sift_score = "SIFT", phylop_score = "phyloP")
  stopifnot(all(d$predictor %chin% names(LAB)), !anyNA(d$dmg_up))

  ## LABELS AND ROW ORDER TAKEN FROM PANEL A'S OWN INPUT. The panels sit in one row and
  ## share a single column of names, supplied by A, so the factor levels have to be
  ## identical or the rows do not line up. Reading auroc.csv here is what guarantees
  ## that; two hand-kept vectors drifted the first time either panel's labels changed
  ## ("alignment diversity" against A's "amino-acid diversity").
  au <- ms_read(file.path(ms_results("07_coding_biology", "04_predictor_auroc"),
                          "auroc.csv"), AUROC_MADE_BY)
  ## SCORED LEVEL CARRIES ACROSS. Shape means "substitution-level or position-level" on
  ## panel A, so it has to mean that here too rather than every point being a circle --
  ## otherwise one glyph means two things on one figure. Read from SUBST_LEVEL, the
  ## constant panel A uses, and BEFORE the two label renames below, because that is the
  ## spelling SUBST_LEVEL holds ("Evo2", not "Evo 2").
  au[, level := fifelse(label %chin% SUBST_LEVEL,
                        "substitution-level", "position-level")]
  au[label == "Evo2", label := "Evo 2"]
  au[label == "alignment diversity", label := "amino-acid diversity"]
  LEV <- au[stratum == "essential"][order(auc), label]
  LVL <- au[stratum == "essential"][, stats::setNames(level, label)]

  d[, `:=`(m     = dmg_up * log(or_marginal),
           j     = dmg_up * log(or_per_sd),
           lab   = factor(LAB[predictor], levels = LEV),
           strat = factor(stratum, levels = c("essential", "non-essential")))]
  d[, level := LVL[as.character(lab)]]
  stopifnot(!anyNA(d$lab), !anyNA(d$level))

  ## shared across BOTH panels, over both fits and their intervals
  XLIM <- range(c(d$m - 1.96 * d$se_marginal, d$m + 1.96 * d$se_marginal,
                  d$j - 1.96 * d$se_per_sd,   d$j + 1.96 * d$se_per_sd))

  if (which == "marginal") {
    d[, `:=`(v = m, se = se_marginal)]; xlab <- "log OR per SD, each alone"
  } else {
    d[, `:=`(v = j, se = se_per_sd)];   xlab <- "log OR per SD, all eight jointly"
  }
  ## GROUPING BAND. B and C both carry this one-level strip, so the two identical
  ## headers sit side by side and read as a single label spanning the pair -- which is
  ## the grouping, got without adding a title element to compose(). A fourth element
  ## would be handed a tag by plot_annotation(tag_levels = "A"), and a bold "D" floating
  ## over B and C is worse than no bracket at all. Each panel's x title then says which
  ## of the two fits it is, so the pair reads "logistic regression: alone | jointly".
  ## SHORT. "logistic regression, log OR per SD" was clipped at both ends on a ~2.3 in
  ## panel -- ggplot does not wrap strip text -- so the units moved to the x title and
  ## the band carries only the two words that do the grouping.
  d[, grp := "logistic regression"]

  ggplot(d, aes(v, lab, colour = strat, shape = level)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey55") +
    geom_linerange(aes(xmin = v - 1.96 * se, xmax = v + 1.96 * se),
                   position = position_dodge(width = 0.55), linewidth = 0.4) +
    geom_point(position = position_dodge(width = 0.55), size = 1.5) +
    ## Both scales guide = "none": the figure collects one legend and panel A supplies
    ## it. Declaring them here as well would be harmless (patchwork merges identical
    ## guides) but it is clearer that A owns the key.
    scale_colour_manual(values = ESS_COL, guide = "none") +
    scale_shape_manual(values = c(`substitution-level` = 16, `position-level` = 17),
                       guide = "none") +
    facet_wrap(~ grp) +
    coord_cartesian(xlim = XLIM) +
    labs(x = xlab, y = NULL) +
    theme_fig(8) +
    ## NAMES ON EVERY PANEL. They were on A alone, which saved width but left B and C as
    ## two grids of points a reader had to track back across the figure to identify.
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 7.5),
          panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25))
}
