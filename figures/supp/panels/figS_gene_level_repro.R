## Supplementary gene-level panel A — the gene score, computed twice.
##
## The claim it supports: "Gene scores in galactose were highly reproducible between the
## two replicate cultures (r = 0.91)".
##
## Only the gene-score r IS ANNOTATED. The sentence also gives the variant-level r = 0.69
## for contrast, and an earlier version printed both here. It read as though the panel
## were showing two correlations when it draws one: the 0.69 is computed on 308,437
## variants that are nowhere on these axes, so a number sitting on a scatter of 5,919
## genes invites the reader to look for it. The comparison belongs in the sentence, which
## makes it; the panel shows the quantity it actually plots.
##
## The two axes are the SAME SCORE FIT INDEPENDENTLY ON EACH SCREEN, not a split of one
## fit -- 03_gene_reproducibility_numbers.R refits per screen, so a gene's two values
## share no data and the correlation is not inflated by a common term. Genes scored in
## only one arm have no second value and are absent; 5,919 of 5,919 genes carry both.
##
## Why the pathway genes are marked. The section's two named results, the galactose
## requirement and the nutrient dropout, should land at the depleted extreme in BOTH
## screens if they are real, and that is a stronger statement than the overall r: a
## correlation of 0.91 is compatible with the specific genes being noise. Marking them
## shows they are reproducibly extreme, and it is the same membership panel B draws.
##
## No per-gene labels except UNG1. Seventeen marked genes on a 3.5-inch panel is a label
## thicket, and the genes are named individually elsewhere -- the uracil and leucine ones
## on panel B's y axis, the galactose ones on Figure 4D's. UNG1 is labelled because it is
## the one mark on the enriched side and the section that follows is about it.
##
## HOLLOW = FUNCTIONALLY REDUNDANT, the same convention Figure 4's panels document:
## URA5/URA10, LEU9/BAT2, GAL3/PGM1/GAL80 are the genes a paralogue covers or the
## regulator that is not needed once the pathway is induced, so they are the ones that
## should NOT deplete. Drawing them hollow rather than dropping them makes the prediction
## checkable in both screens at once.
##
## Reads:  results/06_gene_level/03_gene_reproducibility/gene_effect_per_screen.csv
##         results/06_gene_level/03_gene_reproducibility/gene_reproducibility_stats.csv
##         results/06_gene_level/03b_condition_specific_pathways/condition_specific_pathways.csv
## Returns: a ggplot. Writes nothing.

figS_gene_level_repro <- function() {
  RR <- ms_read(file.path(ms_results("06_gene_level", "03_gene_reproducibility"),
                          "gene_effect_per_screen.csv"),
                "analysis/06_gene_level/03_gene_reproducibility.R")
  ST <- ms_read(file.path(ms_results("06_gene_level", "03_gene_reproducibility"),
                          "gene_reproducibility_stats.csv"),
                "analysis/06_gene_level/03_gene_reproducibility.R")

  ## Pathway membership from 03b, plus UNG1, which is not one of 03b's sets: it is the
  ## top enriched gene and belongs to the editor-cost result, not to a nutrient pathway.
  ## The same sets panel B facets, so the two panels mark the same genes.
  PS <- .drop_sets()
  PS[, path := SET_PATH[set]]
  hl <- rbind(PS[, .(alias, path, redundant = grepl("redundant|dispensable", set))],
              data.table(alias = "UNG1", path = "UNG1", redundant = FALSE))

  d <- merge(RR, hl, by = "alias", all.x = TRUE)
  d[, `:=`(x = pct_per_gen(effect_screen1), y = pct_per_gen(effect_screen2))]
  ## A marked gene with no score in one arm cannot be plotted; none currently.
  d[is.na(x) | is.na(y), path := NA_character_]
  d[, path := factor(path, names(PATH_COL))]

  bulk <- d[is.na(path)]
  mark <- d[!is.na(path)][order(path)]

  r_gene <- ST$pearson_r[1]

  ## The annotation goes in the TOP-LEFT corner. A reproducible scatter fills the
  ## diagonal and leaves both off-diagonal corners empty; top-left is the one the legend
  ## does not want, since the marked genes are depleted and sit bottom-left.
  lim <- range(c(d$x, d$y), na.rm = TRUE)

  ggplot(bulk, aes(x, y)) +
    ## Zero in both arms, so "no effect" is a visible position rather than something the
    ## reader interpolates off the axis ticks; the same grey rule panel B draws at zero.
    ## Solid and lighter than the identity line, which is the dashed one.
    geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.4) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey70",
                linewidth = 0.4) +
    geom_point(colour = "grey82", size = 0.5, shape = 16) +
    geom_point(data = mark, aes(colour = path, shape = redundant), size = 1.9,
               stroke = 0.7) +
    ggrepel::geom_text_repel(
      data = mark[alias == "UNG1"], aes(label = alias), size = 2.6, fontface = "italic",
      colour = "grey25", min.segment.length = 0, segment.colour = "grey70",
      nudge_x = -1.4, nudge_y = 0.9, seed = 1) +   # unseeded, the label moved run to run
    annotate("text", x = lim[1], y = lim[2], hjust = 0, vjust = 1, size = 2.9,
             colour = "grey25", label = sprintf("r = %.2f", r_gene)) +
    scale_colour_manual(values = PATH_COL, drop = FALSE, name = NULL,
                        labels = c(galactose = "galactose utilization",
                                   uracil = "uracil biosynthesis",
                                   leucine = "leucine biosynthesis",
                                   UNG1 = "UNG1")) +
    ## 21 is the hollow circle, 16 the filled one; `colour` carries both, so a dispensable
    ## gene is a ring in its pathway's hue rather than a different hue.
    ##
    ## The shape gets its own key, in panel B's words. Hollow-means-dispensable was stated
    ## only in the caption, which made the one encoding carrying the figure's PREDICTION
    ## the one a reader had to leave the panel to decode. The keys are drawn in grey so
    ## the shape legend does not also appear to name a pathway.
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), name = NULL,
                       breaks = c(FALSE, TRUE),
                       labels = c("required", "dispensable"),
                       guide = guide_legend(
                         override.aes = list(colour = "grey30", size = 1.9))) +
    coord_equal(xlim = lim, ylim = lim) +
    ## "gene score", NOT "gene score (%/gen)". The score is scaled like a per-generation
    ## percentage and is comparable with one, but it is an EQUAL-WEIGHTED composite of a
    ## gene's nonsynonymous and truncating arms -- not the growth rate of any strain that
    ## exists. Labelling the axis %%/gen invites a reader to take it as one. fig3A has
    ## always used the bare "gene score"; these were the panels that disagreed.
    labs(x = "gene score, replicate 1", y = "gene score, replicate 2") +
    theme_fig(11) +
    theme(axis.title = element_text(size = 8.5),
          legend.position = "inside",
          legend.position.inside = c(0.97, 0.03),
          legend.justification = c(1, 0),
          legend.text = element_text(size = 7.2),
          legend.key.height = unit(9, "pt"),
          legend.key.width = unit(9, "pt"),
          ## pathway above shape, both in the empty lower-right triangle a reproducible
          ## scatter leaves; stacked rather than side by side so neither runs into the
          ## point cloud along the diagonal
          legend.box = "vertical",
          legend.box.just = "right",
          legend.spacing.y = unit(1, "pt"),
          legend.margin = margin(0, 0, 0, 0))
}
