## Supplementary gene-level panel B — the nutrient dropout the medium predicts.
##
## THE CLAIM IT SUPPORTS: "Genes involved in leucine and uracil biosynthesis were also
## depleted, consistent with the omission of these nutrients from the medium and the
## resulting requirement for cells to synthesize them", and the galactose sentence above
## it.
##
## THE GEOMETRY IS FIGURE 4 D-F's, deliberately: estimate, its nominal 95% interval, and
## stars for BH-FDR, one row per gene, facets split the sets. A reader who has read
## Figure 4 reads this without learning a new encoding, and the two figures make the same
## kind of claim about the same score.
##
## THE INTERVAL IS NOMINAL 95% (|z| > 1.96) WHILE THE STARS ARE BH-FDR across 5,919
## genes, which is the same split Figure 4F documents: a bar can exclude zero while the
## gene carries no star. The SE is taken from the score fit (se_effect), not recovered
## from z, because 09 emits it directly; it agrees with |effect / z| to the digit.
##
## WHAT MAKES THIS A TEST AND NOT A LIST. The medium is galactose + CSM lacking uracil
## and leucine, so before any score is looked at it predicts, for each of three pathways:
##   the genes with no functional backup should deplete
##   the paralogue-covered ones and the dispensable regulator should be spared
## That is three predictions with a negative arm each, and the panel is read in pairs --
## every pathway facet is followed by its spared arm. Dropping the spared facets would
## leave a panel showing only that some genes deplete, which is not the claim.
##
## THE GALACTOSE PAIR IS ALSO FIGURE 4D's LEFT BLOCK, for the six required genes. It is
## drawn again here because the three pathways are one prediction and splitting them
## across two figures made the medium's argument readable in neither; this panel adds the
## dispensable arm (GAL3, PGM1, GAL80), which Figure 4 leaves out, so the pair is complete
## for the first time. The colour is taken from Figure 4's own SET_COL, so the same genes
## are the same purple in both.
##
## NO SUPPLIED-NUTRIENT FACET. HIS3 and MET15 were the controls for the nutrients the
## medium provides. MET15 carries no gene score in this screen, which left HIS3 as a
## one-gene facet, and one gene is not a control arm -- it reads as a result rather than
## as the background it was meant to be. The spared arm is carried by the three
## dispensable/redundant facets instead: six genes, and the comparison 03b tests.
##
## URA3 AND LEU2 ARE IN THE DE NOVO SETS, not held out as plasmid markers. They are
## carried in trans on the single-copy CEN plasmid, are edited there like any target, and
## are themselves the terminal-step biosynthesis enzymes -- so their depletion is the
## same auxotrophy biology as the endogenous genes. 03b makes the same choice and says
## so; this panel must not quietly make the other one. URA3 is the single most depleted
## gene score in the screen, which is what the prediction says it should be.
##
## Reads:  results/06_gene_level/03b_condition_specific_pathways/condition_specific_pathways.csv
##         results/06_gene_level/02_gene_score/class_balanced_gene_score.csv
## Returns: a ggplot. Writes nothing.

figS_gene_level_dropout <- function() {
  PS <- .drop_sets()
  GS <- ms_read(file.path(ms_results("06_gene_level", "02_gene_score"),
                          "class_balanced_gene_score.csv"),
                "analysis/06_gene_level/02_gene_score.R")

  ## The SE comes from the score fit. Both it and the estimate are per-HOUR log rates, so
  ## the same conversion puts the point and its interval on one axis.
  d <- merge(PS, GS[, .(alias, est = pct_per_gen(gene_effect),
                        se = pct_per_gen(se_effect), padj)], by = "alias")
  dropped <- setdiff(PS$alias, d$alias)
  if (length(dropped))
    stop("[figS_gene_level] gene(s) in a drawn set with no gene score: ",
         paste(sort(dropped), collapse = ", "))

  d[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]
  d[, star := fcase(padj < 0.001, "***", padj < 0.01, "**", padj < 0.05, "*",
                    default = "")]
  d[, col := PATH_COL[SET_PATH[set]]]
  d[, set := factor(DROP_SETS[set], DROP_SETS)]

  ## Deepest at the bottom of each facet; ggplot puts factor level 1 at the bottom.
  setorder(d, set, est)
  d[, alias := factor(alias, unique(alias))]

  ggplot(d, aes(est, alias)) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.4) +
    geom_errorbar(aes(xmin = lo, xmax = hi, colour = col), orientation = "y",
                  width = 0, linewidth = 0.45) +
    geom_point(aes(colour = col), size = 2.1) +
    geom_text(aes(x = hi, label = star), hjust = -0.25, vjust = 0.75, size = 2.81,
              colour = "grey30") +
    scale_colour_identity() +
    ## Right expansion reserves the star column, as Figure 4's panels do: the stars are a
    ## geom and are clipped to the panel, so a third asterisk outside the scale is cut.
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.22))) +
    facet_grid(set ~ ., scales = "free_y", space = "free_y", switch = "y") +
    ## "gene score", NOT "gene score (%/gen)". The score is scaled like a per-generation
    ## percentage and is comparable with one, but it is an EQUAL-WEIGHTED composite of a
    ## gene's nonsynonymous and truncating arms -- not the growth rate of any strain that
    ## exists. Labelling the axis %%/gen invites a reader to take it as one. fig3A has
    ## always used the bare "gene score"; these were the panels that disagreed.
    labs(x = "gene score, galactose", y = NULL) +
    theme_fig(11) +
    theme(axis.title = element_text(size = 8.5),
          legend.position = "none",
          axis.text.y = element_text(face = "italic", size = 8, colour = "black"),
          axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          strip.background = element_blank(),
          strip.placement = "outside",
          ## The strips are the set names and are the only thing telling a reader why
          ## URA5 sits apart from URA4, so they are drawn -- unlike Figure 4's, where the
          ## two blocks are carried by colour and the caption.
          strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7.6,
                                           colour = "grey25", lineheight = 1.05),
          panel.grid.major.y = element_line(colour = "grey94", linewidth = 0.3))
}
