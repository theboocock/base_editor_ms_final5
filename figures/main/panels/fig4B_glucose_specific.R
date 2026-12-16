## Figure 4B — the genes that carry more condition-dependent variants than their size
## predicts, one scatter each.
##
## REPLACES fig4B_ras_scatters. That panel drew IRA1/IRA2/GPB2/CDC25 as "the Ras/cAMP
## regulators", which the Results no longer claim: no GO enrichment on the glucose side
## survives a null that matches on how heavily each gene is tiled, and of the five
## negative regulators only IRA2 clears the per-gene burden test. The selection rule here
## is that test rather than a pathway, which is the one rule in this figure that is not
## circular -- it is stated before the genes are looked at, and it prices in tiling, so a
## gene cannot qualify just by being long. IRA1 and IRA2 sit at the 99.8th and 99.9th
## percentile for variants per gene, which is why the pathway reading looked strong.
##
## GENES, from GLU_PANEL in _fig4_sets.R: PTK2 and IRA2, the two that carry more
## glucose-specific variants than the number tested in them predicts (5 of 109, expected
## 0.058, FDR 3.1e-05; 4 of 252, expected 0.135, FDR 0.038).
##
## EVERY VARIANT IS DRAWN, not just the movers. A panel of the five PTK2 alleles would
## look like a clean gene-level effect, and the gene-level test says there is none
## (PTK2 gene FDR 0.79). The cloud on the diagonal is the point: these are allele-level
## effects that aggregation does not see.
##
## AXES ARE LINEAR, SHARED BETWEEN THE TWO FACETS AND BETWEEN x AND y. A signed-square-
## root scale was tried while this panel still carried a GAL facet and is gone with it:
## the nonlinear tick spacing makes a reader translate before they can judge a distance,
## and with only these two genes the range is small enough that it buys nothing. x and y
## share limits and coord_fixed holds the aspect, so the identity line is a true 45
## degrees and vertical distance from it -- the quantity the panel is read for -- is a
## distance the eye can judge.
##
## COLOUR CARRIES OVER FROM A, C AND D: a facet's movers take their GENE's set colour,
## ochre for the glucose-specific pair and purple for GAL7. The reader has already met
## both hues twice by the time they reach B, so the facets need no key of their own, and
## a gene marked ochre in A is marked ochre here. The colour still means what it means
## everywhere else in this figure -- which named set the gene belongs to, never which
## direction the variant moved, which the axes already say.
##
## change_label, NOT change: `change` pastes the concatenated residues onto the FIRST
## codon position, so a multi-codon edit is named at the wrong residue -- IRA2's
## "DS2493DF" is S2494F.
##
## Reads:  results/12_replication/01_carbon_source_comparison/{variants_named_genes.csv,
##         gene_level_condition.csv}
## Returns: a ggplot. Writes nothing.

fig4B_glucose_specific <- function() {
  RES <- ms_results("12_replication", "01_carbon_source_comparison")
  MK  <- "analysis/12_replication/01_carbon_source_comparison.R"

  v <- ms_read(file.path(RES, "variants_named_genes.csv"), MK)[ALIAS %chin% GLU_PANEL]
  ## PROTEIN-ALTERING ONLY (2026-11-11), matching the pathway enrichment the panel
  ## illustrates (12_replication/02). A synonymous variant does not change the protein, so
  ## it is not evidence about these negative regulators; IRA2 V1849V was highlighted here
  ## under the unfiltered glucose fit and is most likely a bystander edit.
  v <- v[CONSEQUENCE %chin% c("nonsynonymous", "stop_gained")]
  stopifnot(nrow(v) > 0, uniqueN(v$ALIAS) == length(GLU_PANEL))

  v[, sig := FDR_d < 0.05]
  v[, ALIAS := factor(ALIAS, GLU_PANEL)]
  ## the class, matching panel A: every significant variant in these three genes is
  ## glucose-specific, so this is one colour, defined the same way in both panels
  v[, set := factor(class, names(COND_COL))]
  ## THE GENE-SCORE DIAMOND IS GONE, 2026-10-14. It marked each gene's own score, to show
  ## the gene had not moved even though its variants had, and panels D to F carried the
  ## matching numbers. The section is variant-level now: the gene-score paragraph, the
  ## gene-level panels and the by-condition gene table are all out, so the diamond was the
  ## last trace of a claim the text no longer makes and would have been the only thing on
  ## the figure a reader could not find in the prose.

  lab <- v[sig == TRUE]
  lab[, lb := change_label]
  ## GAL7 carries twelve movers against five and four in the other two facets, and they
  ## sit in one tight arc in the upper left, so labels there crowd each other rather than
  ## the data. THREE are named, not four: at four the leaders crossed and "W23stop" landed
  ## on its own point. Three is enough to show the arc runs off the diagonal, and the nine
  ## unlabelled ones are still drawn.
  ##
  ## NO NUDGE. Pushing GAL7's labels into the empty lower-left put one outside the scale
  ## limits, and limits DROP a label rather than clipping it -- it vanished with only a
  ## warning. Repulsion is given more room instead (force and box.padding below), which
  ## cannot move a label off the panel.
  ## EVERY SIGNIFICANT VARIANT IS LABELLED (user, 2026-12-14). The cap was three per
  ## facet, set when B had five facets and six labels overprinted each other in GPB2 and
  ## ran off the panel edge in PTK2. B has had three facets since 2026-10-14, each about
  ## 67% wider, and the counts are GPB2 4, IRA2 4, IRA1 2 -- so the cap was dropping two
  ## labels and never reached the crowding it was written for. It also made the caption
  ## false: that promises every highlighted variant carries its amino-acid change.
  lab <- lab[order(-abs(pct_delta))]

  ## AXES ARE SCALED SEPARATELY, 2026-10-14. One shared range across both axes stretched
  ## the x axis out to -15 to fit the GLUCOSE effects, while every galactose value in
  ## these genes sits between about -3 and +1 -- these are glucose-specific variants, so
  ## being flat in galactose is what defines them. Seventy percent of each facet was
  ## empty and the grey cloud collapsed to a vertical smear on the zero line.
  ## PADDED WIDE ENOUGH FOR THE LABELS, not just the points. ggrepel pushes a label
  ## sideways and scale limits DROP a label that lands outside rather than clipping it,
  ## so too tight a range loses names silently. At 0.8 GPB2's Q369* printed on the facet
  ## border; 2.0 gives repulsion somewhere to go.
  xlim <- range(v$pct_gal) + c(-2.0, 2.0)
  ylim <- range(v$pct_glu) + c(-1.2, 1.2)

  ggplot(v, aes(pct_gal, pct_glu)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.35) +
    geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.3) +
    ## NO DIAGONAL, for the same reason figS_gal_condition has none: with the axes on
    ## their own scales a y = x line is steep, clipped into one corner and nowhere near
    ## the data, so it reads as an arbitrary reference rather than equality. Panel A
    ## carries the diagonal, on axes where it means something. Here the horizontal zero
    ## line is the reading: below it a variant costs growth in glucose.
    geom_point(data = v[sig == FALSE], colour = "grey80", size = 0.7, alpha = 0.85) +
    ## 95% INTERVALS ON THE HIGHLIGHTED VARIANTS ONLY, both axes. The claim each
    ## coloured point makes is that its two conditions differ, so the precision of each
    ## arm is part of the claim and belongs on the figure. Drawn UNDER the points so a
    ## whisker never covers the estimate it belongs to, and left off the grey cloud,
    ## where several hundred overlapping intervals would be a smear rather than a
    ## measurement.
    ##
    ## 1.96 SE PER ARM, NOT the interval on the difference. se_gal and se_glu come from
    ## 02b already on each arm's own per-generation scale (2.8 h galactose, 2.4 h
    ## glucose), so a bar matches the axis it is drawn against.
    geom_errorbar(data = v[sig == TRUE],
                  aes(ymin = pct_glu - 1.96 * se_glu, ymax = pct_glu + 1.96 * se_glu),
                  width = 0, linewidth = 0.4, colour = "grey45") +
    geom_errorbarh(data = v[sig == TRUE],
                   aes(xmin = pct_gal - 1.96 * se_gal, xmax = pct_gal + 1.96 * se_gal),
                   height = 0, linewidth = 0.4, colour = "grey45") +
    ## COLOURED BY SET, NOT ONE COLOUR FOR THE ROW. The first four facets are the Ras
    ## signalling result and the fifth is PTK2's own burden test; drawing all five the
    ## same said they were one finding. The mapping comes from RAS_HITS rather than from
    ## the facet position, so adding or dropping a facet cannot silently recolour it.
    geom_point(data = v[sig == TRUE], aes(colour = set), size = 1.9) +
    scale_colour_manual(values = COND_COL, guide = "none") +
    ggrepel::geom_text_repel(data = lab, aes(label = lb), size = 2.81, seed = 1,
                             colour = "grey10", bg.color = "white", bg.r = 0.16,
                             force = 8, force_pull = 0.3,
                             box.padding = 0.8, point.padding = 0.45,
                             min.segment.length = 0, max.overlaps = Inf,
                             segment.size = 0.2, segment.colour = "grey55") +
    facet_wrap(~ ALIAS, nrow = 1) +
    ## THREE BREAKS, not the default. The galactose range is only about 9 points wide
    ## and each facet is ~1.5 in, so the default put a tick every 2 and the labels ran
    ## into the next facet's -- the axis read "4-6 -4 -2 0 2 4" across the boundary.
    scale_x_continuous(limits = xlim, n.breaks = 3,
                       labels = fixed_ticks(0, width = 4)) +
    scale_y_continuous(limits = ylim, labels = fixed_ticks(0, width = 4)) +
    ## WITHOUT coord_fixed the identity line is not at 45 degrees: the facets are wider
    ## than they are tall, so a shared range on both axes still renders the slope-1 line
    ## steep, and "distance below the diagonal" -- the one quantity this panel is read for
    ## -- stops being a distance the eye can judge. Square facets cost horizontal space
    ## and are worth it.
    coord_fixed() +
    labs(x = "variant effect, galactose (%/gen)",
         y = "variant effect, glucose (%/gen)") +
    theme_fig(11) +
    theme(axis.title = element_text(size = 9),
          ## no legend: the dark points are the condition-dependent variants, which the
          ## labels identify, and panel C already carries that key
          legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_text(face = "bold.italic", size = 10))
}
