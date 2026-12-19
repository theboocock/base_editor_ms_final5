## Supplementary — the galactose-utilization genes, variant by variant, across the
## carbon-source switch. The positive control for the condition comparison.
##
## What it is for. The condition section's result is that variant effects depend on the
## carbon source, and the evidence for it is a pathway enrichment plus named alleles in
## genes the reader has no prior expectation about. This panel is the half the reader
## CAN check: six genes whose requirement galactose imposes and glucose removes, so the
## direction is known before the screen is consulted. If the comparison works at all,
## these variants must cost in galactose and not in glucose, and they do.
##
## The same genes as GAL_NONRED, which 07_humanization_design/04_gal_pathway.R and the
## gene-score section also use. The split into required and paralogue-covered is prior
## pathway biology, not a result, and only the required six are drawn: the dispensable
## three are the gene-level section's contrast and carry no condition-dependent variants
## worth faceting.
##
## NO DIAGONAL, unlike fig4B_glucose_specific. There the points straddle y = x and the
## line is what the eye measures against. Here the two axes span 27 and 11 points, so a
## y = x line is steep and clipped into one corner, nowhere near the data, and reads as
## an arbitrary reference rather than equality. The horizontal zero line carries the
## reading instead: above it a variant costs nothing in glucose.
##
## One range on both axes (user, 2026-10-15). Scaled to its own data the glucose axis
## spans 10.6 points against galactose's 27.0, so a variant that costs 20%/gen in
## galactose and 2% in glucose is drawn with a vertical offset that looks comparable to
## the horizontal one. Sharing the range, -25.9 to 6.3 over both, makes "costs less in
## glucose" a distance the eye can measure. It does leave the upper left of each facet
## empty, which is the shape of the result rather than wasted space.
##
## Every variant is drawn, movers in colour and the rest in grey, so the panel cannot be
## read as "the pathway moved" when what moved is a minority of its alleles. GAL7 carries
## one condition-dependent variant that depletes in BOTH conditions (about -16 %/gen in
## galactose and -4 in glucose); it is drawn rather than filtered, because the claim is
## that these variants cost less in glucose, not that they cost nothing.
##
## Reads:  results/12_replication/01_carbon_source_comparison/variants_named_genes.csv
## Returns: a ggplot. Writes nothing.

source(lib("sets_gal"))

figS_gal_condition <- function() {
  RES <- ms_results("12_replication", "01_carbon_source_comparison")
  MK  <- "analysis/12_replication/01_carbon_source_comparison.R"

  v <- ms_read(file.path(RES, "variants_named_genes.csv"), MK)[ALIAS %chin% GAL_NONRED]
  stopifnot(nrow(v) > 0, uniqueN(v$ALIAS) == length(GAL_NONRED))
  v[, sig := FDR_d < 0.05]
  v[, ALIAS := factor(ALIAS, GAL_NONRED)]

  ## Two per facet, single-residue names first. A multi-codon label ("W186*+C187Y") is
  ## two to three times as wide as a single one and these facets are about 1.4 in; at
  ## three labels the multi-codon ones overran their neighbours. The sort puts single
  ## changes ahead of concatenated ones and then takes the largest, so a facet only shows
  ## a long label when it has nothing shorter to name.
  lab <- v[sig == TRUE][order(grepl("\\+", change_label), -abs(pct_delta)),
                        head(.SD, 2L), by = ALIAS]
  lab[, lb := change_label]

  LIM <- range(c(v$pct_gal, v$pct_glu)) + c(-1.5, 1.5)

  ggplot(v, aes(pct_gal, pct_glu)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.35) +
    geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.3) +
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
    geom_point(data = v[sig == TRUE], colour = SET_COL[["galactose utilization"]],
               size = 1.9) +
    ggrepel::geom_text_repel(data = lab, aes(label = lb), size = 2.6, seed = 1,
                             colour = "grey10", bg.color = "white", bg.r = 0.16,
                             force = 8, force_pull = 0.3,
                             box.padding = 0.7, point.padding = 0.4,
                             min.segment.length = 0, max.overlaps = Inf,
                             segment.size = 0.2, segment.colour = "grey55") +
    facet_wrap(~ ALIAS, nrow = 1) +
    scale_x_continuous(limits = LIM, labels = fixed_ticks(0, width = 4)) +
    scale_y_continuous(limits = LIM, labels = fixed_ticks(0, width = 4)) +
    labs(x = "variant effect, galactose (%/gen)",
         y = "variant effect, glucose (%/gen)") +
    theme_fig(11) +
    theme(axis.title = element_text(size = 9), legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_text(face = "bold.italic", size = 10))
}
