## Figure 4A — every scored variant, galactose against glucose, by condition class.
##
## The classes are 02b's, and they are not "significant in one arm and not the other":
## every coloured point already has a significant BETWEEN-CONDITION difference
## (FDR_d < 0.05), and the class then records which arm carries the effect.
##   galactose-specific  an effect in galactose, none in glucose
##   glucose-specific    an effect in glucose, none in galactose
##   differs, both arms  significant in both, magnitudes differ
##
## Glucose-specific is the HARDER call of the two: it needs the noisier arm (median SE
## 0.00426) to clear FDR while the cleaner one (0.00204) fails to. So the glucose-specific
## corner is the conservative one, which matters because that is where Ras/cAMP sits.
##
## Colour is gene set, not condition class. Galactose-specific is the region above the diagonal and
## glucose-specific the region below it, so colouring the classes would restate the axes
## -- and the only two sensible hues for it, purple and red, already mean the two named
## GENE SETS in C and D. Colour is spent on the sets; the classes are read off position.
##
## Reads:  results/12_replication/01_carbon_source_comparison/{all_variants_condition.csv.gz,
##         numbers.csv, ras_camp_enrichment.csv}
## Returns: a ggplot. Writes nothing.

fig4A_variant_gal_vs_glu <- function() {
  RES <- ms_results("12_replication", "01_carbon_source_comparison")
  MK  <- "analysis/12_replication/01_carbon_source_comparison.R"
  v   <- ms_read(file.path(RES, "all_variants_condition.csv.gz"), MK)
  n   <- ms_read(file.path(RES, "numbers.csv"), MK)
  nv  <- setNames(n$value, n$metric)

  v[, sig := FDR_d < 0.05]
  ## Colour is gene-set membership, nothing else: every condition-dependent variant in
  ## either set is coloured, whichever corner it falls in. An earlier version intersected
  ## each set with the class it is named for, which made the colour quietly mean "set AND
  ## corner" and hid the more interesting half of the Ras/cAMP result.
  ##
  ## The sets are not confined to one corner, and that is the point:
  ##   galactose utilization  51 of 53 are galactose-specific; GAL4 and GAL1 are
  ##                          significant in BOTH arms, costing -8.3 and -12.2 %/gen in
  ##                          galactose while being significantly ENRICHED in glucose
  ##   glucose-specific       PTK2 and IRA2, the two genes carrying more glucose-specific
  ##                          variants than the number tested in them predicts (5 of 109,
  ##                          FDR 3.1e-05; 4 of 252, FDR 0.038). They fall BELOW the
  ##                          diagonal, opposite the galactose set, which is the panel's
  ##                          point: the two directions are different genes.
  ## EVERY variant of each direction, not the subset in a named gene. Dark grey is left
  ## for the 61 that differ while being significant in BOTH arms, or in neither alone --
  ## those are real condition differences but belong to neither direction.
  v[, set := fcase(class == "galactose-specific", "galactose-specific",
                   class == "glucose-specific",  "glucose-specific")]
  v[, set := factor(set, names(COND_COL))]
  hi  <- v[!is.na(set)]
  lim <- range(c(v$pct_gal, v$pct_glu)) + c(-0.5, 0.5)

  ggplot(v, aes(pct_gal, pct_glu)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_point(colour = BULK_COL, size = 0.3, alpha = 0.4) +
    geom_point(data = v[sig == TRUE], aes(colour = "differs between conditions"),
               size = 1.1, alpha = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40",
                linewidth = 0.4) +
    geom_point(data = hi, aes(colour = set), size = 1.9) +
    ## r ALONE, no P. Not rp_label(): that is shared with Figure 1 and still carries the
    ## P there. At n = 338,643 the P underflows and prints as the bound "P < 10^-10",
    ## which is the floating-point floor rather than evidence, and the panel is read for
    ## the spread around the diagonal, not for whether r differs from zero.
    ##
    ## hjust -0.55, NOT -0.06: the corner label is offset from the top-left in units of
    ## its OWN text height, so narrowing the figure to 9 in drops it in data space (the
    ## same 1.6 text-heights is a bigger slice of a shorter panel) and the far-left
    ## outlier at (-26.5, 7.6) came up under it. vjust cannot fix it -- clearing the point
    ## needs about a whole text-height of lift, which puts the label off the top of the
    ## panel -- so the label moves RIGHT instead, past the outlier. Nothing else sits at
    ## this height until the cloud at y ~ 5.
    annotate("text", x = -Inf, y = Inf, hjust = -0.55, vjust = 1.6, size = 2.81,
             parse = TRUE,
             label = sprintf("italic(r) == %.2f", as.numeric(nv[["r_arms"]]))) +
    scale_colour_manual(values = c(`differs between conditions` = DIFF_COL, COND_COL),
                        name = NULL, breaks = c("differs between conditions",
                                                names(COND_COL)),
                        guide = guide_legend(override.aes = list(size = 2.2))) +
    scale_x_continuous(labels = fixed_ticks(0, width = 4)) +
    scale_y_continuous(labels = fixed_ticks(0, width = 4)) +
    ## SQUARE. Both axes already carry the same range, but equal limits are not enough:
    ## the panel's allocated box is wider than it is tall, so the y = x line drew at well
    ## under 45 degrees and the cloud read as flatter against it than it is. Condition
    ## class in this panel IS position relative to that line -- galactose-specific above,
    ## glucose-specific below -- so the aspect has to be 1 or the figure misstates its own
    ## encoding. Same fix as figS_persistence_48_96.
    coord_fixed(ratio = 1, xlim = lim, ylim = lim) +
    labs(x = "variant effect, galactose (%/gen)",
         y = "variant effect, glucose (%/gen)") +
    theme_fig(11) +
    ## NO LEGEND. The caption already names the dark-grey class and both gene sets,
    ## member genes included, and panel C repeated the same three keys underneath --
    ## two legends for one encoding, worded differently ("differs between conditions"
    ## against "differs by condition"), which read as two schemes rather than one.
    theme(axis.title = element_text(size = 9), legend.position = "none")
}
