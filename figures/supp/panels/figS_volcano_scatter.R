## Figure 1D — variant-level volcano: measured effect against significance, for every
## scored variant, with the validation panel named and the HDR-remade set marked.
##
## Reads:  data/cache/cbe_df.qs (passed in as `d`)
##         results/11_validation_panel/01_guide_estimates/validation_guide_estimates.csv
##         results/12_replication/03_coupled_crispr/cch_vs_be_per_variant.csv
## Returns: a ggplot. Writes nothing.

## Default floor on -log10 FDR. NOT needed to keep points finite -- no FDR is exactly
## zero in either table (min 6.4e-69 in cbe_df, 1.9e-39 in the HDR export) -- it is there
## to stop the y axis running to 68 and squashing the bulk of the cloud into the bottom
## half. Pass fdr_floor = 0 for the unfloored axis, which is what the simple build does:
## with no labels competing for the top of the panel there is nothing to protect.

## Tranche levels, labels and palette are shared with the HDR panel -- see _setup.R


## `highlight = FALSE` draws the BARE volcano -- direction and FDR, nothing else. The
## labels and the HDR diamonds name variants that panels E and F score; a build that does
## not contain those panels should not point at them. See figure1_simple.R.
figS_volcano_scatter <- function(d, highlight = TRUE, fdr_floor = 1e-40) {
  ## EVERY scored guide, not just variant representatives. is_variant_rep collapses a
  ## focal edit to one guide by an effect-independent rule so that CLASS RATES do not
  ## count one variant several times. A volcano is not a rate: nothing is counted here,
  ## so the filter would only hide guides -- including one of the arrayed-panel guides.
  d <- d[!is.na(estimate) & !is.na(FDR) &
         CONSEQUENCE %chin% c("stop_gained", "nonsynonymous", "synonymous", "noncoding")]
  d[, pct := pct_per_gen(estimate)]
  d[, y := -log10(pmax(FDR, fdr_floor))]
  d[, dir := factor(fcase(FDR < 0.05 & estimate < 0, "depleted",
                          FDR < 0.05 & estimate > 0, "enriched",
                          default = "not significant"),
                    levels = names(DIR_COL))]

  lab <- cch <- tr_col <- NULL
  if (highlight) {
    d <- add_variant_label(d)   # shared with the plate-reader panel, see _setup.R

    ## The labelled points are the VALIDATION PANEL, not the extremes of each tail. Naming
    ## the extremes says only "the biggest effects are big"; naming the panel shows where
    ## the variants chosen for individual reconstruction sit in the whole distribution.
    ## The 20 arrayed-panel guides. The 7 STE7/STE11 gBlock guides were labelled here
    ## too until 2026-10-05; those experiments are deferred and out of the manuscript, so
    ## validation_panel_ste.tsv is no longer read. To restore, rbind it back in --
    ## the file is still in analysis/11_validation_panel/.
    vp  <- fread(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                           "validation_guide_estimates.csv"))
    panel <- vp[, .(guide)]
    if (anyDuplicated(panel$guide)) stop("[fig1D] duplicate spacer across the panel files")
    lab <- d[guide %chin% panel$guide]
    lab <- dedupe_labels(lab)   # shared, see _setup.R
    if (nrow(lab) != nrow(panel))
      stop(sprintf("[fig1D] only %d of %d panel guides matched a scored row",
                   nrow(lab), nrow(panel)))

    ## The variants remade by CRISPR-HDR (panel F), marked by their base-editing tranche.
    ## Plotted from be_per_gen / be_FDR_min in the coupled-CRISPR export rather than by
    ## joining back to cbe_df, so D and F cannot drift: they read the same two columns.
    ## Do NOT join that file on gUID -- it is the HDR guide, not the base-editing guide,
    ## and matches the wrong cbe_df rows (r = 0.02 against be_est).
    cch <- fread(file.path(ms_results("12_replication", "03_coupled_crispr"),
                           "cch_vs_be_per_variant.csv"))
    ## NOT deduped on gUID. Two rows share a gUID (COP1 W25*;V26I appears twice in the
    ## coupled export), so deduping gave this panel 107 variants against the HDR panel's
    ## 109 -- and with counts now printed in both legends, the same tranche read "n = 24"
    ## here and "n = 25" there. The duplicate plots at the identical point, so keeping it
    ## costs nothing visually and keeps the two panels describing the same set.
    cch[, tranche := factor(be_tranche, levels = TRANCHE_LV, labels = TRANCHE_LB)]
    if (anyNA(cch$tranche)) stop("[fig1D] unrecognised be_tranche level")
    cch[, `:=`(x = 100 * be_per_gen, y = -log10(pmax(be_FDR_min, fdr_floor)))]
    ## n per tranche goes in the legend, so the reader can size each group without
    ## cross-referencing panel F
    levels(cch$tranche) <- sprintf("%s (n = %d)", TRANCHE_LB, tabulate(cch$tranche))
    tr_col <- stats::setNames(unname(TRANCHE_COL), levels(cch$tranche))
  }

  p <- ggplot(d, aes(pct, y)) +
    geom_vline(xintercept = 0, colour = "grey88", linewidth = .3) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey55",
               linewidth = .3) +
    ## grey bulk first so the two tails sit on top of it
    geom_point(data = d[dir == "not significant"], colour = DIR_COL[["not significant"]],
               size = 0.30, alpha = 0.25) +
    geom_point(data = d[dir != "not significant"], aes(colour = dir),
               size = 0.45, alpha = 0.55)

  if (highlight) p <- p +
    ## diamonds so the HDR set never reads as another direction category; white outline
    ## cuts a halo out of the orange cloud so each one separates from the points behind
    geom_point(data = cch, aes(x, y, fill = tranche), shape = 23, size = 2.7,
               stroke = .5, colour = "white", inherit.aes = FALSE) +
    scale_fill_manual(values = tr_col, name = "remade by CRISPR-HDR",
                      guide = guide_legend(override.aes = list(size = 3.4), order = 2)) +
    ## ring the panel variants so they are findable before the label is read. Ring and
    ## label text are BLACK: the point underneath already carries direction, and coloured
    ## type on white was the hardest thing on the panel to read.
    ## Mapped to a constant so the ring earns a legend key. Without it the rings are
    ## unexplained and the reader has to infer that they are the individually
    ## reconstructed set -- the key names them and points at the panel that scores them.
    ## `shape` is free here: the bulk points map nothing to it and the HDR diamonds set
    ## shape = 23 as a fixed argument, not a mapping.
    geom_point(data = lab, aes(shape = "individual base editing"),
               size = 2.4, stroke = .8, fill = NA, colour = "black") +
    scale_shape_manual(values = c("individual base editing" = 21), name = NULL,
                       guide = guide_legend(order = 3)) +
    ggrepel::geom_label_repel(data = lab, aes(label = aa), colour = "black", size = 2.4,
                              fontface = "italic", fill = alpha("white", 0.90),
                              label.size = 0.16, label.padding = unit(0.12, "lines"),
                              max.overlaps = Inf, box.padding = .45, point.padding = .35,
                              force = 5, min.segment.length = 0, segment.size = .22,
                              segment.colour = "grey45", seed = 1, show.legend = FALSE)

  p +
    ## Title the legend with the threshold: "depleted"/"enriched" are not descriptions
    ## of the cloud, they are the FDR < 0.05 calls, and the dashed line alone does not
    ## say what cut made them.
    scale_colour_manual(values = DIR_COL,
                        name = expression(paste(italic(P)[adj], " < 0.05")),
                        breaks = c("depleted", "enriched"),
                        guide = guide_legend(override.aes = list(size = 2.4, alpha = 1),
                                             order = 1)) +
    ## bottom-left, not top-left: the top-left holds the two legends, and the strongest
    ## depleted calls repel their labels into that corner
    ## Bottom expansion cut from 0.13 to 0.02. The 13% was added when this panel was one
    ## row tall and ggrepel had nowhere to put the labels; it spans three rows
    ## now, so the labels fit inside the data range -- and -log10 FDR below zero is space
    ## no point can ever occupy, so labels sitting there read as off-scale.
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.04))) +
    ## Same x-axis label as E and F. All three plot the SAME quantity on x -- what the
    ## pooled screen measured -- so naming it identically lets the reader carry one scale
    ## across the three panels instead of re-reading it each time.
    labs(x = "pooled screen estimate (%/gen)", y = expression(-log[10]~FDR)) +
    theme_fig(10) +
    theme(legend.position = c(.135, .70), legend.box = "vertical",
          legend.spacing.y = unit(2, "pt"),
          legend.title = element_text(size = 8), legend.text = element_text(size = 8))
}
