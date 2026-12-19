## Figure 2, panel D: the scR1 secondary-structure map.
## Constants, palette and scr1_variant_names() come from figures/_lib/scr1.R.

fig2D_scr1_map <- function() {
  RES <- ms_results("08_noncoding", "05_scr1_structure_domains")
  v   <- fread(file.path(RES, "scr1_variants_annotated.csv"))
  dom <- fread(file.path(RES, "domain_map.csv"))

  ## reserved band for the schematic, just above the tallest lollipop
  ## SIGNED, not "growth reduction": negative is depleted, positive enriched, zero is no
  ## effect. The source table stores growth reduction (positive = depleted), so it is
  ## negated once here. This matches B and F -- before this the figure carried C at
  ## "positive = worse" and F at "negative = worse", the same quantity with opposite signs
  ## two panels apart.
  v[, eff := -pct_per_gen]
  bot  <- min(v$eff)
  ## LINEAR y, UNLIKE A. This panel used a pseudo-log axis for the same reason A does --
  ## one variant at -22 %/gen against 24 others between -2 and +1 -- and the compression
  ## did keep every variant readable. But it also drew a 6.6-fold gap (-22.2 against the
  ## next at -3.4) as roughly a 3-fold one, and the size of that gap is this panel's
  ## point: one base pair in a 522 nt locus costs more than everything else in it put
  ## together. A linear axis states that instead of flattening it.
  ##
  ## The price is paid knowingly: the 24 near-zero variants compress to a band about a
  ## tenth of an inch deep and can no longer be told apart. They are context here -- the
  ## panel's claim is about the outlier, and their individual depths are in
  ## scr1_variants_annotated.csv. A carries the pseudo-log axis because ITS claim is about
  ## the bulk of each class, which a linear axis destroys; the two panels differ because
  ## the two claims do.
  ##
  ## The schematic band is placed in DATA units on the positive side, where no variant
  ## sits. Stretching the axis stretched the old band (0.9 to 1.9) down onto the data, so
  ## it is re-cut here as a fixed share of the panel: about a sixth of the height, clear
  ## of the largest positive effect.
  y0   <- 1.8; y1 <- 7.0; ymax <- 8.5

  nm <- scr1_variant_names()
  v  <- merge(v, nm[, .(edit_idx_1based, rebuilt = name)],
              by = "edit_idx_1based", all.x = TRUE)
  ## Four keys, not two. The two rebuilt variants own the saturated colours because they
  ## are the ones D and E go on to score; the other three significant variants step back
  ## to dark grey rather than sharing a hue with a specific variant.
  v[, mark := factor(fcase(!is.na(rebuilt), rebuilt,
                           hit, "other, FDR < 0.05",
                           default = "n.s."),
                     levels = c(nm$name, "other, FDR < 0.05", "n.s."))]
  MARK_COL <- c(stats::setNames(unname(SCR1_VAR_COL[nm$strain]), nm$name),
                `other, FDR < 0.05` = "grey25", `n.s.` = "grey65")
  ## draw order: the named variants last, so their lollipops sit on top
  setorder(v, -mark)

  ggplot(v, aes(first_tpos, eff)) +
    ## domain IV runs the full height: the shading is the panel's claim, so it sits
    ## behind both the schematic and the data
    annotate("rect", xmin = SRP54_SITE[1], xmax = SRP54_SITE[2], ymin = -Inf, ymax = y0,
             fill = SCR1_WASH, alpha = 0.10) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
    ## ── the schematic, in the reserved band ──
    annotate("segment", x = 1, xend = SCR1_LEN, y = (y0 + y1) / 2, yend = (y0 + y1) / 2,
             linewidth = 0.4, colour = "grey70") +
    ## One highlight, and it is domain IV. The panel used to carry two encodings at once:
    ## the eleven subdomain boxes AND a band beneath them, both shaded light grey for the
    ## Alu-domain and dark grey for the S-domain. Because the S-domain spans II-III-IV-II
    ## as one continuous dark run with the red wash on IV nested inside it, a reader saw
    ## two highlighted regions and could not tell which one the caption meant.
    ##
    ## The Alu/S split is gone because NOTHING IN THE PROSE USES IT. The SCR1 paragraph
    ## claims only that four of the five depleted variants fall in domain IV; it never
    ## mentions either domain. The split was architecture for its own sake, and it was
    ## costing the panel its actual claim. SCR1_PARTS is kept defined above in case the
    ## text ever needs it again.
    ##
    ## The boxes are now uniform except IV, which carries the wash colour so the
    ## highlight runs unbroken from the schematic down through the data to G341A/G342A.
    geom_rect(data = dom, inherit.aes = FALSE,
              aes(xmin = start, xmax = end, ymin = y0 + (y1 - y0) * 0.34, ymax = y1,
                  fill = domain == "IV"), colour = "white", linewidth = 0.2) +
    geom_text(data = dom, inherit.aes = FALSE,
              aes(x = (start + end) / 2, y = y0 + (y1 - y0) * 0.67, label = domain),
              size = 2.81, colour = "grey15") +
    scale_fill_manual(values = SCR1_BOX, guide = "none") +
    ## NO "domain IV (Srp54p site)" CALLOUT. At 8 pt it is 3.4 units deep in this panel's
    ## y range and the schematic band tops out at y1 = 7.0, so it sat across the III and IV
    ## boxes. The schematic already labels that box IV and the shading already marks it,
    ## so the callout was naming a thing the panel names twice over.
    ## ── the data ──
    geom_segment(aes(xend = first_tpos, yend = 0, colour = mark), linewidth = 0.45) +
    geom_point(aes(colour = mark), size = 1.4) +
    ## The biggest effect carries its number, because the axis understates it. Compressing
    ## the axis is what lets all 25 variants and the schematic fit a 1.85 in row -- on a
    ## linear axis 24 of them collapse onto the zero line and two thirds of the row is
    ## empty -- but the cost is that a 6.6-fold gap over the next variant (-22.2 against
    ## -3.4 %/gen) is drawn as about a 3-fold one. Stating the value means the reader takes
    ## the magnitude from a number rather than from a stem length the transform shortened.
    ## Named on the data, not in the key. Both rebuilt variants carry their name beside
    ## their own lollipop. In the key they were 28 of its 39 characters, which at the 8 pt
    ## floor forced it onto a second row that sat well below the axis title and read as a
    ## caption; dropped from the key entirely they left a lone purple lollipop that nothing
    ## on this panel named, and the reader had to get it from the panel next door.
    ## The two labels do not collide, even though the variants are 17 nt apart on a 522 nt
    ## axis, because they are at opposite ends of the y range: G341A/G342A is at -22.2
    ## %/gen with its label on the floor of the panel, C324T/C326T/C327T at -3.4 near the
    ## zero line. That is what the earlier in-panel attempt got wrong -- it put both at
    ## their lollipops' x and let them fight over the same band.
    geom_text(data = v[which.min(eff)], inherit.aes = FALSE,
              aes(x = first_tpos, y = eff,
                  label = sprintf("%s\n%.1f %%/gen", rebuilt, eff)),
              hjust = -0.12, vjust = 0.5, size = 2.81, lineheight = 0.95,
              colour = SCR1_VAR_COL[["SCR_1"]], fontface = "bold") +
    ## The second variant is labelled on a leader, not in place. It sits at -3.4 %/gen,
    ## inside the band where 24 of the 25 variants are stacked, and its name is 129 nt wide
    ## on a 522 nt axis -- so placed at its own lollipop it lies straight across its
    ## neighbours, which is what the earlier in-panel attempt did and why it was removed.
    ## Pushed down-left into the empty quarter of the panel it covers nothing, and the
    ## leader does the pointing.
    ggrepel::geom_text_repel(
      data = v[!is.na(rebuilt)][rebuilt != v[which.min(eff), rebuilt]],
      inherit.aes = FALSE, aes(x = first_tpos, y = eff, label = rebuilt),
      size = 2.81, fontface = "bold", colour = SCR1_VAR_COL[["SCR_2"]],
      hjust = 1, nudge_x = -70, nudge_y = -8, seed = 1, box.padding = 0.2,
      min.segment.length = 0, segment.size = 0.25, segment.colour = "grey60",
      max.overlaps = Inf) +
    ## The break strings are INTERNAL KEYS -- they are also factor levels on `v` and
    ## names on MARK_COL, so they stay as they are; `labels` sets what is drawn, which
    ## lets the legend carry an italic P with an "adj" subscript that a factor level
    ## could not.
    scale_colour_manual(values = MARK_COL, name = NULL,
                        breaks = c("other, FDR < 0.05", "n.s."),
                        labels = expression(paste("other, ", italic(P)[adj],
                                                  " < 0.05"), "n.s."),
                        guide = guide_legend(order = 2, keyheight = unit(8, "pt"))) +
    ## the two rebuilt variants named on the panel, each in its own colour, so C, D and E
    ## can be read against one another
    ## No in-panel callouts. The legend under the panel already names both variants
    ## against their colours, so a text label beside each lollipop said the same thing
    ## twice -- and the two variants are 17 nt apart on a 522 nt axis while their labels
    ## are several times that wide, so they overlapped each other, the domain IV shading
    ## and the lollipops they pointed at.
    scale_x_continuous(limits = c(0, SCR1_LEN + 1), breaks = seq(0, 500, 100),
                       expand = c(0.005, 0)) +
    ## breaks stop at the data. The schematic band lives inside the y range, so an
    ## automatic scale puts a labelled 30 beside it and the axis claims effects the
    ## panel does not contain.
    ## a zero line, because zero now means something: no effect
    annotate("segment", x = 1, xend = SCR1_LEN, y = 0, yend = 0,
             colour = "grey70", linewidth = 0.3) +
    scale_y_continuous(breaks = c(-20, -15, -10, -5, 0)) +
    coord_cartesian(ylim = c(bot * 1.08, ymax), clip = "off") +
    ## Italic gene name, the same expression() form figS_scr1_alignment.R uses for the
    ## same axis, so the two panels name the gene identically.
    labs(x = expression(italic("SCR1") ~ "position (bp)"), y = "effect (%/gen)") +
    theme_fig(10) +
    ## UNDER the panel. Inside it, the four keys sat across the schematic bar and the
    ## first 200 nt of the axis at every height and width this panel has been given.
    ## One row again. Six keys at 8 pt needed 5.6 in against a 4.5 in panel and had to be
    ## stacked; four keys need about 3.2 in and fit, so the key is back beside the axis
    ## instead of floating under it. Key glyphs raised from 6 pt to match the 8 pt text.
    ## Legend inside the panel (user, 2026-10-12), bottom left. Below the panel it added
    ## a third row to this panel's stack -- ticks, axis title, legend -- which is why its
    ## axis line sat higher than C's and why C needed a bottom margin to match. Inside, it
    ## occupies the corner the data leaves empty: every point sits at or above -5 %/gen
    ## except the labelled G341A/G342A spike, which is on the right.
    theme(legend.position = "inside", legend.position.inside = c(0.01, 0.02),
          legend.justification = c(0, 0),
          legend.box = "horizontal", legend.direction = "horizontal",
          legend.spacing.x = unit(4, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.background = element_blank(), legend.key = element_blank(),
          legend.key.size = unit(8, "pt"), legend.text = element_text(size = 8))
}
