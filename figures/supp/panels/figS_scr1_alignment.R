## Figure 3D, ALTERNATIVE — the SRP RNA alignment itself, rather than a logo of it.
##
## The logo version is fig2E_scr1_logo.R and both are kept: they answer the same question
## with different evidence, and which belongs in the figure is a judgement about what the
## reader should be able to check. The logo says "this column is invariant" and asks to be
## believed; the alignment SHOWS twelve sequences and lets the reader see it.
##
## THE COST, stated because it is exactly why the logo was written first: twelve taxa are
## a sample of 1,105, chosen to span the three domains of life, so an alignment can only
## illustrate the claim, never be the evidence for it. The panel therefore carries the
## whole-database frequency for the edited columns in its own annotation, so the twelve
## sampled rows are never the only quantitative statement on the panel.
##
## THE DISPLAY SET IS SHARED WITH E's alternative. 06_srpdb_global_alignment.R picks the
## twelve taxa and 07_srp54_interface.R reuses that exact list for the protein, so the two
## alignment panels beside each other are one comparison seen from both sides.
##
## Constants (ALN_FIRST_NT, ALN_LAST_NT, D4_START, ALN_MADE_BY) come from
## fig2E_scr1_logo.R, which must be sourced first -- the two versions must not be able to
## disagree about which window they are drawing.
##
## Reads:  results/08_noncoding/06_srpdb_global_alignment/{helix8_alignment.csv,
##           helix8_columns.csv}
## Returns: a ggplot. Writes nothing.

## THE LEFT MARGIN OF BOTH ALIGNMENTS, shared with fig2F_srp54_alignment.R (figure2.R
## sources this file first). Both panels carry the same twelve taxa in the same order, so
## the geometry is identical and belongs in one place.
##
## IT DRAWS THE SPECIES NAMES TOO, and that is the whole point. Three versions put the
## kingdom bracket in the plot MARGIN -- left of the axis labels, then right of the
## alignment -- and every one broke, because positioning in data units against a margin
## measured in points is a sum that does not hold: at 30 pt the labels clipped to
## "cteria" and "haea", and in D they left the canvas altogether. Putting the bracket
## inside the panel fixed the clipping but then it sat to the RIGHT of the axis labels,
## which reads backwards.
##
## So the axis labels are switched off and the names are drawn as data. Domain, bracket
## and species name are then three columns in ONE coordinate space, ordered the way they
## nest, and the only requirement is that the caller pads its x limits far enough left to
## hold them -- one number against another in the same units, which is checkable.
##
## IN GREY, DELIBERATELY. Every other colour in these two panels means a base or a residue
## class, and a fourth scheme on the row margin would read as a fifth data channel. The
## kingdom is named in words, which is what actually distinguishes the three; the bracket
## only has to group.
KINGDOM_ORDER <- c("Bacteria", "Archaea", "Eukarya")

## ABBREVIATED, because the 8 pt floor applies to this label and the full words do not fit.
## The gutter is sized by its longest item, so every point added to the kingdom word is
## taken off the alignment columns. Measured on the 9 in render, panel E, 50 columns:
## full words at 8 pt give a 1.47 in gutter and 3.63 pt per column (-14% on the letters);
## three letters give 1.13 in and 4.07 pt (-3%); single letters give 0.99 in and 4.28 pt
## (+2%, i.e. slightly better than before). Three letters is the middle of those and the
## only one that is still read as a word. The bracket already groups the rows; this names
## the group.
KINGDOM_ABBR <- c(Bacteria = "Bac", Archaea = "Arc", Eukarya = "Euk")

## `dt` must carry a `taxon` factor (the y scale) and the kingdom, in a column called
## either `domain_of_life` (E's table, straight off the analysis output) or `dom` (D's,
## which renames it while reshaping). Taking both is less fragile than making one panel
## rename its column to suit the other.
##
## `row_lab` is the taxon -> display name lookup. The three x values are in the panel's
## own units, so they are different numbers in D (74 columns) and E (31) for the same
## physical offset; each is right-aligned at its x and grows leftwards.
## clip = "off" is not needed -- nothing is drawn outside the panel -- but the caller MUST
## pin the range with coord_cartesian(xlim = c(<far enough left>, ...)), because
## annotate() trains the scales and would otherwise let these layers stretch the axis.
alignment_left_margin <- function(dt, row_lab, x_name, x_bracket, x_label,
                                  name_size = 2.81, label_size = 2.81) {
  kcol <- if ("domain_of_life" %chin% names(dt)) "domain_of_life" else "dom"
  lv <- levels(dt$taxon)
  k  <- unique(data.table::data.table(taxon = as.character(dt$taxon),
                                      kingdom = as.character(dt[[kcol]])))
  k[, i := match(taxon, lv)]
  br <- k[, .(lo = min(i), hi = max(i)), by = kingdom]
  br[, mid := (lo + hi) / 2]
  nm <- data.table::data.table(taxon = factor(lv, levels = lv), lab = row_lab[lv])
  list(
    ggplot2::geom_text(data = nm, ggplot2::aes(x = x_name, y = taxon, label = lab),
                       inherit.aes = FALSE, hjust = 1, vjust = 0.5, size = name_size,
                       fontface = "italic", colour = "grey15"),
    ggplot2::annotate("segment", x = x_bracket, xend = x_bracket,
                      y = br$lo - 0.42, yend = br$hi + 0.42,
                      colour = "grey45", linewidth = 0.5),
    ## HORIZONTAL, not rotated. Rotated, a label has to fit inside its block's height, and
    ## the Bacteria block is two rows -- "Bacteria" overran it into Archaea's at every size
    ## that stayed legible.
    ggplot2::annotate("text", x = x_label, y = br$mid,
                      label = unname(KINGDOM_ABBR[br$kingdom]),
                      size = label_size, colour = "grey35", vjust = 0.5, hjust = 1)
  )
}

## S. cerevisiae's row in the SRPDB alignment; = SCER in 06_srpdb_global_alignment.R
SCER_TAXON <- "Sacc.cere._X17308"
## the two rebuilt variants, as scR1 transcript positions (= the keys of SCR1_STRAIN)
ALN_VAR_NT <- list(SCR_1 = c(341L, 342L), SCR_2 = c(324L, 326L, 327L))

figS_scr1_alignment <- function() {
  RES <- ms_results("08_noncoding", "06_srpdb_global_alignment")
  al  <- ms_read(file.path(RES, "helix8_alignment.csv"),   ALN_MADE_BY)
  cm  <- ms_read(file.path(RES, "helix8_columns.csv"),     ALN_MADE_BY)

  ## the pairing mask is a different kind of row and is not a sequence
  al <- al[domain_of_life != "mask"]
  al <- keep_display_taxa(al)

  ## THE SAME WINDOW AS THE LOGO: every column between the two anchors, insertions kept.
  keep <- cm[tpos == ALN_FIRST_NT, col]:cm[tpos == ALN_LAST_NT, col]
  tpos_at <- cm[match(keep, col), tpos]

  ## ONE COLUMN PER scR1 BASE. Three of the 50 columns in this window (alignment columns
  ## 22, 61 and 65) are insertions that no scR1 base occupies, and none of the six
  ## displayed species carries a base in any of them either -- they drew as three columns
  ## of nothing but gap dashes, the first of them between 326 and 327.
  ##
  ## They also made the axis dishonest. It is labelled in scR1 transcript positions now,
  ## and a column that corresponds to no transcript position puts a step in that scale:
  ## 326 and 327 are adjacent bases but were drawn two columns apart. Dropping the
  ## insertions makes every column one scR1 position and the axis linear in it.
  ##
  ## THE COST, if the display set ever changes: a species that DOES carry one of these
  ## insertions would have that base hidden rather than shown as an extra column. None of
  ## the six does. The full alignment is unchanged in helix8_alignment.csv.
  keep    <- keep[!is.na(tpos_at)]
  tpos_at <- tpos_at[!is.na(tpos_at)]

  long <- rbindlist(lapply(seq_len(nrow(al)), function(i) {
    ch <- strsplit(al$seq[i], "")[[1]]
    data.table(taxon = al$taxon[i], dom = al$domain_of_life[i],
               x = seq_along(keep), base = toupper(ch[keep]))
  }))
  ## GAPS ARE DRAWN, not left blank. These are real indels in the SRPDB alignment -- 3 to
  ## 9 of the 50 columns per row, and three of the 50 columns are insertions no scR1 base
  ## occupies. Mapped to NA and dropped they left white holes, and with nothing marking
  ## the grid the rows stopped reading as rows: the panel looked like floating islands of
  ## letters rather than an alignment. A grey dash keeps each row continuous and says what
  ## the hole is.
  long[base %chin% c("-", "."), base := "-"]
  long[base == "U", base := "T"]

  ## Bacteria -> Archaea -> Eukarya, S. cerevisiae last so the screen's own sequence is
  ## the row nearest the axis and the reader's eye lands on it first.
  al[, dom := factor(domain_of_life, levels = c("Bacteria", "Archaea", "Eukarya"))]
  setorder(al, dom, taxon)
  lv <- c(setdiff(al$taxon, SCER_TAXON), SCER_TAXON)
  long[, taxon := factor(taxon, levels = rev(lv))]

  ## "Esch.coli._X01074" -> "E. coli"
  nice <- function(t) paste0(toupper(substr(t, 1, 1)), ". ",
                             sub("^[^.]+\\.([^.]+)\\..*$", "\\1", t))
  row_lab <- setNames(nice(lv), lv)
  row_lab[SCER_TAXON] <- "S. cerevisiae"

  x_of <- function(nt) which(tpos_at %in% nt)
  e1 <- x_of(ALN_VAR_NT$SCR_1); e2 <- x_of(ALN_VAR_NT$SCR_2)

  ## NO WHOLE-DATABASE ANNOTATION. "94% conserved, n = 1,105" was here so the displayed
  ## rows were never the only quantitative claim on the panel. The figure legend carries
  ## the sentence; on the panel it was a third string competing for one line of margin.
  ## The counts table is still read by the logo version, and the number is unchanged.

  ggplot(long, aes(x, taxon)) +
    ## in the reserved gutter: names, then bracket, then domain, right to left
    ## RE-DERIVED FOR 8 PT NAMES. These are data units, so they are inches divided by the
    ## column pitch, and the pitch changes when the gutter does -- they cannot be nudged
    ## one at a time. Budget, right to left from the first column: 0.09 in gap, 0.71 in of
    ## name (0.39 in at 4.4 pt, scaled), 0.05 in, bracket, 0.05 in, 0.22 in of kingdom =
    ## 1.13 in of a 3.99 in region, which is 20 units at the resulting 0.0566 in per unit.
    alignment_left_margin(long, row_lab, x_name = -1.1, x_bracket = -14.6,
                          x_label = -15.5) +
    annotate("rect", xmin = min(e1) - 0.5, xmax = max(e1) + 0.5, ymin = -Inf, ymax = Inf,
             fill = SCR1_VAR_COL[["SCR_1"]], alpha = 0.16) +
    annotate("rect", xmin = e2 - 0.5, xmax = e2 + 0.5, ymin = -Inf, ymax = Inf,
             fill = SCR1_VAR_COL[["SCR_2"]], alpha = 0.13) +
    ## 1.65 mm = 4.70 pt, up from 1.3 mm = 3.70 pt. Exempt from the 8 pt floor, but with
    ## six rows instead of twelve there is no reason to leave the room unused. The cap is
    ## the COLUMN pitch, not the row pitch: 50 columns in 2.83 in is 4.08 pt per column,
    ## and a capital's advance is 0.72 em, so 4.82 pt is where the letters start touching
    ## sideways. The rows are at 11.1 pt and could hold 13 pt.
    geom_text(aes(label = base, colour = base), size = 1.65, fontface = "bold",
              na.rm = TRUE, show.legend = FALSE) +
    scale_colour_manual(values = c(BASE_COL, `-` = "grey72"), na.value = "grey85") +
    scale_y_discrete(expand = expansion(add = 0.7)) +
    ## scR1 TRANSCRIPT POSITIONS, the same coordinate C's axis uses and the same one the
    ## variant names are in (G341A/G342A is transcript 341/342). This axis used to be
    ## re-based to domain IV, so the same bases were "17, 18" here and "341, 342"
    ## everywhere else in the figure, and the reader had to carry a 323 nt offset between
    ## two panels in the same column.
    scale_x_continuous(breaks = x_of(seq(325, ALN_LAST_NT, by = 5)),
                       labels = seq(325, ALN_LAST_NT, by = 5),
                       expand = c(0.004, 0)) +
    ## EACH LABEL CENTRED ON THE SHADED BLOCK IT NAMES, on the centre of the shading's own
    ## span rather than on the mean of the edited columns -- C324T/C326T/C327T edits 324,
    ## 326 and 327, so the block runs 0.5 to 4.5 and its centre is 2.5, not 2.67.
    ## TWO LINES, because that is forced: the labels are 1.43 in and 1.04 in against a
    ## 2.78 in alignment block and their blocks are 16 columns apart, so centred on one
    ## line they overlap. On separate lines each sits squarely over its own bases.
    ## C324T's block is two columns from the left edge, so centring it does put part of the
    ## string over the gutter; on its own line it covers nothing.
    annotate("text", x = (min(e2) + max(e2)) / 2, y = Inf, hjust = 0.5, vjust = -2.1,
             size = 2.81, colour = SCR1_VAR_COL[["SCR_2"]],
             label = "C324T/C326T/C327T") +
    annotate("text", x = (min(e1) + max(e1)) / 2, y = Inf, hjust = 0.5, vjust = -0.7,
             size = 2.81, colour = SCR1_VAR_COL[["SCR_1"]], label = "G341A/G342A") +
    ## PINNED: the kingdom bracket sits outside the data range and annotate() trains the
    ## scales, so without this the axis stretches to include it.
    ## far enough left to hold name, bracket and kingdom label; see
    ## alignment_left_margin(). Nothing is drawn outside the panel, so nothing can clip.
    ## THE X AXIS LINE IS DRAWN, NOT THEMED. theme_classic's axis.line spans the whole
    ## panel, and the panel now extends left of the alignment to hold the species names
    ## and the domain bracket -- so the line ran underneath them and the y line boxed them
    ## in. Both are switched off below and the base of the alignment is drawn here, over
    ## the data columns only.
    annotate("segment", x = 0.5, xend = length(keep) + 0.5, y = -Inf, yend = -Inf,
             colour = "black", linewidth = 0.4) +
    coord_cartesian(xlim = c(-20, length(keep) + 0.5), clip = "off") +
    ## plotmath, so the gene name is italic as it is everywhere in the prose. The tilde
    ## is a space in an expression; a literal " " would be dropped.
    labs(x = expression(italic("SCR1") ~ "position (bp)"), y = NULL) +
    theme_fig(10) +
    theme(panel.grid = element_blank(),
          ## both axis lines off: theme_classic spans them across the whole panel, and the
          ## panel now reaches left of the alignment to hold the names and the bracket, so
          ## the x line ran under them and the y line boxed them in. The base of the
          ## alignment is drawn above instead, over the data columns only.
          axis.line = element_blank(),
          ## the names are drawn as data by alignment_left_margin(), not by the axis
          axis.text.y = element_blank(),
          axis.text.x = element_text(size = 8),
          axis.ticks.y = element_blank(),
          ## 26 pt holds the two stacked variant labels above the panel
          plot.margin = margin(26, 4, 2, 2))
}
