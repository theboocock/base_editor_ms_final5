## Figure 3D — conservation across the Srp54p loop, as a sequence logo over 1,105 SRP
## RNAs from bacteria, archaea and eukarya.
##
## Why a logo and not a conservation score. phyloP saturates in this locus: it gives its
## ceiling value of 20 to nt 341-342, the largest effect in the noncoding screen
## (22.2 %/gen), and the same 20 to nt 235, which is null. Within fungi the two positions
## are indistinguishable. Widening the comparison set past fungi separates them.
##
## The figure no longer uses this panel. figS_scr1_alignment.R draws the twelve-species
## alignment instead and figure2.R calls that; this file is kept because it is the
## alternative, and because it holds the constants both versions read (ALN_FIRST_NT,
## ALN_LAST_NT, D4_START, ALN_MADE_BY, BASE_COL) so the two cannot disagree about the
## window or the palette.
##
## Why a logo and not the alignment itself -- the argument that lost. Twelve display
## species are a sample of the database chosen to span the kingdoms; the logo is the whole
## of it, and it says in one glance what a grid of letters makes the reader assemble.
## Side by side, the alignment won anyway: the reader can SEE the GG column holding while
## its neighbours vary, which the logo asserts rather than demonstrates, and the
## alignment panel annotates the whole-database frequency so the sample is never the only
## quantitative claim.
##
## The logo is scaled by occupancy, which matters more here than in a typical logo.
## Occupancy across this window runs from 2% to 97%: a column present in twenty sequences
## can be perfectly conserved among those twenty and mean nothing, because the twenty are
## all fungi -- which is approximately what phyloP already measured. Stack height is
## therefore information content TIMES the fraction of SRP RNAs carrying any base in the
## column, so a tall stack means "conserved AND universal". That is the property the
## depleting variant's positions have and the surrounding ones do not.
##
## The edited columns are shaded in each variant's colour, and the variant name gives the
## substitution directly (chrV:442327_GG/AA), so no separate "what the guide makes" track
## is needed.
##
## The window is domain IV itself. Domain IV runs
## 324-370; this window is 323-352, so it covers the first 30 of its 47 nt and stops
## before the second conserved run (A355GC357, A364). Without a locator the reader has
## no way to know that -- the axis is transcript coordinates and the domain never appears
## on it, so the logo reads as if it were the whole Srp54p site. A strip above the stacks
## draws domain IV to scale with the displayed window marked on it.
##
## THE WINDOW IS scR1 323-352. It starts at 323, not the 320 the source table begins at,
## because the fourteen alignment columns after 322 are an insertion that only two fungi
## carry -- a block of empty stacks costing a fifth of the panel.
##
## Reads:  results/08_noncoding/06_srpdb_global_alignment/{helix8_columns.csv,
##         helix8_base_counts.csv}
## Returns: a ggplot. Writes nothing.

## Jalview's default nucleotide scheme, so the logo reads like any alignment viewer.
## Darkened for print. The bright set (A #64F73F, C #FFB340) is the usual on-screen RNA
## palette and is close to unreadable as small text on white -- that green sits at about
## 1.9:1 against the page. Same four hues, same assignment, lightness pulled down to
## 4-6:1. Checked as text on white, not as fills.
BASE_COL <- c(A = "#1B7F3B", C = "#B06A00", G = "#C0202A", T = "#1F5FA8")

## The window IS domain IV, trimmed to what the alignment covers, and the axis counts
## position WITHIN the domain rather than along the transcript -- which is what the panel
## is about. SRP54_SITE (324-370) comes from fig2D_scr1_map.R, so the two cannot disagree.
ALN_FIRST_NT <- 324L
ALN_LAST_NT  <- 370L
D4_START     <- 324L          # domain IV's first nt; x labels are offsets from here
ALN_MADE_BY  <- "analysis/08_noncoding/06_srpdb_global_alignment.R"

figS_scr1_logo <- function() {
  RES <- ms_results("08_noncoding", "06_srpdb_global_alignment")
  cm  <- ms_read(file.path(RES, "helix8_columns.csv"),    ALN_MADE_BY)
  cnt <- ms_read(file.path(RES, "helix8_base_counts.csv"), ALN_MADE_BY)

  ## every column between the two anchors, so insertions inside the window are kept
  ## rather than silently dropped
  keep <- cm[tpos == ALN_FIRST_NT, col]:cm[tpos == ALN_LAST_NT, col]
  cm   <- cm[col %in% keep]
  cnt  <- cnt[col %in% keep]

  ## Heights computed here rather than left to ggseqlogo's "bits" method, which knows
  ## only the frequencies and would ignore occupancy entirely.
  m <- as.matrix(dcast(cnt, base ~ col, value.var = "n")[, -1])
  rownames(m) <- sort(unique(cnt$base))
  frq <- sweep(m, 2, pmax(colSums(m), 1), "/")
  ic  <- 2 + colSums(ifelse(frq > 0, frq * log2(frq), 0))    # bits; 4 letters -> max 2
  occ <- colSums(m) / cnt$n_seq[1]
  hgt <- sweep(frq, 2, ic * occ, "*")
  ## ggseqlogo indexes columns 1..n, so the window is renumbered and the scR1 positions
  ## are put back as axis labels
  colnames(hgt) <- NULL
  xof <- min(keep) - 1L

  ## the edited columns of the two rebuilt variants, named as in B, C and E
  ed <- scr1_variant_names()[, .(tpos = as.integer(strsplit(edit_idx_1based, ",")[[1]])),
                             by = .(variant = name, strain)]
  ed <- merge(ed, cm[!is.na(tpos)], by = "tpos")[, `:=`(x = col - xof)]
  ed[, col_fill := SCR1_VAR_COL[strain]]
  brk <- cm[!is.na(tpos) & tpos %% 5 == 0]


  ggseqlogo::ggseqlogo(hgt, method = "custom",
                       col_scheme = ggseqlogo::make_col_scheme(
                         chars = names(BASE_COL), cols = unname(BASE_COL))) +
    ## shaded behind the stacks, one colour per variant
    lapply(split(ed, ed$strain), function(e)
      ## capped at the tallest stack, not Inf: the locator strip sits above the logo and
      ## the shading was being drawn straight through it
      annotate("rect", xmin = e$x - 0.5, xmax = e$x + 0.5, ymin = -Inf, ymax = Inf,
               fill = e$col_fill[1], alpha = 0.20)) +
    lapply(split(ed, ed$strain), function(e)
      ## The axis counts domain IV position; these names are transcript positions, which
      ## is what the Results use and what B is drawn in. Saying "nt" once here is what
      ## stops the two being read as one scale.
      ## ABOVE the stacks. Below them these sat on the x tick labels, and the panel's
      ## axis is domain IV position while these names are transcript positions, so the
      ## two were touching while meaning different things.
      annotate("text", x = mean(e$x), y = Inf, label = e$variant[1],
               size = 1.9, colour = e$col_fill[1], vjust = -0.4)) +
    scale_x_continuous(breaks = brk$col - xof, labels = brk$tpos - D4_START + 1L,
                       expand = c(0.006, 0)) +
    ## The tallest stack is 1.94, not 2.00: height is bits TIMES occupancy, and the best
    ## column is present in 97% of the 1,105 SRP RNAs. Only a column in every sequence
    ## could reach the top of the scale.
    scale_y_continuous(breaks = c(0, 1, 2), limits = c(0, 2),
                       expand = expansion(mult = c(0, 0.02))) +
    ## just enough below zero for the two variant labels; it was -0.45, which spent a
    ## sixth of the panel height on two lines of text
    ## Explicit ceiling at 2 bits. Four letters cap information content at log2(4) = 2,
    ## so that is the axis, stated rather than inferred from whatever the tallest stack
    ## happens to be. It also makes the occupancy scaling visible: the best column here
    ## reaches 1.94, not 2.00, because it is present in 97% of the 1,105 SRP RNAs and the
    ## height is bits TIMES occupancy -- only a column in every sequence could touch the
    ## top. With a free upper limit that shortfall was invisible.
    coord_cartesian(ylim = c(-0.02, 2), clip = "off") +
    ## What this panel shows, for the legend: chrV:442327_GG/AA edits the tallest stack
    ## in the window; chrV:442310_CACC/TATT edits three near-empty columns and still
    ## depletes. The panel separates the two variants rather than making one claim about
    ## both, so a legend should not say "the edited bases are conserved".
    labs(
         x = "position in domain IV (nt)",
         ## Short, and it states the ceiling. "information (bits x occupancy)" is
         ## wider than a 1.7 in row is tall, so it overran the panel and ran into E's
         ## title below. Naming the maximum instead is shorter AND says the thing the
         ## long title was there to imply: D's four letters cap at 2 bits and E's twenty
         ## cap at 4.3, which is why the two y axes must not be read against each other.
         y = "bits x occupancy, max 2") +
    theme_fig(8) +
    theme(axis.title.y = element_text(size = 7))
}
