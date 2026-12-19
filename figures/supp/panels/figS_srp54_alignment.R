## Figure 3E, ALTERNATIVE — the SRP54 alignment at the contact residues, rather than a
## logo of it. The pair to figS_scr1_alignment.R; the logo version is fig2F_srp54_logo.R.
##
## Same twelve taxa as D. 06_srpdb_global_alignment.R picks them for the RNA and
## 07_srp54_interface.R reuses that exact list here, so D and E stacked are one comparison
## seen from both sides rather than two unrelated samples of two databases.
##
## Same caveat as D, and it matters more here: six of 379 SRP54s illustrate the claim,
## they are not the evidence for it. The whole-database identity at the five residues that
## touch the edited bases is annotated on the panel for that reason.
##
## WHAT IT SHOWS, for the legend: the two bases chrV:442327_GG/AA destroys are gripped by
## G415 and S416, which are the same residue in every one of the twelve and in 98% and 82%
## of all 379 SRP54s. The other three contacts to those bases are not conserved -- visible
## here as columns that vary -- so the claim is about G415/S416, not about the interface.
##
## STRUCTURE: PDB 2V3C, Hainzl, Huang & Sauer-Eriksson (2007) PNAS 104:14911-14916 --
## cite as @hainzl_2007. The 31 columns are the Srp54 residues within 4 A of helix 8 in
## that structure; which residues those are is an inference from someone else's
## coordinates and the legend must say so.
##
## A contiguous region of the protein, not a list of scattered columns.
##
## This panel used to draw the 31 residues within 4 A of helix 8. Those come from five
## separate patches of Srp54p -- 18 | 77-78 | 131-139 | 289-313 | 381-417 -- so laid out as
## one flat axis the chain jumped up to 150 residues (139 to 289) between neighbouring
## columns, and the panel read as a coordinate with a broken scale rather than as an
## alignment: "18, then 131" looks like an error.
##
## It now draws Srp54p 381-417 as a real sequence window: 37 consecutive residues, every
## one of them, no jumps and no break marks. That region is the one the panel is about,
## because it contains ALL FIVE residues that touch the edited bases -- K381, Y385, K414,
## G415, S416 -- which stay shaded. The other four patches contact other parts of helix 8.
##
## WHAT IS LOST: the 15 scattered columns were the wide version of "most of the interface
## is not conserved". The contrast survives inside this window and is easier to see, now
## that it is read against sequence rather than against a list: K381, Y385 and K414 vary
## while G415 and S416 do not. The full 31-column table is untouched in contact_alignment.csv
## and the whole-database frequencies are in logo_columns.csv.
##
## Reads:  results/08_noncoding/07_srp54_interface/region_alignment.csv
## Returns: a ggplot. Writes nothing.

figS_srp54_alignment <- function() {
  RES <- ms_results("08_noncoding", "07_srp54_interface")
  al  <- ms_read(file.path(RES, "region_alignment.csv"), SRP54_MADE_BY)

  al <- keep_display_taxa(al)
  ## x comes from the analysis script as 1..37 along the window, so there is nothing to
  ## re-rank: one column per S. cerevisiae residue, gap-free in the reference row.
  ## gaps drawn, not left blank -- same reason as D: with nothing marking the grid the
  ## rows stop reading as rows. These are real indels relative to the yeast residue range.
  al[aa %chin% c("-", "."), aa := "-"]

  ## Bacteria -> Archaea -> Eukarya, S. cerevisiae nearest the axis, exactly as in D
  ord <- unique(al[, .(taxon, domain_of_life)])
  ord[, dom := factor(domain_of_life, levels = c("Bacteria", "Archaea", "Eukarya"))]
  setorder(ord, dom, taxon)
  sc <- grep("^Sacc\\.cere", ord$taxon, value = TRUE)[1]
  lv <- c(setdiff(ord$taxon, sc), sc)
  al[, taxon := factor(taxon, levels = rev(lv))]

  nice <- function(t) paste0(toupper(substr(t, 1, 1)), ". ",
                             sub("^[^.]+\\.([^.]+)\\..*$", "\\1", t))
  row_lab <- setNames(nice(lv), lv)
  row_lab[sc] <- "S. cerevisiae"

  cols <- unique(al[, .(x, yeast_pos, yeast_aa, touches_edited)])
  setorder(cols, x)
  ed <- cols[touches_edited == TRUE, x]
  ## Regular position ticks, every fifth residue, because the axis is now an honest
  ## coordinate: 37 consecutive residues with nothing skipped, so evenly spaced ticks mean
  ## what they look like. The list version needed break marks and a tick at the start of
  ## each patch to stop it reading as a broken scale; none of that applies here.
  ## Horizontal, not rotated: five columns apart is 27 pt and "Y385" at 8 pt is 19 pt wide.
  ## plus the first residue, so the axis states where the window starts rather than leaving
  ## the reader to count back from 385. It is 4 columns from the next tick, which is 21.6 pt
  ## against a 19 pt label -- the tightest pair on the axis, and it clears.
  brk <- cols[yeast_pos %% 5L == 0L | x == 1L, x]

  ## No whole-database annotation. "G415 / S416: same residue in 98% / 82% of 379 SRP54s"
  ## was here so the displayed rows were never the only quantitative claim. The figure
  ## legend carries the sentence; logo_columns.csv still holds the frequencies.

  ggplot(al, aes(x, taxon)) +
    ## the three domains of life, bracketed in the left margin. kingdom_bracket() is
    ## defined in figS_scr1_alignment.R, which figure2.R sources first: the two panels
    ## carry the same twelve taxa in the same order and must bracket them identically.
    ## E has 31 columns where D has 74, so the same physical offset is a smaller number
    ## E has 31 columns to D's 74, so the same physical gutter is a smaller number of them
    ## Re-derived for 37 columns, on the same 1.16 in physical gutter as D. These are data
    ## units, so the same gutter is a different number in each panel: 15.6 of 53.1 here
    ## against 20 of 67.5 in D.
    alignment_left_margin(al, row_lab, x_name = -0.7, x_bracket = -11.0,
                          x_label = -11.7) +
    ## the five contacts to the edited bases are two runs, not one block, so each is
    ## shaded separately -- a single span would silently include the columns between
    annotate("rect", xmin = ed - 0.5, xmax = ed + 0.5, ymin = -Inf, ymax = Inf,
             fill = SCR1_VAR_COL[["SCR_1"]], alpha = 0.16) +
    ## 2.2 mm = 6.26 pt. Under the 8 pt floor and inside the alignment-grid exemption
    ## (SPEC.md, 2026-10-08); the species names beside it are read as language and stay at
    ## 8 pt. The cap is the column pitch: 37 columns in a 2.77 in block is 5.4 pt each, and
    ## a capital's advance is 0.72 em, so 6.4 pt is where the letters start touching
    ## sideways. The rows are at 9.2 pt and would carry 11 pt. Widening the window traded
    ## glyph size for a contiguous axis, knowingly: it was 7.26 pt over 31 scattered
    ## columns.
    geom_text(aes(label = aa, colour = aa), size = 2.2, fontface = "bold",
              na.rm = TRUE, show.legend = FALSE) +
    ## AA_COL from fig2F_srp54_logo.R: Taylor's chemistry scheme collapsed to six classes
    scale_colour_manual(values = c(AA_COL, `-` = "grey72"), na.value = "grey85") +
    scale_y_discrete(expand = expansion(add = 0.7)) +
    scale_x_continuous(breaks = brk,
                       labels = cols[match(brk, x),
                                     sprintf("%s%d", yeast_aa, yeast_pos)],
                       expand = c(0.01, 0)) +
    ## The five contacts are named, not just shaded. The shading says which columns touch
    ## the edited bases but not what they are called, and the regular ticks only happen to
    ## No residue list. It read "contacts G341A/G342A: K381, Y385, K414, G415, S416" and
    ## the five names were redundant with the panel: the shading marks exactly those
    ## columns and the axis is in residue numbers, so a reader can read them off. What
    ## the annotation has to say is whose contacts these are, and the colour ties it to
    ## the variant.
    ## Right-aligned. Flush left it starts at the panel region's left edge, which in the
    ## composed figure is where the tag letter sits -- the standalone panel does not show
    ## that because it carries no tag.
    annotate("text", x = Inf, y = Inf, hjust = 1, vjust = -0.7, size = 2.81,
             colour = SCR1_VAR_COL[["SCR_1"]],
             label = "contacts G341A/G342A") +
    ## pinned, for the reason given on kingdom_bracket()
    ## E has 31 columns to D's 74, so the same physical space is a smaller number of them
    ## The X axis line is drawn, not themed. theme_classic's axis.line spans the whole
    ## panel, and the panel now extends left of the alignment to hold the species names
    ## and the domain bracket -- so the line ran underneath them and the y line boxed them
    ## in. Both are switched off below and the base of the alignment is drawn here, over
    ## the data columns only.
    annotate("segment", x = 0.5, xend = nrow(cols) + 0.5, y = -Inf, yend = -Inf,
             colour = "black", linewidth = 0.4) +
    coord_cartesian(xlim = c(-15.6, nrow(cols) + 0.5), clip = "off") +
    labs(x = "Srp54p residue (S. cerevisiae)", y = NULL) +
    theme_fig(10) +
    theme(panel.grid = element_blank(),
          ## both axis lines off: theme_classic spans them across the whole panel, and the
          ## panel now reaches left of the alignment to hold the names and the bracket, so
          ## the x line ran under them and the y line boxed them in. The base of the
          ## alignment is drawn above instead, over the data columns only.
          axis.line = element_blank(),
          ## drawn as data by alignment_left_margin(), not by the axis
          axis.text.y = element_blank(),
          ## HORIZONTAL now. Rotated was forced when every column had to be named in a
          ## 6.4 pt slot; the ticks are five residues apart here, which is 27 pt against a
          ## 19 pt label, so they read straight.
          axis.text.x = element_text(size = 8),
          axis.ticks.y = element_blank(),
          ## 8 pt, not the theme's 10: this title is 55 characters and at 10 pt it is
          ## 3.8 in against a 3.9 in panel. At the floor, not below it.
          axis.title.x = element_text(size = 8),
          plot.margin = margin(16, 4, 2, 2))
}
