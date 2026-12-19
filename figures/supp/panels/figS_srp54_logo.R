## Figure 3E — the protein side of the same interface, as a sequence logo over 378 SRP54s.
##
## This is D turned around. D shows the RNA columns the depleting variant edits; E shows
## the Srp54p residues that hold those columns, drawn the same way so the pair reads as
## one interface rather than as two alignments.
##
## Why this is not just "SRP54 IS CONSERVED TOO". The panel is restricted to the 31
## residues within 4 A of helix 8 in 2V3C, and the five that contact the two edited bases
## are shaded. Those five are not a selected set: they fall out of the coordinates.
## Without that restriction an SRP54 logo would say nothing the reader does not assume.
##
## STRUCTURE: PDB 2V3C, Hainzl, Huang & Sauer-Eriksson (2007) PNAS 104:14911-14916 --
## cite as @hainzl_2007. The legend must name it: the contact set is an inference from
## someone else's coordinates, not something this screen measured.
##
## The coordinate chain, all asserted in the analysis script rather than eyeballed:
##   2V3C chain C resnum -> SRPDB Meth.jann._U67467 position (identity, offset 0)
##   -> srp54_ali.fasta column -> Sacc.cere._P20424 position
## Axis labels are the YEAST residue, because the yeast protein is what the screen
## measured and what panels B, C and D are numbered in.
##
## Scaled by occupancy, exactly as in D: stack height is information content times the
## fraction of the 378 SRP54s carrying any residue in the column. With 20 letters the
## ceiling is log2(20) = 4.32 bits, so the two panels' y axes are NOT comparable and the
## axis title says which alphabet each is on.
##
## WHAT IT SHOWS, for the legend: the two bases chrV:442327_GG/AA destroys are gripped by
## G415 and S416, invariant in 98% and 82% of SRP54s. The other three contacts to those
## bases are not conserved, and the contact set as a whole is no more conserved than the
## interface average (median 0.58 either way) -- the claim is about G415/S416, not about
## the interface.
##
## Reads:  results/08_noncoding/07_srp54_interface/logo_columns.csv
## Returns: a ggplot. Writes nothing.

## Taylor's chemistry scheme, collapsed to the six classes a reader can hold at once, so
## the protein logo is legible at panel size where twenty hues are not.
## Darkened for print, same six classes and the same hue for each. The light set
## (hydrophobic #F5A623, aromatic #C77DBB) was chosen as fill for a logo's blocks and does
## not survive being used as small text on white.
AA_COL <- c(
  G = "#A8690A", A = "#A8690A", V = "#A8690A", L = "#A8690A", I = "#A8690A",
  M = "#A8690A", P = "#A8690A", F = "#9B4F96", W = "#9B4F96", Y = "#9B4F96",
  S = "#2E7D4F", T = "#2E7D4F", N = "#2E7D4F", Q = "#2E7D4F", C = "#2E7D4F",
  K = "#1F5FA8", R = "#1F5FA8", H = "#1F5FA8",
  D = "#C0202A", E = "#C0202A")

SRP54_MADE_BY <- "analysis/08_noncoding/07_srp54_interface.R"
## chain M nucleotides edited by chrV:442327_GG/AA, i.e. scR1 341/342
SRP54_EDITED_NT <- c(204L, 205L)

figS_srp54_logo <- function() {
  lg <- ms_read(file.path(ms_results("08_noncoding", "07_srp54_interface"),
                          "logo_columns.csv"), SRP54_MADE_BY)
  lg <- lg[!is.na(yeast_pos)]
  setorder(lg, yeast_pos)

  ## one column per contact residue, ordered along the yeast protein
  cols <- unique(lg[, .(aln_col, yeast_pos, yeast_aa, mj_res, nt, touches_edited,
                        occupancy, n_obs, n_seq)])
  setorder(cols, yeast_pos)
  cols[, x := .I]

  ## counts -> frequencies -> bits, then scaled by occupancy, as in D
  m <- matrix(0, nrow = length(unique(lg$aa)), ncol = nrow(cols),
              dimnames = list(sort(unique(lg$aa)), NULL))
  idx <- match(lg$aln_col, cols$aln_col)
  m[cbind(match(lg$aa, rownames(m)), idx)] <- lg$n

  frq <- sweep(m, 2, pmax(colSums(m), 1), "/")
  ## 20 letters, so the information ceiling is log2(20) = 4.32 bits, not 2
  ic  <- log2(nrow(m)) + colSums(ifelse(frq > 0, frq * log2(frq), 0))
  occ <- colSums(m) / cols$n_seq[1]
  hgt <- sweep(frq, 2, ic * occ, "*")
  colnames(hgt) <- NULL

  ed <- cols[touches_edited == TRUE]
  lab <- sprintf("%s%d", cols$yeast_aa, cols$yeast_pos)

  ## every third label, plus every shaded column, so the axis is readable at 31 columns
  show <- sort(unique(c(ed$x, seq(1, nrow(cols), by = 3))))

  ggseqlogo::ggseqlogo(hgt, method = "custom",
                       col_scheme = ggseqlogo::make_col_scheme(
                         chars = names(AA_COL), cols = unname(AA_COL))) +
    annotate("rect", xmin = ed$x - 0.5, xmax = ed$x + 0.5, ymin = -Inf, ymax = Inf,
             fill = SCR1_VAR_COL[["SCR_1"]], alpha = 0.20) +
    ## anchored to the RIGHT edge of the last shaded column and drawn leftwards: centring
    ## on mean(ed$x) puts it between the two blocks and overflows the panel.
    ## In the headroom, not on the stacks. At y = Inf this label sat on top of the R/R
    ## pair at 4.2 bits; the axis now runs to 5.2 and the label sits at 4.95, above every
    ## stack rather than over one.
    annotate("text", x = max(ed$x) + 0.5, y = 4.95, vjust = 0.5, hjust = 1, size = 1.9,
             colour = SCR1_VAR_COL[["SCR_1"]],
             label = "contacts G341A/G342A") +
    scale_x_continuous(breaks = cols$x[show], labels = lab[show],
                       expand = c(0.006, 0)) +
    scale_y_continuous(breaks = c(0, 2, 4), expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(-0.62, 5.2), clip = "off") +
    labs(x = "Srp54p residue (S. cerevisiae), in contact with helix 8",
         ## see the note on D's y title: short, and the ceiling is the point. Twenty
         ## letters cap at log2(20) = 4.32 bits where D's four cap at 2.
         y = "bits x occupancy, max 4.3") +
    theme_fig(8) +
    theme(axis.title.y = element_text(size = 7),
          axis.text.x  = element_text(size = 5.2, angle = 90, hjust = 1, vjust = 0.5))
}
