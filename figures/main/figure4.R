## FIGURE 3 — the growth environment shapes variant effects, and at two different levels.
##
## RENUMBERED 4 -> 3 (user, 2026-10-12): the UNG1 and mating-pathway figures went to
## the supplement, so the main figures are molecular consequence, noncoding,
## gene-by-environment, purifying selection. The panels are unchanged. The number is
## assigned by first mention in manuscript.Rmd and mfile() resolves
## figures_final/figure<N>.png by it, so the `out` stem below has to move with it.
##
##   A  every variant, galactose vs glucose, by condition class   fig4A_variant_gal_vs_glu
##   B  the genes that clear the per-gene burden test             fig4B_glucose_specific
##   C  the same two gene sets at the gene level                  fig4C_gene_gal_vs_glu
##   D  which set carries the effect up to the gene score         fig4D_gene_level_signal
##
## THE ARGUMENT, in panel order: condition-dependent variants exist and split by which
## carbon source they cost in (A); the genes carrying more of them than their tiling
## predicts are PTK2 and IRA2 on the glucose side and GAL7 on the galactose side, and in
## PTK2 and IRA2 the effect is a handful of alleles in a gene that is otherwise flat (B);
## aggregate to the gene and the galactose set is still off the diagonal (C); quantified,
## five of six galactose genes differ between conditions (D). So galactose utilisation is
## an environmental dependency the GENE score sees, and the glucose-specific genes are
## ones only the ALLELES see.
##
## B WAS the Ras/cAMP regulators until 2026-10-05. The Results no longer make a pathway
## claim there: no GO enrichment on the glucose side survives a tiling-matched null, and
## of the five negative regulators only IRA2 clears the per-gene burden test.
##
## Run:  source("figures/main/figure4.R")
## Out:  figures_final/figure4.png

source("figures/_setup.R")
source(lib("sets_gal"))
for (f in c("fig4A_variant_gal_vs_glu", "fig4B_glucose_specific"))
  source(panel(f))

## TWO PANELS SINCE 2026-10-14 (user: "4 A and B"). C to F were the gene-level half --
## gene scores in each condition and the difference -- and they went when the section
## did: the Results are variant-level throughout now, the gene-score paragraph is cut and
## the by-condition gene table is deregistered. Their panel scripts, fig4C_gene_gal_vs_glu.R
## and fig4DEF_gene_levels.R, are left in figures/panels/ and are called by nothing.
##
## WHY NOT KEEP THEM AS A SUPPLEMENTARY FIGURE: the gene-level argument is already made,
## earlier and better, by the gene-score section and figS_genescore -- reproducibility and
## the galactose requirement, which is what the gene score is for here. A second
## by-condition version would be the same point with less power behind it.
##
## B IS NOW FIVE FACETS, not two (GLU_PANEL in _fig4_sets.R), so it takes more of the row
## than it did: the Ras genes the text names plus PTK2. A stays a square scatter.
figure4 <- compose(
  list(A = fig4A_variant_gal_vs_glu(),
       B = fig4B_glucose_specific()),
  ## A TAKES 5 OF 16, NOT 6. B is five facets now; at 6/16 of a 9 in figure each got
  ## about 1.1 in, the variant labels overprinted one another in GPB2 and PTK2's ran off
  ## the panel edge. Widening the figure to 11.5 and giving B 11 columns puts each facet
  ## near 1.6 in, which is what the two-facet version had.
  ## A TAKES 4 OF 16. Once A is square its plotting area is limited by the ROW HEIGHT,
  ## not by the columns it is given, so any column beyond that becomes white space
  ## centred inside A's own box -- a gap on both sides of the scatter with B pushed
  ## needlessly right. Four columns is about what the square plus its axis labels needs
  ## at this height; the rest goes to B, whose facets have no aspect constraint and get
  ## wider for free.
  ## TWO AREAS WITH EXPLICIT WIDTHS rather than a sixteen-column letter grid. A is
  ## square (coord_fixed), so patchwork sizes it from the row height and the letter grid
  ## only ever approximated what it needed; stating the ratio directly is both what we
  ## mean and easier to tune.
  ## HEIGHT DRIVES THIS FIGURE, not the widths. A is coord_fixed, so its plotting area
  ## is the row height minus its axis furniture; any width beyond that square becomes
  ## white space inside A's own box and a gap before B. At heights = 0.34 (3.06 in) A's
  ## square was ~2.2 in against the 3.0 in of column it was given. Raising the row to
  ## 0.42 (3.78 in) lets the square grow into its column and gives B's facets the extra
  ## height at the same time.
  layout = "AB", widths = c(1, 2), heights = 0.42,
  out = "figure4", width = 9,
  panel_names = c(A = "fig4A_variant_gal_vs_glu", B = "fig4B_glucose_specific"))
