## Supplementary figure — the gene score: does it reproduce, and does it recover the
## dependency the medium creates?
##
##   A  the score computed independently on each screen    figS_gene_level_repro
##   B  the nutrient-dropout pathways, with 95% intervals  figS_gene_level_dropout
##
## The argument. A gene score is an aggregate, and an aggregate can be stable without
## being right: averaging 50 variants will reproduce whatever bias the averaging carries.
## A answers the first half -- the score computed on two independent cultures agrees at
## r = 0.91 -- and B answers the second, against a prediction the medium makes before any
## score is seen. The screen is run in galactose + CSM lacking uracil and leucine, so for
## each of those three nutrients the genes with no functional backup must be required and
## the paralogue-covered ones must not be. Three predictions, each with a negative arm,
## is what makes B a test rather than a list of depleted genes.
##
## The galactose pair overlaps figure 4D, which draws the same six required genes. It is
## here because the three nutrient dependencies are ONE prediction and splitting them
## across two figures made the argument readable in neither; B adds the dispensable arm
## (GAL3, PGM1, GAL80) that Figure 4 leaves out. The purple is taken from Figure 4's own
## SET_COL, so the shared genes are the same colour in both.
##
## NOT A REVIVAL of the archived gene-level figure (06_gene_level/_archive/
## 09_figure2_gene_level_figures.R). That one carried its own copies of the pathway
## membership and a predictor forest; these panels read membership from the analysis that
## tests it, and the forest is not a claim this section makes.
##
## Run:  source("figures/supp/figS_gene_level.R")
## Output: the manuscript-numbered gene_level figure in figures_final/supplementary/.

source("figures/_setup.R")
source("figures/supplementary.R")
## The set definitions are shared, not a panel. ms_final4 kept them in a
## figS_gene_level_sets.R panel that read its gene lists back out of a CSV written by
## 06_gene_level/03b_condition_specific_pathways.R -- a script that hardcoded the 22
## genes in the first place. 03b is gone and the lists live once, in _lib/sets_gene_level.R.
source(lib("sets_gene_level"))
for (f in c("figS_gene_level_repro", "figS_gene_level_dropout"))
  source(panel(f))

## A is a square scatter and B is a single-axis strip with five facets and a gene name on
## every row, so B wants the taller aspect and A the squarer one. Side by side at 7.2 in,
## split 10/6: A keeps enough width to stay square at this height, B's rows stay legible.
figS_gene_level <- compose(
  list(A = figS_gene_level_repro(),
       B = figS_gene_level_dropout()),
  layout = "AAAAAAAAAABBBBBB", heights = 0.60,
  out = supp_figure_stem("genescore"), width = 7.2,
  panel_names = c(A = "figS_gene_level_repro", B = "figS_gene_level_dropout"))
