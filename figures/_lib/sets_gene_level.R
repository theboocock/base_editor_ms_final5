## Gene sets and colours shared by the gene-level supplementary figure's two panels, so
## the same pathway cannot be drawn with two memberships or two colours across it.
##
## MEMBERSHIP IS DEFINED HERE, ONCE (see DROP_GENES below). It used to be read back from
## 03b_condition_specific_pathways.R's CSV -- but 03b hardcoded the very same lists at
## its own line 44, so the "analysis's answer" was a hand-typed list making a round trip
## through a file. Two copies is exactly what let the archived Figure 2 drift, with LEU9
## in the leucine set there and in leucine_redundant in the analysis. There is now one
## copy, in this file, next to the set names and colours it belongs with.
##
## WHY THESE PATHWAYS AND NOT A TOP-N. The screen medium is galactose + CSM lacking
## uracil and leucine, with URA3 and LEU2 supplied in trans on the CEN plasmid. The three
## sets are therefore the three nutrient dependencies the medium PREDICTS, named before
## any score was looked at, and each has a spared arm -- a redundant paralogue or a
## dispensable regulator -- which is what makes the figure a test rather than a list.
source(lib("sets_gal"))

## The facet order of panel B, and the set names as the strips print them. Galactose
## first because it is the carbon source and the largest effect; each pathway is followed
## immediately by its spared arm, so the contrast is read across a facet gap rather than
## across the panel.
##
## NO SUPPLIED-NUTRIENT CONTROL ROW. HIS3 and MET15 were the matched controls for the
## nutrients the medium provides, and both are gone: MET15 carries no gene score in this
## screen, which left HIS3 alone, and one gene is not a control arm. The spared arm of
## the prediction is carried by the three dispensable/redundant facets instead, which is
## six genes rather than one, and is the comparison these sets exist to make.
##
## ONE PAIR OF WORDS FOR ALL THREE PATHWAYS: required / dispensable. The raw set names
## are not parallel -- gal_required, uracil_denovo, leucine, and then _dispensable for
## galactose against _redundant for the other two -- and printing them verbatim made the
## strips say three different things about one distinction. "de novo" in particular is
## not a contrast with anything here: every gene in the three upper facets is a de novo
## biosynthesis gene, leucine's included, so the label named a property all six facets
## share rather than the one that separates them. The distinction the panel draws is
## whether the cell can manage without the gene, which is what required/dispensable says.
## The MECHANISM of dispensability still differs by pathway -- a covering paralogue for
## URA5/URA10, LEU9/BAT2, GAL3 and PGM1, a repressor that is not needed once the pathway
## is induced for GAL80 -- and that belongs in the caption, not in a two-line strip.
DROP_SETS <- c(gal_required      = "galactose,\nrequired",
               gal_dispensable   = "galactose,\ndispensable",
               uracil_denovo     = "uracil,\nrequired",
               uracil_redundant  = "uracil,\ndispensable",
               leucine           = "leucine,\nrequired",
               leucine_redundant = "leucine,\ndispensable")

## COLOUR MEANS ONE THING HERE: which nutrient pathway a gene belongs to. Redundancy is
## NOT a second colour -- it is a facet in panel B and a hollow point in panel A, so a
## redundant paralogue is still unambiguously its pathway's colour.
##
## GALACTOSE IS FIGURE 4's PURPLE, taken from that figure's own SET_COL rather than
## restated, so the two figures cannot drift: the same six genes appear in Figure 4D and
## in panel B here, and a reader moving between them is looking at one colour for one set.
## Olive and brown are the two Dark2 slots this manuscript has not spent: _setup.R's
## DIR_COL has taken red and blue, ESS_COL and CLASS_COL orange, teal and pink, Figure 4
## ochre, Figure 8 #D7191C. Olive separates from the teal that means non-essential, and
## brown from the orange that means essential, at point size.
PATH_COL <- c(galactose = unname(SET_COL[["galactose utilization"]]),
              uracil    = "#66A61E",
              leucine   = "#A6761D",
              ## grey5, MATCHING PANEL C's SCORE_COL. UNG1 was DIR_COL's enriched blue,
              ## which made it read as a fourth pathway alongside galactose, uracil and
              ## leucine when it is not one -- it is the single gene the figure follows
              ## from A through to E. C draws a gene score in grey5, and the UNG1 mark
              ## here IS a gene score, so the two panels spend the same ink on the same
              ## thing. It also stops UNG1 competing with the three pathway hues.
              UNG1      = "grey5")

## Which pathway colour a set name takes.
SET_PATH <- c(gal_required = "galactose", gal_dispensable = "galactose",
              uracil_denovo = "uracil", uracil_redundant = "uracil",
              leucine = "leucine", leucine_redundant = "leucine")

## The pathway membership, read from the analysis rather than restated.
## THE GENE LISTS LIVE HERE NOW, beside the set names they belong to.
##
## They used to come from 03b_condition_specific_pathways.R, which hardcoded exactly
## these lists at its line 44, computed depletion statistics on them, wrote them to a
## CSV, and this function read them back and filtered to the same six set names already
## hardcoded in DROP_SETS above. Nothing was derived -- the CSV was a courier for a list
## typed by hand two files away, and the round trip meant the same 22 genes were written
## down twice and could drift apart. None of 03b's statistics was printed anywhere, so
## with the lists moved here that script has no reason to exist.
##
## supplied_control (HIS3, MET15) is not carried over: it was never in DROP_SETS, so
## this function never returned it.
DROP_GENES <- list(
  gal_required      = c("GAL1", "GAL2", "GAL4", "GAL7", "GAL10", "PGM2"),
  gal_dispensable   = c("PGM1", "GAL80", "GAL3"),
  uracil_denovo     = c("URA1", "URA2", "URA3", "URA4", "URA7"),
  uracil_redundant  = c("URA5", "URA10"),
  leucine           = c("LEU1", "LEU2", "LEU4", "LEU3"),
  leucine_redundant = c("LEU9", "BAT2"))

.drop_sets <- function() {
  stopifnot(setequal(names(DROP_GENES), names(DROP_SETS)))
  PS <- data.table::data.table(
    alias = unlist(DROP_GENES, use.names = FALSE),
    set   = rep(names(DROP_GENES), lengths(DROP_GENES)))
  ## essential comes off the gene score rather than being typed a third time; an
  ## update-join so the rows stay in DROP_GENES order.
  GS <- ms_read(file.path(ms_results("06_gene_level", "02_gene_score"),
                          "class_balanced_gene_score.csv"),
                "analysis/06_gene_level/02_gene_score.R")
  PS[data.table::as.data.table(GS), on = "alias", essential := i.essential]
  PS[, .(alias, set, essential)]
}
