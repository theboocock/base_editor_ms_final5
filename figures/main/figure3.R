## SUPPLEMENTARY FIGURE — the cellular cost of base editing, and what Ung1 does to it.
##
## MOVED OUT OF THE MAIN TEXT (user, 2026-10-12), together with the mating-pathway
## figure. The main figures are now the four the Results argue in order: molecular
## consequence, noncoding, gene-by-environment, purifying selection. This one keeps its
## panels unchanged; only where it is published moved.
##
##   A  the editor's cost, and that it is Ung1-dependent       fig3A_ung1_rescue
##   B  ADE1 reporter editing, ung1-delta against UNG1         fig3B_ade2_editing
##
## FILE NAME / PANEL LETTER MISMATCH -- read this before editing anything below.
## The panel FILES keep the names they were given under an earlier panel order, so
## neither matches the letter it draws:
##
##   fig3A_ung1_rescue.R  ->  panel A
##   fig3B_ade2_editing.R ->  panel B
##
## The LETTERS are deliberately not chased: the stems are written into
## figures_final/supplementary/figS_ung1_panels/ and are referenced from other panels' comment headers, so
## renaming them would break those references for a cosmetic gain. The mapping is made
## exactly twice, in the compose() call and in panel_names, and nowhere else.
##
## The NUMBER did move, 2026-10-09: this figure was 4 until the Results put the UNG1
## section ahead of the condition section, and figure numbers are assigned by first
## mention in manuscript.Rmd. The whole fig4* group swapped prefixes with the condition
## group in one pass; mfile() resolves figures_final/figure<N>.png by that number, so the
## two had to move together or the composed images would have been exchanged.
##
## THE ENRICHED-GENES PANEL IS OUT (user, 2026-10-12). fig3A_enriched_genes drew the
## twelve genes with a positive gene score; it was panel A from 2026-10-08. The figure is
## now the two wet-lab panels alone, which is the Ung1 argument and nothing else: the
## enriched genes are a list the prose states, and the one that matters is named there.
## The panel script is parked at figures/panels/fig3A_enriched_genes.R, called by nothing,
## the same way fig3B_ung1_variants was parked below.
##
## RESTRUCTURED 2026-10-08, four panels. Panel A was rewritten to draw the twelve gene
## scores as a tick over grey per-variant data with no coloured calls -- the coloured
## calls made A read as a claim about opposing directions, which is figure 5's argument,
## not this one. The per-variant calls therefore needed somewhere to live, and the gene
## the section is actually about is the right place: the UNG1 residue track is REVIVED
## from figures/_archive/panels/ as panel B, where the six enriched variants and the one
## depleted variant are shown once, on the gene the section dissects, instead of twelve
## times over on genes it does not.
##
## PREVIOUSLY (2026-10-05): the arrayed-strain panel (fig3B_validated_strains: BEM2, PPM1,
## UNG1) was PULLED to the supplement -- those three strains are a side point and PPM1 is
## now reported from one run rather than a pool, so it needs its own space to show the
## between-run spread. That panel file is still in figures/panels/ and is unused here.
##
## THE ARGUMENT, in panel order: twelve genes improve growth when disrupted and every one
## is non-essential (A); the one the section follows, UNG1, earns its score from several
## enriched variants spread along the protein rather than from one allele (B); the growth
## the editor costs is very nearly all of it Ung1-dependent, and only while induced (C);
## and losing Ung1 cuts C-to-T conversion at a reporter about sevenfold, with the
## uninduced pair showing that is editing and not genotype (D). So the gene whose
## disruption most improves growth is the one that processes the editor's own intermediate.
##
## Run:  source("figures/figureS_ung1.R")
## Out:  figures_final/supplementary/figS_ung1.png

source("figures/_setup.R")
## The two gene-level panels were a separate supplementary figure until 2026-10-11; see
## the layout note below for why they moved up. Their files keep their figS_ names, as
## the two wet-lab panels keep theirs -- a panel's letter is its position in compose(),
## not its stem.
## The three figS_gene_level_* files are no longer sourced here. This figure composes
## neither of the two panels among them -- it only ever wanted .drop_sets(), which now
## lives in figures/_lib/sets_gene_level.R and is sourced by the supplementary figure
## that actually draws those panels.
for (f in c("fig3B_ade2_editing", "fig3A_ung1_rescue")) source(panel(f))

## THE UNG1 CODING-VARIANT PANEL IS OUT, 2026-10-08. It was briefly panel B: every coding
## variant along the 360-residue protein, to show the gene score was not one lucky allele.
## It is gone because the section does not need it -- A already shows UNG1's variants as
## the grey cloud its score is computed from, and the six enriched ones are a count the
## prose can state without a 360-residue axis to point at. The panel script is parked at
## figures/panels/fig3B_ung1_variants.R and is called by nothing.
##
## LAYOUT, REBUILT 2026-10-11. Two rows: the gene score on top, what it found underneath.
##
## A and B came up from figS_gene_level, which no longer exists. The gene-level analysis
## was the only headline result in the paper with no main-figure panel of its own -- it
## borrowed C, which is really the enriched tail -- while its reproducibility and its
## nutrient-requirement test sat in supplementary. The section argues the score is
## trustworthy (A), that it recovers a dependency the medium predicts before any score is
## seen (B), and only then what the positive tail contains (C), which is where UNG1
## enters and the two wet-lab panels (D, E) follow from.
##
## ROW 1 IS THE SCORE, ROW 2 IS UNG1, and the row break falls exactly where the Results
## heading does.
##
## A is a square scatter, B a single-axis strip with five facets and a gene name per row,
## so B wants the taller aspect and A the squarer one -- the 10/6 split they had as a
## supplementary pair, kept here.
##
## heights are FRACTIONS OF THE WIDTH -- compose() sets height = width * sum(heights).
## ROW 1 IS TALLER. B is twenty gene rows in five labelled groups; at the 0.34 both rows
## started with it had 3.06 in against the 4.32 it had as a supplementary panel, and the
## bottom group label ("leucine, dispensable") was clipped away.
##
## THE GENE SCORES WENT BACK TO THE SUPPLEMENT (user, 2026-10-12), where they were
## before 2026-10-11: figures/figureS_gene_level.R composes the replicate scatter and the
## nutrient dropout as their own figure. The enriched-genes panel then went with them (see
## the note above), leaving the two wet-lab panels.
##
## COLUMN COUNT no longer has anything to do: the crowding that forced twenty columns was
## three panels sharing one row, and at 10/10 each panel gets 4.5 in against the 2.70 and
## 3.15 they had. The earlier clipping thresholds are recorded in git if a third panel
## ever comes back.
##
## heights is a FRACTION OF THE WIDTH -- compose() sets height = width * sum(heights).
## DO NOT RAISE IT TO UN-STRETCH THE PANELS. The obvious move once there are two panels
## instead of three is to make the figure taller so each stays near its old aspect, and
## it clips the figure. Both panels draw their genotype table (BE3 / UNG1 / gRNA) BELOW
## the axis, at data coordinates, under clip = "off", into a bottom plot.margin that is a
## hardcoded 52 pt. The rows' offset is a fraction of the y range, so the inches they need
## scale with PANEL HEIGHT while the margin holding them does not: at heights = 0.48
## (4.32 in) the gRNA row falls outside the margin and is cut off in the composed figure
## AND in the standalone panel PNG. 0.34 is the height those margins were tuned at.
layout <- "AAAAAAAAAABBBBBBBBBB"
## 6.5 IN WIDE, NOT 9 (user, 2026-10-12: "way too wide"). Four box groups and four bars
## across nine inches left the figure a 2.9:1 strip, most of it air.
##
## heights IS A FRACTION OF WIDTH, so narrowing alone would also shorten the panel and
## pull the genotype rows back under the axis -- the clipping the note above records.
## The ABSOLUTE height is what those margins were tuned against, so it is held at the
## 3.06 in it had at 9 x 0.34, and the fraction rises to match: 3.06 / 6.5 = 0.47.
FIG_W   <- 6.5
heights <- 3.06 / FIG_W

## compose() creates figures_final/ but not a subdirectory under it, and `out`
## carries one here so the PNG lands with the other supplementary figures.
dir.create(file.path(FIG_OUT, "supplementary"), recursive = TRUE, showWarnings = FALSE)

figS_ung1 <- compose(
  list(A = fig3A_ung1_rescue(),     # file name says D, panel is A here
       B = fig3B_ade2_editing()),   # file name says C, panel is B here
  layout = layout, heights = heights, width = FIG_W,
  out = "figure3", tag_size = 12,
  ## PANEL LETTERS AND FILE NAMES DISAGREE and that is deliberate. The two wet-lab panels
  ## were swapped in 2026-10-05 so the figure follows the text, which argues the editor's
  ## cost before it reaches the ADE1 reporter. The files kept their names because other
  ## things reference them; only the mapping here moved.
  ##
  ## align = FALSE: no two of these panels share an axis, and under the default patchwork
  ## merges them into one gtable and lays their bottom legends out in a single shared row
  ## spanning the figure, which overprints one key on another.
  align = FALSE,
  ## C writes "ung1\u0394"; under the default device the delta drops silently through
  ## mbcsToSbcs and the genotype label reads "ung1"
  png_device = ragg::agg_png,
  ## each panel also written on its own to figures_final/supplementary/figS_ung1_panels/, under its FILE
  ## stem rather than its letter, so the PNG and the script that makes it share a name
  panel_names = c(A = "fig3A_ung1_rescue", B = "fig3B_ade2_editing"))
