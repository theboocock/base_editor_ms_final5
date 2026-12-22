## Shared machinery for the main figures.
##
## The rule this tree enforces: analysis/ computes and writes tables; figures/ reads
## tables and draws. A file under figures/ never fits a model, never does a statistical
## test, and never writes to results/. A file under analysis/ never composes a figure.
##
## Why the tree exists at all: rebuilding Figure 1 used to mean knowing it was assembled
## from six sources spread across four topic directories under analysis/ and
## figures_final/, one of which had no producing script. Now one file per figure names
## every component in panel order, and that file is the only thing that builds it.
##
## Each panel is ONE function that takes whatever data it needs and returns a ggplot.
## Shared inputs are loaded once per figure and passed in, so a figure pays for the
## screen table once rather than once per panel -- and in an interactive session it stays
## loaded, which is what makes re-sourcing a panel after a colour change feel instant.

source("load_frozen.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

FIG_ROOT <- "figures"
FIG_OUT  <- "figures_final"

## Where a panel lives says which kind of figure uses it.
##   figures/main/panels/   drawn in figure1..figure5
##   figures/supp/panels/   drawn in a supplementary figure
##   figures/_lib/          shared DEFINITIONS -- constants, palettes, helpers. These
##                          draw nothing; source them with lib(), not panel().
## This matters because the names do not say it: figS_volcano_scatter, figS_plate_reader and
## figS_hdr_rates are named for figure 1 but no main figure draws them -- that material moved
## to the supplement and the prefixes were left behind. The directory is now the truth.
##
## Call sites pass a bare name, so a panel can move between the three without touching
## every assembler; several source panels from a loop and could not spell out a subdir.
panel <- function(name) {
  name <- sub("[.]R$", "", basename(name))
  for (d in c("main/panels", "supp/panels")) {
    f <- file.path(FIG_ROOT, d, paste0(name, ".R"))
    if (file.exists(f)) return(f)
  }
  stop("[panel] no such panel: ", name, call. = FALSE)
}


## ── shared look ─────────────────────────────────────────────────────────────
## One definition of the series colours and the base theme, so a panel cannot quietly
## drift from its neighbours. Dark2 for direction (it is what the manuscript already
## uses); text is always black, never the series colour -- coloured type on white is the
## hardest thing on a dense panel to read.
## Direction is blue/red, and it is the one place this tree leaves Dark2.
##
## It was Dark2's teal and orange. Two problems. Teal-green against orange is the
## red-green-adjacent pair, and under deuteranopia the separation is poor; and the
## three Dark2 slots that remain free cannot fix it -- pink against the existing teal
## measures dE 1.7 under deutan, indistinguishable, so keeping one colour and swapping
## the other is not available. The best pair buildable from what Dark2 has left is
## pink/olive at dE 11.9.
##
## Blue/red measures dE 21.6 under protanopia and 31.8 to normal vision (validated
## with the dataviz palette checker, not judged by eye). Dark2 contains no blue at all,
## which is the whole reason the family rule and the accessibility goal conflict here,
## and direction is the encoding that appears in nearly every figure -- the one worth
## spending an exception on.
##
## Red is depleted, blue is enriched. Two conventions compete here and only one can
## win: red as the positive end of a diverging scale, or red as harm. This manuscript
## takes the second -- a depleted variant is a fitness COST, and red reading as cost is
## the association most readers bring to a figure about deleterious mutations. Stated
## because the other choice is equally conventional and a reader coming from expression
## heatmaps will expect the opposite; the axis carries the sign either way.
DIR_COL <- c(depleted = "#CA0020", enriched = "#2166AC", `not significant` = "grey80")
ESS_COL <- c(essential = "#FC8D62", `non-essential` = "#66C2A5")

## BSP1 M299I, shared by Figure 8's first two panels. A is rendered under analysis/ (the
## ggtree fan in 10_natural_variants/24_bsp1_phylogeny.R, whose `bsp_cols` carries THE
## Same three values) and B is drawn here, so the two sit either side of the analysis /
## figures boundary and cannot share an object. If one moves, move the other.
##
## The focal allele is RED in both, never orange: orange is the HETEROZYGOUS genotype in
## panel A's ring, so an orange M299I tile in B would name a different thing with the
## same colour. `linked` is the light blue from the same RdYlBu ramp the ring is built
## on, which keeps B a subset of A's scheme rather than a second palette.
BSP_COL <- c(M299I = "#D7191C", linked = "#ABD9E9", reference = "grey90")

## Per-variant-class fills, shared by the two panels that draw class rates
## (fig1C_class_rates_vertical.R, fig1C_class_rates.R) so they cannot drift apart.
## ── the species the two alignment panels draw ───────────────────────────────
## Six rows, two per kingdom, shared by Figure 2D and 2E.
##
## Not a simplification for its own sake -- a geometric requirement. The alignment rows sit
## at a 7.2-7.6 pt pitch, and at twelve rows an 8 pt species name does not fit in one:
## raised to the floor, the names overlapped each other. The alignment letters are exempt
## from the 8 pt floor (SPEC.md, 2026-10-08); the species names beside them are not. Six
## rows roughly double the pitch and the names fit with room.
##
## WHICH SIX. The two bacteria are the only two in the set. M. jannaschii is kept because
## Figure 2F's structure IS M. jannaschii (PDB 2V3C), so the alignments and the structure
## name the same organism. S. solfataricus is the one crenarchaeon, so the two archaea span
## the domain instead of doubling up on Euryarchaeota. H. sapiens carries the
## yeast-to-human reading and S. cerevisiae is the screen's own organism.
##
## DROPPED: A. fulgidus, D. melanogaster, A. thaliana, S. pombe, C. albicans, K. lactis.
## The eukaryotic spread goes from seven rows to two, which is the real cost. The
## whole-database frequencies are unaffected -- they are computed over 1,105 RNAs and 379
## proteins, not over the displayed rows.
##
## Here, not in a panel. Both alignment panels need it and neither owns it; defining it in
## one of them made the other depend on its source order. The analysis scripts
## (08_noncoding/06_srpdb_global_alignment.R and 07_srp54_interface.R) still emit the full
## twelve-taxon tables, so this subsets what the figure draws and nothing has to be re-run.
##
## Matched on the genus.species PREFIX, because the RNA and protein tables carry different
## accessions for the same organism (Sacc.cere._X17308 against Sacc.cere._P20424).
DISPLAY_TAXA <- c("Esch.coli", "Baci.subt", "Meth.jann", "Sulf.solf",
                  "Homo.sapi", "Sacc.cere")

keep_display_taxa <- function(dt)
  dt[sub("^([^.]+\\.[^.]+)\\..*$", "\\1", taxon) %chin% DISPLAY_TAXA]

CLASS_COL <- c(`premature stops` = "#66C2A5", nonsynonymous = "#FC8D62",
               noncoding = "#8DA0CB", synonymous = "#E78AC3",
               `non-targeting` = "grey65")
## Noncoding RNA genes, where they are shown as a class of their own rather than folded
## into noncoding. Figure 2A needs it because ncRNA is the one class with no host gene
## to be stratified by, so it repeats across both essentiality facets and the repetition
## has to be legible as one number rather than two; 2B uses it so the class is not a
## different colour one panel later. Set2's tan, the only slot CLASS_COL leaves free.
NCRNA_COL <- "#E5C494"

## `title = TRUE` keeps a descriptive panel title instead of blanking it. Figure 1 has
## none -- its legend carries the descriptions and the panels are large enough to read
## unaided. Figure 2 is four small panels of four different things, and without a title
## on each the reader has to go to the legend to learn what any of them is about.
theme_fig <- function(base_size = 10, title = FALSE) {
  theme_classic(base_size = base_size) +
    theme(axis.text   = element_text(colour = "black"),
          ## indented past the tag: compose() puts the letter at the very corner of the
          ## panel area, and a hjust = 0 title would start underneath it
          plot.title  = if (title)
                          element_text(size = base_size, colour = "grey15", hjust = 0,
                                       margin = margin(b = 3, l = 8))
                        else element_blank(),
          plot.subtitle = element_blank(),
          legend.background = element_blank(),
          legend.key.height = unit(10, "pt"),
          ## Default gutter for the panel tag. Here rather than in compose()'s `&` block,
          ## because `&` overrides a panel's own theme and so would make it impossible for
          ## a panel to correct its left edge -- which is exactly what the right-hand
          ## column needs, since its three panels' y tick labels are not the same width.
          plot.margin = margin(t = 14, r = 4, b = 4, l = 10, unit = "pt"))
}

## Sequential single hue for the HDR tranches, weakest -> strongest. GREEN, and the
## constraint is where these marks SIT: figS_volcano_scatter is the one panel drawing the
## direction scale and this ramp together, and almost every tranche mark lands on the
## depleted cloud, so the ramp has to separate from red (#CA0020) first and from
## enriched blue (#2166AC) second. Two earlier ramps failed one of those: blue collided
## with `enriched` outright (its "moderate" step was #3182BD against #2166AC), and
## purple read as a shade of the red cloud at the dark end. Green is far from both.
## It starts mid-ramp rather than at the pale end, because a near-white first step
## vanished wherever a marginal variant fell outside the point cloud.
## #66C2A5 (non-essential, ESS_COL) is a near neighbour but reaches no panel that draws
## tranches; if one is ever built, re-check this.
TRANCHE_LV  <- c("marginal", "weak", "moderate", "strong", "top10")
TRANCHE_LB  <- c("marginal", "weak", "moderate", "strong", "top 10%")
TRANCHE_COL <- stats::setNames(
  c("#A1D99B", "#74C476", "#41AB5D", "#238B45", "#00441B"), TRANCHE_LB)

## ── how a variant is named, everywhere ──────────────────────────────────────
## One definition so panels that show the same variants cannot label them differently.
## "GENE D327N", "GENE W33stop", or "GENE noncoding" where no residue changed.
## Stops are named with "*" (user, 2026-10-14), matching the prose.
## A change whose reference and alternate residue are the SAME ("I354I") names no change
## at all -- it is a synonymous call, and writing it out reads as a missense that failed.
## fig1D's aa_label() already drops silent residues, so without this the same variant was
## labelled "COG4 synonymous" in one panel and "COG4 I354I" in another.
fmt_variant <- function(gene, change, consequence) {
  silent <- grepl("^([A-Z])[0-9]+\\1$", change)
  ifelse(is.na(change) | change == "" | silent,
         paste0(gene, " ", gsub("_", " ", consequence)),
         paste0(gene, " ", change))
}

## r and its P, formatted for a panel corner. Pearson throughout, matching the text.
## A P that underflows to 0 is reported as a bound rather than as "0".
## P is reported down to 1e-10 and bounded below that. A p-value quoted as 10^-300 is
## reporting the floating-point floor, not evidence -- at n = 338,643 the cross-screen P
## underflows to exactly 0, and no reader gains anything from the exponent.
P_FLOOR <- 1e-10
rp_label <- function(r, p) {
  if (is.na(p) || p < P_FLOOR) sprintf("italic(r) == %.2f * \",\" ~ italic(P) < 10^-10", r)
  else sprintf("italic(r) == %.2f * \",\" ~ italic(P) == %s", r,
               sub("e([+-]?)0*(\\d+)", " %*% 10^\\1\\2", sprintf("%.1e", p)))
}

## ── proportions on a panel ──────────────────────────────────────────────────
## Figure 2's three rate panels all draw a percentage with an exact binomial interval
## and, where the text makes a contrast, the test on the panel.
##
## This is the one place figures/ COMPUTES ANYTHING, and it is deliberate but not ideal:
## the emitting analysis scripts predate the decision to put intervals and significance
## on the figure, so they write counts without them. The proper fix is for those scripts
## to emit lo/hi and the test beside the counts; until then the alternative is a panel
## with hard-coded numbers, which is worse.

## exact binomial CI on a percentage, added in place as lo/hi
add_binom_ci <- function(dt, dep = "n_dep", tot = "n_total") {
  dt[, `:=`(lo = 100 * binom.test(get(dep), get(tot))$conf.int[1],
            hi = 100 * binom.test(get(dep), get(tot))$conf.int[2]),
     by = seq_len(nrow(dt))]
  dt[]
}

## P as a compact Unicode string. Companion to rp_label(), which is plotmath for a
## parse = TRUE annotation; this one is a plain character vector geom_text accepts, so
## it can be mapped from data. Needs a device that encodes the superscripts -- see the
## png_device note on compose().
.SUP <- c("0"="⁰","1"="¹","2"="²","3"="³","4"="⁴",
          "5"="⁵","6"="⁶","7"="⁷","8"="⁸","9"="⁹","-"="⁻")
psup <- function(p) {
  ## Same floor as rp_label(): report down to P_FLOOR and bound below it. A P quoted as
  ## 10^-300 is reporting the floating-point floor, not evidence -- this one underflowed
  ## to exactly 0 on 226,651 variants -- and no reader gains anything from the exponent.
  if (!is.finite(p) || p < P_FLOOR) return("P < 10\u207B\u00B9\u2070")
  if (p >= 0.01) return(sprintf("P = %.2f", p))
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("P = %.0f × 10%s", m,
          paste0(.SUP[strsplit(as.character(e), "")[[1]]], collapse = ""))
}

## bracket + P over a pair of bars, in data coordinates
sig_bracket <- function(x1, x2, y, label, tick = 0.03, size = 2.2) {
  list(annotate("segment", x = x1, xend = x2, y = y, yend = y,
                linewidth = 0.3, colour = "grey30"),
       annotate("segment", x = x1, xend = x1, y = y, yend = y - tick * y,
                linewidth = 0.3, colour = "grey30"),
       annotate("segment", x = x2, xend = x2, y = y, yend = y - tick * y,
                linewidth = 0.3, colour = "grey30"),
       annotate("text", x = (x1 + x2) / 2, y = y, label = label,
                vjust = -0.45, size = size, colour = "grey25"))
}

## ── axis alignment ──────────────────────────────────────────────────────────
## Panels stacked in a column only line up if their y tick labels occupy the same width,
## because wider tick text pushes the plot region further right. patchwork cannot fix
## this for us here: A and B are wrap_elements() rasters, which are opaque to its gtable
## alignment, so the column's widths are never actually negotiated. Padding the labels to
## a fixed character width is deterministic and survives the data changing.
## TICK_W is the widest label any right-column panel needs ("-0.10" is five characters).
## Pad the TICK TEXT, not the plot margin. A left margin sits BEFORE the axis title, so
## widening it moves the title too and the titles stop lining up even though the panels
## do. Padding the tick labels widens only the space between title and panel.
TICK_W <- 5L
fixed_ticks <- function(digits = 0, width = TICK_W) {
  function(x) formatC(x, width = width, format = "f", digits = digits)
}

## ALIAS is NA for RNA genes; the systematic id is unreadable, so name the few that
## actually appear in a figure.
RNA_NAME <- c(YNCE0024W = "SCR1")

## Name every point "GENE D327N", "GENE W33stop", or "GENE noncoding".
##
## predictCoding returns the residues of an edit spanning TWO codons CONCATENATED
## ("QD" -> "QN") while PROTEINLOC stays a two-element vector, so REFAA/VARAA must be
## paired against PROTEINLOC by CHARACTER. Collapsing with ";" and testing
## REFAA %chin% LETTERS is FALSE for a two-character string, so every two-codon variant
## silently fell through to its consequence class -- IPL1_2 read "IPL1 nonsynonymous"
## when it is D327N. Single-codon multi-base edits (IPL1 W33stop) were unaffected, which
## is why the bug was not obvious.
##
## Silent co-edits are dropped: a residue whose REFAA equals its VARAA is not named, so
## IPL1_2 is "IPL1 D327N", not "IPL1 Q326Q+D327N". Stops are named "*", matching the prose.
.aa_label <- function(ra, pl, va, gene, cons) {
  r <- strsplit(ra, "")[[1]]; v <- strsplit(va, "")[[1]]; pl <- unlist(pl)
  n <- min(length(r), length(v), length(pl))
  k <- if (n) r[seq_len(n)] != v[seq_len(n)] else logical(0)
  if (!any(k)) return(paste0(gene, " ", gsub("_", " ", cons)))
  paste0(gene, " ", paste(paste0(r[seq_len(n)][k], pl[seq_len(n)][k], v[seq_len(n)][k]),
                          collapse = "+"))
}
.cat_aa <- function(x) vapply(x, function(z) paste0(unlist(z), collapse = ""), character(1))

## Attach `aa` to a cbe_df-shaped table. Shared so the volcano and the plate-reader panel
## name the same variant identically -- the panel table's own aa_change column is the raw
## concatenated form ("QD326;327QN" for IPL1_2), which is not what either panel should show.
add_variant_label <- function(d) {
  d <- copy(d)
  d[, .gene := fifelse(is.na(ALIAS) | ALIAS %chin% c("", "NA"),
                       as.character(model_gene_id), as.character(ALIAS))]
  d[.gene %chin% names(RNA_NAME), .gene := RNA_NAME[.gene]]
  d[, aa := mapply(.aa_label, .cat_aa(REFAA), PROTEINLOC, .cat_aa(VARAA), .gene,
                   as.character(CONSEQUENCE), USE.NAMES = FALSE)]
  d[, .gene := NULL][]
}

## Number labels that are not unique, in genomic order: "SCR1 noncoding 1", "... 2".
## A variant with no residue change is named by gene and class alone, so two guides in
## the same ncRNA collide. Shared, because EVERY panel that names variants needs it --
## it lived inside the volcano panel and the plate-reader panel consequently printed
## "SCR1 noncoding" twice. Only collisions are numbered; everything else is untouched.
dedupe_labels <- function(dt, col = "aa", pos = "gUID") {
  dt   <- copy(dt)
  lab  <- dt[[col]]
  ## genomic coordinate out of the gUID (chr_pos_spacer_strand), for a stable order
  coord <- suppressWarnings(as.integer(sub("^[^_]+_([0-9]+)_.*$", "\\1", dt[[pos]])))
  for (L in unique(lab[duplicated(lab)])) {
    k <- which(lab == L)
    lab[k] <- paste0(L, " ", rank(coord[k], ties.method = "first"))
  }
  data.table::set(dt, j = col, value = lab)
  dt[]
}

## scR1's two reconstructed variants both come back from add_variant_label() as
## "SCR1 noncoding", because the consequence is all the screen annotation knows about a
## noncoding edit. dedupe_labels() can then only separate them as "1" and "2", which
## names nothing a reader can carry to Figure 2 -- and a panel that skips the dedupe
## prints the same string twice. Figure 2 names them by the substitutions they install,
## and fig2D_scr1_map.R owns that naming, so this reuses it rather than restating it.
##
## Gene prefix added here, not there: Figure 2 is scR1 throughout and would only repeat
## itself, whereas these panels show the two variants among fifteen other loci.
scr1_display_names <- function() {
  if (!exists("scr1_variant_names", mode = "function"))
    source(lib("scr1"))
  n <- scr1_variant_names()
  stats::setNames(paste("SCR1", n$name), n$strain)
}

## Apply those names to a table keyed on the panel's culture label ("SCR_1", "SCR_2").
## Call BEFORE dedupe_labels(): once these two are distinct there is no collision left
## to number, which is the point.
name_scr1 <- function(dt, col = "aa", key = "label") {
  sn <- scr1_display_names()
  k  <- dt[[key]] %in% names(sn)
  if (any(k)) data.table::set(dt, i = which(k), j = col,
                              value = unname(sn[dt[[key]][k]]))
  dt[]
}

## ── reading results tables ──────────────────────────────────────────────────
## A bare fread() on a table that has not been written yet says only that the file is
## missing, which leaves the reader to grep for whatever produces it. Every panel in this
## tree reads a table some analysis script had to write first, so a missing one should
## name the command that makes it.
ms_read <- function(path, made_by) {
  if (!file.exists(path))
    stop(sprintf("missing results table:\n  %s\nrun this first:\n  source(\"%s\")",
                 path, made_by), call. = FALSE)
  fread(path)
}

## ── shared inputs ───────────────────────────────────────────────────────────
## Memoised: sourcing a panel file again in the same session must not re-read 338k rows.
.screen_cache <- new.env(parent = emptyenv())
load_screen <- function(force = FALSE) {
  if (force || is.null(.screen_cache$d)) {
    .screen_cache$d <- data.table::copy(cbe_df)
    message("[figures] loaded cbe_df: ", format(nrow(.screen_cache$d), big.mark = ","),
            " rows")
  }
  .screen_cache$d
}

## ── panels that are artwork, not plots ──────────────────────────────────────
## BioRender schematics live with their figure under figures/art/, not in figures_final/
## where they were previously mixed in with finished figures.
## A real ggplot with the image drawn inside it, NOT wrap_elements(). wrap_elements()
## ignores plot.margin, so the raster fills its entire slot and the panel tag set in
## compose() lands on the artwork -- the A tag sat on "Library of custom oligos" and the
## B tag on "Base Editor Off". A theme_void() ggplot honours the margin like every other
## panel, so the tag gets its gutter and the artwork keeps its aspect.
art <- function(rel) {
  f <- file.path(FIG_ROOT, "art", rel)
  if (!file.exists(f)) stop("missing artwork: ", f)
  g <- grid::rasterGrob(png::readPNG(f), interpolate = TRUE)
  ggplot() + annotation_custom(g) + theme_void()
}

## A panel that has no producing script yet, carried in as its existing PNG so the figure
## still builds. Prints a warning every time on purpose: this is a gap, not a design.
art_placeholder <- function(path, why) {
  if (!file.exists(path)) stop("missing placeholder panel: ", path)
  warning("[figures] ", basename(path), " is a raster placeholder: ", why, call. = FALSE)
  g <- grid::rasterGrob(png::readPNG(path), interpolate = TRUE)
  ggplot() + annotation_custom(g) + theme_void()
}

## ── composition ─────────────────────────────────────────────────────────────
## `heights` is explicit rather than derived from each panel's aspect: a ggplot has no
## native aspect until it is drawn, and guessing one is how panels end up stretched.
## Being explicit also means the layout is editable in one visible place.
## `widths` is optional: by default the column split is whatever the layout string
## implies by letter count, which is fine when the split is a round fraction and awkward
## when it is not. Pass a vector one entry per COLUMN to set it explicitly.
## `png_device`: pass ragg::agg_png for any figure whose panels carry Unicode
## superscripts (psup()) or prime glyphs -- under the default device those silently drop
## through mbcsToSbcs.
## PNG ONLY. This tree wrote a .pdf beside every .png until 2026-09-28. The manuscript
## embeds the PNGs, nothing read the PDFs, and two formats of the same figure is two
## things to keep in step -- a stale PDF beside a fresh PNG looks like a deliverable.
## Re-render a vector copy from the figure script when a journal asks for one.
## `tag_size`: 16 pt suits a 12 in figure; a 7.2 in one needs it smaller.
## `panel_names`: named character vector, tag letter -> file stem, e.g.
##   c(A = "fig2A_noncoding_rates", ...). Supply it and each panel is also written on its
## own to figures_final/<out>_panels/; omit it and only the composed figure is written.
## `align = FALSE` STOPS PATCHWORK EQUALISING THE AXIS GUTTERS.
## By default patchwork merges every panel into one gtable and gives the corresponding
## non-panel columns -- y title, axis text -- the SAME width across all panels that share
## grid columns. That is what makes stacked panels share an axis line, and it is usually
## what you want. It also means the widest y-axis text in a column silently sizes every
## panel under it: in Figure 3, A's category names ("promoter 100-250 bp") were setting a
## 390 px gutter for C, E and F as well, and shortening A's labels moved all three by
## 233 px. Measured, not assumed -- the same figure rendered twice with long and short
## labels put C's axis at 449 px and 216 px.
##
## wrap_elements() hands patchwork an opaque grob instead of a ggplot, so it lays the cell
## out and leaves the contents alone. Each panel then sizes its own gutter and fills its
## own cell, and panels stop being coupled to their neighbours' label lengths. The cost is
## the thing the default buys: panels in a column no longer share an axis line, so if two
## panels are meant to be read against one shared axis they must stay aligned.
## `legend`: NULL leaves every panel's own legend where it is, which is what every
## figure in this tree did before this argument existed and is still the default. A
## position string ("bottom", "right", ...) instead COLLECTS the guides -- identical
## legends across panels are merged into one and placed once for the whole figure. Use
## it when the panels share a scale, as fig. S15's three do: three copies of
## essential/non-essential is noise, and a legend hanging under the leftmost panel only
## makes that panel look shorter than its neighbours.
## Collection needs real ggplots in the layout, so it is incompatible with align = FALSE
## (wrap_elements hands patchwork an opaque grob and the guides are inside it).
compose <- function(panels, layout, heights, out, width = 7.2, dpi = 300,
                    widths = NULL, tag_size = 16, png_device = NULL,
                    panel_names = NULL, align = TRUE, legend = NULL) {
  stopifnot(is.null(legend) || align)
  rows <- strsplit(trimws(layout), "\n")[[1]]
  stopifnot(length(heights) == length(rows))
  if (!is.null(widths)) stopifnot(length(widths) == nchar(trimws(rows[1])))
  ## Tags GO in the margin, not on the panel. plot.tag.position = c(0, 1) placed the
  ## letter at the corner of the panel's own area, which is exactly where a rotated
  ## y-axis title starts -- so every panel with one had its tag printed over it, and the
  ## overlap moved around with every change of row height because the title's extent
  ## depends on the panel's height. plot.tag.location = "margin" (ggplot2 >= 3.5) puts
  ## the letter outside the plotting region altogether, which is geometry-independent;
  ## the left and top margins below reserve the room for it. Panels that set their own
  ## plot.margin have it widened here rather than replaced, so their internal spacing
  ## survives.
  pad <- function(p) {
    if (!inherits(p, "ggplot")) return(p)
    m <- tryCatch(p$theme$plot.margin, error = function(e) NULL)
    if (is.null(m)) m <- ggplot2::margin(2, 2, 2, 2)
    p + theme(plot.margin = ggplot2::margin(
      t = max(as.numeric(m[1]), 10), r = as.numeric(m[2]),
      b = as.numeric(m[3]), l = max(as.numeric(m[4]), 14), unit = "pt"))
  }
  panels <- lapply(panels, pad)
  ## tags are applied to the wrapped element, so they survive; the panel keeps its own
  ## theme because wrap_elements does not touch the plot it holds
  laid <- if (align) panels else lapply(panels, function(p)
    if (inherits(p, "ggplot")) patchwork::wrap_elements(full = p) else p)

  fig <- patchwork::wrap_plots(laid, design = layout, heights = heights,
                               widths = widths)
  if (!is.null(legend)) fig <- fig + patchwork::plot_layout(guides = "collect")
  fig <- fig + patchwork::plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = tag_size, hjust = 0, vjust = 1),
          plot.tag.position = "topleft", plot.tag.location = "margin")
  ## after the tag theme, so the position is not overwritten by it
  if (!is.null(legend)) fig <- fig & theme(legend.position = legend)
  h <- width * sum(heights)
  png_path <- file.path(FIG_OUT, paste0(out, ".png"))
  dir.create(dirname(png_path), recursive = TRUE, showWarnings = FALSE)
  png_args <- list(png_path, fig, width = width,
                   height = h, dpi = dpi, bg = "white", limitsize = FALSE)
  if (!is.null(png_device)) png_args$device <- png_device
  do.call(ggsave, png_args)
  ## ── per-panel PNGs, at the size each panel occupies in the composed figure ──
  ## figures_final/<out>_panels/ is where this tree keeps them. Written here rather than
  ## by each figure script so every figure gets them, and AT THE COMPOSED SIZE, because a
  ## panel judged at some other size is judged on the wrong figure -- the same argument
  ## show_fig() makes. A panel's width is the fraction of columns it spans; its height is
  ## its row's fraction. Panels that are not ggplots (rasters) are skipped.
  if (!is.null(panel_names)) {
    grid <- do.call(rbind, strsplit(rows, ""))
    pdir <- file.path(FIG_OUT, paste0(out, "_panels"))
    dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
    wfrac <- if (is.null(widths)) rep(1 / ncol(grid), ncol(grid)) else widths
    for (tag in names(panels)) {
      cells <- which(grid == tag, arr.ind = TRUE)
      if (!nrow(cells)) next
      pw <- width * sum(wfrac[sort(unique(cells[, "col"]))])
      ph <- h * sum(heights[sort(unique(cells[, "row"]))]) / sum(heights)
      f  <- file.path(pdir, paste0(panel_names[[tag]], ".png"))
      ok <- tryCatch({
        args <- list(f, panels[[tag]], width = pw, height = ph, dpi = dpi, bg = "white",
                     limitsize = FALSE)
        if (!is.null(png_device)) args$device <- png_device
        do.call(ggsave, args); TRUE
      }, error = function(e) FALSE)
      if (!ok) message(sprintf("[figures]   panel %s not written (not a ggplot?)", tag))
    }
    message(sprintf("[figures] %s panels -> %s", out, pdir))
  }

  message(sprintf("[figures] %s  %.1f x %.1f in  (%s)", out, width, h,
                  paste(names(panels), collapse = " ")))
  ## carry the size on the object so show_fig() can reproduce it interactively
  attr(fig, "fig_size") <- c(width = width, height = h)
  invisible(fig)
}

## Draw a composed figure in a new R device AT ITS REAL SIZE.
##
## Printing a patchwork straight to the default device gives a different figure from the
## saved one: panel text is at absolute point sizes, so the same plot in a 7 x 7 window
## has type half again as large relative to the panels as the 9 x 7.8 in file does.
## Anything judged in that window about label collisions or legend placement is judged on
## the wrong figure.
##
##   source("figures/figure2.R")
##   show_fig(figure2)            # a device at the figure's real size
##   show_fig(fig2D_scr1_map())   # or any single panel, at a size you pass
##
## `scale` shrinks the device when the figure is taller than the screen; the ASPECT and
## the type-to-panel ratio are preserved, which is what makes the preview trustworthy.
## x11() EXPLICITLY, not dev.new(). With no screen device available dev.new() falls back
## to the default device, which is pdf -- so it silently writes Rplots.pdf into the
## working directory and opens no window at all.
show_fig <- function(p, scale = 1, width = NULL, height = NULL) {
  sz <- attr(p, "fig_size")
  if (is.null(width))  width  <- if (!is.null(sz)) unname(sz["width"])  else 7.2
  if (is.null(height)) height <- if (!is.null(sz)) unname(sz["height"]) else 5.0
  if (!capabilities("X11"))
    stop("this R has no X11 device; run the figure script and open the PNG instead")
  x11(width = width * scale, height = height * scale)
  print(p)
  invisible(p)
}

## Shared definitions: gene sets, palettes, the protein-track machinery, scR1 constants.
## Separate from panel() because these are libraries, not panels -- several were being
## sourced by figures that wanted one helper out of a few hundred lines of drawing code.
lib <- function(name) {
  f <- file.path(FIG_ROOT, "_lib", paste0(sub("[.]R$", "", basename(name)), ".R"))
  if (!file.exists(f)) stop("[lib] no such shared file: ", name, call. = FALSE)
  f
}
