## Figure 5A -- where STE5, STE7 and STE11 sit in the pheromone cascade.
##
## A RASTER, not a ggplot. The artwork is figures/art/figure5/A_mating_cascade.png, drawn
## outside this repo ("Fig 5A Pathway-selection", 2026-10-07).
##
## It carries numbers for three genes only, and that is what makes this version workable.
## Earlier drafts printed a count and a predicted-direction symbol on every node, so the
## image restated the whole results table in a form that could not update with it: the
## tables moved three times on the day it was first dropped in, and twice the figure built
## cleanly while saying something they no longer said. Now only STE5, STE11 and STE7 carry
## counts, they are the three genes panels B, C and D resolve, and those three counts are
## checked against the live table on every build. Everything else is context.
##
## The guard stops rather than warns: a figure whose numbers disagree with its own results
## table should not render at all.
##
## The context nodes are drawn generically (receptor, G protein, Fus3/Kss1, Far1, Cln3,
## Ste12) so the cascade reads as a cascade without implying a measurement. That is also
## why the pathway-wide counts are not here: they belong to the text, which reports them
## over all 20 genes, not to a schematic that draws 9.
##
## Reads:  results/09_gof_biology/02_mating_pathway_comprehensive/mating_gene_level.csv
## Returns: a ggplot (theme_void with the raster drawn inside). Writes nothing.

## The genes drawn with a split fill and a count, read off the image as
## (enriched / depleted). The split fill asserts both directions are non-zero; the numbers
## assert the exact counts. Both are checked.
.MC_ART_SPLIT <- data.table::data.table(
  ALIAS      = c("STE5", "STE11", "STE7"),
  n_enriched = c(     2,       3,      3),
  n_depleted = c(     1,       2,      3))

## Trim the blank margin off the artwork before drawing it. The panel is width-limited,
## so any blank border the export carries is drawn at that width along with the diagram
## and the diagram itself comes out smaller. Cropping to the ink makes it bigger on the
## page without rescaling anything, and it sets the aspect the figure script fits to.
.mc_trim <- function(img, tol = 0.985) {
  if (length(dim(img)) != 3) return(img)
  flat <- if (dim(img)[3] == 4) {
    a <- img[, , 4]
    array(c(img[, , 1] * a + (1 - a), img[, , 2] * a + (1 - a),
            img[, , 3] * a + (1 - a)), dim = c(dim(img)[1:2], 3))
  } else img
  ink <- apply(flat, c(1, 2), function(z) any(z < tol))
  rows <- which(apply(ink, 1, any)); cols <- which(apply(ink, 2, any))
  if (!length(rows) || !length(cols)) return(img)
  img[min(rows):max(rows), min(cols):max(cols), , drop = FALSE]
}

fig5A_mating_cascade_art <- function(slot_aspect = NULL) {
  g <- ms_read(file.path(GOF_RES, "02_mating_pathway_comprehensive",
                         "mating_gene_level.csv"),
               GOF_MK("02_mating_pathway_comprehensive"))
  live <- data.table::as.data.table(g)

  miss <- setdiff(.MC_ART_SPLIT$ALIAS, live$ALIAS)
  if (length(miss))
    stop("[fig5A] drawn with a count but absent from mating_gene_level.csv: ",
         paste(miss, collapse = ", "), call. = FALSE)
  cmp <- merge(.MC_ART_SPLIT, live[, .(ALIAS, n_enriched, n_depleted)],
               by = "ALIAS", suffixes = c("_art", "_now"))
  bad <- cmp[n_enriched_art != n_enriched_now | n_depleted_art != n_depleted_now]
  if (nrow(bad))
    stop("[fig5A] the counts drawn on the artwork no longer match ",
         "mating_gene_level.csv:\n",
         paste0("  ", bad$ALIAS, ": artwork ", bad$n_enriched_art, "/",
                bad$n_depleted_art, ", table ", bad$n_enriched_now, "/",
                bad$n_depleted_now, " (enriched/depleted)", collapse = "\n"),
         "\n  redraw figures/art/figure5/A_mating_cascade.png and retype the counts",
         call. = FALSE)
  ## the split fill says both directions are non-zero, which the counts above would not
  ## catch on their own if a gene went to 0 on one side and the artwork were retyped
  flat <- cmp[n_enriched_now == 0 | n_depleted_now == 0]
  if (nrow(flat))
    stop("[fig5A] drawn with a split fill but no longer scored in both directions: ",
         paste(flat$ALIAS, collapse = ", "), call. = FALSE)

  ## NOT art(). That helper draws the raster at unit(1, "npc") in both directions, so the
  ## image stretches to whatever slot it is given and the figure script has to set the row
  ## height to the image's exact aspect or the diagram comes out distorted. Here A spans
  ## the three track rows, and those rows are sized by what the TRACKS need; tying them to
  ## the artwork's aspect instead is what squashed the tracks to 0.9 in. coord_fixed holds
  ## the aspect and centres the image in whatever it is given, so the two are independent.
  f <- file.path(FIG_ROOT, "art", "figure5", "A_mating_cascade.png")
  if (!file.exists(f)) stop("missing artwork: ", f, call. = FALSE)
  img <- .mc_trim(png::readPNG(f))
  ih <- dim(img)[1]; iw <- dim(img)[2]

  ## TOP-ALIGNED, not centred. A spans the three track rows, so its cell is taller than
  ## the artwork: 5.1 in of cell against about 4.0 in of diagram. coord_fixed centres what
  ## it draws, which split that 1.1 in evenly and left a visible gap between the panel tag
  ## and the top of the diagram -- the tag is placed at the top of the CELL, not of the
  ## artwork. Extending the y range downwards instead parks the whole difference below the
  ## diagram, so the tag sits against it.
  ##
  ## `slot_aspect` is the cell's height/width, which only the figure script knows
  ## (sum(heights) / widths[1]). Left NULL the panel just draws the image, so the function
  ## is still usable on its own.
  ylo <- 0
  if (!is.null(slot_aspect) && is.finite(slot_aspect) && slot_aspect > ih / iw)
    ylo <- ih - iw * slot_aspect

  ggplot() +
    annotation_custom(grid::rasterGrob(img, interpolate = TRUE),
                      xmin = 0, xmax = iw, ymin = 0, ymax = ih) +
    coord_fixed(ratio = 1, xlim = c(0, iw), ylim = c(ylo, ih), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(t = 2, r = 2, b = 2, l = 2))
}
