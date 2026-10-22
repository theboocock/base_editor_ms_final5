## Figure 3F — the Srp54p-helix 8 interface, drawn from the 2V3C coordinates.
##
## STRUCTURE: PDB 2V3C, Hainzl, Huang & Sauer-Eriksson (2007) PNAS 104:14911-14916 --
## cite as @hainzl_2007. The Srp54-Srp19-7S.S RNA core of M. jannaschii at 2.5 A.
##
## TWO VIEWS, AND THAT IS THE POINT. A reader has two questions -- where on the particle
## is this, and what does the contact look like -- and no single zoom answers both. The
## close-up fills the panel; the whole particle sits inset in its empty corner. Both come
## from one render script and one orientation, so the inset is literally the same view
## pulled back, not a second figure.
##
## THIS PANEL IS A RAY-TRACED RENDER, NOT A PLOT. It was a projected Ca/P backbone trace
## drawn in ggplot, because no molecular renderer was installed and the alternative was a
## hand-made image pasted in, which would have broken the rule that every panel here
## rebuilds from its script. PyMOL is now installed (conda env `pymol`) and the render is
## itself a script -- 08_noncoding/08_render_interface.py -- so the rule holds and the
## panel is drawn by the tool the job needs. Every geometry, orientation and colour
## decision lives in that file; this one places the results and labels them.
##
## WHY LABELS HERE AND NOT IN PYMOL: set in the figure's own type at the figure's own
## sizes, which is the only way they match the other five panels. PyMOL's would not.
##
## THE BOXES ARE MEASURED, not guessed. Each render's alpha bounding box comes from
##   convert <file> -alpha extract -threshold 1% -format "%@" info:
## and is recorded below as fractions of its own frame. place_raster() then solves for the
## rect that puts the CONTENT where this panel wants it, so whatever margin a render
## happens to carry falls outside the panel and is clipped. RE-RUNNING THE PYTHON WITH A
## DIFFERENT VIEW OR ZOOM MOVES THESE BOXES -- re-measure them.
##
## WHAT IT SHOWS, for the legend: the two bases chrV:442327_GG/AA edits (red) sit at the
## join between the RNA and Srp54p, not elsewhere on the molecule. The five Srp54p
## residues within 4 A of them are drawn as sticks; which residues those are, and how
## conserved, is E's job. The 4 A contacts themselves are not drawn -- at this size a 4 A
## dash is under a point and reads as noise. That is a division of labour between D/E and
## F, not an omission.
##
## Reads:  results/08_noncoding/08_render_interface/interface_{zoom,overview}.png
## Returns: a ggplot. Writes nothing.

STRUCT_DIR     <- function() ms_results("08_noncoding", "08_render_interface")
STRUCT_MADE_BY <- paste("conda run -n pymol pymol -cq",
                        "analysis/08_noncoding/08_render_interface.py")

## THE FIGURE'S PALETTE RULE (see figure2.R): the scR1 block uses structural context
## colours that carry no other meaning in the figure, plus SCR_1 red on the thing being
## pointed at. These three are checked against SCR1_VAR_COL (#B2182B, #542788) and
## CLASS_COL -- none of which they come near -- and they are the same three the python
## sets, which is the only place they are actually applied.
STRUCT_COL <- c(rna = "#2F4B5C", srp54 = "#C08552", srp19 = "#A9B4BC",
                ## the five Srp54p residues within 4 A of the edited bases. Drawn in
                ## Srp54p's own tan they were sticks on a tan cartoon and vanished; gold
                ## separates at panel size and collides with nothing else in the figure.
                grip = "#E8B41F")

## alpha bounding boxes as fractions of each render's own frame, y measured bottom-up
##   zoom      2250x1700+0+0   in 2250x1700 (the close-up fills its frame)
##   overview  1200x908 +0+89  in 1200x1000
BOX_ZOOM <- c(xmin = 0.000, xmax = 1.000, ymin = 0.000, ymax = 1.000)
BOX_OVER <- c(xmin = 0.000, xmax = 1.000, ymin = 0.003, ymax = 0.911)

## Where each view goes, in panel coordinates. The close-up sits on the floor of the
## panel and leaves a strip at the top for the key; the inset sits in the close-up's empty
## upper-left corner, which is empty in this orientation and in no other.
ZOOM_AT  <- c(x0 = 0.000, y0 = 0.000)      # width fixed at 1; height follows the aspect
## y0 LOWERED 0.600 -> 0.585 when the key went to two lines at 8 pt. The key's white strip
## now reaches down to 0.915 and the inset's own ground topped out at 0.903; 0.015 of
## clearance is not enough to read as two objects. Measured, not nudged.
OVER_AT  <- c(x0 = 0.015, y0 = 0.585, w = 0.275)

## Solve for the raster rect that lands a render's CONTENT on [x0,x1] x [y0,y1].
## annotation_raster stretches to the rect it is given, so the two scales are computed
## once and used for both axes -- pass different ones and the molecule is squashed.
place_raster <- function(box, x0, x1, y0, y1) {
  sx <- (x1 - x0) / (box[["xmax"]] - box[["xmin"]])
  sy <- (y1 - y0) / (box[["ymax"]] - box[["ymin"]])
  c(xmin = x0 - box[["xmin"]] * sx, xmax = x0 + (1 - box[["xmin"]]) * sx,
    ymin = y0 - box[["ymin"]] * sy, ymax = y0 + (1 - box[["ymin"]]) * sy)
}

figS_srp54_structure <- function(panel_w = 4.5, panel_h = 3.4) {
  d  <- STRUCT_DIR()
  fz <- file.path(d, "interface_zoom.png"); fo <- file.path(d, "interface_overview.png")
  for (f in c(fz, fo))
    if (!file.exists(f))
      stop(sprintf("missing render:\n  %s\nrun this first:\n  %s", f, STRUCT_MADE_BY),
           call. = FALSE)
  zi <- png::readPNG(fz); oi <- png::readPNG(fo)
  ## THE RESIDUE LABELS COME FROM THE RENDER, not from a person looking at it. The python
  ## projects each residue through the same view it renders and writes a screen fraction,
  ## so changing the view or the zoom moves the labels with the molecule. Drawn here
  ## rather than in PyMOL because PyMOL's labels collide with each other and are set in a
  ## font that matches nothing else in the figure.
  lp <- ms_read(file.path(d, "label_positions.csv"), STRUCT_MADE_BY)
  ## the two edited bases are labelled too, in SCR_1 red so they read as the same thing
  ## the key and panels C-F call G341A/G342A; the five Srp54p residues stay gold-anchored
  ## and near-black. Both sets use the same measured anchors.
  lp[, dot_col := fifelse(kind == "base", SCR1_VAR_COL[["SCR_1"]],
                          STRUCT_COL[["grip"]])]

  ## content aspect of each render, from its measured box and its pixel dimensions
  asp <- function(img, box) (dim(img)[2] * (box[["xmax"]] - box[["xmin"]])) /
                            (dim(img)[1] * (box[["ymax"]] - box[["ymin"]]))

  ## close-up: full panel width, height whatever keeps it square-on
  zh <- (1 / asp(zi, BOX_ZOOM)) * panel_w / panel_h
  rz <- place_raster(BOX_ZOOM, ZOOM_AT[["x0"]], 1,
                     ZOOM_AT[["y0"]], ZOOM_AT[["y0"]] + zh)
  ## inset: fixed width, height likewise
  oh <- (OVER_AT[["w"]] / asp(oi, BOX_OVER)) * panel_w / panel_h
  ro <- place_raster(BOX_OVER, OVER_AT[["x0"]], OVER_AT[["x0"]] + OVER_AT[["w"]],
                     OVER_AT[["y0"]], OVER_AT[["y0"]] + oh)

  ## PUSH EACH LABEL RADIALLY OUT OF THE SITE. Left to settle on its own, ggrepel parks a
  ## label wherever it finds room, which for the residues in the middle of the cluster is
  ## directly on top of the residue they name -- G415's label was covering G415. Nudging
  ## along the vector from the anchors' own centroid sends every label outward, away from
  ## the structure the panel is about, whatever the view happens to be.
  ## 0.14 is enough to clear the residue. At 0.30 the labels crossed half the panel,
  ## their leaders tangled, and one landed on the inset's caption.
  ## THE CENTROID IS THE FIVE RESIDUES', NOT ALL SEVEN ANCHORS'. Adding the two base
  ## labels moved the centroid, which changed the outward direction for every residue
  ## label and rearranged placements that were already settled. Anchoring it to the
  ## residues keeps adding or removing a base label from disturbing them.
  cx <- lp[kind == "residue", mean(fx)]; cy <- lp[kind == "residue", mean(fy)]
  th <- atan2(lp$fy - cy, lp$fx - cx)
  lp[, `:=`(nx = 0.14 * cos(th), ny = 0.14 * sin(th))]

  ## NO INSET-AVOIDANCE STEP. One was added to stop K414's label reaching the inset and
  ## it disturbed placements that were already right; the radial nudge plus ggrepel's own
  ## repulsion settles all seven acceptably on its own.

  ## THE KEY IS ONE HORIZONTAL LINE in the strip the close-up leaves at the top. It was a
  ## stack of four in the corner, which is where the inset now goes; a single line fits
  ## the strip and reads as a key rather than as a caption. No leader to the red spheres:
  ## red appears nowhere else in the panel and there are exactly two red spheres, so
  ## naming the colour points as precisely as an arrow did and costs no ink over the
  ## structure. Srp19p's and the contact label take their hues darkened -- one cartoon is
  ## at 72% transparency and the other surface at 72%, and a label at that apparent
  ## lightness is unreadable at 2 pt.
  ## TWO LINES, BECAUSE ONE WILL NOT HOLD IT AT 8 PT. Measured on the 9 in render: the
  ## five entries on one line occupied 3.73 in of a 4.21 in plotting region at 5.69 pt --
  ## 89% full. At the floor the same five need 5.25 in, which does not fit at this panel's
  ## width or at any width this layout can give it. Three entries then two, each line
  ## ending near 0.5, which also leaves the right half clear for "PDB 2V3C".
  ## x is measured against the rendered panel, as before: these are not round numbers and
  ## they do not survive a change of size. Re-measure if the key text changes.
  key <- data.frame(
    x   = c(0.000, 0.295, 0.430,   0.000, 0.225),
    y   = c(1.000, 1.000, 1.000,   0.955, 0.955),
    lab = c("7S.S RNA (SCR1)", "Srp54p", "Srp19p",
            "G341A/G342A", "Srp54p contact residues"),
    col = c(STRUCT_COL[["rna"]], STRUCT_COL[["srp54"]], "#6E7A83",
            SCR1_VAR_COL[["SCR_1"]], "#B8890B"),
    stringsAsFactors = FALSE)

  ggplot() +
    annotation_raster(zi, xmin = rz[["xmin"]], xmax = rz[["xmax"]],
                      ymin = rz[["ymin"]], ymax = rz[["ymax"]], interpolate = TRUE) +
    ## THE INSET SITS ON ITS OWN WHITE GROUND, not on the close-up. Drawn transparent it
    ## let the close-up's cartoon show through behind the particle, which made a second
    ## view read as an overlay. The fill goes down before the raster; the hairline keeps
    ## it a separate object.
    annotate("rect", xmin = OVER_AT[["x0"]] - 0.012, xmax = OVER_AT[["x0"]] + OVER_AT[["w"]] + 0.012,
             ## the ground extends below the raster to hold the caption, so that sits on
             ## white too rather than on whatever cartoon is behind it
             ymin = OVER_AT[["y0"]] - 0.090, ymax = OVER_AT[["y0"]] + oh + 0.028,
             fill = "white", colour = "grey55", linewidth = 0.25) +
    annotation_raster(oi, xmin = ro[["xmin"]], xmax = ro[["xmax"]],
                      ymin = ro[["ymin"]], ymax = ro[["ymax"]], interpolate = TRUE) +
    annotate("text", x = OVER_AT[["x0"]] + OVER_AT[["w"]] / 2, y = OVER_AT[["y0"]] - 0.044,
             hjust = 0.5, vjust = 1, size = 2.81, colour = "grey40",
             label = "whole particle") +
    ## repelled, with a white halo: five residues in a diagonal cluster cannot be labelled
    ## in place, and italic text at this size disappears into the cartoon without one.
    ## LEGIBILITY OVER SUBTLETY. These were 1.9 pt in mid gold with a thin halo, sitting
    ## on a tan cartoon -- gold on tan is a hue difference, and hue is the first thing to
    ## go at this size. Bigger, near-black, and with a halo thick enough to carve the text
    ## out of whatever is behind it. The gold now lives only in the spheres and the leader,
    ## which is where it has something to point at.
    ## AN ANCHOR DOT AT EACH RESIDUE. Without it the leader line stops in mid air beside
    ## the residue and the reader has to guess which of five gold sticks it means -- the
    ## labels were pointing at a projected atom position that nothing on the panel marked.
    ## The dot sits exactly where the projection puts the residue, so the leader visibly
    ## terminates on it.
    geom_point(data = lp, aes(fx, fy, fill = dot_col), size = 0.9, shape = 21,
               stroke = 0.3, colour = "grey15", show.legend = FALSE) +
    scale_fill_identity() +
    ## TWO REPEL LAYERS, one per kind, because ggrepel takes segment.colour only as a
    ## parameter and not as a mapping -- and the leader has to carry a colour. A neutral
    ## grey leader is the same lightness trap as everywhere else here: grey25 against the
    ## RNA backbone (#2F4B5C) vanished, and K414's leader crosses exactly that. Gold for a
    ## residue, SCR_1 red for a base; both read against navy and against tan.
    ggrepel::geom_text_repel(data = lp[kind == "residue"],
                             aes(fx, fy, label = label), size = 2.81,
                             fontface = "bold", colour = "grey10",
                             bg.color = "white", bg.r = 0.32,
                             nudge_x = lp[kind == "residue", nx],
                             nudge_y = lp[kind == "residue", ny],
                             seed = 1, box.padding = 0.45, point.padding = 0.45,
                             force = 2.5, force_pull = 0.5,
                             min.segment.length = 0, max.overlaps = Inf,
                             segment.size = 0.4, segment.colour = "#8A6608") +
    ggrepel::geom_text_repel(data = lp[kind == "base"],
                             aes(fx, fy, label = label), size = 2.81,
                             fontface = "bold", colour = SCR1_VAR_COL[["SCR_1"]],
                             bg.color = "white", bg.r = 0.32,
                             nudge_x = lp[kind == "base", nx],
                             nudge_y = lp[kind == "base", ny],
                             seed = 1, box.padding = 0.45, point.padding = 0.45,
                             force = 2.5, force_pull = 0.5,
                             min.segment.length = 0, max.overlaps = Inf,
                             segment.size = 0.4,
                             segment.colour = SCR1_VAR_COL[["SCR_1"]]) +
    ## A STRIP BEHIND THE KEY. At 18 A the close-up fills its frame edge to edge, so
    ## there is no empty band left to set the key in and it was being read against tan
    ## cartoon -- the red entry in particular. Leaving a real band would mean either
    ## distorting the raster or white space down the sides, because the render is already
    ## exactly the panel's aspect; a translucent strip costs a sliver of one loop instead.
    annotate("rect", xmin = 0, xmax = 1, ymin = 0.915, ymax = 1,
             fill = "white", alpha = 0.84) +
    ## FLUSH WITH THE TAG. At y = 0.975 with vjust 0.5 the key's cap height sat below the
    ## tag's and the panel read as starting late. Anchored to the very top of the panel
    ## region with vjust = 1, the two line up.
    geom_text(data = key, aes(x, y, label = lab, colour = col),
              hjust = 0, vjust = 1, size = 2.81, fontface = "bold",
              show.legend = FALSE) +
    scale_colour_identity() +
    annotate("text", x = 1, y = 1, hjust = 1, vjust = 1, size = 2.81,
             colour = "grey45", label = "PDB 2V3C") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    ## NO EXTRA BOTTOM MARGIN. It looks as though this panel overshoots the alignment
    ## beside it -- the alignment's letters stop well above the structure -- but the
    ## alignment's x-axis TITLE runs down to within 4 px of the structure's last row.
    ## They already end level; adding margin here lifts the structure 91 px clear of its
    ## neighbour instead of fixing anything. Measured, twice.
    ## TOP AND LEFT MARGIN FOR THE PANEL TAG. This panel is theme_void with a raster
    ## filling the whole plotting region, so it has no axis furniture to hold the tag off
    ## the artwork -- the letter was printed straight onto the structure and the key. The
    ## other panels get this for free from their axis text. compose() raises the top to
    ## at least 10 pt and the left to 14; a 12 pt tag needs more than that here.
    ## 2 pt on top. The panel is a picture with no axis furniture, so the top margin only
    ## exists to keep the tag off the artwork -- and the tag sits in the LEFT margin's
    ## column, clear of the key, so it needs almost none. At 10 and 20 pt the key sat a
    ## visible band below the tag and the whole panel rode low in its cell.
    theme(plot.margin = margin(2, 1, 1, 20))
}
