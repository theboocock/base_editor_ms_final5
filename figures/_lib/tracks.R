## Per-gene annotation for the protein tracks, and the generic track function.
##
## Extracted from fig5D_ipl1_protein_track.R when STE7 and STE11 gained tracks: three
## near-copies of a 150-line panel would be three places for the residue logic to
## drift, and the residue logic is the part that was already subtly wrong once (see the
## PROTEINLOC note in the function).
##
## DOMAIN BOUNDS ARE READ, NOT TYPED. They come from 04_protein_domains.R, which parses
## the PROSITE-ProRule assignments out of data/interpro/yeast_uniprot_domains.tsv. This
## replaced three hand-typed constants, and the replacement immediately paid for itself:
## STE11's kinase domain, which had been left undrawn because I would not type a bound
## I could not verify, is 415-712 and was in the repo the whole time. Its two damaging
## missense (202, 393) fall outside it and its three beneficial variants (549, 577,
## 680) inside, which is the positional claim the prose makes.
##
## DISORDER REGIONS ARE NOT DRAWN AS DOMAINS. The same table carries MobiDB-lite
## "Disordered" calls; they are predictions, not PROSITE assignments, so the panel
## draws only kind == "domain". IPL1's 1-52 disordered region happens to contain W33,
## which is worth knowing and is not the same claim as a domain boundary.
##
## WHICH VARIANTS ARE NAMED: the significant ones, and only those. Every scored variant
## is drawn; a label is spent on the calls at FDR < 0.05.
##
## THE RECONSTRUCTED ALLELES ARE NO LONGER MARKED, 2026-10-07. The panel used to read the
## two order tables (19_ste_validation_panel for STE7/STE11, 11_validation_panel/01 for
## IPL1) and give those alleles a second, heavier mark, so that "a strain was built for
## this" was visible in the figure. It came off at the user's request, and the reasoning
## holds: no strain in either panel has been assayed for growth or mating, so the heaviest
## mark on the figure was being spent on a construction rather than a measurement. The
## reader of a published figure cannot be expected to carry that distinction.
##
## .fig5_ordered(), which cached the two order tables, went with it -- it had no other
## caller. Both are in git if the assays land and the marks should come back.
##
## `marks` stays typed. Met69/Met86 are positions in the Ipl1 sequence and Asp579 is
## the STE11 catalytic residue: sequence facts, not annotation records, and no table
## in the repo emits them.
FIG6_TRACKS <- list(
  ## IPL1's two reinitiation methionines came OFF the figure 2026-10-08. The dotted
  ## lines and their two-line note sat in the stretch W33stop's label needs and crowded
  ## the one annotation the panel exists to carry. The Results still discuss M69 and M86
  ## as the explanation for W33stop's viability; that argument is made in prose and did
  ## not depend on the figure drawing them.
  IPL1  = list(gene = "YPL209C", marks = integer(0), mark_note = NA_character_),
  STE7  = list(gene = "YDL159W", marks = integer(0), mark_note = NA_character_),
  ## STE11 carried a mark on Asp579, the catalytic aspartate. Removed 2026-10-07: no
  ## variant in the panel sits on it, the dotted line and its two-line note crossed the
  ## enriching variants at 549 and 577, and the residue is not something the figure makes
  ## a claim about. `marks` is still here for a track that needs one.
  STE11 = list(gene = "YLR362W", marks = integer(0), mark_note = NA_character_),
  ## STE5 carries NO premature stop. It is drawn anyway: its three significant calls are
  ## two enriching missense (35, 505) and one depleting missense (862), so it is a third
  ## gene scored in both directions even though it is the weakest form of that claim --
  ## missense in both directions is what graded loss of function also looks like, where
  ## STE7's three stops at 188-193 are not. The scaffold has no catalytic residue to mark.
  STE5  = list(gene = "YDR103W", marks = integer(0), mark_note = NA_character_))

## The emitted domain table, read once per session.
.fig5_domains <- local({
  cache <- NULL
  function() {
    if (is.null(cache))
      cache <<- ms_read(file.path(GOF_RES, "04_protein_domains", "protein_domains.csv"),
                        GOF_MK("04_protein_domains"))
    cache
  }
})

## One scored coding variant per residue, placed on the protein, coloured by direction
## and shaped by class. `gene` keys into FIG6_TRACKS.
## `key = TRUE` draws the shape and colour legend. Only ONE track should set it: all
## three encode variant class and direction identically, so repeating the key three
## times spends space restating it. It goes on the first track the reader meets.
fig5_protein_track <- function(d, gene, key = FALSE, domains = TRUE,
                               text_scale = 1,
                               label = c("all", "stops", "missense", "none")) {
  label <- match.arg(label)
  cfg <- FIG6_TRACKS[[gene]]
  if (is.null(cfg)) stop("[track] no annotation for ", gene)

  ## Protein length is READ, not typed: it is a property of the annotation the screen
  ## was called against, and the axis must not disagree with the callset.
  LEN <- d[ALIAS == gene & !is.na(protein_length_codons),
           as.integer(protein_length_codons[1])]
  if (!length(LEN) || is.na(LEN)) stop("[track] no protein length for ", gene)

  ## EVERY GUIDE, NOT ONE PER VARIANT. This panel used to filter is_variant_rep, on the
  ## reasoning that a variant measured by several guides would stack marks and read as
  ## several alleles. That filter hid a real result. IPL1 Q146stop is installed by two
  ## guides carrying the identical edit (chrXVI:157158:G:A, bases.edited == 1 for both);
  ## mark_variant_representative() breaks the tie on highest forecast_be_score, and the
  ## guide it keeps is the one that sees nothing (-1.82 %/gen, FDR 0.13) while the one
  ## it drops reports -6.36 %/gen at FDR 1.4e-25 and replicates in both screens. On a
  ## panel whose whole subject is which variants disagree within a gene, silently
  ## keeping one measurement per variant on a prediction-based tie-break is the wrong
  ## default: the disagreement between two guides at one residue is information.
  ##
  ## Guides at the SAME residue are nudged apart so both are visible; the nudge is
  ## cosmetic and sub-residue, and `n_guides` records how many share a position.
  ## SYNONYMOUS VARIANTS ARE NOT DRAWN. They used to be, as a third shape. They came off
  ## because the tracks sit under panel A and A counts protein-coding calls only: STE5
  ## reads 2 enriched / 1 depleted on the diagram while its track was showing two further
  ## depleting marks, both silent (codons 293 and 828). The two panels were counting
  ## different things in the same figure. This is a DISPLAY choice scoped to these tracks
  ## and nothing upstream is filtered: a bystander edit can make a "synonymous" call a
  ## real protein change, which is exactly why it cannot be shown next to A as if it were
  ## a fourth class of the same kind.
  v <- d[model_gene_id == cfg$gene &
         CONSEQUENCE %chin% c("stop_gained", "nonsynonymous") &
         !is.na(estimate) & !is.na(FDR)]
  if (!nrow(v)) stop("[track] no scored variants for ", gene)
  v <- add_variant_label(v)
  v[, vlab := sub(paste0("^", gene, " "), "", aa)]

  ## RESIDUE FROM THE LABEL, not PROTEINLOC[1]. A two-codon edit carries
  ## PROTEINLOC = c(326, 327) while the residue that changed is 327, so the first
  ## element would print the name over the wrong mark. The PROTEINLOC line is now only
  ## a guard: every class still drawn names a residue in its label, so it should never
  ## fire, and it is kept so a label that fails to parse lands on its codon rather than
  ## silently dropping out of the panel.
  v[, res := suppressWarnings(as.integer(sub("^[A-Z]([0-9]+).*$", "\\1", vlab)))]
  v[is.na(res), res := vapply(PROTEINLOC, function(z) as.integer(unlist(z)[1]), 1L)]
  ## Two variants CAN still make the same protein change: STE7 carries a single-base
  ## edit at codon 189 and a two-base edit spanning 188-189 whose first codon is
  ## silent, so both are Q189stop and both are significant (+1.83 and +1.79 %/gen).
  ## They are independent guides corroborating each other, not a duplicate, so both
  ## are drawn and the shared rule numbers them.
  ## NOT dedupe_labels() here. Two guides installing the identical edit get the same
  ## name, and numbering them ("Q146stop 1", "Q146stop 2") labels the guides when the
  ## thing being named is the variant. Both marks are still drawn -- the disagreement
  ## between co-located guides is the point -- but the name is written once.
  ## LABEL EVERY SIGNIFICANT CALL, and nothing else.
  ##
  ## The rule used to be "the alleles a guide was ordered for, plus every significant
  ## premature stop", and those ordered alleles also got a second, heavier mark. Both
  ## came off together. The heavy mark read as "validated" when no strain in either
  ## panel has been assayed for growth or mating: what exists is a construction, and a
  ## figure should not spend its strongest visual weight on that. Once the heavy marks
  ## were gone, keeping the ORDER as the labelling rule meant naming marks by a property
  ## the reader could no longer see, which is worse than either rule on its own.
  ##
  ## Significance is a rule the panel already draws, in colour, so every name now sits on
  ## a mark the reader can see is called. It also retires the STE5 special case: STE5 has
  ## no ordered guide and no stop, so under the old rule its three significant missense
  ## went unnamed on a 918-residue axis and needed a fallback to rescue them.
  ## WHAT GETS A NAME, set per track, because the three panels of figure 5 and the IPL1
  ## panel are making different claims.
  ##
  ##   "all"       every significant call. IPL1 only: that panel exists to show W33stop
  ##               against Q146stop, so its stop names are its whole content.
  ##   "missense"  significant missense, stops drawn but unnamed. STE7 and STE11: the
  ##               prose reads the stops as a class ("stop variants in both genes
  ##               increased growth") and never names one, while the depleting missense
  ##               are the variants the argument turns on. It also removes a real puzzle
  ##               -- STE7 has THREE enriching stop marks and only TWO names, because the
  ##               single-base edit at codon 189 and the two-base edit spanning 188-189
  ##               are both Q189stop and the name is written once. Three arrows and two
  ##               labels reads as a mistake.
  ##   "stops"     significant premature stops only. IPL1: its section is an argument
  ##               about two stops and where they fall, W33stop before the kinase domain
  ##               and Q146stop inside it, and every other named residue on that track was
  ##               a variant no sentence picks up.
  ##   "none"      nothing named. Figure 5's three tracks: the claim there is read off
  ##               colour and shape, and no sentence names a residue.
  v[, label_it := FDR < 0.05 &
                  switch(label, all = TRUE, none = FALSE,
                         stops    = CONSEQUENCE == "stop_gained",
                         missense = CONSEQUENCE != "stop_gained")]
  v[, pct := pct_per_gen(estimate)]
  ## sub-residue nudge for co-located guides, widest for the pairs that disagree
  v[, n_guides := .N, by = res]
  v[, res_draw := res + (seq_len(.N) - (.N + 1) / 2) * (LEN * 0.006), by = res]
  v[, dir := factor(fcase(FDR < 0.05 & estimate < 0, "depleted",
                          FDR < 0.05 & estimate > 0, "enriched",
                          default = "not significant"), levels = names(DIR_COL))]
  v[, cls := factor(fifelse(CONSEQUENCE == "stop_gained", "premature stops",
                            "nonsynonymous"),
                    levels = c("premature stops", "nonsynonymous"))]

  span <- range(c(v$pct, 0)); pad <- diff(span) * 0.12
  y0 <- span[2] + pad; y1 <- y0 + diff(span) * 0.12; ymax <- y1 + diff(span) * 0.30

  ## BOTH FEATURE KINDS, drawn differently. The table carries PROSITE domains and
  ## MobiDB-lite disorder predictions; earlier only domains were drawn, which quietly
  ## dropped the most relevant annotation on this figure -- IPL1's disordered region is
  ## residues 1-52 and W33stop sits inside it. A predicted disordered stretch is a
  ## weaker claim than a PROSITE domain, so it is drawn as an outline rather than a
  ## fill and named in lower case, but it is drawn.
  ft <- .fig5_domains()[ALIAS == gene][order(start)]
  dm <- ft[kind == "domain"]
  rg <- ft[kind == "region"]

  ## THE GENE MODEL IS NOT DRAWN IN DATA SPACE. It used to be a rectangle placed at a
  ## y computed from the effect range, which put a schematic inside the plotting area
  ## and ran the %/gen axis straight through it. It is now its own strip above the
  ## panel, sharing only the residue axis.
  ##
  ## gggenes rather than bare geom_rect: geom_gene_arrow gives the chain a direction
  ## and geom_subgene_arrow clips each domain to it, so a domain cannot be drawn
  ## hanging off the end of the protein, and the result is the conventional look for
  ## this kind of figure. Already a dependency of this project, so no new package.
  XLIM <- c(0, LEN * 1.02)
  chain <- data.table(gene = gene, xmin = 1L, xmax = LEN, y = 1)
  ## "Protein kinase" is the PROSITE-ProRule name and it is what 04_protein_domains.R
  ## emits, so the table keeps it. On the figure it is wrong for what the band marks: the
  ## band is the kinase DOMAIN of a protein, not a protein called a kinase. Renamed here,
  ## at display, rather than in the table, which should go on saying what the source says.
  sub   <- if (nrow(dm)) cbind(chain[rep(1, nrow(dm))],
                               dm[, .(xsubmin = start, xsubmax = end,
                                      feat = fifelse(name == "Protein kinase",
                                                     "Kinase", name))])
           else NULL

  strip <- ggplot(chain, aes(xmin = xmin, xmax = xmax, y = y)) +
    gggenes::geom_gene_arrow(fill = "grey92", colour = "grey55", linewidth = 0.3,
                             arrowhead_height = grid::unit(5, "mm"),
                             arrowhead_width  = grid::unit(2.2, "mm"),
                             arrow_body_height = grid::unit(5, "mm"))
  ## DISORDERED REGIONS ARE NO LONGER DRAWN, 2026-10-08. IPL1 was the only track with
  ## one, and as a dashed open rectangle sitting inside the chain it read as a rendering
  ## fault rather than an annotation. It is also the only MobiDB-lite PREDICTION on a band
  ## otherwise built from PROSITE assignments, and no sentence in the Results uses it. `rg`
  ## is still read above, so putting it back is two layers.
  if (!is.null(sub))
    strip <- strip +
      gggenes::geom_subgene_arrow(data = sub,
                                  aes(xsubmin = xsubmin, xsubmax = xsubmax, fill = feat),
                                  colour = "grey30", linewidth = 0.25,
                                  arrowhead_height = grid::unit(5, "mm"),
                                  arrowhead_width  = grid::unit(2.2, "mm"),
                                  arrow_body_height = grid::unit(5, "mm")) +
      ## PLAIN WHITE TEXT ON A DARKER BAND. This label went through a halo -- ggrepel
      ## with bg.color, added so the subgene's own border would not strike through a
      ## label wider than its box -- and the halo was the problem: at this size the
      ## outline around each glyph closed up the counters and the word turned to mush on
      ## a mid-grey fill. Darkening the band gives the contrast directly, so the text can
      ## be plain, and the border is dropped for the same reason.
      geom_text(data = sub, inherit.aes = FALSE,
                aes(x = (xsubmin + xsubmax) / 2, y = 1,
                    label = sprintf("%s (%d-%d)", feat, xsubmin, xsubmax)),
                size = 2.4, colour = "white")
  strip <- strip +
    ## darker than they were (grey62 / grey78) so white text reads on them
    scale_fill_manual(values = c(Kinase = "grey42", SAM = "grey58"),
                      guide = "none", na.value = "grey58") +
    scale_x_continuous(limits = XLIM, expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(limits = c(0.55, 1.55), expand = c(0, 0)) +
    theme_void() + theme(plot.margin = margin(t = 2, r = 4, b = 1, l = 10),
                         plot.title = element_text())
  ## the residue marks belong to both rows, so they are drawn on both
  if (length(cfg$marks))
    strip <- strip + geom_vline(xintercept = unname(cfg$marks), linetype = 3,
                                colour = "grey40", linewidth = 0.3)

  p <- ggplot(v, aes(res_draw, pct)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3)
  if (length(cfg$marks))
    p <- p +
      geom_vline(xintercept = unname(cfg$marks), linetype = 3, colour = "grey40",
                 linewidth = 0.3) +
      ## ANCHORED RIGHT OF THE RIGHTMOST MARK, not centred on them. Centred, the note
      ## grows outward in both directions and on IPL1 it ran left into W33stop's label,
      ## whose mark sits at residue 33 against marks at 69 and 86. Starting it just past
      ## the last dotted line keeps it in the empty stretch between the marks and the
      ## kinase domain, which is where there is room on this track.
      annotate("text", x = max(unname(cfg$marks)), y = span[2] + pad,
               vjust = 1, hjust = -0.06, size = 2.1,
               colour = "grey30", lineheight = 0.95,
               label = paste0(paste(names(cfg$marks), collapse = ", "),
                              if (!is.na(cfg$mark_note))
                                paste0("\n(", cfg$mark_note, ")") else ""))

  p <- p +
    geom_segment(aes(xend = res_draw, yend = 0, colour = dir), linewidth = 0.4) +
    geom_point(aes(colour = dir, shape = cls), size = 2.0) +
    ## TWO LEGENDS, EACH KEYED IN A GLYPH THE OTHER DOES NOT USE, and in figure 4's
    ## order: direction first, class second. With no override the colour keys fell back
    ## to the default circle, which is the nonsynonymous glyph, so a direction key and a
    ## class key were the same mark. Squares are free here -- this track carries only
    ## stops and nonsynonymous.
    scale_colour_manual(values = DIR_COL, name = NULL) +
    scale_shape_manual(values = c(`premature stops` = 17, nonsynonymous = 16),
                       name = NULL) +
    ggrepel::geom_text_repel(data = v[label_it == TRUE][order(FDR)][!duplicated(vlab)],
                             ## 3.1, not 2.4. Measured on the composed figure, the old
                             ## size put these at 3.3 pt of ink once scaled to the printed
                             ## width -- the smallest text in the figure, under any
                             ## journal's floor, and about a third the size of the gene
                             ## names in panel A beside them. These name the variants the
                             ## whole figure is about, so they should not be the hardest
                             ## thing on it to read.
                             aes(label = vlab), size = 3.1,
                             seed = 1, fontface = "bold", colour = "grey10",
                             bg.color = "white", bg.r = 0.16, box.padding = 0.4,
                             min.segment.length = 0.3, max.overlaps = Inf,
                             segment.size = 0.2, segment.colour = "grey55",
                             show.legend = FALSE) +
    scale_x_continuous(limits = XLIM, expand = expansion(mult = c(0.01, 0.01))) +
    coord_cartesian(ylim = c(span[1] - pad * 0.4, span[2] + pad * 1.9)) +
    labs(x = sprintf("%s residue (of %d)", gene, LEN), y = "effect (%/gen)") +
    ## TEXT SCALE. The sizes below are tuned for a track on a 9 in figure. In figure 5
    ## these sit beside a hand-drawn diagram whose own labels are set in the artwork and
    ## scale with the panel, so at the default the axis text measured about half the
    ## height of A's body text and printed near 5.5 pt. `text_scale` lifts the whole
    ## block together, keeping the hierarchy inside the track intact. IPL1's supplementary
    ## track has no diagram to match and keeps the default of 1.
    theme_fig(10 * text_scale) +
    theme(axis.title = element_text(size = 8 * text_scale),
          legend.position = if (key) "bottom" else "none",
          ## VERTICAL BOX, so the colour guide and the shape guide each get their own
          ## row. Side by side they are five keys on one line, which is wider than the
          ## ~5.8 in this panel gets in the composed figure and the last key was clipped
          ## off the right edge.
          legend.box = "vertical", legend.spacing.y = unit(1, "pt"),
          legend.text = element_text(size = 7 * text_scale),
          legend.key.height = unit(9 * text_scale, "pt"), legend.margin = margin(t = -2),
          ## l = 22 reserves room for the composed panel tag. compose() puts tags in the
          ## margin and raises a panel's left margin to at least 14 pt, which is enough
          ## for a full-width track but not for these: side by side with A the tracks
          ## start mid-figure and the tag landed on the rotated y-axis title.
          ## scales with the text: the y-axis title grows with text_scale and the gutter
          ## has to grow with it, or the title's closing bracket runs into the tag
          plot.margin = margin(t = 1, r = 4, b = 4, l = 22 * text_scale)) +
    ## DIRECTION KEYS ARE SQUARES, shape 15, which is neither class glyph. At 16 they
    ## were circles -- the nonsynonymous mark -- so a direction key and a class key were
    ## the same thing on the page, one a call and one a class. 17 = stop and 16 =
    ## nonsynonymous is used in five panels and is not what changes.
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 15, size = 2.2)),
           shape  = guide_legend(order = 2, override.aes = list(colour = "grey35")))

  ## Strip over plot, aligned on the residue axis. patchwork negotiates the two
  ## gtables' widths, so the schematic lines up with the lollipops even though only
  ## the lower panel carries a y axis.
  ## ONE TAG FOR THE WHOLE TRACK. tag_level = "keep" alone was not enough: a nested
  ## plot_annotation() starts a new annotation context and patchwork then tags the
  ## strip and the plot separately, which turned six panels into A, B/C, D/E, F, G/H,
  ## I. So the gene name goes on the STRIP as an ordinary ggtitle and the nested
  ## layout carries no annotation of its own.
  ## `domains = FALSE` drops the strip entirely and the gene name moves onto the plot.
  ## Figure 5's three tracks use it: the claim there is that stops and missense in the
  ## same protein go opposite ways, which is about direction and class, not position, so
  ## the domain bands were decoration. IPL1 keeps the default, where the text argues from
  ## position -- W33stop sits before the kinase domain at 104-355 and Q146stop inside it.
  ttl <- theme(plot.title = element_text(face = "italic", size = 10 * text_scale, hjust = 0,
                                         margin = margin(b = 2, l = 0)))
  trk <- if (domains)
           (strip + ggtitle(gene) + ttl) / p + patchwork::plot_layout(heights = c(0.17, 1))
         else
           p + ggtitle(gene) + ttl
  ## wrap_elements, because tag_level = "keep" does not collapse a nested layout: the
  ## outer figure still walked into it and spent two letters per track (A, B/C, D/E,
  ## ...). Wrapping makes the track ONE element to the parent, so it gets one tag.
  ## _setup.R's warning about wrap_elements ignoring plot.margin applies to a raster
  ## filling its slot; here the inner panels carry their own margins, so the tag has
  ## the gutter compose() reserves for it.
  patchwork::wrap_elements(full = trk)
}

## A panel for an experiment that has not been done yet. Draws an empty frame naming
## what belongs there, so the layout can be judged at its real proportions and the gap
## is visible in the composed figure rather than discovered at submission. Warns on
## every build, like art_placeholder() in _setup.R and for the same reason.
fig5_pending <- function(title, detail) {
  warning("[figures] PENDING panel drawn: ", title, call. = FALSE)
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
             fill = "grey97", colour = "grey75", linewidth = 0.3, linetype = "22") +
    annotate("text", x = 0.5, y = 0.58, label = title, size = 3.2,
             fontface = "bold", colour = "grey35") +
    annotate("text", x = 0.5, y = 0.40, label = detail, size = 2.5,
             colour = "grey45", lineheight = 1.05) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() + theme(plot.margin = margin(4, 4, 4, 4))
}
