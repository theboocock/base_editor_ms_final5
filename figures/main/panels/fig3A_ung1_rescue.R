## Figure 3C — the editor's growth cost, and that losing Ung1 relieves it.
##
## TWO SEPARATE EXPERIMENTS, SIDE BY SIDE. They were run on different plates with
## different strains and different controls, so they do not share a baseline and are not
## drawn against one:
##
##   left   editor cost   CBE (no gRNA) against a Cas9 plasmid WITHOUT the deaminase,
##                        plate cbe_control_gal, 6 wells per arm. Both strains carry a
##                        Cas9 plasmid, so what differs is the deaminase.
##   right  Ung1 rescue   ung1D-BE3 against BE3 (no gRNA), plate ung1vsbe3_92826,
##                        5 wells per arm.
##
## Each panel's own control sits on zero and every point is a measured well, expressed
## against the mean of the control wells for its own plate and carbon source, which is
## how growth_vs_control_pct is defined upstream.
##
## WHAT THIS REPLACES. The previous version drew ONE axis with a simulated WT-Cas9
## column -- wells drawn from a normal and recentred on zero -- and placed BE3 at a
## TYPED -10.1 %/gen that no table produced, in galactose only, extrapolated from a
## glucose measurement on a third plate (be_validation_sep21). All three are gone: the
## cost is now the measured cbe_control_gal contrast, -6.1 %/gen in galactose.
##
## THE GLUCOSE ARM OF THE COST EXPERIMENT IS NOT A NULL, and the panel shows it rather
## than hiding it. CBE sits below Cas in glucose too, and further below than in
## galactose (-9.4 against -6.1 %/gen). Whatever separates those two strains is present
## with the editor repressed, so the galactose gap cannot be read as the cost of running
## the deaminase on its own. The rescue experiment on the right does behave as its
## design intends: +6.8 %/gen induced, +0.3 and not significant uninduced.
##
## UNITS. numbers.csv is in the plate's own growth_vs_control_pct, 100*(mu/mu_control-1)
## on mu_geom. Everything here is converted to the screen's per-generation scale with
## ucg() (x ln2), as the Rmd does, so the panel and the text cannot disagree: the
## rescue reads +6.8 %/gen here and in the prose, not the +9.8 the raw column gives.
##
## Reads:  results/12_replication/06_ung1_editor_cost/{ung1_vs_be3_wells.csv,
##           be3_cost_wells.csv, numbers.csv}
## Returns: a ggplot. Writes nothing. Runs no test: the estimates and P values are
##          carried from the contrast tables, and ucg() is a linear rescaling.

## growth_vs_control_pct is a % change in GROWTH RATE, built from mu_geom upstream, and
## (%/generation) = (% growth rate) * ln2 with the generation time cancelling. The Rmd's
## ucg() is a formatter over a named metric and is not in scope here, so the conversion
## itself is restated: this is the numeric half of the same rule, applied to the points
## and to the annotations together so they cannot drift apart.
.ucg <- function(x) x * log(2)

fig3A_ung1_rescue <- function() {
  R <- file.path(.MS5_ROOT, "results", "12_replication", "06_ung1_editor_cost")
  made_by <- "analysis/12_replication/06_ung1_editor_cost.R"
  n  <- ms_read(file.path(R, "numbers.csv"), made_by)
  g  <- function(k) n$value[n$metric == k][1]
  uw <- ms_read(file.path(R, "ung1_vs_be3_wells.csv"), made_by)

  ## One strip per EXPERIMENT, naming the comparison and its control. The full forms
  ## ("CBE vs Cas9 (no deaminase)") overran the panel width, so what the control is
  ## belongs in the caption.
  ## THE TRAILING NEWLINE IS LOAD-BEARING. Panel C's strips wrap to two lines
  ## ("galactose\n(editor on)"), and with align = FALSE each panel sizes itself inside
  ## its cell, so a one-line strip here made B's plot area taller than C's and their x
  ## axes sat at different heights in the same row. Matching the strip height is what
  ## lines them up; the bottom margins below are matched for the same reason.
  ## ONE EXPERIMENT, TWO MEDIA (user, 2026-10-13). The facets were two different
  ## experiments on two plates -- the deaminase cost (CBE vs Cas9, cbe_control_gal) and
  ## this one -- merged onto a common baseline by an explicit SHIFT. That merge is gone.
  ## Both facets are now ung1_vs_be3: the same two strains, the same five wells each,
  ## with the editor induced and repressed. The glucose facet is the control that makes
  ## the galactose gap attributable to editing rather than to the deletion, and it is
  ## internal to the comparison rather than borrowed from another plate.
  ##
  ## The strips name the MEDIUM, as panel B's already do, so the two panels read alike.
  ## THE TRAILING NEWLINE IS LOAD-BEARING, for the reason recorded below.
  EXP <- c(galactose = "galactose\n(editor on)", glucose = "glucose\n(editor off)")

  ## BOTH MEDIA NOW. The glucose arm used to be held back because the OTHER experiment's
  ## editor-off columns misbehaved: on cbe_control_gal the CBE strain sits below the Cas
  ## strain in glucose too, and further below than in galactose, so that pair raised a
  ## question about those two strains instead of answering one about editing. That
  ## experiment is no longer drawn, and this one's glucose arm is the clean null its
  ## design intends: +0.3 %/gen, 95% CI -2.1 to +2.7, P = 0.79.
  ##
  ## Wells arrive already expressed against BE3's mean WITHIN each medium, so each
  ## facet's control centres on zero by construction and its spread is the baseline that
  ## facet's contrast is read against. Two media, two honest zeros, no shift between
  ## them: unlike the old pair of facets these share a comparison, not just an axis.
  d <- uw[, .(exp = EXP[[condition[1]]],
              arm = fifelse(strain == "BE3", "control", "test"),
              y = .ucg(rate)), by = condition][, condition := NULL][]
  d[, exp := factor(exp, levels = unname(EXP))]

  ## NO SHIFT. The previous version moved one facet's points by the measured deaminase
  ## cost, because its two facets came from two plates whose zeros meant different
  ## things: Cas9-with-no-deaminase on one side, BE3 on the other. Both facets are now
  ## the same two strains on one plate, so each zero is BE3 in that medium and the two
  ## are directly comparable. A display-only offset is exactly the kind of thing that
  ## outlives its reason, so it is removed rather than set to zero.
  ##
  ## NAME THE STRAINS, do not label the arms generically. Both arms carry the editor in
  ## both facets, so "editor" would be wrong everywhere here: the comparison is
  ## ung1-delta against UNG1 with BE3 on both sides, which isolates the loss of Ung1
  ## rather than the presence of an editor. The reference arm stays leftmost in both
  ## facets, so position still reads as "the thing being compared against".
  d[, arm := factor(fifelse(arm == "control", "UNG1", "ung1\u0394"),
                    levels = c("UNG1", "ung1\u0394"))]

  ## GENOTYPE MATRIX UNDER THE AXIS. The strain names alone do not say what the design
  ## is: the rescue facet compares ung1-delta against UNG1 with BE3 on BOTH sides, and a
  ## reader seeing "UNG1 / ung1delta" cannot tell the editor is present in either. This
  ## script's own note already called that out -- "'editor' was outright wrong in the
  ## rescue facet, where BOTH arms carry the editor" -- and naming the strains fixed the
  ## label without fixing the design. Two +/- rows make both factors explicit at a glance.
  ##
  ## Drawn as text under the panel rather than folded into the tick labels: a three-line
  ## tick label would repeat the factor name four times, and the rows have to line up
  ## across facets to be read as a matrix.
  ## THREE ROWS, AND gRNA IS THE ONE THAT MAKES THE EXPERIMENT READABLE. Every arm here
  ## is guide-free -- 06_ung1_editor_cost.R says so three times ("BE3 expressed with no
  ## gRNA", "CBE, no gRNA, vs Cas9 no-deaminase control", "ung1D-BE3 vs BE3, no gRNA") --
  ## so the cost being measured is the deaminase acting without a target, which is the
  ## whole reason the UNG1 result means anything. A reader cannot infer that from strain
  ## names, and a row of four minus signs states it.
  ## EVERY ARM APPEARS IN BOTH FACETS NOW, so the matrix is the two strains crossed with
  ## the two media rather than one pair of strains per facet.
  GENO <- data.table::CJ(arm = levels(d$arm), exp = factor(unname(EXP), levels = unname(EXP)),
                         row = c("gRNA", "BE3", "UNG1"), sorted = FALSE)
  ## BE3 is + and gRNA is - in all four columns: both strains carry the editor and
  ## neither carries a guide. Constant rows look redundant but they are the point --
  ## what differs between the columns is UNG1 alone, and what differs between the facets
  ## is whether the editor is induced, so the cost being measured is the deaminase
  ## acting without a target.
  GENO[, sign := data.table::fcase(
         row == "gRNA",                       "\u2212",
         row == "BE3",                        "+",
         row == "UNG1" & arm == "ung1\u0394", "\u2212",
         default = "+")]
  GENO[, arm := factor(arm, levels = levels(d$arm))]
  ## y positions below the data, in data units, placed off the bottom of the panel
  ## BELOW THE AXIS, NOT INSIDE THE PANEL. Drawn inside, the +/- rows sit at real y
  ## values and read as data -- two more points at -13 %/gen. They belong under the strain
  ## names, where a genotype table belongs. Placing them means y below the panel's lower
  ## limit, clip = "off" so they are not cut, and bottom plot.margin to give the margin
  ## area the height. The offsets clear the axis text, which is about 2 data units tall
  ## at this panel size.
  YR <- range(d$y)
  ## gRNA LAST. The two rows that vary come first, so a reader comparing columns reads
  ## them without stepping over a row of four identical signs; gRNA sits underneath as
  ## the constant the whole panel is held at.
  ## ROW HEIGHTS ARE FRACTIONS OF THE PANEL, NOT OF THE DATA. B and C have different y
  ## ranges, so identical data-unit offsets put their matrices at different distances
  ## below their axes and the two sets of rows did not line up across the figure. Both
  ## panels now place rows at GENO_F of the panel's own span below its lower limit; since
  ## their plot areas are the same height, the same fraction is the same distance.
  ## fig3C_ade2_editing.R carries the matching constant -- change both together.
  GENO_F <- c(0.115, 0.195, 0.275)
  PAN_LO <- min(YR) - diff(YR) * .08          # coord_cartesian's lower limit, below
  PAN_SP <- diff(YR) * 1.34                   # its full span (-.08 to +.26)
  GENO[, yy := PAN_LO - PAN_SP * GENO_F[data.table::fcase(row == "BE3", 1L,
                                                          row == "UNG1", 2L,
                                                          default = 3L)]]
  ## THE ROW NAMES MUST CARRY `exp`. A geom_text whose data lacks the facet variable is
  ## replicated into EVERY facet, so dropping it printed "BE3"/"UNG1" again in the middle
  ## of the rescue facet, on top of its first column.
  GLAB <- GENO[exp == EXP[["galactose"]] & arm == "UNG1", .(exp, row, yy)]
  GLAB[, row := factor(row, levels = c("BE3", "UNG1", "gRNA"))]

  ## Contrast labels: the measured estimate and P, on the same per-generation scale
  ## as the points.
  ann <- data.table(
    exp = factor(unname(EXP), levels = unname(EXP)),
    ## Both facets are now the same contrast in the two media, so both read ung1_*.
    est = .ucg(c(g("ung1_gal_pct"), g("ung1_glu_pct"))),
    p   = c(g("ung1_gal_p"), g("ung1_glu_p")))
  ## Significance BRACKET spanning the two arms, as in panel C, so the two wet-lab
  ## panels mark a contrast the same way. The effect size rides above the bracket; the
  ## floating text block it replaces sat in open space and did not say which pair of
  ## columns the P belonged to.
  rng  <- diff(range(d$y))
  ybar <- max(d$y) + rng * 0.10
  tick <- rng * 0.035
  ## psup() takes one P at a time, so it is mapped rather than called on the column
  ## P ONLY ON THE BRACKET, 2026-10-08. The label used to carry the effect size too
  ## ("-11.1 %/gen, P = 2 x 10^-4"). At 13 in that fitted; at 9 in each facet is about
  ## 1.3 in and geom_text CLIPS to the panel, so the label lost its leading digit at one
  ## end and its exponent at the other -- it read "1 %/gen, P = 2 x 1C". The effect sizes
  ## are in the prose, where they can be quoted to their own precision; the bracket only
  ## has to say the comparison was tested.
  ## NO P ON THE BRACKET (user, 2026-10-12); the label is n instead. The contrast is
  ## tested in the prose, which quotes the statistic once. What the panel was missing is
  ## how many wells each column is, which is what a reader needs to judge a boxplot of
  ## this size.


  ## NO COLOUR. Hue here could only restate the x axis -- left is the arm being compared
  ## against, right is the comparison -- and the axis now names both strains, so the
  ## accent carried no information. Panel A already spends colour on the screen's call,
  ## and fig3B_validated_strains dropped its accent for the same reason: one hue should
  ## not mean three things across one figure.
  ggplot(d, aes(arm, y)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = .3, colour = "grey60") +
    geom_boxplot(width = .45, outlier.shape = NA, linewidth = .3, fill = NA,
                 colour = "grey35") +
    geom_point(position = position_jitter(width = .11, height = 0, seed = 1),
               size = 1.4, alpha = .85, colour = "grey25") +
    geom_text(data = GENO, inherit.aes = FALSE,
              aes(x = arm, y = yy, label = sign), size = 2.81, colour = "grey25") +
    ## inside the panel, right-aligned ahead of the first column: outside it the names
    ## land in the axis gutter and collide with the rotated y-axis title
    geom_text(data = GLAB, inherit.aes = FALSE, aes(y = yy, label = row),
              x = 0.62, hjust = 1, size = 2.47, colour = "grey35") +
    ## STRIPS DRAWN AGAIN (2026-10-13). They were blanked on 2026-10-12, when the two
    ## facets were two experiments and the strip only restated the genotype rows beneath
    ## it. The facets are now the two MEDIA, which the genotype matrix cannot encode --
    ## BE3 is + and gRNA is - in all four columns -- so without a strip there is nothing
    ## to say which facet has the editor induced, and that is the whole control. They
    ## also match panel B's strips, which name the same two media.
    facet_wrap(~ exp, scales = "free_x") +
    ## bottom expansion makes room for the two genotype rows; clip off lets the row
    ## names sit outside the first facet's left edge
    ## NO SCALE EXPANSION: coord_cartesian below already sets the panel range, and the
    ## two compound. With both, the real panel bottom sat lower than PAN_LO above and the
    ## first genotype row landed on the axis line instead of below it. Panel C hit the
    ## same thing and is fixed the same way -- the two must agree or the matrices cannot.
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    ## left pad so the row names have somewhere to sit ahead of the first column
    ## the left pad is sized for the row names, not for looks: right-aligned at x = 0.62
    ## "UNG1" reaches back about 0.6 of a category width, so anything less clips it into
    ## the axis gutter and over the rotated y title
    scale_x_discrete(expand = expansion(add = c(1.45, 0.45))) +
    ## ylim PINNED TO THE DATA. geom_text TRAINS THE SCALE, so placing the genotype rows
    ## at y below the data simply stretched the axis down to include them and they came
    ## out inside the panel again, floating above the axis line. Fixing the view to the
    ## data's own expanded range leaves them outside it, and clip = "off" then draws them
    ## in the margin under the strain names, which is where a genotype table belongs.
    coord_cartesian(ylim = range(d$y) + c(-.08, .26) * diff(range(d$y)),
                    clip = "off") +
    ## "own control" WAS TRUE AND IS NOT ANY MORE. It described each facet being
    ## normalised to its own control, which is exactly what the shift above removed:
    ## every column is now read against the Cas9 no-deaminase strain, including the
    ## rescue arm, so the axis has to name that one baseline.
    labs(x = NULL, y = "normalized growth (%/gen)") +
    ## base 10, not 8. theme_classic sets axis.text at rel(0.8), so theme_fig(8) was
    ## putting the y tick labels at 6.4 pt -- the smallest type on figure 3 and below the
    ## 8 pt floor the figure set holds to.
    theme_fig() +
    ## room under the axis for the two genotype rows that clip = "off" draws there
    ## STRAIN NAMES OFF THE AXIS. With three genotype rows the matrix specifies each arm
    ## completely, and "Cas9 / BE3 / UNG1 / ung1delta" underneath repeated it in a second
    ## vocabulary. The one thing the matrix cannot say is that the deaminase-free control
    ## is a Cas9 nickase rather than no protein at all -- that belongs in the caption now.
    ## ONE theme() call. Two of them, and the second silently undid the first: the strain
    ## names kept rendering over the genotype rows because the later block re-set
    ## axis.text.x to element_text() after the earlier one had blanked it.
    theme(plot.margin = margin(4, 4, 52, 4),
          ## LABELS OFF, TICKS ON. The strain names were redundant with the matrix, but
          ## the ticks are not: without them nothing on the axis says where the four
          ## columns are, and the +/- rows float free of the data above them.
          axis.text.x = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(size = 8, colour = "grey25"),
          panel.spacing.x = unit(7, "pt"))
}
