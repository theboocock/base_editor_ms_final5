## Plot individual wells for the editor-matched control and the two reconstructed SCR1
## variants. The well table stores percent differences in growth rate against the plate
## control. The G341A/G342A strain has a longer lag before exponential growth, so its
## fitted growth rate and integrated growth describe different features of the growth
## curve.
##
## Reads:  results/12_replication/04_scr1_validation/scr1_wells.csv
##         results/08_noncoding/05_scr1_structure_domains/scr1_variants_annotated.csv
##         results/08_noncoding/06_srpdb_global_alignment/srpdb_per_base.csv
## Returns: a ggplot. Writes nothing.

fig2C_scr1_strains <- function() {
  RES <- ms_results("12_replication", "04_scr1_validation")
  w   <- fread(file.path(RES, "scr1_wells.csv"))
  nm  <- scr1_variant_names()

  VAR <- nm[order(match(strain, c("SCR_1", "SCR_2"))), name]
  ## The longer allele name is broken over two lines: at 8 pt "C324T/C326T/C327T" is
  ## wider than the third of the panel its column gets.
  LAB <- stats::setNames(sub("^(C324T/C326T/)", "\\1\n", VAR), VAR)
  XLV <- c("control", VAR)

  wl <- rbindlist(c(
    list(data.table(x = "control",
                    ## NOT `key =`: data.table() reads that as the key argument, not as
                    ## a column, and errors with "some columns are not in the data.table"
                    pct = w[strain == "control", rate_vs_control_pct], kcol = "control")),
    lapply(VAR, function(v) {
      sn <- nm[name == v, strain]
      data.table(x = v, pct = w[strain == sn, rate_vs_control_pct], kcol = sn)
    })))
  ## Convert percent differences in plate growth rate to percent per generation.
  wl[, `:=`(x = factor(x, XLV), pct = pct * log(2))]


  KEY_COL <- c(SCR1_VAR_COL, control = "grey45")

  ggplot(wl, aes(x, pct, colour = kcol)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey60") +
    ## Wider boxes and bigger points. At 0.26 and size 1.3 the ten wells of a strain read
    ## as a smudge; the panel exists to show that the two distributions do not touch the
    ## control's, and that needs the points to be individually visible.
    geom_boxplot(aes(group = x), width = 0.55, outlier.shape = NA, linewidth = 0.3,
                 fill = NA, colour = "grey55") +
    geom_point(position = position_jitter(width = 0.16, height = 0, seed = 1),
               size = 1.9, alpha = 0.85) +
    scale_colour_manual(values = KEY_COL, guide = "none") +
    scale_x_discrete(drop = FALSE, labels = LAB) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    ## GROWTH, not "effect". Each well is a growth rate expressed against the plate
    ## control, so the control sits at zero with its own scatter and the two strains are
    ## read against that scatter.
    labs(x = NULL, y = "growth (%/gen)") +
    theme_fig(10) +
    ## Match the bottom margin to the adjacent RNA map so the axes align.
    theme(plot.margin = margin(14, 4, 9, 10),
          axis.text.x = element_text(size = 8, lineheight = 0.95),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(size = 8, face = "bold"),
          panel.grid.major.x = element_blank(),
          legend.position = "none")
}
