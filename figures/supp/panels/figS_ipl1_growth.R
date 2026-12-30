## Plot individual wells for the IPL1 W33* strain and its editor-matched control. The
## well table uses GG203-1 from the same run as the reference and stores percent
## differences in growth rate. The plate workflow excludes GG203-2 as a reference.

figS_ipl1_growth <- function() {
  w <- ms_read(file.path(.MS5_ROOT, "results", "12_replication",
                         "05_arrayed_validation_pooled", "wells.csv"),
               file.path("analysis", "12_replication",
                         "05_arrayed_validation_pooled.R"))
  MAP <- data.table(label = "IPL1", allele = "W33*",
                    wells = "IPL1 W33*", ctrl = "GG203-1 (control)")
  SRC <- c("control", "W33*")

  wl <- rbindlist(lapply(seq_len(nrow(MAP)), function(i) {
    m <- MAP[i]
    rbind(w[label == m$ctrl][,  .(allele = m$allele, src = SRC[1], rate)],
          w[label == m$wells][, .(allele = m$allele, src = m$allele, rate)])
  }))
  if (!nrow(wl[allele == "W33*" & src == SRC[2]]))
    stop("[fig5C] no W33stop wells; rerun script 08")
  ## Convert both the control and W33* wells to percent per generation.
  wl[, `:=`(allele = factor(allele, MAP$allele), src = factor(src, SRC),
            rate = rate * log(2))]

  ggplot() +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_boxplot(data = wl, aes(src, rate, colour = src), fill = NA, width = 0.45,
                 linewidth = 0.35, outlier.shape = NA, show.legend = FALSE) +
    geom_point(data = wl, aes(src, rate, colour = src),
               position = position_jitter(width = 0.10, height = 0, seed = 1),
               size = 2.1, alpha = 0.9, show.legend = FALSE) +
    scale_colour_manual(values = stats::setNames(c("grey55", "grey20"), SRC)) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    ## GROWTH, as in fig2C_scr1_strains: each well is a rate expressed against the plate
    ## control, which is why the control column sits at zero with its own scatter.
    labs(x = NULL, y = "growth (%/gen)") +
    theme_fig(10) +
    theme(axis.title = element_text(size = 8),
          axis.text.x = element_text(size = 8, lineheight = 0.95),
          ## room for the rotated y title beside the composed panel tag
          plot.margin = margin(t = 2, r = 4, b = 2, l = 16),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(size = 8, face = "bold"),
          panel.grid.major.x = element_blank())
}
