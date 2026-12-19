## Panel builder — IPL1 W33stop Sanger traces, compact enough to sit in figS_ipl1.
##
## Why a second chromatogram drawing exists. 11_validation_panel/09_sanger_chromatograms.R
## draws every colony of every target: eight IPL1 colonies in a 2x4 grid across a full
## page, 30 protospacer positions wide, with a two-line legend explaining five glyphs.
## That page is the right thing for the trace supplement and the wrong thing for a third
## panel of a three-panel figure. This draws two colonies over the edit window only.
##
## It re-draws, it does not re-parse. Reading and aligning .ab1 traces needs sangerseqR,
## Biostrings, pwalign and a BSgenome, and the alignment is the slow part. Script 11 now
## caches its assembled tables per target; this reads IPL1's and plots. The two drawings
## therefore cannot disagree about what the traces say.
##
## Which two colonies, and why not the tidiest two. Of the eight, six carry W33* alone
## and two carry W33* with an R34K bystander. Drawing two clean ones would make the
## bystander invisible; drawing one of each shows the real composition of the set and
## costs nothing, since the caption carries 8/8 either way.
##
## Returns: a ggplot, for sourcing by 17_ipl1.R. Writes a standalone PNG when run.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
if (!exists("FIG_ROOT")) source("figures/_setup.R")

## same four channel colours as the full trace pages, including purple for G: the
## conventional ABI black is unreadable as a letter
.TR_CHAN <- c(A = "#33A02C", C = "#1F78B4", G = "#6A3D9A", T = "#E31A1C")
.TR_WIN  <- 4:8          # the canonical editing window
.TR_SHOW <- c("sep2426 B05", "sep2426 A05")   # clean W33*, then W33* + R34K

fig_ipl1_traces <- function(cache = file.path(
      ms_results("11_validation_panel", "05_sanger_genotyping"),
      "traces", "traces_IPL1.qs")) {
  if (!file.exists(cache))
    stop("[ipl1_traces] no cached IPL1 traces; run analysis/11_validation_panel/09_sanger_chromatograms.R")
  tr <- qs2::qs_read(cache)
  D <- tr$D; A <- tr$A
  ## the genotype calls, so the strip counts come from the same table the caption reads
  gen <- read.csv(file.path("results", "11_validation_panel",
                            "05_sanger_genotyping", "per_colony_calls.csv"))
  gen <- gen[gen$label == "IPL1", ]
  if (!nrow(gen)) stop("[18] no IPL1 rows in per_colony_calls.csv")

  miss <- setdiff(.TR_SHOW, unique(D$colony))
  if (length(miss)) stop("[18] colony not in the cache: ", paste(miss, collapse = ", "))

  ## Cropped to the window and a little flank. The full page runs -5 to 29 so a reader
  ## can see the whole protospacer; here the claim is only about the two programmed
  ## bases, and 30 positions squeezed into a third of a figure makes every peak a spike.
  XLO <- 0; XHI <- 11
  D <- D[D$colony %in% .TR_SHOW & D$x >= XLO & D$x <= XHI, , drop = FALSE]
  A <- A[A$colony %in% .TR_SHOW & A$proto_pos >= XLO & A$proto_pos <= XHI, , drop = FALSE]

  ## relabel to something a reader of this figure can act on; the tube ID is the key
  ## into the sample sheet and stays on the full trace page, not here.
  ##
  ## The count goes on the strip. Each panel is one colony, so without it a reader has
  ## no way to tell whether the bystander is the rule or the exception and has to go to
  ## the caption to find out. Counted the same way the caption's readers count: a clean
  ## colony is EDITED with no bystander in the window, the protospacer or the PAM.
  nclean <- sum(gen$call == "EDITED" & gen$bystander_window == 0 &
                gen$bystander_proto == 0 & gen$bystander_pam == 0)
  ntot   <- nrow(gen)
  lab <- c(`sep2426 B05` = sprintf("W33stop alone   (%d/%d colonies)", nclean, ntot),
           `sep2426 A05` = sprintf("W33stop + partial R34K (\u25c6)   (%d/%d)",
                                   ntot - nclean, ntot))
  D$colony <- factor(lab[D$colony], levels = unname(lab[.TR_SHOW]))
  A$colony <- factor(lab[A$colony], levels = unname(lab[.TR_SHOW]))

  ggplot() +
    annotate("rect", xmin = min(.TR_WIN) - 0.5, xmax = max(.TR_WIN) + 0.5,
             ymin = -Inf, ymax = Inf, fill = "grey55", alpha = 0.16) +
    geom_vline(xintercept = tr$tg$intended, colour = "grey20", linetype = 2,
               linewidth = 0.35) +
    geom_line(data = D, aes(x, signal, colour = channel), linewidth = 0.3) +
    geom_text(data = A, aes(proto_pos, y_ref, label = ref_base, colour = ref_base),
              size = 2.0, fontface = 3, show.legend = FALSE) +
    geom_text(data = A, aes(proto_pos, y_obs, label = obs_base, colour = obs_base),
              size = 2.3, fontface = 2, show.legend = FALSE) +
    ## box the bases that differ from the reference -- the edits themselves
    geom_tile(data = A[A$mismatch, , drop = FALSE],
              aes(proto_pos, y_obs, width = 0.9, height = abs(y_obs) * 0.42),
              fill = NA, colour = "grey20", linewidth = 0.25, inherit.aes = FALSE) +
    ## The mixed peak is the only thing separating the two colonies. R34K is a partial
    ## edit: position 2 carries both a C and a T peak and the basecaller resolves it to
    ## C, so the letter rows are identical in the two panels and the difference lives in
    ## the trace alone. Without this marker the second panel is labelled for a variant a
    ## reader cannot see, which is worse than not drawing it.
    geom_point(data = A[A$mixed, , drop = FALSE], aes(proto_pos, y_obs * 1.75),
               shape = 18, size = 1.3, colour = "#7570B3", inherit.aes = FALSE) +
    facet_wrap(~colony, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = .TR_CHAN, name = NULL, breaks = names(.TR_CHAN),
                        na.value = "grey60") +
    scale_x_continuous(breaks = seq(0, 10, 5), minor_breaks = NULL) +
    labs(x = "protospacer position", y = NULL) +
    theme_fig(9) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          panel.grid = element_blank(),
          strip.text = element_text(size = 7, hjust = 0),
          strip.background = element_blank(),
          legend.position = "bottom", legend.margin = margin(t = -4),
          legend.key.size = unit(7, "pt"), legend.text = element_text(size = 7),
          plot.margin = margin(4, 4, 2, 2))
}

## A standalone-run block that wrote the panel to plots/ stood here. This file is a
## PANEL: figures/supp/figS_ipl1.R sources it and composes the result. Nothing read
## the plots/ copy, and ms_plots() does not exist in this tree.
