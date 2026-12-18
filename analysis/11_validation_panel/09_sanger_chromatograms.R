## Trace chromatograms over the protospacer, one panel per colony, one PNG per
## target, plus a single multi-page PDF carrying every target for the supplement.
##
## ms_final4: ported from ms_final3, where the PNGs that were sitting in
## ms_final4/plots/ had been copied from. That copy was 14 targets; APC11_2 and
## YRB1_2 had no trace figure at all. Every colony in per_colony_calls.csv is drawn
## here, so the trace set and the genotype calls cannot disagree about which colonies
## exist: the script stops if a target in the calls table produces no page.
##
## Every trace is resampled onto a shared protospacer-position axis by
## interpolating between called peak centres. Raw scan coordinates differ from
## trace to trace, so plotting them directly would leave each facet on its own
## x scale and the position markers would not line up. Traces are drawn in
## guide-strand orientation, and the reference and observed bases are printed
## under each panel.
source("load_frozen.R")

suppressMessages({
  library(sangerseqR); library(Biostrings); library(pwalign); library(ggplot2)
  library(BSgenome.Scerevisiae.UCSC.sacCer3)
})

## The vendored traces, see 05. The per-target PNGs sit beside the multi-page PDF they
## compose, which is where a reader of the figures looks. NEITHER IS DEPOSITED: the
## supplement offers the .ab1 files themselves, as table_S8_sanger_traces.zip, built by
## 12_trace_archive.R. These renderings are for the figures only.
AB1_ROOT <- ms_external("sanger", "ab1")
RES_DIR  <- ms_results("11_validation_panel", "05_sanger_genotyping")
PLOT_DIR <- file.path(.MS5_ROOT, "figures_final", "supplementary", "chromatograms")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)
TRACE_CACHE <- file.path(RES_DIR, "traces")
dir.create(TRACE_CACHE, showWarnings = FALSE, recursive = TRUE)

GENOME   <- BSgenome.Scerevisiae.UCSC.sacCer3
FLANK    <- 6        # bases either side of the protospacer to draw
EDIT_WIN <- 4:8
## Four clearly separable colours used for BOTH the trace and the base letters.
## The conventional ABI black for G is unreadable as a letter, so G is purple.
CHAN     <- c(A = "#33A02C", C = "#1F78B4", G = "#6A3D9A", T = "#E31A1C")

## NOT `panel`: this script sources figures/_setup.R below for add_variant_label()
## and name_scr1(), and that file defines panel() -- the helper that resolves a panel
## script by name. Sourcing it into the global environment SHADOWED this table with a
## function, and the merge below died with "cannot coerce class function to a
## data.frame". The collision arrived with the figures/ restructure, which is when
## panel() was introduced.
pnl <- read.csv(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                            "validation_guide_estimates.csv"), stringsAsFactors = FALSE)
prim  <- read.csv(file.path(ms_results("11_validation_panel", "02_primer_design"),
                            "validation_primers.csv"), stringsAsFactors = FALSE)
sheet <- read.csv(file.path(RES_DIR, "sample_sheet.csv"),      stringsAsFactors = FALSE)
col   <- read.csv(file.path(RES_DIR, "per_colony_calls.csv"),  stringsAsFactors = FALSE)
sheet$read_id <- paste(sheet$run, sheet$sample, sep = ":")
sheet$path    <- file.path(AB1_ROOT, sheet$run, sheet$file)
sheet <- sheet[sheet$read_id %in% col$read_id, ]
stopifnot(all(file.exists(sheet$path)))

amp_of <- do.call(rbind, lapply(seq_len(nrow(prim)), function(i)
  data.frame(label = strsplit(prim$amplicon[i], "\\+")[[1]], chrom = prim$chrom[i],
             amp_start = prim$amp_start[i], amp_end = prim$amp_end[i], stringsAsFactors = FALSE)))

## ---- variant names, the same ones Figure 2 prints ---------------------------
## NOT the panel file's own aa_change column. That is the raw concatenated form
## ("QD326;327QN" for IPL1_2) and it is EMPTY for the two noncoding targets, which left
## scR1's pages identified by tube label alone. add_variant_label() is what the volcano,
## the plate-reader panel and Figure 2 all name variants with, and name_scr1() resolves
## the two scR1 cultures to the substitutions each installs -- both live in
## figures/_setup.R precisely so every panel names a strain the same way.
source(file.path(.MS5_ROOT, "figures", "_setup.R"))
.key <- merge(data.table::as.data.table(pnl)[, .(label, guide)],
              add_variant_label(load_screen())[, .(guide, aa)], by = "guide")
.key <- name_scr1(unique(.key, by = "label"))
VNAME <- stats::setNames(.key$aa, .key$label)
.miss <- setdiff(unique(col$label), names(VNAME))
if (length(.miss)) stop("[09] no Figure 2 label for: ", paste(.miss, collapse = ", "))

geom <- function(lab) {
  p <- pnl[pnl$label == lab, ][1, ]; a <- amp_of[amp_of$label == lab, ][1, ]
  ref <- as.character(getSeq(GENOME, a$chrom, a$amp_start, a$amp_end))
  proto <- substr(p$guidePAM, 1, nchar(p$guidePAM) - 3)
  hp <- start(matchPattern(DNAString(proto), DNAString(ref)))
  hm <- start(matchPattern(reverseComplement(DNAString(proto)), DNAString(ref)))
  plus <- length(hp) == 1; off <- if (plus) hp else hm
  idx  <- (1 - FLANK):(23 + FLANK)
  gpos <- if (plus) a$amp_start + off - 1 + (idx - 1) else a$amp_start + off - 1 + 19 - (idx - 1)
  ai   <- gpos - a$amp_start + 1
  ok   <- ai >= 1 & ai <= nchar(ref)
  rb   <- rep(NA_character_, length(idx))
  bp   <- substring(ref, ai[ok], ai[ok])
  rb[ok] <- if (plus) bp else as.character(complement(DNAStringSet(bp)))
  ed   <- as.integer(sapply(strsplit(strsplit(p$vcf_id, ";")[[1]], ":"), `[`, 2))
  list(ref = ref, amp_start = a$amp_start, plus = plus, idx = idx, gpos = gpos,
       ref_base = rb, intended = idx[gpos %in% ed], aa = p$aa_change,
       conseq = p$CONSEQUENCE, vcf = p$vcf_id, n_edits = length(ed))
}

pos_map <- function(aln) {
  pc <- strsplit(as.character(pattern(aln)), "")[[1]]
  sc <- strsplit(as.character(subject(aln)), "")[[1]]
  pi <- cumsum(pc != "-") + start(pattern(aln)) - 1L
  si <- cumsum(sc != "-") + start(subject(aln)) - 1L
  k <- pc != "-" & sc != "-"
  setNames(pi[k], as.character(si[k]))
}

trace_for <- function(path, tg) {
  sg  <- makeBaseCalls(sangerseq(read.abif(path)), ratio = 0.20)
  sq  <- as.character(primarySeq(sg, string = TRUE)); n <- nchar(sq)
  sec <- as.character(secondarySeq(sg, string = TRUE))
  tm  <- traceMatrix(sg); colnames(tm) <- c("A","C","G","T")
  ppm <- peakPosMatrix(sg)
  pk  <- suppressWarnings(apply(ppm, 1, function(r) if (all(is.na(r))) NA else mean(r, na.rm = TRUE)))

  refD <- DNAString(tg$ref)
  af <- pairwiseAlignment(DNAString(sq), refD, type = "local")
  rc <- as.character(reverseComplement(DNAString(sq)))
  ar <- pairwiseAlignment(DNAString(rc), refD, type = "local")
  flip <- score(ar) > score(af); aln <- if (flip) ar else af
  sq_or  <- if (flip) rc else sq
  sec_or <- if (flip) as.character(reverseComplement(DNAString(gsub("[^ACGTN]", "N", sec)))) else sec

  pm <- pos_map(aln)
  ai <- tg$gpos - tg$amp_start + 1
  bi_or <- pm[as.character(ai)]                    # oriented basecall index
  if (sum(!is.na(bi_or)) < 6) return(NULL)
  bi <- if (flip) n - bi_or + 1L else bi_or        # original basecall index
  sc_pos <- pk[bi]                                 # scan coordinate of each position
  keep <- !is.na(sc_pos)
  if (sum(keep) < 6) return(NULL)

  ## scan window covering the drawn positions
  lo <- max(1, floor(min(sc_pos[keep])) - 8)
  hi <- min(nrow(tm), ceiling(max(sc_pos[keep])) + 8)
  xs <- lo:hi
  ## interpolate scan -> protospacer position, so all traces share one axis
  ord <- order(sc_pos[keep])
  xx  <- sc_pos[keep][ord]; yy <- tg$idx[keep][ord]
  ppos <- approx(xx, yy, xout = xs, rule = 2)$y

  ## Put trace and basecalls on the GUIDE strand, which is what the protospacer
  ## numbering and the reference row use. traceMatrix channels are read-native;
  ## sq_or is plus-strand because it was oriented onto the plus-strand amplicon.
  comp1 <- function(b) c(A="T", C="G", G="C", T="A", N="N")[b]
  net_comp <- xor(flip, !tg$plus)          # read-native -> guide strand
  sl <- tm[xs, , drop = FALSE]
  df <- data.frame(x = rep(ppos, 4),
                   channel = rep(if (net_comp) c("T","G","C","A") else c("A","C","G","T"),
                                 each = length(xs)),
                   signal = as.vector(sl))
  ob <- substring(sq_or, bi_or[keep], bi_or[keep])
  sb <- substring(sec_or, bi_or[keep], bi_or[keep])
  if (!tg$plus) { ob <- unname(comp1(ob)); sb <- unname(comp1(sb)) }
  ann <- data.frame(proto_pos = tg$idx[keep],
                    ref_base  = tg$ref_base[keep],
                    obs_base  = ob,
                    sec_base  = sb,
                    stringsAsFactors = FALSE)
  ann$mismatch <- !is.na(ann$ref_base) & ann$obs_base != ann$ref_base
  ann$mixed    <- ann$sec_base %in% c("A","C","G","T") & ann$sec_base != ann$obs_base
  list(df = df, ann = ann, ymax = max(sl, na.rm = TRUE))
}

targets <- sort(unique(sheet$label))
if (!setequal(targets, unique(col$label)))
  stop("[09] the sample sheet and per_colony_calls.csv disagree on which targets exist: ",
       paste(symdiff <- setdiff(union(targets, col$label),
                                intersect(targets, col$label)), collapse = ", "))
PAGES <- list()   # collected for the combined supplementary PDF
for (lab in targets) {
  tg <- geom(lab)
  rows <- sheet[sheet$label == lab, ]
  D <- list(); A <- list()
  for (i in seq_len(nrow(rows))) {
    tr <- tryCatch(trace_for(rows$path[i], tg), error = function(e) NULL)
    if (is.null(tr)) next
    id <- paste(rows$run[i], rows$well[i])
    tr$df$colony <- id; tr$ann$colony <- id; tr$ann$ymax <- tr$ymax
    D[[id]] <- tr$df; A[[id]] <- tr$ann
  }
  if (!length(D)) next
  D <- do.call(rbind, D); A <- do.call(rbind, A)
  ## letter rows sit below zero, scaled to each panel's own signal height
  A$y_ref <- -0.12 * A$ymax
  A$y_obs <- -0.30 * A$ymax

  ## CACHE THE ASSEMBLED TABLES -- FOR THE TARGETS A FIGURE ACTUALLY REDRAWS.
  ## Reading and aligning .ab1 traces is the expensive part of this script and needs
  ## sangerseqR, Biostrings, pwalign and a BSgenome; a figure that wants one of these
  ## colonies should not pay that or re-implement it. The tables carry everything a
  ## panel needs: the trace, the reference and basecall rows, the mismatch and
  ## mixed-peak flags, and the per-colony signal height.
  ##
  ## IT USED TO CACHE ALL SIXTEEN, 2026-10-21. Only IPL1 is ever read -- by
  ## figures/supp/panels/figS_ipl1_traces.R -- and the other fifteen were 1 MB of
  ## results/ that nothing opened. Nothing is lost by not writing them: the 152 .ab1
  ## files are vendored under data/external/sanger/ab1, so a panel for another target
  ## is this one line plus a re-run.
  ##
  ## WHAT THE SUPPLEMENT DEPOSITS IS NOT WRITTEN HERE. manuscript.Rmd promises the raw
  ## traces for all colonies, and those are the .ab1 files, selected and given a
  ## manifest by 12_trace_archive.R as table_S8_sanger_traces.zip. The per-target PNGs
  ## and the multi-page PDF written below are renderings for the figures and are not
  ## deposited at all; they are still produced for EVERY target.
  ## qs2, not saveRDS: it is what data/frozen and every other cache in the tree use,
  ## it round-trips this object identically, and it is 58% of the size.
  TRACE_CACHE_LABELS <- "IPL1"
  if (lab %in% TRACE_CACHE_LABELS)
    qs2::qs_save(list(D = D, A = A, tg = tg, label = lab, vname = VNAME[[lab]]),
                 file.path(TRACE_CACHE, paste0("traces_", lab, ".qs")))


  p <- ggplot() +
    annotate("rect", xmin = min(EDIT_WIN) - 0.5, xmax = max(EDIT_WIN) + 0.5,
             ymin = -Inf, ymax = Inf, fill = "grey55", alpha = 0.16) +
    geom_vline(xintercept = tg$intended, colour = "grey20", linetype = 2, linewidth = 0.4) +
    geom_line(data = D, aes(x, signal, colour = channel), linewidth = 0.3) +
    geom_text(data = A, aes(proto_pos, y_ref, label = ref_base, colour = ref_base),
              size = 2.3, fontface = 3, show.legend = FALSE) +
    geom_text(data = A, aes(proto_pos, y_obs, label = obs_base, colour = obs_base),
              size = 2.6, fontface = 2, show.legend = FALSE) +
    geom_tile(data = A[A$mismatch, , drop = FALSE],
              aes(proto_pos, y_obs, width = 0.9, height = abs(y_obs) * 0.42),
              fill = NA, colour = "grey20", linewidth = 0.25, inherit.aes = FALSE) +
    geom_point(data = A[A$mixed, , drop = FALSE], aes(proto_pos, y_obs * 1.55),
               shape = 18, size = 0.9, colour = "#7570B3", inherit.aes = FALSE) +
    facet_wrap(~colony, ncol = 2, scales = "free_y") +
    scale_colour_manual(values = CHAN, name = NULL, breaks = names(CHAN),
                        na.value = "grey60") +
    scale_x_continuous(breaks = seq(-5, 25, 5), minor_breaks = NULL,
                       limits = c(1 - FLANK, 23 + FLANK)) +
    labs(x = "protospacer position   (grey row = sacCer3 reference, bold row = basecall)",
         y = NULL,
         ## Figure 2's name for the strain, so a reader carries one name across the
         ## manuscript. The tube label stays in parentheses: it is the key into the
         ## sample sheet and the .ab1 filenames, and it is the only way back to the
         ## raw traces. n_edits is on the page because a guide programming three bases
         ## is a haplotype, and "complete" on these pages means all three.
         title = paste0(VNAME[[lab]], "   (", tg$n_edits,
                        if (tg$n_edits == 1) " programmed base" else " programmed bases",
                        "; culture ", lab, ")"),
         subtitle = "grey band = positions 4-8; dashed line = intended edit; italic row = reference, bold row = basecall, boxed = differs from reference, diamond = mixed peak") +
    theme_bw(base_size = 8) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          axis.text.y = element_blank(), axis.ticks.y = element_blank())
  nrw <- ceiling(length(unique(D$colony)) / 2)
  ggsave(file.path(PLOT_DIR, paste0("chromatogram_", lab, ".png")),
         p, width = 11, height = max(3, 1.7 * nrw), dpi = 200, limitsize = FALSE)
  PAGES[[lab]] <- list(plot = p, h = max(3, 1.7 * nrw), n = length(unique(D$colony)))
  cat("wrote", lab, "-", length(unique(D$colony)), "colonies\n")
}

missing <- setdiff(targets, names(PAGES))
if (length(missing))
  stop("[09] no trace page produced for: ", paste(missing, collapse = ", "))

## ---- combined supplementary PDF -----------------------------------------------
## One page per target, in panel order rather than alphabetical, so the traces run in
## the same order as every other validation-panel table. Pages keep their own height
## because targets carry 5 to 8 colonies; a fixed page would letterbox the short ones.
ord <- pnl$label[order(pnl$panel_order)]
ord <- c(intersect(ord, names(PAGES)), setdiff(names(PAGES), ord))
OUT_PDF <- file.path(.MS5_ROOT, "figures_final", "supplementary",
                     "figS_sanger_traces.pdf")
dir.create(dirname(OUT_PDF), showWarnings = FALSE, recursive = TRUE)
grDevices::cairo_pdf(OUT_PDF, width = 11, height = 9, onefile = TRUE)
for (lab in ord) print(PAGES[[lab]]$plot)
invisible(grDevices::dev.off())

cat(sprintf("\n%d targets, %d colonies drawn\n", length(PAGES),
            sum(vapply(PAGES, `[[`, numeric(1), "n"))))
cat("chromatograms in", PLOT_DIR, "\n")
cat("combined supplement:", OUT_PDF, "\n")
