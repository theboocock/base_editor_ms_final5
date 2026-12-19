## Genotype the coupled-CRISPR (Cas9 + HDR) IPL1 colonies from their Sanger traces.
##
## Why this is a separate script from 05_sanger_genotyping.R. That one genotypes
## BASE-EDITED colonies: it works in protospacer coordinates, scores per-position C->T
## fractions across the canonical window, and asks how much of the programmed edit took.
## These colonies were not base edited. A double-strand break was repaired from one of two
## synthetic templates, so the only question is which template the colony carries, and
## whether anything else in the amplicon changed. Different question, different call.
##
## The two templates (materials and methods; table S3), both repaired from the same cut
## made by guide GGCGAATGGGATATTCTCCA:
##   nonsense  "IPL-N-*"       chrXVI 157495 C>T and 157496 C>T   codon 33 TGG>TAA (W33*)
##   silent    "IPL-Silent-*"  chrXVI 157492 T>A and 157494 T>G   codon 34 AGA>CGT
##
## These traces were unread until now (2026-12-17). The .ab1 files have sat in
## data/external/sanger/nov0326_ipl1_hdr since November and nothing in the repository
## opened them, so the methods sentence "all sequenced colonies carried the programmed
## template and no other difference across the sequenced amplicon" rested on a result
## that existed only in a lab notebook. This script is that sentence's evidence.
##
## Reads:  data/external/sanger/nov0326_ipl1_hdr/*.ab1, sacCer3
## Output: results/11_validation_panel/11_ipl1_hdr_genotyping/per_colony_calls.csv
source("load_frozen.R")

suppressMessages({
  library(sangerseqR); library(Biostrings); library(pwalign)
  library(BSgenome.Scerevisiae.UCSC.sacCer3)
})

AB1_DIR <- ms_external("sanger", "nov0326_ipl1_hdr")
OUT_DIR <- ms_results("11_validation_panel", "11_ipl1_hdr_genotyping")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

GENOME <- BSgenome.Scerevisiae.UCSC.sacCer3
CHROM  <- "chrXVI"
## The amplicon the base-editing panel already uses for this locus: the HDR colonies were
## sequenced with the same IPL1 primer, so the same window applies.
AMP_START <- 157214
AMP_END   <- 157709

## Programmed positions, genomic (plus-strand) coordinates and the plus-strand base each
## template installs. Reference bases are asserted against sacCer3 below, so a wrong
## coordinate fails loudly instead of silently calling every colony wild type.
PROG <- data.frame(
  pos      = c(157492, 157494, 157495, 157496),
  ref      = c("T",    "T",    "C",    "C"),
  nonsense = c("T",    "T",    "T",    "T"),   # 157495/6 C>T; 157492/4 unchanged
  silent   = c("A",    "G",    "C",    "C"),   # 157492 T>A, 157494 T>G; 157495/6 unchanged
  stringsAsFactors = FALSE)

MIN_Q    <- 20    # per-base Phred floor for calling a programmed position
TRIM_Q   <- 20    # Phred floor for the "anything else changed" scan
## END MARGIN, and why it is not optional. Without it the scan reports a mismatch at
## chrXVI:157262 in IPL-N-3 and IPL-Silent-2 and in no other colony -- and those are
## exactly the two reads whose alignment reaches back to 157261, so the position is the
## second base in from the read edge. The other eight reads start at 157266-157268 and
## never score it. One base called differently by the only two traces that see it, at the
## very edge of both, is trace-start noise; Phred stays high there because the quality
## model has not yet caught up with the peak spacing. Dropping a margin at each end is
## the standard remedy and it costs nothing here: the programmed positions sit ~230 bases
## from the nearest end.
END_MARGIN <- 15  # scored bases ignored at each end of the alignment

ref_amp <- as.character(getSeq(GENOME, CHROM, AMP_START, AMP_END))
stopifnot(identical(
  substring(ref_amp, PROG$pos - AMP_START + 1, PROG$pos - AMP_START + 1), PROG$ref))

## ---- trace -> aligned basecall ---------------------------------------------
## Local alignment of the primary basecall to the amplicon, trying both orientations and
## keeping the better score. Sanger reads of a PCR product come off whichever strand the
## primer sits on, and these were read with a single primer, so orientation is fixed in
## practice -- but deciding it from the alignment costs nothing and documents itself.
align_trace <- function(path) {
  ab   <- read.abif(path)
  sq   <- sangerseq(ab)
  call <- as.character(primarySeq(sq))
  qual <- ab@data$PCON.2
  if (length(qual) != nchar(call)) qual <- rep(NA_integer_, nchar(call))

  try_one <- function(s, q) {
    a <- pairwiseAlignment(DNAString(s), DNAString(ref_amp), type = "local",
                           ## baseOnly = FALSE: basecalls carry IUPAC ambiguity codes at
                           ## noisy positions and a 4x4 matrix throws "key not in lookup
                           ## table" on the first N it meets.
                           substitutionMatrix = nucleotideSubstitutionMatrix(1, -1, FALSE),
                           gapOpening = 10, gapExtension = 2)
    list(aln = a, score = score(a), seq = s, qual = q)
  }
  fwd <- try_one(call, qual)
  rc  <- try_one(as.character(reverseComplement(DNAString(call))), rev(qual))
  best <- if (rc$score > fwd$score) rc else fwd
  best$revcomp <- rc$score > fwd$score
  best
}

## Walk the alignment and return, for every genomic position it covers, the read's base
## and its Phred score. Insertions in the read are skipped; deletions give NA.
map_positions <- function(best) {
  a <- best$aln
  ps <- as.character(pattern(a)); ss <- as.character(subject(a))
  p_i <- start(pattern(a)) - 1
  s_i <- start(subject(a)) - 1
  gpos <- integer(0); gbase <- character(0); gq <- integer(0)
  for (k in seq_len(nchar(ps))) {
    pc <- substr(ps, k, k); sc <- substr(ss, k, k)
    if (pc != "-") p_i <- p_i + 1
    if (sc != "-") {
      s_i <- s_i + 1
      gpos  <- c(gpos,  AMP_START + s_i - 1)
      gbase <- c(gbase, if (pc == "-") NA_character_ else pc)
      gq    <- c(gq,    if (pc == "-") NA_integer_ else
                        if (is.na(best$qual[p_i])) NA_integer_ else best$qual[p_i])
    }
  }
  data.frame(pos = gpos, base = gbase, qual = gq, stringsAsFactors = FALSE)
}

files <- sort(list.files(AB1_DIR, pattern = "\\.ab1$", full.names = TRUE))
stopifnot(length(files) > 0)
cat("[ipl1-hdr] traces:", length(files), "\n")

rows <- lapply(files, function(f) {
  b      <- sub("\\.ab1$", "", basename(f))
  sample <- sub("\\+.*", "", b)                       # IPL-N-1, IPL-Silent-Control, ...
  arm    <- if (grepl("^IPL-N", sample)) "nonsense" else "silent"
  is_ctl <- grepl("Control$", sample)

  best <- align_trace(f)
  m    <- map_positions(best)

  prog <- merge(PROG, m, by = "pos", all.x = TRUE)
  prog <- prog[order(prog$pos), ]
  obs  <- prog$base
  usable <- !is.na(obs) & !is.na(prog$qual) & prog$qual >= MIN_Q

  matches <- function(target) all(usable) && identical(obs, prog[[target]])
  call <- if (matches("nonsense")) "NONSENSE_TEMPLATE"
          else if (matches("silent")) "SILENT_TEMPLATE"
          else if (all(usable) && identical(obs, prog$ref)) "WILD_TYPE"
          else if (!all(usable)) "LOW_QUALITY"
          else "OTHER"

  ## Anything else different across the amplicon? Only high-quality, non-programmed
  ## positions count: trace ends are noisy and would otherwise invent mismatches.
  keep <- seq_len(nrow(m))
  keep <- keep[keep > END_MARGIN & keep <= nrow(m) - END_MARGIN]
  mi <- m[keep, ]
  mm <- mi[!is.na(mi$base) & !is.na(mi$qual) & mi$qual >= TRIM_Q & !(mi$pos %in% PROG$pos), ]
  ref_at <- substring(ref_amp, mm$pos - AMP_START + 1, mm$pos - AMP_START + 1)
  other  <- mm$pos[mm$base != ref_at]

  data.frame(
    file = basename(f), sample = sample, arm = arm, is_control = is_ctl,
    read_is_revcomp = best$revcomp,
    aln_start = min(m$pos), aln_end = max(m$pos), n_scored = nrow(mm),
    base_157492 = obs[1], base_157494 = obs[2],
    base_157495 = obs[3], base_157496 = obs[4],
    q_min_programmed = suppressWarnings(min(prog$qual, na.rm = TRUE)),
    call = call,
    n_other_mismatches = length(other),
    other_mismatch_pos = if (length(other)) paste(other, collapse = ";") else "",
    stringsAsFactors = FALSE)
})

out <- do.call(rbind, rows)
out <- out[order(out$arm, out$sample), ]
write.csv(out, file.path(OUT_DIR, "per_colony_calls.csv"), row.names = FALSE)

cat("[ipl1-hdr] calls:\n"); print(table(out$arm, out$call))
cat("[ipl1-hdr] colonies with another mismatch:", sum(out$n_other_mismatches > 0), "\n")
cat("[ipl1-hdr] wrote", file.path(OUT_DIR, "per_colony_calls.csv"), "\n")
