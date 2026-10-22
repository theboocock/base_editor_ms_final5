## 05_sanger_genotyping.R
## Genotype colony Sanger traces against the validation-panel guides.
## Reads .ab1 traces, aligns each to its reference amplicon (sacCer3), and
## reports per-position base-editing fractions across the protospacer AND the
## flanking sequence, so edits outside the canonical window are not missed.
source("load_frozen.R")

suppressMessages({
  library(sangerseqR); library(Biostrings); library(pwalign)
  library(BSgenome.Scerevisiae.UCSC.sacCer3)
})

## THE TRACES ARE VENDORED, and only the ones that produce a row: 152 of the 192 .ab1
## files in the pipeline repo. The 40 left behind are the ones EXCLUDE drops anyway --
## all 16 of sep1526 and 24 of sep1426, superseded by later reads of the same targets --
## so their absence changes nothing. The EXCLUDE rules below are kept even though they
## now match nothing: they are the record of WHY those traces are not here.
AB1_DIR <- ms_external("sanger", "ab1")
OUT_DIR <- ms_results("11_validation_panel", "05_sanger_genotyping")

GENOME    <- BSgenome.Scerevisiae.UCSC.sacCer3
EDIT_WIN  <- 4:8      # canonical CBE window, protospacer numbering
FLANK     <- 30       # bases scored either side of the protospacer
SEC_RATIO <- 0.20     # secondary-peak calling threshold

## ---- panel reference -------------------------------------------------------
panel <- read.csv(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                            "validation_guide_estimates.csv"), stringsAsFactors = FALSE)
prim  <- read.csv(file.path(ms_results("11_validation_panel", "02_primer_design"),
                            "validation_primers.csv"), stringsAsFactors = FALSE)

amp_of <- do.call(rbind, lapply(seq_len(nrow(prim)), function(i)
  data.frame(label = strsplit(prim$amplicon[i], "\\+")[[1]], amplicon = prim$amplicon[i],
             chrom = prim$chrom[i], amp_start = prim$amp_start[i], amp_end = prim$amp_end[i],
             stringsAsFactors = FALSE)))

## ---- filename -> panel label ----------------------------------------------
LABEL_MAP <- c(APC11 = "APC11_2", POL13 = "POL31", YGR = "YGR079W")
SCR_COL   <- c("09" = "SCR_2", "10" = "SCR_1")   # 8 colonies/guide, smallest effect first
DROP      <- "PF"                                 # plasmid control, not a colony

## Earlier sequencing superseded by a later run for these targets (user call).
## Only the latest run of each is kept.
EXCLUDE <- data.frame(
  run   = c("sep1426", "sep1426", "sep1426", "sep1526"),
  label = c("SSD1",    "IPL1",    "POL31",   "IPL1"),
  stringsAsFactors = FALSE)

## Runs that re-read colonies already sequenced elsewhere (same sample numbers).
## sep2826 re-reads the sep2426 YRB1_2 (041-048) and APC11 (057-064) colonies, the
## two targets the Phred 40 gate in 07 had dropped entirely (29.8 and 13.7).
REPEAT_RUNS <- c("YRB_repeat_0426", "sep2826")

files <- list.files(AB1_DIR, pattern = "\\.ab1$", recursive = TRUE, full.names = TRUE)
sheet <- do.call(rbind, lapply(files, function(f) {
  b    <- sub("\\.ab1$", "", basename(f))
  tok  <- sub("_2026.*", "", sub(".*\\+", "", b))
  well <- sub(".*_", "", b)
  data.frame(file = basename(f), path = f, run = basename(dirname(f)),
             sample = sub("\\+.*", "", b), token = tok,
             well = well, row = substr(well, 1, 1), col = substr(well, 2, 3),
             stringsAsFactors = FALSE)
}))
sheet       <- sheet[sheet$token != DROP, ]
sheet$label <- ifelse(sheet$token %in% names(LABEL_MAP), LABEL_MAP[sheet$token], sheet$token)
is_scr      <- sheet$token == "SCR"
sheet$label[is_scr] <- SCR_COL[sheet$col[is_scr]]
drop_first  <- paste(sheet$run, sheet$label) %in% paste(EXCLUDE$run, EXCLUDE$label)
cat("dropping superseded traces:", sum(drop_first), "\n")
sheet       <- sheet[!drop_first, ]

## colony identity: a repeat run re-reads the same physical colony
sheet$colony_id <- paste(sheet$label, sheet$sample, sep = ":")
sheet$is_repeat <- sheet$run %in% REPEAT_RUNS
dupes <- table(sheet$colony_id)
if (any(dupes > 1)) {
  d <- sheet[sheet$colony_id %in% names(dupes)[dupes > 1], ]
  bad <- d[!d$run %in% c(REPEAT_RUNS, unique(d$run[!d$is_repeat])), ]
  cat("colonies with >1 read:", sum(dupes > 1), "(expected: the repeat run)\n")
}
sheet <- merge(sheet, amp_of, by = "label", all.x = TRUE)

## ---- per-target reference geometry ----------------------------------------
build_target <- function(lab) {
  p  <- panel[panel$label == lab, ][1, ]
  a  <- amp_of[amp_of$label == lab, ][1, ]
  ref_amp <- as.character(getSeq(GENOME, a$chrom, a$amp_start, a$amp_end))
  proto   <- substr(p$guidePAM, 1, nchar(p$guidePAM) - 3)

  hit_p <- start(matchPattern(DNAString(proto), DNAString(ref_amp)))
  hit_m <- start(matchPattern(reverseComplement(DNAString(proto)), DNAString(ref_amp)))
  stopifnot(length(hit_p) + length(hit_m) == 1)
  plus <- length(hit_p) == 1
  off  <- if (plus) hit_p else hit_m

  ## protospacer numbering, extended into the flanks
  idx  <- (1 - FLANK):(20 + FLANK)
  gpos <- if (plus) a$amp_start + off - 1 + (idx - 1)
          else      a$amp_start + off - 1 + 19 - (idx - 1)

  ## guide-strand reference base at every scored position
  ai   <- gpos - a$amp_start + 1
  ok   <- ai >= 1 & ai <= nchar(ref_amp)
  base <- rep(NA_character_, length(idx))
  b_plus <- substring(ref_amp, ai[ok], ai[ok])
  base[ok] <- if (plus) b_plus else as.character(complement(DNAStringSet(b_plus)))

  ed     <- strsplit(p$vcf_id, ";")[[1]]
  ed_pos <- as.integer(sapply(strsplit(ed, ":"), `[`, 2))

  list(label = lab, amplicon = a$amplicon, chrom = a$chrom,
       amp_start = a$amp_start, amp_end = a$amp_end, ref_amp = ref_amp,
       proto = proto, plus = plus, idx = idx, gpos = gpos, ref_base = base,
       intended_idx = idx[gpos %in% ed_pos],
       aa_change = p$aa_change, pct_per_gen = p$pct_per_gen)
}
targets <- setNames(lapply(unique(sheet$label), build_target), unique(sheet$label))

## ---- trace reading ---------------------------------------------------------
read_trace <- function(path, ref_amp) {
  ab  <- read.abif(path)
  qv  <- suppressWarnings(as.integer(ab@data$PCON.2))
  if (!length(qv)) qv <- suppressWarnings(as.integer(ab@data$PCON.1))
  sg  <- makeBaseCalls(sangerseq(ab), ratio = SEC_RATIO)
  seq <- as.character(primarySeq(sg, string = TRUE))
  amp <- peakAmpMatrix(sg)
  colnames(amp) <- c("A", "C", "G", "T")
  if (nrow(amp) != nchar(seq)) return(NULL)

  refD <- DNAString(ref_amp)
  a_f  <- pairwiseAlignment(DNAString(seq), refD, type = "local")
  rc   <- as.character(reverseComplement(DNAString(seq)))
  a_r  <- pairwiseAlignment(DNAString(rc),  refD, type = "local")
  flip <- score(a_r) > score(a_f)
  if (flip) {
    seq <- rc
    amp <- amp[nrow(amp):1, c("T", "G", "C", "A")]
    colnames(amp) <- c("A", "C", "G", "T")
  }
  aln <- if (flip) a_r else a_f
  ## quality is read-level: PCON indexes the original basecalls, which
  ## makeBaseCalls may renumber, so it is not mapped per position here.
  list(seq = seq, amp = amp, aln = aln, flipped = flip, score = score(aln),
       n_N = sum(strsplit(seq, "")[[1]] == "N"), len = nchar(seq),
       mean_Q = if (length(qv)) round(mean(qv, na.rm = TRUE), 1) else NA_real_,
       q20_bases = if (length(qv)) sum(qv >= 20, na.rm = TRUE) else NA_integer_)
}

pos_map <- function(aln) {
  pc <- strsplit(as.character(pattern(aln)), "")[[1]]
  sc <- strsplit(as.character(subject(aln)), "")[[1]]
  pi <- cumsum(pc != "-") + start(pattern(aln)) - 1L
  si <- cumsum(sc != "-") + start(subject(aln)) - 1L
  keep <- pc != "-" & sc != "-"
  setNames(pi[keep], as.character(si[keep]))
}

region_of <- function(k) ifelse(k >= 1 & k <= 20, "protospacer",
                        ifelse(k >= 21 & k <= 23, "PAM",
                        ifelse(k < 1, "upstream", "downstream")))

## ---- main loop -------------------------------------------------------------
per_pos <- list(); qc <- list()
for (i in seq_len(nrow(sheet))) {
  s  <- sheet[i, ]; tg <- targets[[s$label]]
  tr <- tryCatch(read_trace(s$path, tg$ref_amp), error = function(e) NULL)

  base_qc <- s[, c("run","file","sample","label","well","colony_id","is_repeat")]
  if (is.null(tr) || tr$len < 100) {
    qc[[i]] <- data.frame(base_qc, len = ifelse(is.null(tr), NA, tr$len), pct_N = NA,
                          mean_Q = NA, q20_bases = NA,
                          aln_score = NA, read_is_revcomp = NA, proto_covered = 0L,
                          flank_covered = 0L, status = "FAILED_READ")
    next
  }
  pm  <- pos_map(tr$aln)
  ai  <- tg$gpos - tg$amp_start + 1
  rp  <- pm[as.character(ai)]
  in_proto <- tg$idx >= 1 & tg$idx <= 20
  cov  <- sum(!is.na(rp[in_proto]))

  qc[[i]] <- data.frame(base_qc, len = tr$len, pct_N = round(100 * tr$n_N / tr$len, 1),
                        mean_Q = tr$mean_Q, q20_bases = tr$q20_bases,
                        aln_score = round(tr$score), read_is_revcomp = tr$flipped,
                        proto_covered = cov, flank_covered = sum(!is.na(rp)),
                        status = ifelse(cov == 20, "OK",
                                 ifelse(cov == 0, "NO_ALIGNMENT", "PARTIAL")))
  if (cov == 0) next

  keep <- which(!is.na(rp) & !is.na(tg$ref_base))
  amps <- tr$amp[rp[keep], , drop = FALSE]
  if (!tg$plus) amps <- amps[, c("T", "G", "C", "A"), drop = FALSE]
  colnames(amps) <- c("A", "C", "G", "T")
  tot <- rowSums(amps); fr <- amps / ifelse(tot > 0, tot, NA)
  rb  <- tg$ref_base[keep]

  per_pos[[i]] <- data.frame(
    run = s$run, sample = s$sample, colony_id = s$colony_id, is_repeat = s$is_repeat,
    label = s$label, well = s$well,
    proto_pos = tg$idx[keep], region = region_of(tg$idx[keep]),
    ref_base = rb, in_window = tg$idx[keep] %in% EDIT_WIN,
    intended = tg$idx[keep] %in% tg$intended_idx,
    genomic_pos = tg$gpos[keep],
    frac_A = fr[, "A"], frac_C = fr[, "C"], frac_G = fr[, "G"], frac_T = fr[, "T"],
    edit_frac = ifelse(rb == "C", fr[, "T"] / (fr[, "C"] + fr[, "T"]), NA_real_),
    row.names = NULL)
}

qc_df  <- do.call(rbind, qc)
pos_df <- do.call(rbind, per_pos)

write.csv(sheet[, c("run","sample","file","token","label","well","row","col",
                    "colony_id","is_repeat","amplicon","chrom")],
          file.path(OUT_DIR, "sample_sheet.csv"), row.names = FALSE)
write.csv(qc_df,  file.path(OUT_DIR, "qc_reads.csv"),     row.names = FALSE)
write.csv(pos_df, file.path(OUT_DIR, "per_position.csv"), row.names = FALSE)

cat("\n=== QC ===\n"); print(table(qc_df$status))
cat("\nreads scored:", length(unique(paste(pos_df$run, pos_df$sample))), "\n")
cat("positions scored per read (protospacer +/-", FLANK, "):", length(targets[[1]]$idx), "\n")
cat("written to", OUT_DIR, "\n")
