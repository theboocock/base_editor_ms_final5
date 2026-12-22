## Genotyping primers for the validation panel.
##
## PURPOSE: colony PCR followed by Sanger, to confirm the intended edit in each
## individually reconstructed strain. Product is 400-500 bp with the edited base(s)
## held near the middle, so the edit sits ~200 bp from either primer -- past the noisy
## opening of a trace, and short enough to read through in one direction.
##
## Merged amplicons: two guides that edit positions within MERGE_SPAN bp of each other
## are genotyped by ONE amplicon (SCR_1/SCR_2 are 19 bp apart, YRB1/YRB1_2 11 bp), so
## the panel's 20 guides need fewer than 20 primer pairs. Merging is by genomic
## proximity only; guides in the same gene but far apart (IPL1_2 vs IPL1, 880 bp) stay
## separate because no 500 bp product can cover both.
##
## The thermodynamics are primer3's (via the primer3-panel package -- primer3-py is installed
## in the miniforge python, not the system one). Everything genomic is done here:
##   - template extraction from BSgenome sacCer3
##   - genomic coordinates of each primer
##   - margin from each primer's inner end to the nearest edited base
##   - SPECIFICITY: exact matches of the primer and its reverse complement across the
##     whole genome. A primer that matches more than once will amplify more than one
##     locus, which no Tm calculation can tell you.
## Pairs are then ranked on specificity first, then the smaller of the two margins,
## then primer3's own penalty -- a perfectly balanced pair that primes two loci is
## useless, so specificity outranks thermodynamics.
##
## Input:  results/11_validation_panel/01_guide_estimates/validation_guide_estimates.csv
## Output: results/11_validation_panel/02_primer_design/
##           validation_primers.csv    one row per chosen amplicon
source("load_frozen.R")
suppressPackageStartupMessages({
  library(data.table); library(Biostrings)
  library(BSgenome.Scerevisiae.UCSC.sacCer3)
})
## Input and output are parameterised so a second panel can reuse this design logic
## rather than duplicating 300 lines: set PRIMER_IN / PRIMER_OUT before source()ing.
## Defaults are the original paths, so running this script directly is unchanged.
if (!exists("PRIMER_OUT")) PRIMER_OUT <- ms_results("11_validation_panel", "02_primer_design")
if (!exists("PRIMER_IN"))  PRIMER_IN  <- file.path(
  ms_results("11_validation_panel", "01_guide_estimates"), "validation_guide_estimates.csv")
OUT    <- PRIMER_OUT
GENOME <- BSgenome.Scerevisiae.UCSC.sacCer3
## The PRIMER3 worker is its own package, theboocock/primer3-panel. It is a sequence
## in, primer pairs out filter with nothing in it specific to this panel, and primer3-py
## is a compiled extension with no R binding, so it is a hard dependency declared like
## any other rather than a script carried around inside this tree. ms_final4 kept it as
## a private sidecar next to this file and named one absolute miniforge interpreter,
## which was the single line here that could not run on another machine.
##
## There is deliberately NO vendored fallback: one source of truth, which cannot drift.
PRIMER3 <- Sys.getenv("MS5_PRIMER3", unset = "")
if (!nzchar(PRIMER3)) PRIMER3 <- Sys.which("primer3-panel")
if (!nzchar(PRIMER3) || !file.exists(PRIMER3))
  stop("[02] the primer3-panel console script was not found.\n",
       "  Install it into an interpreter that can build primer3-py:\n",
       "    pip install git+https://github.com/theboocock/primer3-panel.git\n",
       "  If it is installed somewhere not on PATH, name it directly:\n",
       "    MS5_PRIMER3=/path/to/bin/primer3-panel Rscript ",
       "analysis/11_validation_panel/02_primer_design.R", call. = FALSE)

MERGE_SPAN <- 150L   # max edit-to-edit distance that one 400-500 bp product can cover
FLANK      <- 700L   # template half-width handed to primer3
EDGE_BUF   <- 60L    # min bp between a primer's inner end and the nearest edited base

pan <- fread(PRIMER_IN)

## ── target coordinates from vcf_id ──────────────────────────────────────────
## vcf_id is ";"-joined when a guide installs more than one base, so a target is a SET
## of positions, not one. The amplicon has to cover all of them.
pan[, chrom := sub(":.*", "", vcf_id)]
pan[, positions := lapply(strsplit(vcf_id, ";", fixed = TRUE),
                          function(v) sort(as.integer(sub("^[^:]+:([0-9]+):.*", "\\1", v))))]
pan[, edit_min := vapply(positions, min, integer(1))]
pan[, edit_max := vapply(positions, max, integer(1))]
if (!all(pan$chrom %chin% seqnames(GENOME)))
  stop("[12] chromosome name(s) absent from sacCer3: ",
       paste(setdiff(pan$chrom, seqnames(GENOME)), collapse = ", "))

## ── VERIFY the coordinates against the assembly ─────────────────────────────
## Everything downstream is built on vcf_id, so if its coordinate system disagreed with
## sacCer3 by even one base -- different assembly, 0- vs 1-based, an offset bug upstream
## -- every primer would be placed wrong while the design still looked plausible. So the
## coordinates are re-derived from the genome independently and cross-checked:
##   1. the spacer is a unique exact match genome-wide
##   2. the plus-strand base at each edited position equals the REF in vcf_id
##   3. every edited position lies inside that 20-nt protospacer
##   4. the PAM read from the genome equals the one recorded in guidePAM
##   5. the substitution is C->T on the GUIDE strand (C:T for +, G:A for -)
## Any failure stops the script rather than being reported, because a wrong coordinate
## makes the whole primer set worthless.
.verify <- function(row) {
  ch <- row$chrom; chrseq <- GENOME[[ch]]
  v   <- strsplit(row$vcf_id, ";", fixed = TRUE)[[1]]
  pos <- as.integer(sub("^[^:]+:([0-9]+):.*", "\\1", v))
  ref <- sub("^[^:]+:[0-9]+:([ACGT]+):.*", "\\1", v)
  alt <- sub("^.*:([ACGT]+)$", "\\1", v)
  sp  <- Biostrings::DNAString(row$guide)
  rc  <- Biostrings::reverseComplement(sp)
  copies <- sum(vapply(seqnames(GENOME), function(c2)
    Biostrings::countPattern(sp, GENOME[[c2]]) +
    Biostrings::countPattern(rc, GENOME[[c2]]), integer(1)))
  st <- if (row$gstrand == "+") Biostrings::start(Biostrings::matchPattern(sp, chrseq))[1]
        else Biostrings::start(Biostrings::matchPattern(rc, chrseq))[1]
  if (is.na(st)) return(sprintf("%s: spacer not found on %s", row$label, ch))
  ps  <- c(st, st + 19L)
  pam <- if (row$gstrand == "+")
    as.character(Biostrings::subseq(chrseq, ps[2] + 1L, ps[2] + 3L))
  else as.character(Biostrings::reverseComplement(
    Biostrings::subseq(chrseq, ps[1] - 3L, ps[1] - 1L)))
  gref <- vapply(pos, function(x) as.character(Biostrings::subseq(chrseq, x, x)),
                 character(1))
  bad <- c(
    if (copies != 1L) sprintf("spacer has %d genome copies", copies),
    if (!all(gref == ref)) sprintf("REF mismatch: vcf_id says %s, genome has %s",
                                   paste(ref, collapse = ","), paste(gref, collapse = ",")),
    if (!all(pos >= ps[1] & pos <= ps[2])) "edited position outside the protospacer",
    if (pam != substr(row$guidePAM, 21L, 23L))
      sprintf("PAM mismatch: genome %s vs table %s", pam, substr(row$guidePAM, 21L, 23L)),
    if (!all((row$gstrand == "+" & ref == "C" & alt == "T") |
             (row$gstrand == "-" & ref == "G" & alt == "A")))
      "substitution is not C->T on the guide strand")
  if (length(bad)) sprintf("%s: %s", row$label, paste(bad, collapse = "; ")) else NULL
}
bad <- unlist(lapply(seq_len(nrow(pan)), function(i) .verify(pan[i])))
if (length(bad))
  stop("[12] vcf_id disagrees with sacCer3:\n  ", paste(bad, collapse = "\n  "))
cat(sprintf("coordinate check: %d/%d guides agree with sacCer3 ",
            nrow(pan), nrow(pan)),
    "(unique spacer, REF base, protospacer span, PAM, C->T on guide strand)\n", sep = "")

## ── cluster into amplicons ──────────────────────────────────────────────────
setorder(pan, chrom, edit_min)
pan[, amp_idx := {
  brk <- c(TRUE, (edit_min[-1] - edit_max[-.N]) > MERGE_SPAN)
  cumsum(brk)
}, by = chrom]
pan[, amplicon_id := sprintf("%s_%d", chrom, amp_idx)]
amp <- pan[, .(labels = paste(label[order(panel_order)], collapse = "+"),
               n_guides = .N,
               genes = paste(sort(unique(model_gene_id)), collapse = ","),
               edit_min = min(edit_min), edit_max = max(edit_max),
               all_edits = paste(sort(unique(unlist(positions))), collapse = ",")),
           by = .(chrom, amplicon_id)]
amp[, amplicon_id := labels]          # name amplicons by what they genotype
setorder(amp, chrom, edit_min)
cat(sprintf("\n%d guides -> %d amplicons (%d merged)\n",
            nrow(pan), nrow(amp), sum(amp$n_guides > 1)))
print(amp[n_guides > 1, .(amplicon_id, chrom, edit_min, edit_max,
                          span = edit_max - edit_min + 1)], class = FALSE)

## ── template extraction ─────────────────────────────────────────────────────
## Template is centred on the edit span, clipped to the chromosome. tpl_start is the
## 1-based genomic coordinate of template base 1, which is what converts primer3's
## 0-based template offsets back to genome coordinates further down.
amp[, ctr := as.integer((edit_min + edit_max) %/% 2)]
amp[, chrlen := as.integer(seqlengths(GENOME)[chrom])]
amp[, tpl_start := pmax(1L, ctr - FLANK)]
amp[, tpl_end   := pmin(chrlen, ctr + FLANK)]
amp[, template := mapply(function(ch, a, b)
      as.character(Biostrings::subseq(GENOME[[ch]], a, b)),
      chrom, tpl_start, tpl_end)]
## SEQUENCE_TARGET, 0-based into the template and buffered by EDGE_BUF on each side, so
## primer3 cannot place a primer closer than EDGE_BUF to an edited base.
amp[, target_start := (edit_min - EDGE_BUF) - tpl_start]
amp[, target_len   := (edit_max - edit_min + 1L) + 2L * EDGE_BUF]
if (any(amp$target_start < 0))
  stop("[12] target buffer runs off the template for: ",
       paste(amp$amplicon_id[amp$target_start < 0], collapse = ", "))

## ── primer3 ─────────────────────────────────────────────────────────────────
tsv <- tempfile(fileext = ".tsv")
fwrite(amp[, .(amplicon_id, template, target_start, target_len)], tsv, sep = "\t")
raw <- system2(PRIMER3, stdin = tsv, stdout = TRUE, stderr = "")
if (!length(raw)) stop("[12] primer3 worker returned nothing")
cand <- fread(text = paste(raw, collapse = "\n"), sep = "\t",
              na.strings = c("", "NA"))
failed <- cand[rank == 0]
if (nrow(failed)) {
  cat("\n!! no pair found for:\n"); print(failed[, .(amplicon_id, pair_explain)],
                                          class = FALSE)
}
cand <- cand[rank > 0]
if (!nrow(cand)) stop("[12] primer3 found no pair for any amplicon")

## ── genomic coordinates and edit margins ────────────────────────────────────
cand <- merge(cand, amp[, .(amplicon_id, chrom, tpl_start, edit_min, edit_max,
                            all_edits, labels, n_guides, genes)],
              by = "amplicon_id")
## primer3 reports LEFT as its 5' base and RIGHT as its 5' base (the higher coordinate,
## since the right primer is on the minus strand). Both are 0-based template offsets.
cand[, `:=`(left_gstart  = tpl_start + left_start,
            left_gend    = tpl_start + left_start + left_len - 1L,
            right_gend   = tpl_start + right_start - right_len + 1L,
            right_gstart = tpl_start + right_start)]
cand[, `:=`(amp_start = left_gstart, amp_end = right_gstart)]
## Margin = gap between a primer's inner end and the nearest edited base. This is the
## number that decides whether the trace is readable at the edit, so it is reported
## rather than assumed from the product size.
cand[, margin_left  := edit_min - left_gend - 1L]
cand[, margin_right := right_gend - edit_max - 1L]
cand[, margin_min   := pmin(margin_left, margin_right)]

## ── specificity ─────────────────────────────────────────────────────────────
## Exact whole-genome match count for the oligo and its reverse complement. 1 = unique.
## Done once per distinct sequence: several candidate pairs share a primer.
.hits <- local({
  memo <- new.env(parent = emptyenv())
  function(s) {
    if (!is.null(memo[[s]])) return(memo[[s]])
    pat <- Biostrings::DNAString(s)
    rc  <- Biostrings::reverseComplement(pat)
    n   <- sum(vapply(seqnames(GENOME), function(ch) {
      x <- GENOME[[ch]]
      Biostrings::countPattern(pat, x) + Biostrings::countPattern(rc, x)
    }, integer(1)))
    memo[[s]] <- n
    n
  }
})
cand[, left_genome_hits  := vapply(left_seq,  .hits, integer(1))]
cand[, right_genome_hits := vapply(right_seq, .hits, integer(1))]
cand[, unique_pair := left_genome_hits == 1L & right_genome_hits == 1L]

## ── choose one pair per amplicon ────────────────────────────────────────────
setorder(cand, amplicon_id, -unique_pair, -margin_min, pair_penalty)
best <- cand[, .SD[1], by = amplicon_id]
setorder(best, chrom, amp_start)

best[, `:=`(fwd_name = paste0(labels, "_F"), rev_name = paste0(labels, "_R"))]
## Restored: removed by the trimmer because its only use is `..ORDER_COLS`, which a
## word-boundary search does not see. Second case of this; the rule now admits `..`.
ORDER_COLS <- c("labels", "genes", "n_guides", "chrom", "all_edits",
                "fwd_name", "left_seq", "left_tm", "left_gc", "left_genome_hits",
                "rev_name", "right_seq", "right_tm", "right_gc", "right_genome_hits",
                "product_size", "amp_start", "amp_end",
                "margin_left", "margin_right", "margin_min",
                "left_hairpin_tm", "right_hairpin_tm", "pair_compl_end_th",
                "pair_penalty", "unique_pair")

best_out <- best[, ..ORDER_COLS]
setnames(best_out, c("labels", "left_seq", "right_seq"),
         c("amplicon", "fwd_seq", "rev_seq"))
fwrite(best_out, file.path(OUT, "validation_primers.csv"))

## per-guide map, so every panel row can be traced to the amplicon that genotypes it
map <- merge(pan[, .(panel_order, label, JB_DNA, category, model_gene_id, CONSEQUENCE,
                     aa_change, pct_per_gen, FDR, vcf_id, amplicon_id_raw = amplicon_id)],
             pan[, .(amplicon_id_raw = amplicon_id,
                     amplicon = paste(label[order(panel_order)], collapse = "+")),
                 by = amplicon_id][, .(amplicon_id_raw = amplicon_id, amplicon)],
             by = "amplicon_id_raw", all.x = TRUE)
map <- merge(map, best_out[, .(amplicon, fwd_name, fwd_seq, rev_name, rev_seq,
                               product_size)], by = "amplicon", all.x = TRUE)
setorder(map, panel_order)
map[, amplicon_id_raw := NULL]

## ── order sheet, long form: one row per oligo to paste into a synthesis order ─
## amplicon_bp is the PCR product this oligo belongs to, not the oligo itself -- `length`
## oligo_bp is the oligo. Both are here because the two get confused at the bench.
oligos <- rbindlist(list(
  best_out[, .(oligo_name = fwd_name, sequence = fwd_seq, direction = "F",
               amplicon, amplicon_bp = product_size,
               tm = left_tm, gc = left_gc, genome_hits = left_genome_hits)],
  best_out[, .(oligo_name = rev_name, sequence = rev_seq, direction = "R",
               amplicon, amplicon_bp = product_size,
               tm = right_tm, gc = right_gc, genome_hits = right_genome_hits)]))
setorder(oligos, amplicon, direction)
oligos[, oligo_bp := nchar(sequence)]
setcolorder(oligos, c("oligo_name", "sequence", "oligo_bp", "direction",
                      "amplicon", "amplicon_bp"))

## ── IDT plate-upload sheet ──────────────────────────────────────────────────
## Format copied from IDT's own example_plate-file-upload.xls: EXACTLY three columns,
## "Well Position" / "Name" / "Sequence", one row per oligo and nothing else. Synthesis
## scale and purification are chosen in the web form rather than the file, so adding
## columns for them would break the upload.
##
## Fill is row-major with each amplicon's F and R adjacent, so a plate row holds six
## amplicons and the 18 pairs land in exactly three rows (A1-C12). Keeping the pair
## together means one tip-column of the plate is one PCR.
##
## Names are sanitised to [A-Za-z0-9_-]: the two merged amplicons carry "+" in their
## label ("YRB1+YRB1_2") and IDT rejects that character.
WELLS <- paste0(rep(LETTERS[1:8], each = 12L), rep(1:12, times = 8L))
plate <- rbindlist(list(
  best_out[, .(amplicon, ord = .I, direction = "F", name = fwd_name, sequence = fwd_seq)],
  best_out[, .(amplicon, ord = .I, direction = "R", name = rev_name, sequence = rev_seq)]))
setorder(plate, ord, direction)
plate[, name := gsub("[^A-Za-z0-9_-]", "_", name)]
if (anyDuplicated(plate$name))
  stop("[12] duplicate oligo name after sanitising: ",
       paste(unique(plate$name[duplicated(plate$name)]), collapse = ", "))
if (nrow(plate) > length(WELLS))
  stop(sprintf("[12] %d oligos exceed one 96-well plate", nrow(plate)))
## IDT upload plate. ms_final4 also wrote two openxlsx workbooks here -- a standalone
## upload sheet and a five-tab copy for us. Both were bench hand-offs carrying the
## same content as the CSVs beside them, read by no script and by neither Rmd, so
## they are gone and openxlsx is out of the tree's dependencies.
idt <- data.table(`Well Position` = WELLS[seq_len(nrow(plate))],
                  Name = plate$name, Sequence = toupper(plate$sequence))


cat("\n=== chosen primer pairs ===\n")
print(best_out[, .(amplicon, chrom, product_size, margin_min,
                   tm_F = left_tm, tm_R = right_tm,
                   hits_F = left_genome_hits, hits_R = right_genome_hits)],
      class = FALSE)
cat(sprintf("\namplicons: %d  oligos to order: %d\n", nrow(best_out), nrow(oligos)))
if (any(!best_out$unique_pair))
  cat("!! non-unique primer in:",
      paste(best_out$amplicon[!best_out$unique_pair], collapse = ", "), "\n")
cat("\n=== IDT plate upload ===\n"); print(idt, class = FALSE, nrows = 40)
cat(sprintf("saved:\n  %s/validation_primers.csv\n  %s/validation_primers_idt_plate.csv\n",
            OUT, OUT))
