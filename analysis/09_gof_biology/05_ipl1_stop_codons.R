## Every premature stop the screen measured in IPL1, for the Aurora-kinase paragraph.
##
## The paragraph's claim is that W33* is tolerated because reinitiation at M69/M86
## rebuilds the kinase domain. That claim needs the converse measured in the same gene:
## a stop PAST both methionines, inside the kinase domain, which no downstream start can
## rescue. Q146* is that variant and it is strongly depleted, so IPL1 reads as essential
## in the screen and the W33* enrichment is not the gene being dispensable.
##
## WHICH GUIDE. Q146* was hit by two guides and they disagree in magnitude. The depleted
## one (33 barcodes in each screen, z = -6.8 and -8.8) carries is_variant_rep == FALSE:
## the per-variant tie-break kept the other guide, which is the weaker measurement
## (24/25 barcodes, z = -1.9 and -1.8, same sign both screens). So this script does NOT
## filter on is_variant_rep -- it emits BOTH guides and names which is which, because a
## variant_rep filter here silently returns the null one. Both guides are emitted so the
## prose can be checked against the weaker measurement as well as the stronger.
##
## CAVEATS CARRIED IN THE TABLE, not hidden:
##   - the depleted Q146* guide fails both bystander tiers; W33* and Q148* pass both.
##   - Q148*, two codons later and in the same domain, is null on a guide that passes
##     both tiers. Its target cytosine sits at spacer position 8, the edge of the BE3
##     4-8 window, against positions 5 and 6 for the two Q146* guides, so the likeliest
##     reading is under-editing rather than tolerance. That is a property of the guide,
##     not something this screen measures, so it is reported and not resolved.
##
## Output: results/09_gof_biology/05_ipl1_stop_codons/
##   ipl1_stops.csv  one row per (stop, guide), all four measurements
##   numbers.csv     the values the manuscript reads
source("load_frozen.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT <- ms_results("09_gof_biology", "05_ipl1_stop_codons")
GENE <- "YPL209C"                      # IPL1
KINASE <- c(104L, 355L)                # kinase domain, as the paragraph states it

d <- data.table::copy(cbe_df)
s <- d[GENEID == GENE & CONSEQUENCE == "stop_gained"]
if (!nrow(s)) stop("[05] no stop_gained variants for ", GENE)

## PROTEINLOC is a list column; a stop sits at one codon, so take the first element.
s[, codon := vapply(PROTEINLOC, function(x) as.integer(unlist(x)[1]), integer(1))]
s[, `:=`(pct       = pct_per_gen(estimate),
         in_kinase = codon >= KINASE[1] & codon <= KINASE[2])]
s[, abs_z := abs(statistic)]           # setorder takes columns, not expressions
setorder(s, codon, -abs_z)

## `keep` was removed by _manifest/trim_script.R and restored. It reads as dead to a
## word-boundary search because its only use is data.table's `..keep`, and a lookbehind
## that excludes a preceding dot never matches that. Both the trimmer and check_cut.R
## now recognise the `..` prefix; this is the second time a dot has defeated a boundary
## check here, after the dot-prefixed names in check_deadweight.R.
keep <- intersect(c("codon", "REFAA", "VARAA", "in_kinase", "pct", "estimate", "FDR",
                    "statistic", "statistic_screen_121725", "statistic_screen_042326",
                    "nbarcodes_screen_121725", "nbarcodes_screen_042326",
                    "is_variant_rep", "good_guide", "forecast_be_score",
                    "guide_efficiency_score",
                    "bystander_tier1_pass", "bystander_tier2_pass", "guide", "vcf_id"),
                  names(s))

tab <- s[, ..keep]

## The two Q146* rows, strongest-|z| first (that is the 33-barcode guide, and it is the
## one NOT flagged is_variant_rep -- see the header).
q146 <- s[codon == 146]
if (nrow(q146) != 2L) stop("[05] expected two Q146* guides, got ", nrow(q146))
w33  <- s[codon == 33];  if (nrow(w33)  != 1L) stop("[05] expected one W33* row")
q148 <- s[codon == 148]; if (nrow(q148) != 1L) stop("[05] expected one Q148* row")
if (!q146$in_kinase[1]) stop("[05] Q146 is not inside the stated kinase domain")

## Row 1 is the dropped (better-powered) guide, row 2 the retained one. Supplementary
## note "repguide" reads BOTH, including the forecast scores the tie-break ran on and
## the per-screen barcode counts, so the note is live rather than typed.
num <- data.table(
  ## q146_z / w33_z are the META-ANALYSED z that the reported FDR comes from.
  ## q146_z1/z2 are the PER-SCREEN statistics and do NOT match q146_fdr; the prose
  ## must quote q146_z beside q146_fdr, never one of the per-screen pair.
  metric = c("q146_pct", "q146_fdr", "q146_z", "q146_z1", "q146_z2",
             "q146_nbc1", "q146_nbc2", "q146_forecast",
             "q146_alt_pct", "q146_alt_fdr", "q146_alt_z1", "q146_alt_z2",
             "q146_alt_nbc1", "q146_alt_nbc2", "q146_alt_forecast",
             "q148_pct", "q148_fdr", "w33_pct", "w33_fdr", "w33_z",
             "kinase_start", "kinase_end"),
  value  = c(q146$pct[1], q146$FDR[1], q146$statistic[1],
             q146$statistic_screen_121725[1], q146$statistic_screen_042326[1],
             q146$nbarcodes_screen_121725[1], q146$nbarcodes_screen_042326[1],
             q146$forecast_be_score[1],
             q146$pct[2], q146$FDR[2],
             q146$statistic_screen_121725[2], q146$statistic_screen_042326[2],
             q146$nbarcodes_screen_121725[2], q146$nbarcodes_screen_042326[2],
             q146$forecast_be_score[2],
             q148$pct, q148$FDR, w33$pct, w33$FDR, w33$statistic,
             KINASE[1], KINASE[2]))
## The note's argument is that the tie-break kept the guide predicted MORE active and
## that guide is the weaker measurement. Both halves must hold or the note is wrong.
## (|z| ordering is guaranteed by the sort above; what is NOT guaranteed is that the
## weaker row is the one the pipeline kept, or that the tie-break ran on forecast.)
if (!(isTRUE(q146$is_variant_rep[2]) && isFALSE(q146$is_variant_rep[1])))
  stop("[05] the representative Q146* guide is no longer the weaker measurement")
if (!(q146$forecast_be_score[2] > q146$forecast_be_score[1]))
  stop("[05] the retained Q146* guide is no longer the higher-forecast one")
fwrite(num, file.path(OUT, "numbers.csv"))

cat("=== IPL1 premature stops ===\n")
print(tab[, .(codon, in_kinase, pct = round(pct, 2), FDR = signif(FDR, 3),
              z1 = round(statistic_screen_121725, 1),
              z2 = round(statistic_screen_042326, 1),
              nbc = nbarcodes_screen_121725, is_variant_rep,
              tier1 = bystander_tier1_pass, tier2 = bystander_tier2_pass)],
      class = FALSE)
cat("\nsaved ", OUT, "\n", sep = "")
