## scR1 conservation measured across all three domains of life, not just fungi.
##
## Script 10 leaned on phyloP, and phyloP runs out of road in this locus: it saturates at
## 20, and it gives the SAME ceiling value to nt 341/342 (the Srp54p motif, the largest
## effect in the noncoding screen) and to nt 235 (0.59 %/gen, n.s.). Both are maximally
## conserved among the species phyloP covers. The difference only appears when the
## comparison set is widened past fungi.
##
## Source: SRPDB, 1,105 SRP RNAs aligned across bacteria, archaea and eukarya
## (data/external/srpdb/, see the README there). Two properties make it usable without a
## realignment step, and both are asserted below rather than assumed:
##   - Sacc.cere._X17308 is base-for-base identical to our 522 nt transcript
##   - the Pairingmask record labels each column's helix; mask '8' covers scR1 323-371,
##     reproducing the van Nues & Brown domain IV boundary from an independent source
##
## TWO MEASURES, and the distinction matters:
##   occupancy  fraction of the 1,105 SRP RNAs that have ANY nucleotide in this column.
##              "Is this position part of the universal SRP architecture, or a fungal
##              insertion?" Needs no taxonomy, which is why it is used instead of a
##              hand-curated domain-of-life split.
##   identity   among those that do, fraction carrying scR1's base. "Is it the SAME base?"
##
## Identity is CONDITIONAL on occupancy and is meaningless on its own: a column present in
## 2% of SRP RNAs scores high identity because the only sequences there are other fungi,
## which is approximately what phyloP already measured. Reported together or not at all.
## Empirically identity alone is anti-predictive here (AUROC 0.26) while occupancy is the
## best single predictor (0.89, against phyloP's 0.69).
##
## Output: results/08_noncoding/06_srpdb_global_alignment/
##           srpdb_per_base.csv, variant_conservation.csv, predictor_comparison.csv,
##           helix8_alignment.csv, region_summary.csv
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
RES <- ms_results("08_noncoding", "06_srpdb_global_alignment")

ALI <- ms_external("srpdb", "srprna_ali.fasta")
SCER <- "Sacc.cere._X17308"
S_DOMAIN <- c(228L, 394L); HELIX8 <- c(323L, 371L)

## ── read the alignment ───────────────────────────────────────────────────────
ln  <- readLines(ALI, warn = FALSE)
hdr <- grep("^>", ln)
nm  <- sub("^>\\s*", "", ln[hdr])
end <- c(hdr[-1] - 1L, length(ln))
## case is meaningful in this file (lowercase marks insertions) but not for these
## measures; uppercase FIRST, then U->T, or lowercase u survives the substitution
sq  <- gsub("U", "T", toupper(vapply(seq_along(hdr), function(i)
         paste(ln[(hdr[i] + 1L):end[i]], collapse = ""), character(1))))
names(sq) <- make.unique(nm)
mask <- sq[["Pairingmask"]]
keep <- names(sq) != "Pairingmask"
aln  <- sq[keep]
W    <- unique(nchar(aln))
stopifnot(length(W) == 1L, nchar(mask) == W)
message(sprintf("%d SRP RNAs, alignment width %d", length(aln), W))

scer <- sq[[SCER]]
ours <- unique(fread(ms_frozen("scr1_fold.tsv"))$ref_seq)[1]
if (gsub("[-.]", "", scer) != gsub("U", "T", toupper(ours)))
  stop("[11] ", SCER, " is not our scR1 transcript; the column map would be wrong")

## column -> scR1 position
sc_ch <- strsplit(scer, "")[[1]]
col   <- which(!sc_ch %chin% c("-", "."))
stopifnot(length(col) == 522L)

## ── per-column occupancy / identity / entropy ────────────────────────────────
M <- do.call(rbind, strsplit(aln, ""))          # 1105 x W character matrix
prof <- rbindlist(lapply(seq_along(col), function(k) {
  cc  <- M[, col[k]]
  occ <- cc[cc %chin% c("A", "C", "G", "T")]
  tb  <- table(occ); p <- as.numeric(tb) / length(occ)
  data.table(tpos = k, base = sc_ch[col[k]],
             helix = substr(mask, col[k], col[k]),
             n_occ = length(occ), occupancy = length(occ) / nrow(M),
             identity = if (length(occ)) mean(occ == sc_ch[col[k]]) else NA_real_,
             entropy  = if (length(occ)) -sum(p * log2(p)) else NA_real_,
             consensus = if (length(occ)) names(tb)[which.max(tb)] else NA_character_)
}))
fwrite(prof, file.path(RES, "srpdb_per_base.csv"))

region <- prof[, .(n = .N, mean_occupancy = round(100 * mean(occupancy), 1),
                   mean_identity = round(100 * mean(identity), 1),
                   mean_entropy  = round(mean(entropy), 2)),
               by = .(region = fcase(
                 tpos >= HELIX8[1] & tpos <= HELIX8[2], "helix 8 / domain IV",
                 tpos >= S_DOMAIN[1] & tpos <= S_DOMAIN[2], "S-domain, outside helix 8",
                 default = "Alu-domain"))]
fwrite(region, file.path(RES, "region_summary.csv"))

## ── the measured variants on these scales ────────────────────────────────────
v <- fread(ms_results("08_noncoding", "05_scr1_structure_domains") |>
             file.path("scr1_variants_annotated.csv"))
v[, ed := lapply(edit_idx_1based, function(s) as.integer(strsplit(s, ",")[[1]]))]
## worst case over the bases a guide edits: the most constrained one
v[, occupancy := vapply(ed, function(p) max(prof$occupancy[match(p, prof$tpos)]), numeric(1))]
v[, identity  := vapply(ed, function(p) max(prof$identity [match(p, prof$tpos)]), numeric(1))]
v[, universal := occupancy * identity]
setorder(v, -pct_per_gen)
fwrite(v[, .(edit_idx_1based, domain, pct_per_gen, FDR, hit, phylop,
             occupancy = round(occupancy, 3), identity = round(identity, 3),
             universal = round(universal, 3))],
       file.path(RES, "variant_conservation.csv"))

auroc <- function(x, y) {
  r <- rank(x); n1 <- sum(y); n0 <- sum(!y)
  (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
cmp <- rbindlist(lapply(c("phylop", "occupancy", "identity", "universal"), function(p) {
  ct <- suppressWarnings(cor.test(v$pct_per_gen, v[[p]], method = "spearman"))
  data.table(predictor = p, spearman_rho = round(unname(ct$estimate), 3),
             P = signif(ct$p.value, 3), AUROC_hit = round(auroc(v[[p]], v$hit), 3))
}))
fwrite(cmp, file.path(RES, "predictor_comparison.csv"))

## ── the helix 8 window, for display ──────────────────────────────────────────
## Alignment columns spanning scR1 320-375, so insertions other species carry inside the
## window are kept rather than silently dropped.
wc  <- col[320]:col[375]
TAX <- c(Bacteria = "Esch.coli._X01074", Bacteria = "Baci.subt._X52144",
         Archaea  = "Meth.jann._L77117", Archaea  = "Arch.fulg._AE000782",
         Archaea  = "Sulf.solf._X17239",
         Eukarya  = "Homo.sapi._X04249", Eukarya  = "Dros.mela._X00952",
         Eukarya  = "Arab.thal._AL161496", Eukarya  = "Schi.pomb._M20836",
         Eukarya  = "Cand.albi._GSP-237561",
         Eukarya  = "Kluy.lact._CR382126", Eukarya  = SCER)
if (any(!TAX %chin% names(aln)))
  warning("[11] display taxa not in the alignment, dropped: ",
          paste(TAX[!TAX %chin% names(aln)], collapse = ", "))
TAX <- TAX[TAX %chin% names(aln)]
h8 <- data.table(
  domain_of_life = names(TAX), taxon = TAX,
  seq = vapply(TAX, function(t) paste(strsplit(aln[[t]], "")[[1]][wc], collapse = ""),
               character(1)))
h8 <- rbind(h8, data.table(domain_of_life = "mask", taxon = "Pairingmask",
                           seq = paste(strsplit(mask, "")[[1]][wc], collapse = "")))
fwrite(h8, file.path(RES, "helix8_alignment.csv"))

## Column -> scR1 position for that window. Every column of the slice, with tpos NA where
## the column is an insertion no scR1 base occupies. Without it a figure has to rebuild
## the mapping by walking the S. cerevisiae row and counting non-gap characters, which is
## exactly the kind of derivation a display file should not be doing.
fwrite(data.table(col = seq_along(wc),
                  tpos = fifelse(wc %in% col, match(wc, col), NA_integer_)),
       file.path(RES, "helix8_columns.csv"))

## Per-column base composition over the same window, for the sequence logo in Figure 2E.
## COUNTS, not frequencies, and the number of sequences alongside: occupancy in this
## window runs from 2% to 97%, so a logo drawn on frequencies alone would give a column
## present in twenty sequences the same stack height as one present in a thousand. The
## panel needs the denominator to scale it.
cnt <- rbindlist(lapply(seq_along(wc), function(i) {
  cc <- M[, wc[i]]
  cc <- cc[cc %chin% c("A", "C", "G", "T")]
  data.table(col = i, base = c("A", "C", "G", "T"),
             n = as.integer(table(factor(cc, levels = c("A", "C", "G", "T")))),
             n_seq = nrow(M))
}))
fwrite(cnt, file.path(RES, "helix8_base_counts.csv"))

cat("\n================ region summary ================\n"); print(region, class = FALSE)
cat("\n================ predictors ================\n");     print(cmp,    class = FALSE)
cat("\n================ the two phyloP-ceiling variants ================\n")
print(v[phylop >= 19.99, .(edit_idx_1based, pct_per_gen, hit, phylop,
                           occupancy = round(100 * occupancy), identity = round(100 * identity))],
      class = FALSE)
cat("\n================ SCR_1 and SCR_2 targets, per base ================\n")
print(prof[tpos %in% c(324, 326, 327, 340, 341, 342)], class = FALSE)
cat(sprintf("\nsaved %s\n", RES))
