## The protein side of the Srp54p-scR1 interface.
##
## STRUCTURE: PDB 2V3C, Hainzl, Huang & Sauer-Eriksson (2007) PNAS 104:14911-14916,
## doi:10.1073/pnas.0702467104 -- the Srp54-Srp19-7S.S RNA core of M. jannaschii at 2.5 A.
## Cited as @hainzl_2007 in references.bib.
##
## Script 12 put the scR1 variants on 2V3C and found that the two nucleotides the largest
## noncoding variant edits (nt 341/342 -> chain M G204/G205) sit within 4 A of Srp54. This
## script turns the same structure around and asks which Srp54 RESIDUES those are, so the
## figure can show both halves of one interface instead of the RNA alone.
##
## That is the only version of a protein panel worth drawing here. An SRP54 alignment on
## its own would say "this protein is conserved too", which nobody doubts. Restricted to
## the residues that touch helix 8 -- and to the five that touch the two edited bases --
## it says something the screen cannot: the contact is conserved from both sides, and the
## screen's own SRP54 variants are the comparison.
##
## MAPPING, same discipline as script 12 and again not a pairwise alignment:
##   2V3C chain C resnum -> SRPDB Meth.jann._U67467 position   (identity, offset 0, asserted)
##   -> srp54_ali.fasta column -> Sacc.cere._P20424 position
## The offset assertion is not cosmetic: chain C is 404 residues spanning 2-428, so its
## sequence is NOT contiguous and a substring match fails. The check compares residue
## identity at the numbered positions instead.
##
## Output: results/08_noncoding/07_srp54_interface/
##           contacts.csv          Srp54 residue -> nearest RNA nt -> yeast position
##           logo_columns.csv      per contact column, the aa composition over 379 SRP54s
##           contact_alignment.csv the 31 contact columns in the same twelve display taxa
##                                 06_srpdb_global_alignment.R uses for the RNA
##           screen_variants.csv   our SRP54 variants, flagged if they hit a contact residue
##           mapping_checks.csv
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
RES <- "results/08_noncoding/07_srp54_interface"
dir.create(RES, recursive = TRUE, showWarnings = FALSE)

## Both are published downloads, vendored into data/external/ rather than reached for:
## ms_final3 carried the PDB inside a results/ directory, which made a figure in the
## supplement depend on a two-generations-old analysis tree.
PDB  <- ms_external("pdb", "2v3c.pdb")
ALI  <- ms_external("srpdb", "srp54_ali.fasta")
MJ   <- "Meth.jann._U67467"; SC <- "Sacc.cere._P20424"
CUT  <- 4        # angstrom, same cut as the RNA side
## the two nucleotides edited by the largest noncoding variant, in chain M numbering
SCR1_EDITED <- c(204L, 205L)     # = scR1 G341, G342

AA3 <- c(ALA="A",ARG="R",ASN="N",ASP="D",CYS="C",GLN="Q",GLU="E",GLY="G",HIS="H",ILE="I",
         LEU="L",LYS="K",MET="M",PHE="F",PRO="P",SER="S",THR="T",TRP="W",TYR="Y",VAL="V",
         MSE="M")

## ── coordinates ──────────────────────────────────────────────────────────────
pl <- readLines(PDB)
grab <- function(ch) {
  a <- pl[startsWith(pl, "ATOM") & substr(pl, 22, 22) == ch]
  data.table(resnum = as.integer(substr(a, 23, 26)), res = trimws(substr(a, 18, 20)),
             x = as.numeric(substr(a, 31, 38)), y = as.numeric(substr(a, 39, 46)),
             z = as.numeric(substr(a, 47, 54)))
}
prot <- grab("C"); rna <- grab("M")
d  <- as.matrix(dist(rbind(prot[, .(x, y, z)], rna[, .(x, y, z)])))
d  <- d[seq_len(nrow(prot)), nrow(prot) + seq_len(nrow(rna)), drop = FALSE]
mn <- apply(d, 1, min)
nearest_nt <- rna$resnum[apply(d, 1, which.min)]
ct <- data.table(resnum = prot$resnum, res = prot$res, dist = mn, nt = nearest_nt)
ct <- ct[dist <= CUT][order(dist), .SD[1], by = resnum][order(resnum)]
ct[, aa := AA3[res]]
ct[, touches_edited := nt %in% SCR1_EDITED]
message(sprintf("%d Srp54 residues within %g A of helix 8; %d of them touch nt %s",
                nrow(ct), CUT, ct[, sum(touches_edited)],
                paste(SCR1_EDITED, collapse = "/")))

## ── alignment ────────────────────────────────────────────────────────────────
ln  <- readLines(ALI, warn = FALSE)
hdr <- grep("^>", ln); nm <- sub("^>\\s*", "", ln[hdr]); end <- c(hdr[-1] - 1L, length(ln))
sq  <- toupper(vapply(seq_along(hdr), function(i)
         paste(ln[(hdr[i] + 1L):end[i]], collapse = ""), character(1)))
names(sq) <- make.unique(trimws(nm))
W <- unique(nchar(sq)); stopifnot(length(W) == 1L)
message(sprintf("%d SRP54 sequences, alignment width %d", length(sq), W))

chars  <- function(a) strsplit(a, "")[[1]]
col_of <- function(a) { ch <- chars(a); which(!ch %chin% c("-", ".")) }
mj_cols <- col_of(sq[[MJ]]); sc_cols <- col_of(sq[[SC]])
mj_seq  <- paste(chars(sq[[MJ]])[mj_cols], collapse = "")
sc_seq  <- paste(chars(sq[[SC]])[sc_cols], collapse = "")

## OFFSET CHECK. Compare residue identity at the numbered positions rather than matching a
## substring -- chain C has 25 unmodelled residues inside its range, so it is not contiguous.
agree <- ct[resnum <= nchar(mj_seq), mean(aa == substring(mj_seq, resnum, resnum))]
stopifnot(agree == 1)
message(sprintf("offset check: %d/%d contact residues match the SRPDB record at the same number",
                nrow(ct), nrow(ct)))

pos_at_col <- integer(W); pos_at_col[sc_cols] <- seq_along(sc_cols)
ct[, aln_col   := mj_cols[resnum]]
ct[, yeast_pos := pos_at_col[aln_col]]
ct[yeast_pos == 0L, yeast_pos := NA_integer_]
ct[, yeast_aa  := ifelse(is.na(yeast_pos), NA_character_,
                         substring(sc_seq, yeast_pos, yeast_pos))]
ct[, same_aa := !is.na(yeast_aa) & yeast_aa == aa]
fwrite(ct, file.path(RES, "contacts.csv"))

cat("\n=== Srp54 residues contacting helix 8 ===\n")
print(ct[, .(mj = paste0(aa, resnum), nt, dist = round(dist, 2),
             yeast = ifelse(is.na(yeast_pos), "-", paste0(yeast_aa, yeast_pos)),
             conserved = same_aa, touches_edited)], class = FALSE)

## ── composition at each contact column, over all 379 SRP54s ─────────────────
mat <- do.call(rbind, lapply(sq, chars))
logo <- rbindlist(lapply(seq_len(nrow(ct)), function(i) {
  cl <- ct$aln_col[i]
  v  <- mat[, cl]
  occ <- mean(!v %chin% c("-", "."))
  vv  <- v[!v %chin% c("-", ".")]
  tb  <- sort(table(vv), decreasing = TRUE)
  data.table(aln_col = cl, mj_res = paste0(ct$aa[i], ct$resnum[i]),
             yeast_pos = ct$yeast_pos[i], yeast_aa = ct$yeast_aa[i],
             nt = ct$nt[i], touches_edited = ct$touches_edited[i],
             occupancy = round(occ, 4), n_obs = length(vv),
             n_seq = length(sq),
             aa = names(tb), n = as.integer(tb),
             freq = round(as.numeric(tb) / length(vv), 4))
}))
setorder(logo, yeast_pos, -n)
fwrite(logo, file.path(RES, "logo_columns.csv"))

top <- logo[, .SD[1], by = aln_col]
cat("\n=== conservation at the contact columns (379 SRP54s) ===\n")
setorder(top, -touches_edited, -freq)
print(top[, .(mj_res, yeast = paste0(yeast_aa, yeast_pos), nt, touches_edited,
              occupancy, top_aa = aa, top_freq = freq)], class = FALSE)
cat(sprintf("\nmedian identity at contact columns: %.2f;  at the %d residues touching nt %s: %.2f\n",
            median(top$freq), top[, sum(touches_edited)], paste(SCR1_EDITED, collapse = "/"),
            top[touches_edited == TRUE, median(freq)]))

## ── the contact columns in twelve display species ───────────────────────────
## The SAME twelve taxa 06_srpdb_global_alignment.R uses for the RNA, so an alignment
## panel of the protein and an alignment panel of the RNA are the same comparison seen
## from both sides -- if the two display sets differed, putting the panels next to each
## other would be misleading.
##
## Restricted to the 31 contact columns, not the whole protein: a 12 x 500 grid says
## nothing, and the claim is about the interface.
TAX <- c(Bacteria = "Esch.coli._P07019",  Bacteria = "Baci.subt._D14356",
         Archaea  = "Meth.jann._U67467",  Archaea  = "Arch.fulg._GSP-2234",
         Archaea  = "Sulf.solf._AAK41245",
         Eukarya  = "Homo.sapi._U51920",  Eukarya  = "Dros.mela._AAD46831",
         Eukarya  = "Arab.thal._P37107",  Eukarya  = "Schi.pomb._P21565",
         Eukarya  = "Cand.albi._3334344", Eukarya  = "Kluy.lact._XP_453464",
         Eukarya  = SC)
if (any(!TAX %chin% names(sq)))
  warning("[13] display taxa not in srp54_ali.fasta, dropped: ",
          paste(TAX[!TAX %chin% names(sq)], collapse = ", "))
TAX <- TAX[TAX %chin% names(sq)]
disp <- rbindlist(lapply(seq_along(TAX), function(i) {
  ch <- chars(sq[[TAX[i]]])
  data.table(domain_of_life = names(TAX)[i], taxon = TAX[i],
             x = seq_len(nrow(ct)), aln_col = ct$aln_col,
             yeast_pos = ct$yeast_pos, yeast_aa = ct$yeast_aa,
             nt = ct$nt, touches_edited = ct$touches_edited,
             aa = ch[ct$aln_col])
}))
fwrite(disp, file.path(RES, "contact_alignment.csv"))
cat(sprintf("\ndisplay alignment: %d taxa x %d contact columns\n",
            length(TAX), nrow(ct)))

## ── the same taxa over a CONTIGUOUS stretch of Srp54p ───────────────────────
## contact_alignment.csv above is the 31 residues within 4 A of helix 8, and those come
## from five separate patches of the protein -- 18 | 77-78 | 131-139 | 289-313 | 381-417.
## Drawn as one axis that is not a coordinate: the chain jumps 150 residues (139 to 289)
## between neighbouring columns, so the figure panel read as a broken scale rather than as
## an alignment.
##
## This writes the fifth patch as a real sequence window instead -- every S. cerevisiae
## residue from 381 to 417, contiguous, no jumps. That patch is the one the panel is about:
## it holds ALL FIVE residues that touch the edited bases (K381, Y385, K414, G415, S416),
## and the other four patches contact other parts of helix 8.
##
## ONE COLUMN PER S. CEREVISIAE RESIDUE. sc_cols[p] is the alignment column of yeast
## residue p, so the window is gap-free in the reference row by construction; insertions
## other species carry between those columns are skipped rather than drawn, which is what
## keeps the axis a straight 381..417. Same choice the RNA panel makes.
##
## ADDED, NOT SUBSTITUTED. contact_alignment.csv is unchanged and keeps its schema and its
## one reader; this is a new table beside it.
WIN <- 381:417
stopifnot(max(WIN) <= length(sc_cols))
win_cols <- sc_cols[WIN]
reg <- rbindlist(lapply(seq_along(TAX), function(i) {
  ch <- chars(sq[[TAX[i]]])
  data.table(domain_of_life = names(TAX)[i], taxon = TAX[i],
             x = seq_along(WIN), aln_col = win_cols,
             yeast_pos = WIN,
             yeast_aa = substring(sc_seq, WIN, WIN),
             nt = ct[match(WIN, yeast_pos), nt],
             touches_edited = WIN %in% ct[touches_edited == TRUE, yeast_pos],
             aa = ch[win_cols])
}))
fwrite(reg, file.path(RES, "region_alignment.csv"))
cat(sprintf("region alignment: %d taxa x %d contiguous residues (%d-%d); %d contacts, %d of them touching\n",
            length(TAX), length(WIN), min(WIN), max(WIN),
            sum(WIN %in% ct$yeast_pos),
            sum(WIN %in% ct[touches_edited == TRUE, yeast_pos])))

## ── our own SRP54 variants ───────────────────────────────────────────────────
cbe <- data.table::copy(cbe_df)
sv  <- cbe[ALIAS == "SRP54" & is_variant_rep == TRUE & CONSEQUENCE != "noncoding",
           .(gUID, PROTEINLOC, REFAA = REFAA.delta, VARAA = VARAA.delta, CONSEQUENCE,
             estimate, FDR)]
sv[, ploc := as.integer(vapply(PROTEINLOC,
                               function(x) if (length(x)) x[[1]] else NA_integer_, 1L))]
sv[, `:=`(pct = -estimate * 100 * 2.8, hit = FDR < 0.05 & estimate < 0)]
sv[, at_contact := ploc %in% ct$yeast_pos]
fwrite(sv, file.path(RES, "screen_variants.csv"))
cat(sprintf("\nSRP54 screen variants: %d (%d depleted); %d fall on a contact residue (%d depleted)\n",
            nrow(sv), sv[, sum(hit)], sv[, sum(at_contact, na.rm = TRUE)],
            sv[at_contact == TRUE, sum(hit)]))
print(sv[hit == TRUE, .(ploc, REFAA, VARAA, CONSEQUENCE, pct = round(pct, 2),
                        FDR = signif(FDR, 3), at_contact)][order(-pct)], class = FALSE)

fwrite(data.table(
  check = c("chain C numbering == SRPDB Meth.jann._U67467 position",
            "Srp54 residues within 4 A of helix 8",
            "of those, touching nt 204/205 (= scR1 341/342)",
            "median identity at contact columns over 379 SRP54s"),
  value = c("TRUE (all contact residues match)", nrow(ct),
            ct[, sum(touches_edited)], round(median(top$freq), 3))),
  file.path(RES, "mapping_checks.csv"))
cat("\nwrote", RES, "\n")
