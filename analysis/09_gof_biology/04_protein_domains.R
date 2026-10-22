## Protein domain bounds for the genes the figures draw as tracks.
##
## WHY THIS EXISTS. The track panels carried their domain coordinates as typed
## constants (IPL1_KINASE <- c(104L, 355L) and so on), which made them the one thing on
## those panels a reader could not trace to a file. Worse, a bound that cannot be
## looked up cannot be checked: STE11's kinase domain was left undrawn entirely because
## I was unwilling to type a number I could not verify. It is 415-712, and it was in
## the repo the whole time.
##
## SOURCE is data/interpro/yeast_uniprot_domains.tsv, a UniProt export whose
## "Domain [FT]" column carries PROSITE-ProRule assignments as
##   DOMAIN 191..466; /note="Protein kinase"; /evidence="ECO:0000255|..."
## several per protein. "Region" carries MobiDB-lite disorder calls in the same shape,
## kept separately because a PREDICTED disordered region is a different kind of claim
## from a PROSITE domain and must not be drawn as though it were one.
##
## ORF -> UniProt comes from data/foldx/uniprot_orf_map.tsv, the same mapping the FoldX
## pipeline uses, so a gene cannot be annotated here under an accession the rest of the
## repo would resolve differently.
##
## LENGTHS ARE NOT TAKEN FROM HERE. UniProt gives STE7 515 residues where the screen's
## annotation gives 516, and a track axis must agree with the callset its variants were
## called against. The panels read protein_length_codons from cbe_df; only the BOUNDS
## come from this table. A disagreement over one residue is the terminal-methionine
## convention; more than that would be a genuine isoform mismatch, so the script says so.
##
## Output: results/09_gof_biology/04_protein_domains/protein_domains.csv
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
OUT <- ms_results("09_gof_biology", "04_protein_domains")

## IPL1 ONLY. ms_final4 also pulled STE7 and STE11, for a domain track on the MAPK
## module that the manuscript does not carry: figure 5 is the cascade schematic and the
## stop-vs-missense panel, and fig5_protein_track() -- the one consumer of this table --
## is called exactly once, by figS_ipl1.R, for IPL1.
GENES <- c(YPL209C = "IPL1")

## Frozen by freeze/10: the three rows of each table these three genes need, out of
## 5,852 and 6,068. All columns kept, because the ORF and accession columns below are
## discovered by scanning rather than named.
f_map <- ms_frozen("uniprot_orf_map.tsv")
f_dom <- ms_frozen("uniprot_domains.tsv")
for (f in c(f_map, f_dom))
  if (!file.exists(f))
    stop("[04] missing ", f, "\n  Build it:  Rscript freeze/10_protein_domains.R")

mp <- fread(f_map)
orf_col <- names(mp)[vapply(mp, function(z) any(as.character(z) %chin% names(GENES)),
                            logical(1))][1]
if (is.na(orf_col)) stop("[04] no column in ", f_map, " holds these ORF ids")
acc_col <- setdiff(names(mp), orf_col)[1]
mp <- unique(mp[as.character(get(orf_col)) %chin% names(GENES),
                .(orf = as.character(get(orf_col)), acc = as.character(get(acc_col)))])
mp[, ALIAS := GENES[orf]]
if (nrow(mp) != length(GENES))
  stop("[04] mapped ", nrow(mp), " of ", length(GENES), " ORFs to UniProt")

dm <- fread(f_dom)[Entry %chin% mp$acc]

## Each FT column holds several "KEY start..end; /note=..." records. EXTRACT them with
## gregexpr rather than splitting on a lookahead: R's strsplit applied to a zero-width
## pattern does not split where the lookahead matches, it consumes a character first,
## so "DOMAIN 191..466" came back as "D" + "OMAIN 191..466" and every record was lost.
parse_ft <- function(txt, kind) {
  if (length(txt) != 1L || is.na(txt) || !nzchar(txt)) return(NULL)
  pat <- sprintf('%s\\s+([0-9]+)\\.\\.([0-9]+);\\s*/note="([^"]*)"', kind)
  m <- regmatches(txt, gregexpr(pat, txt, perl = TRUE))[[1]]
  if (!length(m)) return(NULL)
  g <- regmatches(m, regexec(pat, m, perl = TRUE))
  rbindlist(lapply(g, function(x)
    data.table(kind = tolower(kind), start = as.integer(x[2]),
               end = as.integer(x[3]), name = x[4])))
}

dom <- rbindlist(lapply(seq_len(nrow(dm)), function(i) {
  ## rbindlist, not rbind: with a NULL argument base rbind dispatches away from the
  ## data.table method and the result is a plain data.frame, so the := below fails.
  r <- rbindlist(list(parse_ft(dm[["Domain [FT]"]][i], "DOMAIN"),
                      parse_ft(dm[["Region"]][i],      "REGION")), fill = TRUE)
  if (is.null(r) || !nrow(r)) return(NULL)
  r[, `:=`(acc = dm$Entry[i], uniprot_length = as.integer(dm$Length[i]))][]
}), fill = TRUE)
dom <- merge(dom, mp[, .(acc, ALIAS, orf)], by = "acc")

cb <- data.table::copy(cbe_df)[
        ALIAS %chin% GENES & !is.na(protein_length_codons),
        .(screen_length = as.integer(protein_length_codons[1])), by = ALIAS]
dom <- merge(dom, cb, by = "ALIAS", all.x = TRUE)
bad <- unique(dom[abs(uniprot_length - screen_length) > 1,
                  .(ALIAS, uniprot_length, screen_length)])
if (nrow(bad)) { cat("[04] LENGTH MISMATCH (>1 residue):\n"); print(bad, class = FALSE) }

setorder(dom, ALIAS, start)
fwrite(dom[, .(ALIAS, orf, acc, kind, name, start, end, uniprot_length, screen_length)],
       file.path(OUT, "protein_domains.csv"))
cat("\n=== domains for the track panels ===\n")
print(dom[, .(ALIAS, kind, name, start, end, uniprot_length, screen_length)], class = FALSE)
cat(sprintf("\nsaved %s\n", OUT))
