#!/usr/bin/env Rscript
## freeze/10_protein_domains.R -- UniProt domain annotation for the three MAPK-module
## proteins the gain-of-function section draws.
##
## 09_gof_biology/04_protein_domains.R needs domain boundaries for ONE gene, IPL1
## (YPL209C), to draw the domain track above the per-codon panel in figS_ipl1. ms_final4
## also carried STE7 and STE11 for a MAPK-module track the manuscript does not use --
## figure 5 is the cascade schematic and the stop-vs-missense panel, and it calls
## nothing from figures/_lib/tracks.R. The two tables in the pipeline repo are:
##
##   data/foldx/uniprot_orf_map.tsv        5,852 rows, ORF -> UniProt accession
##   data/interpro/yeast_uniprot_domains.tsv  6,068 rows, the UniProt feature export
##
## One row of each is the whole requirement. The script already filters the domain table
## itself -- fread(f_dom)[Entry %chin% mp$acc] -- and asserts that every ORF maps, so
## restricting the rows here is lossless by construction and the assertion still does its
## job. The accession is P38991 (IPL1).
##
## All columns are kept. 32 discovers its ORF and accession columns by scanning for one
## that holds the ORF ids rather than naming them, so dropping columns would change which
## one it picks. Rows are the only thing reduced.
##
## Output: data/frozen/{uniprot_orf_map,uniprot_domains}.tsv

suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## the same three the consumer declares
GENES <- c(YPL209C = "IPL1")

f_map <- file.path(PIPE, "data", "foldx", "uniprot_orf_map.tsv")
f_dom <- file.path(PIPE, "data", "interpro", "yeast_uniprot_domains.tsv")
for (f in c(f_map, f_dom)) if (!file.exists(f)) stop("[freeze/10] missing: ", f)

mp <- fread(f_map)
orf_col <- names(mp)[vapply(mp, function(z) any(as.character(z) %chin% names(GENES)),
                            logical(1))][1]
if (is.na(orf_col)) stop("[freeze/10] no column in ", f_map, " holds these ORF ids")
acc_col <- setdiff(names(mp), orf_col)[1]

mp_sub <- mp[as.character(get(orf_col)) %chin% names(GENES)]
if (nrow(mp_sub) != length(GENES))
  stop("[freeze/10] mapped ", nrow(mp_sub), " of ", length(GENES), " ORFs to UniProt")

acc <- unique(as.character(mp_sub[[acc_col]]))
dm  <- fread(f_dom)
dm_sub <- dm[Entry %chin% acc]
if (nrow(dm_sub) != length(acc))
  stop("[freeze/10] ", nrow(dm_sub), " domain rows for ", length(acc), " accessions")

## The track is only worth drawing if the features are actually there.
has_ft <- sum(nzchar(dm_sub[["Domain [FT]"]]) | nzchar(dm_sub[["Region"]]))
if (has_ft < length(acc))
  stop("[freeze/10] only ", has_ft, " of ", length(acc),
       " accessions carry a Domain [FT] or Region record")

## quote = FALSE IS LOAD-BEARING. The UniProt export stores the feature fields as
##     DOMAIN 191..466; /note="Protein kinase"; /evidence="ECO:..."
## UNQUOTED, embedded double quotes and all. fwrite's default quotes the whole field and
## doubles those inner quotes, and fread does not undo it on the way back, so 32's
## regex -- /note="([^"]*)" -- matched the empty string between a doubled pair and every
## domain NAME came back blank while the coordinates stayed right. A silently half-empty
## table; only byte-comparing against ms_final4 caught it. The fields hold no tab or
## newline (asserted below), so writing them verbatim is safe.
.has_sep <- function(d) any(vapply(d, function(z)
  any(grepl("[\t\r\n]", as.character(z))), logical(1)))
if (.has_sep(mp_sub) || .has_sep(dm_sub))
  stop("[freeze/10] a field contains a tab or newline; quote = FALSE would corrupt it")

f_map_out <- file.path(OUT, "uniprot_orf_map.tsv")
f_dom_out <- file.path(OUT, "uniprot_domains.tsv")
fwrite(mp_sub, f_map_out, sep = "\t", quote = FALSE)
fwrite(dm_sub, f_dom_out, sep = "\t", quote = FALSE)

## Round-trip check. Read back what was just written and require the feature fields to
## be character-for-character what the source held. This is the assertion that would
## have caught the quoting bug on the first run.
.back <- fread(f_dom_out)
for (col in c("Domain [FT]", "Region")) {
  a <- as.character(dm_sub[[col]]); b <- as.character(.back[[col]])
  a[is.na(a)] <- ""; b[is.na(b)] <- ""
  if (!identical(a, b))
    stop("[freeze/10] ", col, " did not survive the write; first mismatch:\n  src: ",
         a[which(a != b)[1]], "\n  out: ", b[which(a != b)[1]])
}
## and the thing 32 actually extracts
if (!any(grepl('/note="[^"]+"', .back[["Domain [FT]"]])))
  stop("[freeze/10] no /note=\"...\" survived in Domain [FT]")

cat(sprintf("[freeze/10] uniprot_orf_map.tsv  %d of %s rows\n",
            nrow(mp_sub), format(nrow(mp), big.mark = ",")))
cat(sprintf("[freeze/10] uniprot_domains.tsv  %d of %s rows  (%s)\n",
            nrow(dm_sub), format(nrow(dm), big.mark = ","),
            paste(acc, collapse = ", ")))
