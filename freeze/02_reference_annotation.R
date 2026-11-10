#!/usr/bin/env Rscript
## ms_final5/freeze/02_reference_annotation.R
##
## Vendors the SGD reference annotation: the R64-5-1 GFF3 and the TxDb built from it.
##
## WHY THIS IS A COPY AND NOT A DERIVED TABLE. The plan recorded in the README was "one
## frozen coordinates table" replacing a GFF/TxDb re-parse in 8 scripts. That is the
## wrong shape for two reasons, both found by reading the consumers.
##
##   (1) ONE CONSUMER NEEDS THE TxDb OBJECT ITSELF, not coordinates out of it.
##       04_fitness_genomewide/03_offtarget_edit_predictions.R calls
##       VariantAnnotation::predictCoding(vr, txdb, seqSource = bs), which takes a TxDb
##       and walks its transcript model. No table substitutes for that, so a derived
##       freeze would have forced that script to be rewritten or dropped.
##
##   (2) THE FILES ARE SMALLER THAN THE TABLE WOULD HAVE BEEN WORTH ARGUING ABOUT.
##       gff.gz is 5.2 MB and the TxDb sqlite is 2.0 MB. The whole point of a derived
##       freeze is to avoid shipping something large; 7.2 MB is not that. Copying them
##       keeps every consumer's behaviour byte-identical and costs nothing.
##
## So this lands in data/external/ -- vendored published data, tracked in git, never
## regenerated -- rather than data/frozen/, which is for things freeze/ computes.
##
## The BSgenome that 03_offtarget_edit_predictions.R pairs with the TxDb is
## BSgenome.Scerevisiae.UCSC.sacCer3, a Bioconductor PACKAGE and not a path, so it is a
## library dependency of ms_final5 rather than something to vendor.
##
## NOT CARRIED. data/yeast_ref also holds Essential_ORFs.txt and phenotype_data.tab,
## read only by 05_variant_classes/19_essentiality_annotation_sensitivity.R, which is not
## in run_all and whose output nothing cites. Under the necessity rule for this tree it
## does not come over, so neither do they. The rest of data/yeast_ref (provean RData,
## phastCons wigs, the release tarballs) is read by nothing in the manuscript.
##
## Touches the parent repo. That is what freeze/ is for.
##
## Output: data/external/sgd_R64-5-1_20240529/
##           saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz
##           txdb_R64-5-1_20240529.sqlite
##           CHECKSUMS                           md5, so a silent swap is detectable

suppressPackageStartupMessages({ library(tools) })

HERE   <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
            commandArgs(FALSE), value = TRUE)[1]))))
source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PARENT <- PIPELINE_ROOT
REF    <- file.path(PARENT, "data/yeast_ref/S288C_reference_genome_R64-5-1_20240529")
OUT    <- file.path(HERE, "data/external/sgd_R64-5-1_20240529")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

FILES <- c("saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz",
           "txdb_R64-5-1_20240529.sqlite")

for (f in FILES) {
  s <- file.path(REF, f)
  if (!file.exists(s)) stop("[freeze02] missing in the parent repo: ", s)
  d <- file.path(OUT, f)
  ok <- file.copy(s, d, overwrite = TRUE)
  if (!ok) stop("[freeze02] copy failed: ", f)
  if (!identical(tools::md5sum(s)[[1]], tools::md5sum(d)[[1]]))
    stop("[freeze02] md5 mismatch after copy: ", f)
  message(sprintf("[freeze02] %-52s %5.1f MB", f, file.size(d) / 1024^2))
}

## The TxDb must actually open, not merely copy. A sqlite file truncated in transit is a
## valid file and an invalid database, and the failure would otherwise surface much later
## inside predictCoding().
ok <- requireNamespace("AnnotationDbi", quietly = TRUE) &&
      requireNamespace("GenomicFeatures", quietly = TRUE)
if (ok) {
  txdb <- AnnotationDbi::loadDb(file.path(OUT, "txdb_R64-5-1_20240529.sqlite"))
  ng   <- length(GenomicFeatures::genes(txdb))
  message(sprintf("[freeze02] TxDb opens: %s genes", format(ng, big.mark = ",")))
  if (ng < 6000L) stop("[freeze02] TxDb carries only ", ng, " genes; expected ~6,600")
} else {
  message("[freeze02] AnnotationDbi/GenomicFeatures not installed; TxDb not opened")
}

writeLines(sprintf("%s  %s", tools::md5sum(file.path(OUT, FILES)), FILES),
           file.path(OUT, "CHECKSUMS"))
message(sprintf("[freeze02] wrote %s/CHECKSUMS", OUT))
