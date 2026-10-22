## Manuscript Section: "Genome-wide base editor screen design" — what "genes
## covered" actually means.
##
## 04_cbe_targetable_saturation.R reports n_genes_covered on model_gene_id =
## coalesce(GENEID, nearest_GENEID), so a gene counts as covered even when the
## only guide near it is a NONCODING guide assigned by proximity, and non-ORF
## features (tRNA/ncRNA/etc.) count too. That inflates the figure past the number
## of real protein-coding genes. This script splits it:
##
##   in-feature  : >=1 targeting guide overlapping the annotated feature (GENEID)
##   proximity   : counted only via nearest_GENEID (no guide inside the feature)
## crossed with the SGD ORF classification (Verified / Uncharacterized / Dubious /
## not an ORF), so the manuscript can quote a non-dubious protein-coding count.
##
## Inputs:  guide_universe, manifest (load_frozen.R),
##          yeastannot::load_sgd_orf_status() -> data/external/sgd_R64-5-1_20240529/
## Outputs: results/02_screen_design/05_gene_coverage_by_orf_class/
##            gene_coverage_by_orf_class.csv  (assignment x classification counts)
##            numbers.csv                     (headline counts for the Rmd)
source("load_frozen.R")
## The ORF classification comes from yeastannot, which vendors the same SGD release
## in its own inst/extdata. The paths are passed explicitly anyway, so the numbers are
## read from THIS tree's tracked freeze (freeze/02) rather than from whichever
## yeastannot happens to be installed. Both copies of the two files are byte-identical
## as of R64-5-1_20240529; passing the paths is what keeps that from mattering.

suppressPackageStartupMessages({ library(data.table) })

OUT <- ms_results("02_screen_design", "05_gene_coverage_by_orf_class")

## guide_universe IS the unwrapped table. ms_final4 held it inside a list as
## cbe_full_export$df and reached it through get_full_export_df(); freeze/01 stores
## the data frame itself, so both the wrapper and the accessor are gone.
df <- data.table::copy(guide_universe)
if (!"is_targeting_guide" %in% names(df))
  df[, is_targeting_guide := guide %in% manifest$targeting_guides]

## Same universe filter as script 04: genomic CBE edits only, controls dropped.
genomic <- df[!(is_rguide %in% TRUE) &
              !(chr %in% "rndmer") & !(CONSEQUENCE %in% "randomer")]
design  <- genomic[is_targeting_guide %in% TRUE]

.flat <- function(x) {
  if (is.list(x)) vapply(x, function(z) if (length(z)) as.character(z[[1]]) else NA_character_,
                         character(1)) else as.character(x)
}
design[, gene_in  := .flat(GENEID)]
design[, gene_near := .flat(nearest_GENEID)]

## in-feature = a targeting guide overlaps the annotated feature itself
genes_in   <- unique(na.omit(design$gene_in))
## model_gene_id universe = the 6,722-style count (in-feature OR proximity)
genes_model <- unique(na.omit(fifelse(!is.na(design$gene_in), design$gene_in, design$gene_near)))
genes_prox <- setdiff(genes_model, genes_in)

## ── SGD ORF classification ────────────────────────────────────────────────
orf <- as.data.table(yeastannot::load_sgd_orf_status(
  path           = ms_external("sgd_R64-5-1_20240529", "SGD_features.tab"),
  essential_path = ms_external("sgd_R64-5-1_20240529", "Essential_ORFs.txt")
))[, .(GENEID, orf_classification)]

classify <- function(g, label) {
  d <- merge(data.table(GENEID = g), orf, by = "GENEID", all.x = TRUE)
  d[, cls := fifelse(is.na(orf_classification), "not an ORF (RNA/other)",
                     orf_classification)]
  d[, .(assignment = label, n = .N), by = cls]
}

tab <- rbindlist(list(classify(genes_in,   "in-feature"),
                      classify(genes_prox, "proximity only")))
tab <- dcast(tab, cls ~ assignment, value.var = "n", fill = 0L)
tab[, total := rowSums(.SD), .SDcols = setdiff(names(tab), "cls")]
setorder(tab, -total)

cat("=== genes covered, by assignment route x SGD ORF classification ===\n")
print(tab)

## ── headline numbers ──────────────────────────────────────────────────────
cls_of <- function(g) {
  d <- merge(data.table(GENEID = g), orf, by = "GENEID", all.x = TRUE)
  d$orf_classification
}
c_in <- cls_of(genes_in)

n_model        <- length(genes_model)
n_in           <- length(genes_in)
n_in_orf       <- sum(!is.na(c_in))
n_in_dubious   <- sum(c_in %in% "Dubious")
n_in_nondub    <- sum(!is.na(c_in) & !(c_in %in% "Dubious"))
n_in_verified  <- sum(c_in %in% "Verified")

## Guides per gene on the clean set: non-dubious ORFs with a guide in the feature.
## Script 04's mean/median are over all 6,722 model_gene_id, which includes
## proximity-only genes reached by a handful of nearby noncoding guides.
per_gene_in <- design[!is.na(gene_in), .(n_guides = uniqueN(guide)), by = .(GENEID = gene_in)]
per_gene_in <- merge(per_gene_in, orf, by = "GENEID", all.x = TRUE)
nd  <- per_gene_in[!is.na(orf_classification) & orf_classification != "Dubious"]
ver <- per_gene_in[orf_classification %in% "Verified"]
fwrite(per_gene_in[order(-n_guides)], file.path(OUT, "guides_per_gene_classified.csv"))

nums <- data.table(
  metric = c("n_genes_model_gene_id", "n_genes_in_feature", "n_genes_in_feature_orf",
             "n_genes_in_feature_dubious", "n_genes_in_feature_nondubious_orf",
             "n_genes_in_feature_verified", "n_genes_proximity_only",
             "mean_guides_per_gene_nondubious", "median_guides_per_gene_nondubious",
             "mean_guides_per_gene_verified", "median_guides_per_gene_verified"),
  value  = c(n_model, n_in, n_in_orf, n_in_dubious, n_in_nondub, n_in_verified,
             length(genes_prox),
             round(mean(nd$n_guides)),  round(stats::median(nd$n_guides)),
             round(mean(ver$n_guides)), round(stats::median(ver$n_guides))))
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("\n=== headline ===\n"); print(nums)
cat(sprintf("\nsaved: %s/\n", OUT))
