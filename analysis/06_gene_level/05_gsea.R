## GSEA on the CLASS-BALANCED gene ranking, as the direct counterpart to
## the superseded joint-FE ranking's GSEA, which is no longer part of this tree.
##
## WHY A SEPARATE SCRIPT. The two rankings share only 33% of their top 100 genes, so
## the four processes the main text names (translation, ribosome biogenesis, DNA
## replication, nucleotide biosynthesis) cannot be assumed to carry over -- they have
## to be re-derived. Everything else is held identical to 08 so the comparison is
## like-for-like: same gene-set enrichment, same ontology, same BH cutoff, same seed, and the
## same keyword filter for the "growth processes" bound the prose quotes.
##
## Output: results/06_gene_level/05_gsea/
##           growth_bound.csv          the n / NES / FDR bound the paragraph would use
source("load_frozen.R")
suppressPackageStartupMessages({
  library(data.table); library(clusterProfiler)
})
OUT <- ms_results("06_gene_level", "05_gsea")

## PINNED, 2026-10-21. This called gseGO(OrgDb = org.Sc.sgd.db) -- live -- inside a
## tryCatch that returns NULL, so a Bioconductor release that moved the annotation
## would have written an EMPTY CSV rather than failing. org.Sc.sgd.db reships a new
## ORF->GO mapping twice a year.
##
## GSEA(TERM2GENE=) over the frozen snapshot is EXACTLY what gseGO does internally:
## it builds the same propagated (GOALL) BP map, applies the same default size window,
## and hands the same ranked list to fgsea. Verified before the switch -- 311 terms
## either way, identical ID sets, max |delta| of 0 on setSize, NES and FDR.
GO_SNAP <- ms_frozen("go_annotation.qs")
if (!file.exists(GO_SNAP))
  stop("[05] missing ", GO_SNAP, "\n  Build it:  Rscript freeze/07_go_annotation.R")

gs <- fread(file.path(ms_results("06_gene_level", "02_gene_score"),
                      "class_balanced_gene_score.csv"))
gs <- gs[!is.na(gene_effect) & !is.na(GENEID)]

## Seeded exactly as in 08: GSEA P values are permutation-based, and the main text
## quotes the NES and FDR bounds live from the CSV, so they must be reproducible.
## PER STRATUM, as gseGO did. It built its gene sets from the genes in the ranked list
## it was handed, so the sets are rebuilt here the same way rather than once over the
## union -- same inputs, same defaults, same result.
.term2gene <- function(genes) {
  g2g <- yeastannot::build_gene2go(genes, "BP", propagate = TRUE, annotation = GO_SNAP)
  unique(rbindlist(Map(function(g, terms) data.table(GO = terms, gene = g),
                       names(g2g), g2g)))
}

run_gsea <- function(df, label) {
  if (!nrow(df)) return(NULL)
  ranked <- df[order(-gene_effect), stats::setNames(gene_effect, GENEID)]
  t2g <- .term2gene(names(ranked))
  tm  <- yeastannot::go_terms(unique(t2g$GO), annotation = GO_SNAP)
  ## NO tryCatch. The old one swallowed every error and returned NULL, which wrote an
  ## empty CSV and let the manuscript read nothing -- the failure this pinning exists
  ## to make impossible. If GSEA cannot run, that is a fact worth stopping on.
  set.seed(20260805L)
  res <- GSEA(geneList = ranked, TERM2GENE = t2g,
              TERM2NAME = data.table(GO = tm$GO, term = tm$term),
              pAdjustMethod = "BH", pvalueCutoff = 0.05, verbose = FALSE)
  if (!nrow(as.data.frame(res))) return(NULL)
  out <- setDT(as.data.frame(res)); out[, stratum := label]; out
}

## POOLED ONLY. The essential and non-essential strata were run here until 2026-10-21
## and fed exactly one thing: gsea_class_balanced.csv, which no Rmd, figure, downstream
## script or supplementary-table tab ever opened. Everything that IS read -- `bound`
## below, and the two console tables -- filters to stratum == "pooled", so two of the
## three GSEA runs were computing a table for nobody.
##
## REMOVING THEM CANNOT MOVE THE POOLED RESULT, because set.seed() sits INSIDE
## run_gsea(), before each GSEA call. Every stratum starts from the same seed and none
## of them sees the others' draws; the runs are independent, not a single stream.
all <- run_gsea(gs, "pooled")

## Same keyword filter as the manuscript's .gsea_bound(), so the number the paragraph
## would quote is produced the same way rather than eyeballed off the table.
KW <- "translat|ribosom|replicat|nucleotide|nucleoside|monophosphate"
h <- all[stratum == "pooled" & NES < 0 & p.adjust < 0.05 &
         grepl(KW, Description, ignore.case = TRUE)]
bound <- data.table(n = nrow(h), nes_bound = if (nrow(h)) max(h$NES) else NA_real_,
                    fdr_max = if (nrow(h)) max(h$p.adjust) else NA_real_,
                    n_all_down = all[stratum == "pooled" & NES < 0 & p.adjust < 0.05, .N],
                    n_all_up   = all[stratum == "pooled" & NES > 0 & p.adjust < 0.05, .N])
fwrite(bound, file.path(OUT, "growth_bound.csv"))

## The term-overlap comparison against the joint-FE ranking is gone with the script
## that produced it. It read 08_gene_level_go_enrichment/gsea_ranked_z.csv to ask
## whether the class-balanced score recovers the same GO terms as the superseded
## estimator -- a question from the changeover, answered then. 08 is not in this
## tree, so the guard was permanently false, and overlap_with_joint.csv was read
## by nothing.

cat("\n=== class-balanced GSEA, pooled ===\n")
print(bound, class = FALSE)
cat("\nDOWN (depleted tail), top 20:\n")
print(all[stratum == "pooled" & NES < 0][order(p.adjust)][1:20,
      .(Description, setSize, NES = round(NES, 2), FDR = signif(p.adjust, 2))], class = FALSE)
cat("\nUP (enriched tail), top 10:\n")
print(all[stratum == "pooled" & NES > 0][order(p.adjust)][1:10,
      .(Description, setSize, NES = round(NES, 2), FDR = signif(p.adjust, 2))], class = FALSE)
cat(sprintf("\nsaved to %s/\n", OUT))
