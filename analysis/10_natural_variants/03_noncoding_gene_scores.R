## Locus-level fitness scores for non-coding-RNA genes.
##
## The per-variant edit-burden confound means we cannot attribute a
## non-coding-RNA effect to any single edit (see NCRNA_HITS_REPORT.md); the
## honest unit is the locus. This fits the SAME joint fixed-effect model used for
## coding genes and for intron loci (R/fit_joint_logistic.R::
## fit_gene_level_with_controls), keyed on the RNA-gene locus (model_gene_id)
## instead of GENEID. The per-locus fixed effect is the mean fitness cost of
## perturbing that RNA.
##
## ms_final4 gene-score contract (see ms_final4/_scaffolds/gene_score.R): the locus
## score is the reported response (estimate / std.error) with the editing covariates
## (activity, edit count, tiered burden) IN the locus model — loci differ
## systematically in cytosine density, so the control lives in the model that
## produces the P.
##
## That IS the covariate design, so there is no `_cov` companion here.
##
## Output: results/10_natural_variants/03_noncoding_gene_scores/
##           noncoding_gene_scores.csv, numbers.csv
source("load_frozen.R")

suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(rtracklayer)
})
source("R/fit_joint_logistic.R")
OUT <- ms_results("10_natural_variants", "03_noncoding_gene_scores")
GFF <- ms_external("sgd_R64-5-1_20240529",
                   "saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz")

d <- data.table::copy(cbe_df); d <- unique(d, by = "gUID")
## same row universe as the intron-locus sibling (15_intron_gene_scores.R): the
## reported response plus the covariate columns the locus model needs.
nc <- d[CONSEQUENCE == "noncoding" & noncoding_class == "noncoding_gene" &
        !is.na(estimate) & !is.na(std.error) & std.error > 0 &
        !is.na(model_gene_id) & !is.na(forecast_be_score) & !is.na(bases.edited)]

## ── locus-level joint fixed-effect score (>=2 variants per locus) ───────────
## Reported response, single class, so activity / bases.edited / tiered burden enter
## as plain in-model covariates (weights 1/std.error²).
res <- as.data.table(fit_gene_level_with_controls(
  nc, gene_col = "model_gene_id", class_col = NULL, min_n_per_gene = 2L))
res[, padj := p.adjust(p, "BH")]

## ── annotate each locus: RNA type + common name from the GFF ────────────────
gff  <- import.gff3(GFF)
rtypes <- c("snoRNA","snoRNA_gene","snRNA","snRNA_gene","tRNA","tRNA_gene",
            "ncRNA","ncRNA_gene","telomerase_RNA","telomerase_RNA_gene",
            "rRNA","rRNA_gene")
feat <- gff[gff$type %in% rtypes]
ids  <- as.character(feat$ID)
nm   <- as.character(feat$Name)
gn   <- if (!is.null(feat$gene)) as.character(feat$gene) else rep(NA_character_, length(feat))
## common name = gene attribute (e.g. SCR1) if present, else Name, else ID
cname <- ifelse(!is.na(gn), gn, ifelse(!is.na(nm), nm, ids))
rt    <- sub("_gene$", "", as.character(feat$type))
## locus can be matched by its systematic ID, Name, or common gene name
lut <- data.table(
  mgid  = c(ids, nm, gn),
  rtype = rep(rt, 3),
  name  = rep(cname, 3))
lut <- unique(lut[!is.na(mgid)], by = "mgid")
res[lut, on = .(model_gene_id = mgid), `:=`(rtype = i.rtype, common_name = i.name)]

## ── tRNA amino-acid / anticodon + genomic copy number (multi-target proxy) ───
tr    <- gff[gff$type == "tRNA_gene"]
tr_al <- vapply(tr$Alias, function(x) paste(unlist(x), collapse = ","), character(1))
tr_ac <- sub(".*(t[A-Z]\\([A-Za-z]+\\)).*", "\\1", tr_al)
tr_ac[!grepl("^t[A-Z]\\(", tr_ac)] <- NA_character_
tr_note <- if (!is.null(tr$Note))
  vapply(tr$Note, function(x) paste(unlist(x), collapse = " "), character(1)) else NA_character_
tr_aa <- sub(" tRNA.*", "", sub(",.*", "", tr_note))
copies <- as.data.table(table(anticodon = tr_ac))
setnames(copies, "N", "genomic_copies")
trlut <- data.table(model_gene_id = as.character(tr$ID), aa = tr_aa, anticodon = tr_ac)
trlut <- merge(trlut, copies, by = "anticodon", all.x = TRUE)
res[trlut, on = "model_gene_id",
    `:=`(aa = i.aa, anticodon = i.anticodon, genomic_copies = i.genomic_copies)]

## function note (for the named RNP hits) from the GFF
alln <- vapply(gff$Note, function(x) paste(unlist(x), collapse = " "), character(1))
notelut <- unique(data.table(model_gene_id = as.character(gff$ID),
                             func = substr(alln, 1, 90))[!is.na(model_gene_id) & func != ""],
                  by = "model_gene_id")
res[notelut, on = "model_gene_id", func := i.func]

## per-locus context: n variants, n depleted at variant level, best effect
ctx <- nc[, .(n_var = .N,
              n_depleted_var = sum(is_variant_rep & !is.na(FDR) & FDR < 0.05 & estimate < 0),
              best_var_effect = min(estimate)),
          by = model_gene_id]
res[ctx, on = "model_gene_id",
    `:=`(n_var = i.n_var, n_depleted_var = i.n_depleted_var,
         best_var_effect = i.best_var_effect)]

setcolorder(res, c("model_gene_id","common_name","rtype","aa","anticodon",
                   "genomic_copies","n","effect","se","t","p","padj",
                   "n_var","n_depleted_var","best_var_effect","func"))
res <- res[order(p)]
fwrite(res, file.path(OUT, "noncoding_gene_scores.csv"))

## ── guide-cassette interaction controls ─────────────────────────────────────
## The guide is expressed from the SNR52 Pol III promoter with a glycine tRNA
## in the processing cassette. Two artifact predictions, both testable here:
##  (1) glycine-tRNA loci (homologous to the cassette tRNA) should be the hits
##      if cassette self-editing drove the signal;
##  (2) the endogenous SNR52 locus could show promoter self-interaction.
gly     <- res[grepl("Glycine", aa)]
snr52_n <- nrow(nc[model_gene_id == "YNCE0020C"])   # endogenous SNR52 = YNCE0020C

## ── summary ─────────────────────────────────────────────────────────────────
sig <- res[padj < 0.05 & effect < 0]
cat(sprintf("\nLoci scored (>=2 variants): %d\n", nrow(res)))
cat(sprintf("Depleted at locus level (padj<0.05, effect<0): %d\n", nrow(sig)))
cat("\nBy RNA class (scored / depleted):\n")
print(res[, .(scored = .N, depleted = sum(padj < 0.05 & effect < 0)),
          by = rtype][order(-depleted)])
cat("\nTop depleted RNA loci:\n")
print(head(sig[, .(common_name, rtype, aa, genomic_copies, n, effect, padj)], 20))
cat("\n-- cassette controls --\n")
cat(sprintf("glycine-tRNA loci scored: %d ; depleted: %d\n",
            nrow(gly), nrow(gly[padj < 0.05 & effect < 0])))
cat(sprintf("endogenous SNR52 (YNCE0020C) variants in set: %d\n", snr52_n))

## ── single-copy vs multicopy tRNA redundancy ────────────────────────────────
## Only tRNAs carry a genomic copy number, so the redundancy contrast is testable
## within that class: a uniquely encoded tRNA has no paralogous locus to buffer
## disruption, a member of a multicopy family does. Both arms are read off the
## same locus-level callset (padj < 0.05 & effect < 0) used everywhere else.
trn <- res[rtype == "tRNA" & !is.na(genomic_copies)]
trn[, `:=`(single = genomic_copies == 1, dep = padj < 0.05 & effect < 0)]
trn_tab <- table(single = factor(trn$single, c(TRUE, FALSE)),
                 dep    = factor(trn$dep,    c(TRUE, FALSE)))
trn_ft  <- fisher.test(trn_tab, alternative = "greater")
## Smallest FDR in the multicopy arm: the main text states that arm against the
## FDR < 0.05 callset rather than a separate test, so it needs the floor.
trn_multi_fdr_min <- min(trn[single %in% FALSE, padj], na.rm = TRUE)
cat("\n-- tRNA copy-number redundancy --\n"); print(trn_tab)
cat(sprintf("single-copy %d/%d vs multicopy %d/%d ; Fisher's exact (one-sided) P = %.4g\n",
            trn[single %in% TRUE  & dep %in% TRUE, .N], trn[single %in% TRUE,  .N],
            trn[single %in% FALSE & dep %in% TRUE, .N], trn[single %in% FALSE, .N],
            trn_ft$p.value))
cat(sprintf("multicopy arm smallest FDR = %.3f\n", trn_multi_fdr_min))

## ── manuscript numbers ──────────────────────────────────────────────────────
named <- sig[!is.na(common_name) & !grepl("^YNC", common_name), common_name]
nums <- data.table(metric = c(
  "loci_scored","loci_depleted",
  "dep_tRNA","dep_snoRNA","dep_ncRNA","dep_snRNA",
  "gly_loci_scored","gly_loci_depleted","snr52_variants",
  "tRNA_single_scored","tRNA_single_dep","tRNA_multi_scored","tRNA_multi_dep",
  "tRNA_copy_p","tRNA_multi_fdr_min",
  "named_hits"),
  value = c(nrow(res), nrow(sig),
            nrow(sig[rtype=="tRNA"]), nrow(sig[rtype=="snoRNA"]),
            nrow(sig[rtype=="ncRNA"]), nrow(sig[rtype=="snRNA"]),
            nrow(gly), nrow(gly[padj<0.05 & effect<0]), snr52_n,
            trn[single %in% TRUE,  .N], trn[single %in% TRUE  & dep %in% TRUE, .N],
            trn[single %in% FALSE, .N], trn[single %in% FALSE & dep %in% TRUE, .N],
            trn_ft$p.value, trn_multi_fdr_min,
            paste(sort(named), collapse=", ")))
fwrite(nums, file.path(OUT, "numbers.csv"))
