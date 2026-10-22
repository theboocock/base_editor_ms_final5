## Genome-wide scan for gain-of-function signatures, in BOTH directions. In each, the
## gene's stop codons establish what loss of function does, and a missense pointing the
## OTHER way therefore cannot be loss of function -- leaving gain of function as the
## reading. The gene supplies its own internal control, which is what makes this stronger
## than nominating a GOF allele from its effect size alone.
##
##   UP   enriching stop + depleting missense.
##        Truncation HELPS, so the gene's activity carries a fitness cost. A missense that
##        HURTS is then most simply read as RAISING that costly activity. This is the STE7
##        argument generalised.
##
##   DOWN depleting stop + enriching missense.
##        Truncation HURTS, so the gene's activity is required. A missense that HELPS is
##        then a hypermorph: it does the required job better than wild type. This is the
##        classical GOF case and the one the manuscript's GOF section already discusses.
##
## Restricted to missense and stops; synonymous and noncoding are out of scope.
##
## Two things are flagged rather than assumed away:
##   the opposite-direction counts (n_dep_stop / n_enr_stop, n_enr_mis / n_dep_mis), which
##     say whether a class in that gene also points the other way; and
##   the REPLICATION CHECK below, which is the more important of the two.
##
## Canonical callset (FDR < 0.05 + sign(estimate)), variant level (is_variant_rep), no
## adjustment layer.
##
## Outputs: results/09_gof_biology/03_stop_enriched_missense_depleted/
##   signature_genes_up.csv     genes with enriching stop + depleting missense
##   signature_genes_down.csv   genes with depleting stop + enriching missense
##   gof_candidates_up.csv      the depleting missense alleles in the UP genes
##   gof_candidates_down.csv    the enriching missense alleles in the DOWN genes
##   summary.csv                headline counts
source("load_frozen.R")

source("_scaffolds/gene_score.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })

OUT <- ms_results("09_gof_biology", "03_stop_enriched_missense_depleted")

d <- data.table::copy(cbe_df)[is_variant_rep == TRUE & !is.na(estimate)]
g1 <- function(x) { x <- unlist(x); if (!length(x)) NA else x[1] }
d[, aa  := vapply(PROTEINLOC, function(x) suppressWarnings(as.integer(g1(x))), integer(1))]
d[, ess := vapply(essential,  function(x) as.logical(g1(x)), logical(1))]
d[, vid := vapply(vcf_id, function(x) paste(unlist(x), collapse = "|"), character(1))]
d[, dir := fcase(FDR < 0.05 & estimate > 0, "enriched",
                 FDR < 0.05 & estimate < 0, "depleted", default = "n.s.")]
d[, pct := pct_per_gen(estimate)]
d <- d[CONSEQUENCE %chin% c("nonsynonymous", "stop_gained")]

sig <- d[dir != "n.s."]

per_gene <- sig[, .(
  n_sig      = .N,
  n_enr_stop = sum(CONSEQUENCE == "stop_gained"   & dir == "enriched"),
  n_dep_stop = sum(CONSEQUENCE == "stop_gained"   & dir == "depleted"),
  n_dep_mis  = sum(CONSEQUENCE == "nonsynonymous" & dir == "depleted"),
  n_enr_mis  = sum(CONSEQUENCE == "nonsynonymous" & dir == "enriched"),
  best_enr_stop_pct = { z <- pct[CONSEQUENCE == "stop_gained" & dir == "enriched"]
                        if (length(z)) round(max(z), 2) else NA_real_ },
  worst_dep_stop_pct = { z <- pct[CONSEQUENCE == "stop_gained" & dir == "depleted"]
                         if (length(z)) round(min(z), 2) else NA_real_ },
  earliest_enr_stop_pos = { z <- codon_position_rel[CONSEQUENCE == "stop_gained" & dir == "enriched"]
                            if (length(z)) round(100 * min(z, na.rm = TRUE)) else NA_real_ },
  earliest_dep_stop_pos = { z <- codon_position_rel[CONSEQUENCE == "stop_gained" & dir == "depleted"]
                            if (length(z)) round(100 * min(z, na.rm = TRUE)) else NA_real_ },
  worst_dep_mis = { z <- pct[CONSEQUENCE == "nonsynonymous" & dir == "depleted"]
                    if (length(z)) round(min(z), 2) else NA_real_ },
  best_enr_mis  = { z <- pct[CONSEQUENCE == "nonsynonymous" & dir == "enriched"]
                    if (length(z)) round(max(z), 2) else NA_real_ },
  essential = g1(ess)),
  by = .(ALIAS, model_gene_id)]

## ---- the replication check (the "HKR1 check") -------------------------------
## Selecting a gene for having ONE significant stop in a given direction selects on a noisy
## extreme: across thousands of genes with several stops each, some will clear FDR 0.05 by
## chance. The median effect across ALL of the gene's stops, significant or not, is not
## selected on, so it is the honest estimator of what truncating the gene does. HKR1 is why
## this exists: 1 of its 5 stops enriches at FDR 0.047 while the other four, including an
## equally early one at codon 214, sit flat, giving a median of only +0.21. The check is
## only meaningful where several stops were scored, so n_stops_scored travels with it.
allstops <- d[CONSEQUENCE == "stop_gained",
              .(n_stops_scored = .N, median_stop_pct = round(median(pct), 2),
                n_stops_pos = sum(estimate > 0)),
              by = model_gene_id]
per_gene <- merge(per_gene, allstops, by = "model_gene_id", all.x = TRUE)

## ---- the two signatures -----------------------------------------------------
up   <- per_gene[n_enr_stop > 0 & n_dep_mis > 0]
down <- per_gene[n_dep_stop > 0 & n_enr_mis > 0]
## the check agrees with the claimed direction when the median stop effect points the
## same way as the significant stop(s) that selected the gene.
up  [, check_agrees := median_stop_pct > 0]
down[, check_agrees := median_stop_pct < 0]
setorder(up,   -median_stop_pct)
setorder(down,  median_stop_pct)

cand <- function(genes, mis_dir) {
  if (!nrow(genes)) return(data.table())
  m <- merge(sig[CONSEQUENCE == "nonsynonymous" & dir == mis_dir,
                 .(model_gene_id, ALIAS, codon = aa, protein_length_codons,
                   pct = round(pct, 2), FDR = signif(FDR, 3),
             ## the z behind FDR, so the prose can report the statistic and not
             ## merely name the test (`statistic` == estimate/std.error on cbe_df)
             z = round(statistic, 1), bases.edited,
                   bystander_tier1_pass, bystander_tier2_pass, guide, vcf_id = vid)],
             genes[, .(model_gene_id, essential, n_stops_scored, median_stop_pct,
                       check_agrees)],
             by = "model_gene_id")
  setorder(m, -check_agrees, ALIAS, codon)
  m[]
}
cand_up   <- cand(up,   "depleted")
cand_down <- cand(down, "enriched")

## ---- two stop-free selections -----------------------------------------------
## The two signatures above need STOPS in the gene to establish what loss of function does,
## which restricts them to genes that happen to carry scored truncations. There are two
## other ways to know a gene's function is required, neither of which needs stops:
##
##   ESSENTIAL   the gene is annotated essential. Deleting it is lethal, so any variant
##               that IMPROVES fitness is a hypermorph candidate by definition.
##   DEPLETING   the gene's own aggregate score depletes significantly in this screen.
##               Same logic, established from the data rather than from annotation.
##
## In both, the candidates are simply the significant ENRICHING variants. This is the
## selection the manuscript's GOF section already uses. Evidence is gene-level rather than
## within-gene, so it is weaker per allele, but it is not restricted to genes with stops.
gs <- as.data.table(cbe_gene_stat_joint)
if (!"gene_effect" %in% names(gs) && "effect" %in% names(gs)) setnames(gs, "effect", "gene_effect")
gkey <- if ("model_gene_id" %in% names(gs)) "model_gene_id" else "GENEID"
gl <- gs[, .(model_gene_id = get(gkey), gene_effect, padj)]
gl[, gene_pct := round(pct_per_gen(gene_effect), 3)]

enr <- sig[dir == "enriched",
           .(model_gene_id, ALIAS, codon = aa, protein_length_codons, CONSEQUENCE,
             pct = round(pct, 2), FDR = signif(FDR, 3),
             ## the z behind FDR, so the prose can report the statistic and not
             ## merely name the test (`statistic` == estimate/std.error on cbe_df)
             z = round(statistic, 1), bases.edited,
             bystander_tier1_pass, bystander_tier2_pass, guide, vcf_id = vid)]

## per-gene context that travels with both selections
ctx <- per_gene[, .(model_gene_id, essential, n_sig, n_enr_mis, n_enr_stop, n_dep_mis,
                    n_dep_stop, n_stops_scored, median_stop_pct)]

## emit() WRITES ONE TABLE, NOT FOUR. On 2026-10-22 both fwrite()s were removed here on
## the claim that all four enriching_in_{essential,depleting}_{genes,alleles}.csv files
## were read by nothing. That was wrong for one of them: manuscript.Rmd reads
## enriching_in_essential_alleles.csv for IPL1 W33*, the opposing-effects result in the
## main text, and from then until it was restored the effect size and its P rendered as
## NA. The check that was supposed to catch this asks "does every file on disk have a
## reader"; a file that has been DELETED is not on disk, so it was never asked about.
## The other three have no reader and are not written.
emit <- function(keep, tag) {
  al <- merge(enr[model_gene_id %chin% keep], gl, by = "model_gene_id")
  al <- merge(al, ctx, by = "model_gene_id")
  setorder(al, -pct)
  gn <- al[, .(n_enriched = .N, best_enr = max(pct), classes = paste(sort(unique(
           fifelse(CONSEQUENCE == "stop_gained", "stop", "missense"))), collapse = "+")),
         by = .(model_gene_id, ALIAS, essential, gene_pct, padj, n_dep_mis, n_dep_stop,
                n_stops_scored, median_stop_pct)]
  setorder(gn, -best_enr)
  if (tag == "enriching_in_essential")
    fwrite(al, file.path(OUT, paste0(tag, "_alleles.csv")))
  list(genes = gn, alleles = al)
}

ess_set <- emit(ctx[essential == TRUE]$model_gene_id,            "enriching_in_essential")
dep_set <- emit(gl[padj < 0.05 & gene_effect < 0]$model_gene_id, "enriching_in_depleting")

## ---- report ----------------------------------------------------------------
shw <- function(x, cols) print(x[, ..cols], class = FALSE)

cat(sprintf("\n%d genes carry >=1 significant variant (missense or stop)\n", nrow(per_gene)))
cat(sprintf("  %d have >=1 ENRICHING stop, %d have >=1 DEPLETING stop\n",
            per_gene[n_enr_stop > 0, .N], per_gene[n_dep_stop > 0, .N]))

cat("\n================ UP: enriching stop + depleting missense ================\n")
cat(sprintf("%d genes, %d candidate alleles; %d genes pass the replication check\n\n",
            nrow(up), nrow(cand_up), up[check_agrees == TRUE, .N]))
shw(up[order(-median_stop_pct)],
    c("ALIAS","essential","n_stops_scored","n_enr_stop","median_stop_pct","check_agrees",
      "earliest_enr_stop_pos","n_dep_mis","worst_dep_mis","n_enr_mis"))

cat("\n================ DOWN: depleting stop + enriching missense ================\n")
cat(sprintf("%d genes, %d candidate alleles; %d genes pass the replication check\n\n",
            nrow(down), nrow(cand_down), down[check_agrees == TRUE, .N]))
shw(down[order(median_stop_pct)],
    c("ALIAS","essential","n_stops_scored","n_dep_stop","median_stop_pct","check_agrees",
      "earliest_dep_stop_pos","n_enr_mis","best_enr_mis","n_dep_mis"))

cat("\n-- DOWN candidate alleles (enriching missense in a gene whose truncation hurts) --\n")
if (nrow(cand_down)) {
  shw(cand_down, c("ALIAS","essential","codon","protein_length_codons","pct","FDR",
                   "bases.edited","bystander_tier2_pass","n_stops_scored",
                   "median_stop_pct","check_agrees"))
} else cat("(none)\n")

cat("\n============ enriching variants in genes ANNOTATED ESSENTIAL ============\n")
cat(sprintf("%d alleles in %d genes\n\n", nrow(ess_set$alleles), nrow(ess_set$genes)))
shw(ess_set$genes, c("ALIAS","gene_pct","padj","n_enriched","best_enr","classes",
                     "n_dep_mis","n_stops_scored","median_stop_pct"))

cat("\n============ enriching variants in genes with a DEPLETING gene score ============\n")
cat(sprintf("%d alleles in %d genes, %d essential\n\n", nrow(dep_set$alleles),
            nrow(dep_set$genes), dep_set$genes[essential == TRUE, .N]))
shw(dep_set$genes, c("ALIAS","essential","gene_pct","n_enriched","best_enr","classes",
                     "n_dep_mis","n_stops_scored","median_stop_pct"))

summ <- data.table(
  metric = c("genes with >=1 significant variant",
             "genes with >=1 enriching stop", "genes with >=1 depleting stop",
             "UP genes", "UP genes passing replication check", "UP candidate alleles",
             "DOWN genes", "DOWN genes passing replication check", "DOWN candidate alleles",
             "enriching alleles in essential genes", "...in how many genes",
             "enriching alleles in gene-level depleting genes", "...in how many genes"),
  value  = c(nrow(per_gene), per_gene[n_enr_stop > 0, .N], per_gene[n_dep_stop > 0, .N],
             nrow(up), up[check_agrees == TRUE, .N], nrow(cand_up),
             nrow(down), down[check_agrees == TRUE, .N], nrow(cand_down),
             nrow(ess_set$alleles), nrow(ess_set$genes), nrow(dep_set$alleles), nrow(dep_set$genes)))
fwrite(summ, file.path(OUT, "summary.csv"))
cat(sprintf("\nsaved to %s/\n", OUT))
