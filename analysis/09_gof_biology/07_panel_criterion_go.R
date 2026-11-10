## GO enrichment of the genes that pass the panel criterion in 06_panel_criterion.R.
##
## The criterion selects on HAVING significant calls, and a gene with more variants scored
## has more chances to produce one, so a plain hypergeometric against all tested genes
## measures tiling depth as much as biology. ms_final3/analysis/09_gof_biology/
## 25_go_coverage_matched.R showed how much that matters on the neighbouring gene sets: the
## Ras term went from P 0.0046 to 0.058 once coverage was matched. So every term here gets
## two P-values, and only the permutation one is quotable:
##
##   p_hyper  the usual hypergeometric, for comparison with the naive analysis
##   p_perm   draws of |set| background genes matched on COVERAGE DECILE
##
## p_perm cannot go below 1/(B+1), so B must leave headroom under the multiple-testing
## correction. At 2,000 draws the whole head of the table sat tied at the 5e-04 floor and
## q_perm could not rank it. Rather than pay 50,000 draws on every term, including ones at
## P = 0.2 that need no resolving, terms at or near the floor are redrawn with 20,000 and
## the two stages pooled -- the adaptive scheme 02c already used. B_total records how many
## draws stand behind each row, since 1/(1 + B_total) is that row's floor.
##
## q_perm is BH WITHIN ontology; q_perm_all is BH across both sweeps together. Quote
## q_perm_all: BP and MF are being read as one analysis here, so the correction should
## cover every test that was run.
##
## BACKGROUND. Genes with at least MIN_TESTED coding variants tested, i.e. the genes for which
## the criterion was reachable at all. Testing against every gene in the genome would count
## the untiled ones as failures of a test they were never given.
##
## ONTOLOGY. BP and MF are both swept in full, under identical machinery, with BH applied
## within each ontology. MF is here because the manuscript's kinase and GTPase-activator
## claims rest on GO:0004672 and GO:0005096, which a BP-only sweep cannot produce; but
## testing only those two would be choosing the terms after seeing the sentence, so the
## whole ontology is swept and they take their place in it.
##
## The >=2 foreground hits rule is kept for both. A term with one candidate gene cannot
## reach significance under the permutation null at this set size, so including them only
## inflates the BH denominator with tests that cannot reject.
##
## ANNOTATIONS ARE PROPAGATED (GOALL), 2026-10-19, matching 02c. At leaf level a gene
## carries a median of 3 BP terms against 26 propagated, 82% of leaf terms hold under 10
## genes, and the evidence for one pathway splits across many sets too small to test: the
## 21 terms 02c calls for glucose rest on 31 genes that scatter over 141 leaf terms, the
## largest holding 5 of them. Propagating raises the median term here from 33 genes to
## 119 and cuts sub-10-gene terms from 12% to 3%. It costs two terms, spindle assembly
## (q 0.021 -> 0.054) and homologous chromosome segregation (0.023 -> 0.201), whose
## backgrounds grow while their hits do not; neither is named in the manuscript. Every
## term the text does name survives. Note that the BH denominator grows with it (BP 88 ->
## 479 terms) and that nested ancestors now come through together, so the significant
## list is longer and redundant by construction -- read it with the `genes` column, which
## is there to make rows resting on the same genes visible as such.
##
## Ported from analysis/ste_validation/05_panel_criterion_go.R: the enrichment is
## reported in the manuscript, so its outputs land under results/.
##
## Outputs: results/09_gof_biology/07_panel_criterion_go/
##   go_terms.csv   every BP and MF term hit by >=2 candidate genes, both P, both BH
##   numbers.csv    the values the prose quotes
source("load_frozen.R")

## org.Sc.sgd.db and AnnotationDbi WERE loaded here until 2026-10-21. The mapping had
## already moved to the snapshot; the term NAMES had not, and still came from whatever
## GO.db release the machine carried -- so a label and the set it labelled could come
## from two different Bioconductor versions. That is the hazard
## 12_replication/02_condition_pathway_enrichment.R's own comment warns about, sitting
## unnoticed in the script that was on record as already converted.
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1); set.seed(1)

## THE GO MAPPING COMES FROM yeastannot, PINNED. ms_final4 sourced R/stats_enrichment.R,
## which wrapped clusterProfiler against a live org.Sc.sgd.db -- and that database ships
## a new ORF->GO mapping with every Bioconductor release, twice a year, so the same
## script on the same input gave different enrichment on a different machine.
##
## ms_final5 first solved that with its own freeze/07 + R/go_annotation.R. Both are gone:
## the problem belongs to the annotation database, not to this manuscript, so it lives in
## yeastannot now and every consumer gets the fix. build_gene2go() takes the snapshot
## through `annotation=`; verified identical to the retired local copy across all eight
## ontology x propagate combinations.
OUT <- ms_results("09_gof_biology", "07_panel_criterion_go")
GO_SNAP <- ms_frozen("go_annotation.qs")

## Same two-stage permutation as 12_replication/02_condition_pathway_enrichment.R, and
## deliberately the same numbers: the two coverage-matched enrichments in the manuscript
## should not be read against different amounts of permutation. B_REFINE was 100000 until
## 2026-10-26: 02 dropped to 20,000 on 2026-10-21 and this script did not follow.
B_PERM    <- 2000L
B_REFINE  <- 20000L
REFINE_AT <- 0.005
## Background: genes with at least three protein-altering variants tested, i.e. the
## genes for which the criterion was reachable at all. This counts variants TESTED,
## not variants significant, so it has to match the criterion's threshold of three in
## 34: at 2 the background admitted 143 genes that could never produce three
## significant calls, which is exactly what the "reachable at all" rule is meant to
## exclude. Moving it to 3 leaves the term list and both q_hyper counts unchanged and
## costs one BP term at q_perm_all (31 -> 30).
MIN_TESTED <- 3L

hit <- fread(file.path(ms_results("09_gof_biology", "06_panel_criterion"),
                       "panel_gene_candidates.csv"))

d <- data.table::copy(cbe_df)
d <- d[is_variant_rep == TRUE & !is.na(estimate) & !is.na(FDR) & !is.na(model_gene_id) &
       CONSEQUENCE %chin% c("nonsynonymous", "stop_gained")]
bg0 <- d[, .(n_tot = .N, alias = ALIAS[1]), by = model_gene_id][n_tot >= MIN_TESTED]

sweep_ontology <- function(ont) {
  g2g <- lapply(yeastannot::build_gene2go(bg0$model_gene_id, ont,
                  propagate = TRUE, annotation = GO_SNAP), unique)
  bg  <- bg0[model_gene_id %chin% names(g2g)]
  fg  <- intersect(hit$model_gene_id, bg$model_gene_id)
  fgt   <- table(unlist(g2g[fg]))
  terms <- names(fgt)[fgt >= 2]
  cat(sprintf("[%s] candidates annotated %d | background %d | terms tested %d\n",
              ont, length(fg), nrow(bg), length(terms)))
  if (!length(terms)) return(NULL)

  M <- vapply(terms, function(t) vapply(g2g[bg$model_gene_id], function(v) t %in% v,
                                        logical(1)), logical(nrow(bg)))
  dimnames(M) <- list(bg$model_gene_id, terms)
  obs <- colSums(M[fg, , drop = FALSE]); bgh <- colSums(M)
  ph  <- phyper(obs - 1, bgh, nrow(bg) - bgh, length(fg), lower.tail = FALSE)

  bg[, stratum := cut(n_tot, unique(quantile(n_tot, seq(0, 1, 0.1))),
                      include.lowest = TRUE, labels = FALSE)]
  tgt <- bg[model_gene_id %chin% fg, .N, by = stratum]
  idx <- split(seq_len(nrow(bg)), bg$stratum)

  ## Draw B coverage-matched sets and return, per term, how often the permuted hit count
  ## reaches the observed one. `cols` restricts the scoring to the terms still in play,
  ## which is what makes the second stage affordable: the draw is shared across terms,
  ## so only the columns being refined are scored.
  draw <- function(B, cols) {
    d <- vapply(seq_len(B), function(i) {
      pick <- unlist(lapply(seq_len(nrow(tgt)), function(j)
        sample(idx[[as.character(tgt$stratum[j])]], tgt$N[j])))
      colSums(M[pick, cols, drop = FALSE])
    }, numeric(length(cols)))
    if (is.null(dim(d))) d <- matrix(d, nrow = length(cols))
    list(ge = rowSums(d >= obs[cols]), sum = rowSums(d))
  }

  s1 <- draw(B_PERM, terms)
  ge <- s1$ge; tot <- s1$sum; bt <- rep(B_PERM, length(terms))
  ## stage two on the terms whose stage-one P is at or near the floor
  hot <- terms[(1 + ge) / (1 + B_PERM) <= REFINE_AT]
  if (length(hot)) {
    cat(sprintf("[%s] refining %d terms at %d draws\n", ont, length(hot), B_REFINE))
    s2 <- draw(B_REFINE, hot)
    h <- match(hot, terms)
    ge[h] <- ge[h] + s2$ge; tot[h] <- tot[h] + s2$sum; bt[h] <- bt[h] + B_REFINE
  }
  pp <- (1 + ge) / (1 + bt)

  ## go_terms() returns SNAPSHOT order, not `terms` order, so this matches rather than
  ## assigns -- the one place the pinned call is not a drop-in for AnnotationDbi::Term().
  .tm <- yeastannot::go_terms(terms, annotation = GO_SNAP)
  r <- data.table(ontology = ont, GO = terms, term = .tm$term[match(terms, .tm$GO)],
                  fg_hits = obs, fg_n = length(fg), bg_hits = bgh, bg_n = nrow(bg),
                  null_mean = round(tot / bt, 2), B_total = bt,
                  p_hyper = ph, q_hyper = p.adjust(ph, "BH"),
                  p_perm = pp, q_perm = p.adjust(pp, "BH"))
  ## M[fg, ] is already in fg order, so take the names from the matrix rather than by
  ## subsetting bg, where the row order differs from fg and would scramble the list.
  r[, genes := vapply(GO, function(t) {
    ids <- fg[M[fg, t]]
    paste(sort(bg$alias[match(ids, bg$model_gene_id)]), collapse = " ")
  }, character(1))]
  r[]
}

out <- rbindlist(lapply(c("BP", "MF"), sweep_ontology))
out[, q_perm_all := p.adjust(p_perm, "BH")]
setorder(out, ontology, p_perm, p_hyper)
fwrite(out, file.path(OUT, "go_terms.csv"))

cat("\n")
print(out[, .(terms = .N, sig_hyper = sum(q_hyper < 0.05), sig_perm = sum(q_perm < 0.05),
              sig_perm_all = sum(q_perm_all < 0.05),
              lost_to_coverage = sum(q_hyper < 0.05 & q_perm_all >= 0.05)), by = ontology],
      class = FALSE)

for (ont in c("BP", "MF")) {
  cat(sprintf("\n=== %s: holds under the coverage-matched null (q_perm_all < 0.05) ===\n", ont))
  print(out[ontology == ont & q_perm_all < 0.05,
            .(term, fg = sprintf("%d/%d", fg_hits, fg_n), bg_hits, null = null_mean,
              q_hyper = signif(q_hyper, 2), q_perm_all = signif(q_perm_all, 2), genes)],
        class = FALSE, nrows = 40)
}

## ── numbers for the prose ─────────────────────────────────────────────────
## Every value the paragraph quotes, so nothing is typed into the Rmd. Terms are
## addressed by GO id rather than by label, because AnnotationDbi::Term() wording can
## change between ontology releases and a renamed term would silently drop a number.
NUM_TERMS <- c(kinase = "GO:0004672", mapkkk = "GO:0004709", mapkk = "GO:0004708",
               scaffold = "GO:0005078",
               ## the three blocks the paragraph names, one representative term each
               pheromone = "GO:0000750",   # pheromone-dependent signal transduction
               osmotic   = "GO:0071474",   # cellular hyperosmotic response
               spindle   = "GO:0051225",   # spindle assembly
               chromseg  = "GO:0045143")   # homologous chromosome segregation
tn <- function(go, col) {
  r <- out[GO == go]
  if (!nrow(r)) return(NA_character_)
  switch(col, fg = as.character(r$fg_hits[1]), null = sprintf("%.1f", r$null_mean[1]),
         q = sprintf("%.3f", r$q_perm_all[1]), genes = r$genes[1])
}
nums <- rbindlist(lapply(names(NUM_TERMS), function(k) data.table(
  metric = paste0(k, c("_n", "_null", "_q", "_genes")),
  value  = vapply(c("fg", "null", "q", "genes"), function(cc) tn(NUM_TERMS[[k]], cc),
                  character(1)))))
## Which declared pheromone-cascade genes the scan returned, split by the direction the
## pathway predicts for them. Emitted rather than typed into the prose: the criterion has
## been retuned more than once and a hardcoded membership list would not survive it.
## Script 10 runs before this one, so its gene table is current.
pwg <- fread(file.path(ms_results("09_gof_biology", "02_mating_pathway_comprehensive"),
                       "mating_gene_level.csv"))
inset <- pwg[ALIAS %chin% hit$alias]
nums <- rbind(data.table(metric = "cascade_in_set_n",
                         value = as.character(nrow(inset))),
              data.table(metric = "cascade_positive",
                         value = paste(sort(inset[predicted == "enriched"]$ALIAS), collapse = " ")),
              data.table(metric = "cascade_negative",
                         value = paste(sort(inset[predicted == "depleted"]$ALIAS), collapse = " ")),
              data.table(metric = "n_candidates", value = as.character(nrow(hit))),
              data.table(metric = "n_background", value = as.character(nrow(bg0))),
              data.table(metric = "n_bp_sig", value = as.character(out[ontology == "BP", sum(q_perm_all < 0.05)])),
              data.table(metric = "n_mf_sig", value = as.character(out[ontology == "MF", sum(q_perm_all < 0.05)])),
              nums)
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("\n=== numbers for the prose ===\n"); print(nums, class = FALSE)
cat("\nsaved", OUT, "\n")
