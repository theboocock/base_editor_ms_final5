## Variant-level enrichment for condition-specific effects, at PATHWAY scale and
## Split by direction.
##
## Why this exists alongside 02b's SCAN. 02b already runs a variant-level GO scan with a
## coverage-matched permutation null, and the Ras term fails it (fdr_perm_k 0.066). Two
## things about that scan make it the wrong instrument for the glucose-specific claim,
## and both are fixed here rather than argued around.
##
##   (1) IT POOLS THE TWO DIRECTIONS. Its indicator is FDR_d < 0.05, so a gene counts
##       whether its variants went glucose-specific or galactose-specific. The galactose
##       side is 192 hits dominated by the GAL pathway and the essential-gene purge, and
##       it is 2.5x the glucose rate, so it is most of the background a glucose-specific
##       term is tested against. 02b's own gene-burden block already learned this and
##       emits per direction, noting that IRA2 and GPB2 clear the glucose-specific test
##       and fail the pooled one. The GO scan never got the same treatment.
##
##   (2) ITS TERMS ARE LEAF-LEVEL. It reads direct GO annotations, so "negative
##       regulation of Ras protein signal transduction" is 5 genes. A 5-gene set cannot
##       carry a permutation test: with 3 of 5 genes hit, the null is coarse and the
##       smallest attainable p is bounded well above anything that survives BH across
##       180 terms. Pathway-scale sets are what the biology is organised at anyway.
##
## What changes, precisely. Annotations are taken from GOALL rather than GO, so a gene
## annotated to a specific term also counts toward that term's ancestors. (The 10-300
## size window this line used to describe was removed on 2026-10-19; see the note at
## MIN_K below.) The test, the statistics and the null are 02b's, unchanged and
## deliberately so: the same hypergeometric point estimate and the same coverage-matched
## permutation over whole genes binned by scored-variant deciles.
##
## One test, over variants (user, 2026-12-18). A second permutation over the NUMBER OF
## GENES hit was reported beside it until today, and it was removed rather than
## explained. It was not the guard it looked like: both statistics came from the same
## draw of whole genes, so the variant test ALREADY carries the clustering correction --
## ten variants from three genes are compared against random three-gene sets carrying
## all of their variants. Flattening each gene's count to a 0/1 indicator only threw
## information away, and in small sets the resulting null is too coarse to reach any
## useful P: all 18 glucose-specific terms that cleared the variant test sat between
## 0.163 and 0.431 on the gene test, which is the argument this file's own header makes
## against leaf-level terms, turned on itself. What it was meant to show -- a pathway
## resting on one densely-tiled gene -- is shown by n_genes_hit and genes_hit, which are
## counts and are still emitted. A reader can see "1" without being given a P value.
##
## This is not a replacement for 02b's SCAN and does not write to its outputs. 02b
## answers "which processes are condition-dependent at all"; this answers "which
## pathways are specifically glucose-dependent, or specifically galactose-dependent".
##
## Not circular. The gene sets are GO's, defined without reference to this screen. The
## pathway grouping that reading the hit list suggests (Ras/PKA, its quiescence and
## storage-carbohydrate outputs, glucose sensing and transport) is NOT used to build a
## set here, because a set drawn from the hits cannot then be tested on them.
##
## SCOPE: protein-altering variants (nonsynonymous, stop_gained) only; see the filter below.
##
## Input:  results/12_replication/01_carbon_source_comparison/all_variants_condition.csv.gz
##         data/cache/cbe_df.qs  (guide -> model_gene_id; the CSV carries ALIAS, which is
##         NA for noncoding rows, and `NA %chin% NA` is TRUE -- the trap 02b documents)
## Output: results/12_replication/02_condition_pathway_enrichment/
##           pathway_enrichment.csv   one row per pathway x direction
##         numbers.csv was dropped on 2026-12-18: nothing read it. The three counts it
##         held are in the console summary, where a person running this can see them.
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
## single-threaded underneath, because the permutation forks (see the fork-BLAS note)
setDTthreads(1); Sys.setenv(OMP_NUM_THREADS = "1")
library(parallel)

OUT    <- ms_results("12_replication", "02_condition_pathway_enrichment")
B_PERM <- 2000L
## Adaptive second stage. A permutation P cannot go below 1/(B+1), so at B = 2000 every
## term at the floor reports 0.0005 and they all take the same BH value. That is a
## resolution limit, not a measurement, and at B = 2000 THIRTEEN glucose-specific terms
## tie there -- which means the list cannot be ranked, and "the most significant pathway"
## is not a statement the permutation supports, only one the hypergeometric does.
## So terms at or near the floor are redrawn with 50x the draws. Everything else keeps
## its first-stage P: a term at P = 0.2 does not need resolving and redrawing all 346 at
## B = 100000 costs an hour to sharpen numbers nobody reads.
## B_REFINE was 100000 until 2026-10-21 (James: 20K instead). The second stage exists
## so a permutation P can go below the 1/(B+1) floor of stage one, which matters because
## BH runs over ~600 terms per direction. At 20,000 the pooled floor is ~4.5e-5, three
## orders below anything the paper quotes, and the stage costs a fifth of what it did.
##
## MEASURED, stage 1 alone vs the old 100000: the printed term GO:0051058 moved 0.00084
## -> 0.012 and the significant counts fell 87->79, 28->22, 59->61, because terms sitting
## AT the floor cannot be separated by BH. 20,000 restores the resolution without the
## cost. Nothing in the manuscript reads these counts; only GO:0051058 is quoted.
##
## The permutation is a threshold test, not a ranking statistic -- it answers "does this
## survive a coverage-matched null", and the hypergeometric orders the table. That is why
## the floor is a resolution question rather than a correctness one.
##
## Watch the size window if you lower it further. The 10-300 window was dropped on
## 2026-10-19 specifically BECAUSE the second stage removed this floor for small terms.
## Take the second stage away entirely and restoring MIN/MAX size is the matching change;
## the two were decided together.
B_REFINE  <- 20000L
REFINE_AT <- 0.005
NCORE  <- 12L

## SEEDED, as of 2026-12-18. Nothing seeded this before, so every run returned slightly
## different P values and the number the manuscript quotes moved with them: the Ras term
## came back 0.00916 one run and 0.00764 the next, and the glucose arm had 18 significant
## terms and then 17. Neither is wrong -- that is permutation error at B = 2000 -- but a
## paper whose numbers change when the pipeline is re-run cannot be checked against
## itself, and a reader re-running run_all.R should get the table that is printed.
##
## L'ECUYER + mc.set.seed = TRUE, not set.seed() alone. With mc.set.seed = FALSE every
## forked child inherits ONE state, so the k-th term in each chunk draws from the same
## uniform stream as the k-th term in every other chunk -- the draws are correlated
## across chunks, which is not what a per-term null is supposed to be. L'Ecuyer-CMRG
## gives each child its own substream, derived deterministically from this seed.
##
## Still load-bearing, for the same reason as before: the substream a term gets depends
## on which child it lands in, so NCORE and the term ORDER both have to stay fixed. They
## are pinned here and sorted at the call site.
RNGkind("L'Ecuyer-CMRG")
SEED   <- 20261218L
set.seed(SEED)
## Size window removed, 2026-10-19, matching 09_gof_biology/07_panel_criterion_go.R,
## which has never had one. The 10-300 window was justified by a resolution floor that
## the adaptive second stage above already removed: at B = 2000 a 5-gene term bottomed
## out at 1/2001 and BH could not rank it, but with the second stage it ranks fine. NOT
## the header's Ras example: that was 5 genes at LEAF level, but under GOALL GO:0051058
## carries 13 and would have passed the window anyway (checked 2026-10-26; this note
## used to claim it as the proof, from before propagation). Dropping the window
## is additive: glucose keeps all 27 terms and gains 30, galactose keeps 11 of 12 (losing
## proteasomal ubiquitin-independent protein catabolism, 0.014 -> 0.056) and gains 17.
## Small terms rest on few genes and should be read with genes_hit, which is emitted for
## exactly that reason.
MIN_K     <- 3L       # a pathway needs at least three hit variants to be worth testing

## org.Sc.sgd.db and GO.db are NO LONGER NEEDED AT RUNTIME. Both the ORF->GO mapping
## and the term names come from the pinned snapshot via yeastannot; the databases are
## only touched by whatever rebuilds that snapshot.
GO_SNAP <- ms_frozen("go_annotation.qs")
if (!file.exists(GO_SNAP))
  stop("[02] missing ", GO_SNAP, "\n  Build it:  Rscript freeze/07_go_annotation.R")

RES <- ms_results("12_replication", "01_carbon_source_comparison")
av  <- fread(file.path(RES, "all_variants_condition.csv.gz"))
d   <- data.table::copy(cbe_df)
av  <- merge(av, unique(d[, .(guide, model_gene_id)], by = "guide"), by = "guide")
av  <- av[!is.na(model_gene_id)]
## Protein-altering variants only (James, 2026-11-11): missense and nonsense. A GO term is
## a claim about what a gene's PRODUCT does, and a synonymous or noncoding variant does
## not change the product, so it cannot be evidence about that function -- a synonymous
## call that moves is more likely a bystander edit elsewhere in the window (IRA2 V1849V,
## the case that prompted this, fails both bystander tiers). The restriction is applied
## to the UNIVERSE, not just the hits, so the background rate, the coverage bins and the
## permutation null are all built on the same protein-altering set the hits are drawn from.
.cons_all <- av[, .N, by = CONSEQUENCE]
av  <- av[CONSEQUENCE %chin% c("nonsynonymous", "stop_gained")]
cat(sprintf("[02] protein-altering only: kept %d of %d variants (dropped %s)\n",
            nrow(av), sum(.cons_all$N),
            paste(.cons_all[!CONSEQUENCE %chin% c("nonsynonymous", "stop_gained"),
                            sprintf("%s %d", CONSEQUENCE, N)], collapse = ", ")))
cat(sprintf("[02] %d variants across %d genes\n", nrow(av), uniqueN(av$model_gene_id)))

## GOALL propagates a gene's annotation up the ontology, which is what makes the sets
## pathway-scale instead of leaf-scale. Deduplicated on (ORF, GO) because a gene reaches
## an ancestor by several evidence paths and would otherwise be counted once per path.
universe <- unique(av$model_gene_id)
## PINNED, 2026-10-21. This read org.Sc.sgd.db LIVE until now, which meant the pathway
## enrichment moved with whatever Bioconductor release the machine had -- the one GO
## consumer in the tree that freeze/07 never covered. yeastannot::build_gene2go() takes
## the snapshot through `annotation=` and returns ORF -> GO ids; the two ontologies are
## requested separately so each term keeps its label, which is what the output carries.
.g2g <- function(ont)
  rbindlist(Map(function(orf, gos) data.table(ORF = orf, GOALL = gos, ONTOLOGYALL = ont),
                names(.l <- yeastannot::build_gene2go(universe, ont, propagate = TRUE,
                                                      annotation = GO_SNAP)),
                .l))
go_all <- rbindlist(lapply(c("BP", "MF"), .g2g))
## BP + MF, 2026-10-19, matching 09_gof_biology/07_panel_criterion_go.R so the two
## coverage-matched enrichments in the manuscript sweep the same ontologies. Purely
## additive here: every term significant under BP alone stays significant, Ras protein
## signal transduction is still first (q 0.0023 -> 0.0028), and glucose gains six terms,
## five of them the kinase family that a BP-only sweep cannot express. BH stays within
## direction, now across both ontologies pooled.
go_all <- unique(go_all[ONTOLOGYALL %chin% c("BP", "MF") & !is.na(GOALL),
                        .(ORF, GO = GOALL, ontology = ONTOLOGYALL)])
## one ontology label per term, carried to the output so a reader can split the sweep
ont_of <- go_all[, .(ontology = ontology[1]), by = GO]
go_all <- unique(go_all[, .(ORF, GO)])

## gv_all IS GENE-LEVEL, one row per (gene, pathway). It must stay that way: the
## variant join happens once, inside scan_direction. Joining variants in here and again
## there multiplies each gene's variant count by itself, which silently turns 275 genes
## into 1.4 million "variants" and makes every count downstream meaningless.
gv_all <- go_all[ORF %chin% universe]
cat(sprintf("[02] %d pathways, no size window\n", uniqueN(gv_all$GO)))

## coverage bins are a property of the library, not of the direction, so they are built
## once from the full scored set
gstat0 <- av[, .(n_var = .N), by = .(ORF = model_gene_id)]
gstat0 <- gstat0[ORF %chin% unique(gv_all$ORF)]
gstat0[, bin := cut(n_var, breaks = unique(quantile(n_var, seq(0, 1, 0.1))),
                    include.lowest = TRUE, labels = FALSE)]
## NO bin_idx HERE. It used to be built on gstat0 row positions, but the null draws index
## NSIG/NHIT, which are taken from `gs` -- and gs is merge()d, so it comes back sorted by
## ORF while gstat0 is in first-appearance order. The permuted sets therefore scored the
## WRONG GENES: a draw picked row 400 because gstat0's row 400 was in the right decile,
## then read the significance count of whatever gene sat at row 400 of the ORF-sorted
## table. The coverage matching was destroyed and the null collapsed to roughly a uniform
## draw over all GO-annotated genes, which understated the expectation (GO:0051058: 0.19
## against a true 0.77) and so overstated significance. The observed statistic was never
## affected -- it indexes gs correctly via match(). Fixed 2026-12-15 by building the bins
## inside the scan, on gs, so draws and counts share one row space.
term_genes <- split(gv_all[, unique(ORF), by = GO]$V1,
                    gv_all[, unique(ORF), by = GO]$GO)

#' One direction's scan: hypergeometric point estimate, then the coverage-matched
#' permutation that 02b uses, over whole genes drawn from matching coverage bins.
#' `lab` is a condition class, or "any direction" for the pooled indicator.
scan_direction <- function(lab) {
  av[, sig := if (lab == "any direction") class != "no condition difference"
             else class == lab]
  ## Aggregate per gene first, then join. This used to be
  ##     merge(gv_all, av[, .(ORF, sig, alias)], by = "ORF", allow.cartesian = TRUE)
  ## which crosses every (gene, GO) pair with every VARIANT of that gene -- a gene with
  ## 50 variants and 100 propagated terms contributes 5,000 rows -- and then collapses
  ## the whole thing back down with by = GO. Across 6,704 genes and 308,214 variants
  ## that is a multi-gigabyte intermediate, built three times, once per direction. It
  ## was the actual cost of this script: ~4 GB resident and minutes of single-threaded
  ## work before the permutation even starts.
  ##
  ## Every quantity it computed is a per-GO SUM over genes, so the variants can be
  ## collapsed to per-gene counts before the join and the cartesian product never
  ## happens. Identical arithmetic: n_var sums the per-gene variant counts, k sums the
  ## per-gene significant counts, n_genes counts the genes, and genes_hit names the
  ## genes with at least one significant variant.
  ga <- av[, .(n_var = .N, k = sum(sig), alias = ALIAS[1L]),
           by = .(ORF = model_gene_id)]
  ## a noncoding hit carries a blank ALIAS; name it by its ORF rather than letting an
  ## empty string into the gene list
  ga[!nzchar(trimws(fifelse(is.na(alias), "", alias))), alias := ORF]
  ga[, hit := k > 0L]
  gv <- merge(gv_all, ga, by = "ORF")        # gene x GO only; no variant dimension
  K <- av[, sum(sig)]; N <- nrow(av)
  ## The hit genes are named, not just counted. These sets nest: Ras protein signal
  ## transduction, regulation of small GTPase mediated signal transduction and its
  ## negative-regulation child are three rows resting on the same four genes, and a
  ## reader seeing three rows at the same FDR will otherwise count three findings.
  ## Spelling the genes out puts the redundancy on the page instead of in a legend.
  r <- gv[, .(n_genes = uniqueN(ORF), n_var = sum(n_var), k = sum(k),
              n_genes_hit = uniqueN(ORF[hit]),
              genes_hit = paste(sort(unique(alias[hit])), collapse = " ")),
          by = GO][k >= MIN_K]
  if (!nrow(r)) return(NULL)
  r[, p_hyper := phyper(k - 1, K, N - K, n_var, lower.tail = FALSE)]

  gs <- merge(gstat0, av[, .(n_sig = sum(sig)), by = .(ORF = model_gene_id)], by = "ORF")
  NSIG <- gs$n_sig
  ## Built HERE, on gs, not on gstat0 above: the draws below index NSIG/NHIT, so the bins
  ## have to be in gs row space. gs is an inner join of gstat0 against a superset of its
  ## ORFs, so it holds the same genes in a different order; splitting after the merge is
  ## what keeps the two aligned. See the note where gstat0 is built.
  bin_idx <- split(seq_len(nrow(gs)), gs$bin)

  #' Draw B coverage-matched gene sets for one term and return both exceedance counts.
  #' Counts rather than P values, so a second stage can be POOLED with the first instead
  #' of replacing it: draws add, and (1 + total exceedances) / (1 + total draws) is the
  #' estimate over every draw taken for that term.
  ## Draw B coverage-matched gene sets for one term and return both exceedance counts.
  ## Counts rather than P values, so a second stage can be POOLED with the first instead
  ## of replacing it: draws add, and (1 + total exceedances) / (1 + total draws) is the
  ## estimate over every draw taken for that term.
  ##
  ## This is the original loop, deliberately. It was rewritten three ways on 2026-10-21
  ## -- inverted nesting, order-statistic selection, chunked allocation -- and every
  ## version was for a configuration that no longer exists. At B_REFINE = 100000 the
  ## key matrix is hundreds of MB per bin inside each fork, and a crossprod to reduce it
  ## pulls BLAS threads into twelve mclapply children. At B = 2000, which is what runs
  ## now that the second stage is off, the matrix is ~10 MB and this plain loop is
  ## perfectly fast. If the second stage is ever turned back on, chunk the draws and
  ## use colSums(v * sel) rather than crossprod -- not the other way round.
  draw_term <- function(go, B) {
    idx <- match(term_genes[[go]], gs$ORF); idx <- idx[!is.na(idx)]
    if (!length(idx)) return(NULL)
    want  <- table(gs$bin[idx])
    obs_k <- sum(NSIG[idx])
    d <- vapply(seq_len(B), function(.) {
      pick <- unlist(lapply(names(want), function(b)
        bin_idx[[b]][sample.int(length(bin_idx[[b]]), want[[b]])]), use.names = FALSE)
      sum(NSIG[pick])
    }, numeric(1))
    data.table(GO = go, B = B, sum_k = sum(d), ge_k = sum(d >= obs_k))
  }

  ## Sorted, and that is load-bearing. mc.preschedule splits the input into contiguous
  ## chunks and each child draws from its own L'Ecuyer substream, so WHICH TERMS SHARE A
  ## CHUNK, and therefore which substream each term gets, is a
  ## function of this vector's ORDER. Until 2026-10-21 that order came from
  ## AnnotationDbi::select()'s row order, which nothing documents and no one controls.
  ## Sorting makes the draw depend on the terms themselves and not on how the annotation
  ## happened to be assembled. NCORE has to stay fixed for the same reason: the chunk
  ## boundaries move with the worker count, so it is pinned at the top of this file.
  .terms <- sort(unique(r$GO))
  st1 <- rbindlist(mclapply(.terms, draw_term, B = B_PERM,
                            mc.cores = NCORE, mc.set.seed = TRUE))
  ## stage two on the terms whose stage-one P is at or near the floor
  hot <- if (REFINE_AT > 0)
    sort(st1[(1 + ge_k) / (1 + B) <= REFINE_AT]$GO)
  else character(0)
  if (length(hot)) {
    cat(sprintf("[02] %s: refining %d terms at %d draws\n", lab, length(hot), B_REFINE))
    st2 <- rbindlist(mclapply(hot, draw_term, B = B_REFINE,
                              mc.cores = NCORE, mc.set.seed = TRUE))
    st1 <- rbind(st1, st2)
  }
  perm <- st1[, .(B_total = sum(B), null_k = sum(sum_k) / sum(B),
                  p_perm_k = (1 + sum(ge_k)) / (1 + sum(B))), by = GO]

  r <- merge(r, perm, by = "GO", all.x = TRUE)
  ## term names from the same snapshot, so a label cannot come from a different
  ## GO.db release than the mapping that built the set
  .tm <- yeastannot::go_terms(unique(r$GO), annotation = GO_SNAP)
  r[, `:=`(set = lab, term = .tm$term[match(GO, .tm$GO)],
           pct = 100 * k / n_var, pct_background = 100 * K / N,
           fdr_hyper   = p.adjust(p_hyper,  "BH"),
           fdr_perm_k  = p.adjust(p_perm_k, "BH"))]
  setorder(r, p_perm_k, p_hyper)
  r
}

## The pooled arm is run here too, and not only for completeness. 02b's scan is pooled,
## but it reads leaf-level GO while this reads GOALL, so the two cannot be differenced:
## any gap between them could be the annotation rather than the pooling. Running all
## three under the SAME annotation and the SAME null makes "pooling dilutes the glucose
## signal" a thing the output shows rather than a thing the header claims. It is the same
## lesson 02b's gene-burden block already learned, which emits all / glucose-specific /
## galactose-specific for exactly this reason.
set.seed(1)
res <- rbindlist(lapply(c("glucose-specific", "galactose-specific", "any direction"),
                        scan_direction), use.names = TRUE)

res <- merge(res, ont_of, by = "GO", all.x = TRUE)

fwrite(res[, .(set, term, GO, ontology, n_genes, n_var, k, n_genes_hit, genes_hit,
               pct = round(pct, 3), pct_background = round(pct_background, 3),
               exp_k = round(null_k, 2),
               p_hyper = signif(p_hyper, 3), fdr_hyper = signif(fdr_hyper, 3),
               p_perm_k = signif(p_perm_k, 3), fdr_perm_k = signif(fdr_perm_k, 3),
               ## how many draws stand behind this row: B_PERM, or B_PERM + B_REFINE for
               ## a term the second stage resolved. A reader comparing two P values needs
               ## it, because 1/(1 + B_total) is the floor of each one.
               B_total)],
       file.path(OUT, "pathway_enrichment.csv"))

for (s in unique(res$set)) {
  cat(sprintf("\n=== %s: %d pathways tested, %d at permutation FDR < 0.05 ===\n",
              s, res[set == s, .N], res[set == s & fdr_perm_k < 0.05, .N]))
  print(head(res[set == s, .(term, n_genes, n_var, k, n_genes_hit, exp_k = round(null_k, 1),
                             fdr_hyper = signif(fdr_hyper, 2),
                             fdr_perm_k = signif(fdr_perm_k, 2))], 15),
        class = FALSE)
}

cat("\nwrote ", OUT, "\n", sep = "")
