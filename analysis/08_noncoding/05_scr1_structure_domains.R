## SCR1 (scR1, the SRP RNA) variants placed on the PUBLISHED secondary structure.
##
## Script 07 showed that the 22 %/gen SCR1 variant sits at the phyloP ceiling and yet
## breaks no base pair in the RNAfold MFE structure. That is a negative result about
## folding, not an explanation. This script supplies the explanation by using the
## experimentally derived domain model instead of a thermodynamic prediction.
##
## Structure source: van Nues & Brown (2004) RNA 10:75-89, "Saccharomyces SRP RNA
## secondary structures: a conserved S-domain and extended Alu-domain" (PMC1370520).
## scR1 is 522 nt, roughly 200 nt longer than human 7SL, and is rod-shaped: an S-domain
## carrying the signal-sequence machinery at one end, an extended Alu-domain carrying the
## elongation-arrest machinery at the other.
##
## COORDINATE CHECK. The paper's numbering is only useful if it is our numbering. It names
## four conserved nucleotides in the Srp54p loop: A331, A340GG342, A355GC357, A364. All
## four match this transcript base for base (asserted below), so the mature-transcript
## coordinate here and the published scR1 coordinate are the same axis. Without that check
## a few nt of TSS disagreement would silently move every variant into the wrong domain.
##
## Output: results/08_noncoding/05_scr1_structure_domains/
##           scr1_variants_annotated.csv, domain_map.csv, domain_tests.csv,
##           domain_iv_coverage.csv, domain_vs_conservation_crosstab.csv,
##           domain_vs_conservation_fit.csv
source("load_frozen.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1)
RES <- ms_results("08_noncoding", "05_scr1_structure_domains")

## SCR1_START survived a trim that removed its two neighbours. All three were declared
## on ONE line -- SCR1_CHR <- "chrV"; SCR1_START <- 441987L; SCR1_END <- 442508L -- and
## _manifest/trim_script.R deletes by line range, so taking the two dead ones took the
## live one with them. The script still parsed and failed only at runtime, 38 steps into
## a rebuild. Restored on a line of its own, which is also why the trimmer now refuses
## to cut a line it does not own outright.
SCR1_START <- 441987L

## RESOLVED IN THREE STEPS, NOT ONE. The default used to be the author's conda path,
## ~/miniforge3/envs/rnafold_mrna/bin/RNAfold, which exists on one machine. RNAFOLD_BIN is
## set nowhere in base_editor_manifest -- not in baseeditor.def, run.sh or the Makefile --
## so `containers/run.sh make main` died here at script 38 of 65, even though the image
## ships RNAfold at /opt/envs/popgen/bin/RNAfold and puts it on PATH. Sys.which() is what
## closes that gap, for the container and for any reader who has RNAfold installed; the
## old path stays last so this machine keeps working if PATH is bare. The same pattern is
## already handled for PyMOL in run_all.R via MS5_PYMOL.
RNAFOLD <- local({
  e <- Sys.getenv("RNAFOLD_BIN", "")
  if (nzchar(e)) return(e)
  w <- Sys.which("RNAfold")
  if (nzchar(w)) return(unname(w))
  "~/miniforge3/envs/rnafold_mrna/bin/RNAfold"
})

## ── sequence and variants ────────────────────────────────────────────────────
f   <- fread(ms_frozen("scr1_fold.tsv"))
seq <- unique(f$ref_seq)[1]
stopifnot(nchar(seq) == 522L)
b <- strsplit(seq, "")[[1]]

## the four conserved Srp54p-loop nucleotides named in the paper, in its numbering
stopifnot(b[331] == "A",
          paste(b[340:342], collapse = "") == "AGG",
          paste(b[355:357], collapse = "") == "AGC",
          b[364] == "A")

## std.error carried through so the screen estimate can be drawn WITH ITS INTERVAL.
## Without one, a variant at -3.4 %/gen reads as though it might overlap zero; its 95% CI
## is -4.6 to -2.2 and does not come close.
d <- data.table::copy(cbe_df)[is_variant_rep == TRUE,
       .(gUID, estimate, std.error, FDR, phylop_score)]
v <- merge(f[, .(gUID, edit_idx_1based, n_edits)], d, by = "gUID")
v[, `:=`(pct_gen = -pct_per_gen(estimate),           # positive = growth reduction
         pct_lo  = -pct_per_gen(estimate + 1.96 * std.error),
         pct_hi  = -pct_per_gen(estimate - 1.96 * std.error),
         hit     = FDR < 0.05 & estimate < 0)]
## a guide edits up to 4 bases; keep every edited position, and the span it covers
pos <- v[, .(tpos = as.integer(strsplit(edit_idx_1based, ",")[[1]])), by = gUID]
v <- merge(v, pos[, .(first_tpos = min(tpos), last_tpos = max(tpos)), by = gUID],
           by = "gUID")

## ── published domain model, scR1 coordinates ─────────────────────────────────
## Alu-domain = nt 1-227 and 395-522, subdomains IA-IF. S-domain = ~228-394, which the
## paper calls the most conserved region and the micrococcal-nuclease "core fragment".
## Domain IV (324-370) is the Srp54p site: an asymmetric and a symmetric internal loop,
## unpaired BY DESIGN because they are a protein interface, not a helix.
DOM <- data.table(
  domain = c("IA","IB","IC","IE/IF","II","III","IV","II","IE/IF","ID","IA"),
  start  = c( 20L, 43L, 88L, 165L, 215L, 249L, 324L, 385L, 418L, 455L, 501L),
  end    = c( 35L, 77L,137L, 197L, 224L, 296L, 370L, 395L, 443L, 500L, 516L),
  part   = c(rep("Alu", 4), rep("S", 4), rep("Alu", 3)))
DOM[, label := paste0(domain, " (", start, "-", end, ")")]
S_DOMAIN <- c(228L, 394L)
SRP54    <- c(324L, 370L)                       # domain IV
SRP54_NT <- c(331L, 340L, 341L, 342L, 355L, 356L, 357L, 364L)
fwrite(DOM, file.path(RES, "domain_map.csv"))

in_any <- function(a, b, s, e) a <= e & b >= s          # interval overlap
dom_of <- function(a, b) {
  hit <- DOM[in_any(a, b, start, end)]
  if (!nrow(hit)) "inter-domain" else paste(unique(hit$domain), collapse = "/")
}
v[, domain      := mapply(dom_of, first_tpos, last_tpos)]
v[, part        := fifelse(in_any(first_tpos, last_tpos, S_DOMAIN[1], S_DOMAIN[2]),
                           "S-domain", "Alu-domain")]
v[, srp54_loop  := in_any(first_tpos, last_tpos, SRP54[1], SRP54[2])]
v[, hits_conserved_nt := mapply(function(g) any(pos[gUID == g]$tpos %in% SRP54_NT),
                                gUID)]

## ── base pairing in the MFE fold, for the "no pairs broken" point ────────────
fa <- tempfile(fileext = ".fa")
writeLines(c(">SCR1", seq), fa)
out <- system(paste(RNAFOLD, "--noPS <", shQuote(fa)), intern = TRUE)
db  <- sub(" +\\(.*", "", out[3])
mfe <- as.numeric(sub(".*\\(([ -][0-9.]+)\\)$", "\\1", out[3]))
stopifnot(nchar(db) == 522L)
paired <- strsplit(db, "")[[1]] != "."
v[, n_paired_ref := mapply(function(g) sum(paired[pos[gUID == g]$tpos]), gUID)]
v[, all_unpaired := n_paired_ref == 0L]

## ── refold every variant ─────────────────────────────────────────────────────
## tools/rnafold_ncrna caps folding at 500 nt, so scR1 (522) has empty ref_mfe /
## bp_distance columns in ncrna_fold_scores.tsv. The cap is right for a 4 kb CUT and
## wrong for this transcript, so the 25 are refolded here rather than left blank.
## bp_distance is the symmetric difference of the two pair sets: pairs in one MFE
## structure and not the other.
mutate_rna <- function(sq, ps) {
  ch <- strsplit(sq, "")[[1]]
  ch[ps] <- ifelse(ch[ps] == "C", "U", ifelse(ch[ps] == "G", "A", ch[ps]))  # C->T either strand
  paste(ch, collapse = "")
}
fold_many <- function(sqs, nms) {
  fa <- tempfile(fileext = ".fa")
  writeLines(as.vector(rbind(paste0(">", nms), sqs)), fa)
  o <- system(paste(RNAFOLD, "--noPS <", shQuote(fa)), intern = TRUE)
  o <- o[nzchar(o)]
  i <- seq(3, length(o), by = 3)
  data.table(name = nms, struct = sub(" +\\(.*", "", o[i]),
             mfe = as.numeric(sub(".*\\(([ -][0-9.]+)\\)$", "\\1", o[i])))
}
pairset <- function(dbs) {
  ch <- strsplit(dbs, "")[[1]]; st <- integer(0); out <- character(0)
  for (i in seq_along(ch)) {
    if (ch[i] == "(") st <- c(st, i)
    else if (ch[i] == ")") { j <- st[length(st)]; st <- st[-length(st)]
      out <- c(out, paste0(j, "-", i)) }
  }
  out
}
alt <- fold_many(vapply(v$gUID, function(g) mutate_rna(seq, pos[gUID == g]$tpos), character(1)),
                 paste0("v", seq_len(nrow(v))))
refP <- pairset(db)
v[, alt_mfe     := alt$mfe]
v[, delta_mfe   := round(alt_mfe - mfe, 2)]
v[, bp_distance := vapply(alt$struct, function(d) length(union(setdiff(refP, pairset(d)),
                                                               setdiff(pairset(d), refP))), integer(1))]

setorder(v, -pct_gen)
ann <- v[, .(gUID, edit_idx_1based, n_edits, first_tpos, last_tpos,
             part, domain, srp54_loop, hits_conserved_nt,
             pct_per_gen = round(pct_gen, 2),
             pct_lo = round(pct_lo, 2), pct_hi = round(pct_hi, 2),
             FDR = signif(FDR, 3), hit,
             phylop = phylop_score, n_paired_ref, all_unpaired,
             delta_mfe, bp_distance)]
fwrite(ann, file.path(RES, "scr1_variants_annotated.csv"))

## ── test: does the Srp54p-binding element separate the hits? ─────────────────
## 25 variants, 5 hits. ONE binary contrast, Fisher exact, on the partition the section
## is about: domain IV, the Srp54p-binding loop. Two further partitions were run here
## previously, S-domain vs Alu-domain and the named conserved nucleotides of the loop,
## and the prose quoted only this one. Three tests with one reported is a selected
## result, so the other two are removed rather than corrected for: the Srp54 loop is
## the hypothesis the section states, and it is now the only test performed.
tst <- rbindlist(lapply(
  list(c("Srp54 loop (IV, 324-370)",    "srp54_loop")),
  function(x) {
    g <- v[, eval(parse(text = x[2]))]
    ft <- fisher.test(table(factor(g, c(FALSE, TRUE)), factor(v$hit, c(FALSE, TRUE))))
    data.table(partition = x[1], n_in = sum(g), n_hit_in = sum(g & v$hit),
               n_out = sum(!g), n_hit_out = sum(!g & v$hit),
               OR = signif(unname(ft$estimate), 3), P = signif(ft$p.value, 3))
  }))
fwrite(tst, file.path(RES, "domain_tests.csv"))

## ── does domain IV add anything over conservation? ───────────────────────────
## The obvious objection to the tests above is that domain IV is simply the most
## conserved stretch, so "hits are in domain IV" would restate "hits are conserved".
## In this molecule the nesting IS present in phyloP (mean 10.4 in IV, 7.6 in the rest
## of the S-domain, 3.1 in the Alu-domain), so the objection has to be answered, not
## waved off. The model-free version is the cross-tab: in the top phyloP tertile,
## 4 of 4 variants inside domain IV deplete and 0 of 4 outside it do.
## n = 25 with 5 hits: two predictors is already thin, and the LRT P is optimistic.
cons_tab <- {
  v[, pt := cut(phylop_score, quantile(phylop_score, c(0, 1/3, 2/3, 1)),
                include.lowest = TRUE, labels = c("low", "mid", "high"))]
  dcast(v[, .N, by = .(phylop_tertile = pt, srp54_loop, hit)],
        phylop_tertile + srp54_loop ~ hit, value.var = "N", fill = 0)
}
m0 <- glm(hit ~ phylop_score, binomial, v)
m1 <- glm(hit ~ phylop_score + srp54_loop, binomial, v)
cons_fit <- data.table(
  model = c("phyloP", "phyloP", "phyloP + domain IV", "phyloP + domain IV"),
  term  = c("phylop", "", "phylop", "domain IV"),
  beta  = signif(c(coef(m0)[2], NA, coef(m1)[2], coef(m1)[3]), 3),
  P     = signif(c(coef(summary(m0))[2, 4], NA,
                   coef(summary(m1))[2, 4], coef(summary(m1))[3, 4]), 3),
  AIC   = signif(c(AIC(m0), NA, AIC(m1), NA), 4),
  LRT_P = c(NA, NA, signif(anova(m0, m1, test = "LRT")$`Pr(>Chi)`[2], 3), NA))

## ── coverage: is the DESIGN enriched in domain IV, or only the hits? ─────────
## The hit test above conditions on the 25 measured variants, so a targeting bias cannot
## manufacture it. It can still decide power, and it is the first thing to ask of any
## "enriched in region X" claim, so it is tested rather than asserted.
## cbe_full_export$df is the design universe (every guide the library carries, measured
## or not); cbe_df is the measured subset. See the cache note in CLAUDE.md.
uni <- data.table::copy(guide_universe)[
         ALIAS == "SCR1" | model_gene_id == "YNCE0024W"]
uni[, pl := lapply(vcf_id, function(x)
       as.integer(sub("^[^:]+:([0-9]+):.*", "\\1", unlist(x))) - SCR1_START + 1L)]
uni <- uni[vapply(pl, function(p) p[1] >= 1L && p[1] <= 522L, logical(1))]
uni[, inIV     := vapply(pl, function(p) any(p >= SRP54[1] & p <= SRP54[2]), logical(1))]
uni[, measured := guide %chin% f$guide]

nIV <- SRP54[2] - SRP54[1] + 1L
cg  <- b %in% c("C", "G")           # a CBE edits a C on either strand
cov <- data.table(
  quantity = c("domain IV length", "editable (C or G) density, domain IV",
               "editable density, rest of transcript",
               "designed variants overlapping domain IV",
               "measured variants overlapping domain IV",
               "domain IV designs that returned an estimate",
               "other designs that returned an estimate"),
  value = c(sprintf("%d of 522 nt (%.1f%%)", nIV, 100 * nIV / 522),
            sprintf("%.1f%%", 100 * mean(cg[SRP54[1]:SRP54[2]])),
            sprintf("%.1f%%", 100 * mean(cg[-(SRP54[1]:SRP54[2])])),
            sprintf("%d of %d (%.1f%%)", sum(uni$inIV), nrow(uni), 100 * mean(uni$inIV)),
            sprintf("%d of %d (%.1f%%)", sum(v$srp54_loop), nrow(v), 100 * mean(v$srp54_loop)),
            sprintf("%d of %d", sum(uni$inIV & uni$measured), sum(uni$inIV)),
            sprintf("%d of %d", sum(!uni$inIV & uni$measured), sum(!uni$inIV))),
  P = c(NA, NA, NA,
        signif(binom.test(sum(uni$inIV), nrow(uni), nIV / 522)$p.value, 3),
        signif(binom.test(sum(v$srp54_loop), nrow(v), nIV / 522)$p.value, 3),
        signif(fisher.test(table(uni$inIV, uni$measured))$p.value, 3), NA))

## The figure that stood here is gone. analysis/ computes and figures/ draws.
## It also carried the ONLY read of data/variant_annotations/phyloP_332.RDS (47.8 MB,
## a per-base conservation track used for one panel). The phylop values kept below
## come from cbe_df's own phylop_score column, which is a different thing.
## The call-out string printed here was the figure annotation's label, built for the
## panel that has been removed. It was console output only; nothing read it.

cat(sprintf("\nscR1 522 nt, MFE %.1f kcal/mol, %d of 522 nt paired\n",
            mfe, sum(paired)))
cat("\n================ variants on the published structure ================\n")
print(ann[, .(first_tpos, last_tpos, part, domain, srp54_loop, hits_conserved_nt,
              pct_per_gen, FDR, hit, phylop, n_paired_ref)], class = FALSE)
cat("\n================ domain tests ================\n")
print(tst, class = FALSE)
cat("\n================ coverage of domain IV ================\n")
print(cov, class = FALSE)
cat("\n================ domain IV vs conservation ================\n")
print(cons_tab, class = FALSE); print(cons_fit, class = FALSE)
cat(sprintf("\nsaved %s\n", RES))
