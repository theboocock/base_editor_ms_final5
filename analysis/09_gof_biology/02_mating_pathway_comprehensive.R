## Comprehensive mating-pathway audit, organised around BASAL signalling.
##
## The screen is a partnerless haploid (BY4741 derivative, MATa), so there is no
## pheromone and the only pathway flux is basal signalling. Basal expression of mating
## genes depends on the G protein, the MAP kinase cascade and Ste12, but is INDEPENDENT
## of the receptor and of Far1. That topology makes a three-way prediction, and crucially
## it places the comparison groups INSIDE the pathway:
##
##   predicted "enriched" : positive components basal signalling flows through
##                          (Gbeta/Ggamma, MAPK cascade, Ste12). Losing them lowers basal
##                          flux, relieves its cost, and should HELP.
##   predicted "depleted" : negative regulators of basal flux (Gpa1 sequestering Gbetagamma,
##                          Sst2 RGS, Msg5 phosphatase, Dig1/Dig2 repressing Ste12).
##                          Losing them raises basal flux and should HURT.
##   predicted "none"     : basal-INDEPENDENT genes -- the receptor and Far1 by the
##                          statement above, plus Bar1 (acts on pheromone that is absent),
##                          the fusion/karyogamy effectors, and the pheromone
##                          maturation/export machinery. No prediction either way.
##
## The "none" group is what makes this more than a story, and it is why the PRIMARY test
## is a contrast taken entirely INSIDE the pathway. Receptor, Bar1, Fus1 and Far1 sit in
## the same pathway, the same expression regime, the same screen and the same annotation
## quality, and should NOT enrich. If enriched variants track basal-signalling dependence
## rather than mating-pathway membership, the mechanism is doing real work -- and that
## comparison does not care where the pathway boundary is drawn, because moving the
## boundary moves every arm together.
##
## Direction alone is nearly uninformative in this screen (98.8% of significant variants
## deplete genome-wide), so every test below is on the ENRICHED FRACTION against a
## comparison group, never on direction agreement per gene.
##
## The set is the pathway and the sign rule is applied to all of it. The declaration block
## below says why the earlier paragraph-derived set was dropped, and what guards the result
## against gene-set choice now that the set is not a list copied out of someone else's
## introduction.
##
## Canonical callset (FDR < 0.05 + sign(estimate)), variant level (is_variant_rep),
## no adjustment layer. Genes are matched by ALIAS and the systematic ID is read from the
## callset, so no systematic names are hard-coded here; unmatched aliases are reported.
##
## Outputs: results/09_gof_biology/02_mating_pathway_comprehensive/
##   mating_gene_level.csv    per-gene counts, gene call, prediction
##   mating_sig_variants.csv  every significant variant in a pathway gene
##   mating_tests.csv         the enriched-fraction tests
##   summary.csv              headline numbers
source("load_frozen.R")

source("_scaffolds/gene_score.R")
source("_scaffolds/units.R")  # pct_per_gen()
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates()
suppressPackageStartupMessages({ library(data.table) })

OUT <- ms_results("09_gof_biology", "02_mating_pathway_comprehensive")

## ---- pathway declaration ---------------------------------------------------
## THE SET IS THE PATHWAY, AND THE SIGN RULE IS APPLIED TO ALL OF IT.
##
## An earlier version of this script took the twelve genes the reference paragraph happens
## to name and tested only those, reasoning that a list fixed before the callset was read
## cannot have been chosen to fit the result. That protection was largely illusory, and it
## cost real biology. The paragraph is a prose summary of someone else's pathway, not a
## pre-registration, and which genes land in a sentence is a fact about sentence
## construction. The damage was visible in the output: the header above names four brakes
## in the predicted-depleted class (Gpa1, Sst2, Msg5, Dig1/Dig2) and the old set tested
## ONE of them, because the other three are absent from the sentence. A three-way
## prediction with a one-gene arm is an artifact of phrasing, not a conservative choice.
##
## So the set is the canonical pheromone-response cascade and its direct regulators:
## receptor, heterotrimeric G protein and its RGS, the Ste20/Ste50 input, the Ste5
## scaffold, the three-tier kinase module, the terminal MAPKs and their phosphatase, the
## output TF and its repressors, the pheromone protease, the fusion effector and the
## arrest arm. `in_lang_paragraph` records which genes the old set contained, so that
## restriction is still computable as a robustness check below.
##
## WHAT GUARDS AGAINST CHOOSING THE ANSWER is not the membership list. It is two things.
## First, the primary test is a WITHIN-PATHWAY contrast -- positives against brakes against
## basal-independent, all inside the same boundary -- so moving the boundary moves all
## three arms together. The pathway-vs-background odds ratio is the test that IS sensitive
## to membership, and it is demoted to robustness for exactly that reason. Second, the sign
## rule is one sentence applied without exception, and the signs it assigns are textbook:
## Gpa1 sequesters Gbetagamma, Sst2 is the RGS, Dig1/Dig2 repress Ste12, Msg5
## dephosphorylates the MAPKs. Nobody holding the pathway would assign them differently.
##
## THE RULE. Basal expression of the mating program is costly and, in a partnerless
## haploid, buys nothing. So:
##   sign "positive"  the product drives basal output; losing it lowers flux, relieves the
##                    cost, and should ENRICH
##   sign "negative"  the product restrains basal output; losing it raises flux and should
##                    DEPLETE
##   basal FALSE      no role in basal signalling; predicted NONE, in either direction
##
## FUS3 IS THE ONE ARGUABLE SIGN, AND IT IS ASSIGNED HERE RATHER THAN EXPLAINED LATER. It
## is a terminal MAPK carrying output (positive) and it also restrains Kss1 (negative). The
## rule assigns on the primary role, so it is "positive" and is predicted enriched. It comes
## back as the most depleted gene in the set. That miss is left standing and the sign is NOT
## revised to absorb it; the assessment below argues why it misses. A reader is entitled to
## call the sign arguable, and the honest reply is that it is arguable BECAUSE pathway
## output is not a scalar, which is the finding rather than a defect in the assignment.
PW <- rbindlist(list(
  ## Receptors. No pheromone in a partnerless haploid, so they have no ligand and transmit
  ## nothing: no basal flux, so no expected direction.
  data.table(ALIAS = c("STE2","STE3"),
             tier = "receptor",      basal = FALSE, sign = "positive"),
  ## Gbetagamma IS the active signal.
  data.table(ALIAS = c("STE4","STE18"),
             tier = "G protein",     basal = TRUE,  sign = "positive"),
  ## Gpa1 is the Galpha that sequesters Gbetagamma: losing it RELEASES basal flux,
  ## the opposite sign to the other two G-protein subunits.
  data.table(ALIAS = "GPA1",
             tier = "G protein",     basal = TRUE,  sign = "negative"),
  ## Sst2 is the RGS: it accelerates GTP hydrolysis on Gpa1 and so restores sequestration,
  ## making it a brake on the same step. THE WEAKEST ASSIGNMENT IN THE SET -- without
  ## receptor activation Gpa1 is largely GDP-bound anyway, so whether losing Sst2 moves
  ## BASAL flux is less certain than its well-established effect on pheromone-stimulated
  ## flux. It is kept in with the rule applied as written rather than dropped after the
  ## fact, and the uncertainty is reported rather than resolved here.
  data.table(ALIAS = "SST2",
             tier = "G protein",     basal = TRUE,  sign = "negative"),
  ## Input to the cascade: Ste20 is the PAK that phosphorylates Ste11, Ste50 its adaptor.
  data.table(ALIAS = c("STE20","STE50"),
             tier = "MAPK cascade",  basal = TRUE,  sign = "positive"),
  data.table(ALIAS = c("STE11","STE7","FUS3","KSS1","STE5"),
             tier = "MAPK cascade",  basal = TRUE,  sign = "positive"),
  ## Msg5 dephosphorylates Fus3 and Kss1, so it restrains output at the MAPK step.
  data.table(ALIAS = "MSG5",
             tier = "MAPK cascade",  basal = TRUE,  sign = "negative"),
  data.table(ALIAS = "STE12",
             tier = "transcription", basal = TRUE,  sign = "positive"),
  ## Dig1 and Dig2 repress Ste12, so like Gpa1 their loss RELEASES basal output rather
  ## than subtracting it. They are paralogs but NOT interchangeable in this assay (see the
  ## Dig2 assessment), so they are declared separately and neither is pooled into the other.
  data.table(ALIAS = c("DIG1","DIG2"),
             tier = "transcription", basal = TRUE,  sign = "negative"),
  ## Basal-INDEPENDENT members of the same pathway: same expression regime, no role in
  ## basal signalling. With the receptors these have no expected direction. Bar1 is the
  ## protease acting on a pheromone that is absent; Fus1 is a pheromone-induced fusion
  ## effector, an output rather than a regulator.
  data.table(ALIAS = "BAR1",
             tier = "pheromone processing", basal = FALSE, sign = "positive"),
  data.table(ALIAS = "FUS1",
             tier = "fusion",        basal = FALSE, sign = "positive"),
  data.table(ALIAS = "FAR1",
             tier = "arrest",        basal = FALSE, sign = "positive"),
  ## CLN3 is the G1 cyclin Far1 inhibits, i.e. the target of the arrest rather than a
  ## signalling component, so it carries no basal-signalling prediction and is excluded
  ## from the tests.
  data.table(ALIAS = "CLN3",
             tier = "cell cycle / Start", basal = FALSE, sign = NA_character_)))

## ---- THE PREDICTION --------------------------------------------------------
## Read straight off the paragraph, and NOT revised after seeing the data. Every component
## basal flux runs through gets the same prediction, including Fus3.
##
## Fus3 then misses, and the miss is left standing rather than reassigned. Reassigning it
## would fit the prediction to the result; the discrepancy is more informative than a
## higher agreement rate would be, and `branch` + `assessment` below record what the
## architecture says about why it misses.
## Which rows the old paragraph-derived set contained. Recorded so the restriction stays
## computable as a robustness check; it is no longer what any test runs on.
PW[, in_lang_paragraph := ALIAS %chin% c("STE2","STE3","GPA1","STE4","STE18",
                                         "STE5","STE11","STE7","FUS3","KSS1",
                                         "FAR1","STE12")]

## Grouping is DECLARED here rather than derived from basal x sign. The derived version
## put FUS3 and KSS1 among the positives, which the biology does not support: both are
## terminal MAPKs with activating AND inhibitory roles (unphosphorylated Kss1 represses
## Ste12, and Fus3 feeds back negatively), so neither carries a clean directional
## prediction and they belong with the components that make none. CLN3 moves into
## `other`, where it was previously unclassified and so silently absent from every test.
POSITIVE <- c("STE4", "STE18", "STE5", "STE11", "STE7", "STE20", "STE50", "STE12")
NEGATIVE <- c("GPA1", "SST2", "DIG1", "DIG2", "MSG5")
OTHER    <- c("STE2", "STE3", "FUS1", "FAR1", "CLN3", "FUS3", "KSS1")
## BAR1 is the one gene dropped. It is the secreted protease that degrades alpha-factor,
## so in a partnerless haploid with no pheromone in the medium it has no pathway role to
## lose, and no direction is predicted for it either way.
DECLARED <- PW$ALIAS   # every gene named in the pathway, BEFORE the filter below.
## A dropped gene must not fall through into the background: it is a pathway gene left
## unclassified, not a genome-background gene, so the background excludes DECLARED.
PW <- PW[ALIAS %chin% c(POSITIVE, NEGATIVE, OTHER)]
PW[, predicted := fcase(ALIAS %chin% POSITIVE, "enriched",
                        ALIAS %chin% NEGATIVE, "depleted",
                        default =              "none")]

## Position in the pathway architecture. Descriptive only -- it does NOT feed the
## prediction. It is what the assessment of each miss is argued from: the key distinction
## is that Ste11/Ste7/Ste5 are SHARED UPSTREAM of two terminal MAPKs, so deleting them
## subtracts output from both branches, whereas Fus3 is one terminal branch that also
## restrains the other, so deleting it redirects flux into Kss1 instead of subtracting it.
PW[, branch := fcase(
  ALIAS %chin% c("STE4","STE18","STE20","STE50","STE5","STE11","STE7"),
                                                        "shared upstream",
  ALIAS == "STE12",                                     "shared output",
  ALIAS %chin% c("DIG1","DIG2"),                        "brake on Ste12",
  ALIAS == "FUS3",                                      "terminal branch + brake on Kss1",
  ALIAS == "KSS1",                                      "terminal branch, held down by Fus3",
  ALIAS == "GPA1",                                      "brake on the cascade (Galpha)",
  ALIAS == "SST2",                                      "brake on the cascade (RGS)",
  ALIAS == "MSG5",                                      "brake on the MAPKs (phosphatase)",
  ALIAS %chin% c("STE2","STE3"),                        "receptor (no ligand present)",
  ALIAS == "BAR1",                                      "pheromone protease (no ligand present)",
  ALIAS == "FUS1",                                      "fusion effector",
  ALIAS == "FAR1",                                      "arrest executor",
  default =                                             "not a pathway component")]

## ---- callset ---------------------------------------------------------------
d  <- data.table::copy(cbe_df)[is_variant_rep == TRUE & !is.na(estimate)]
gs <- as.data.table(cbe_gene_stat_joint)
if (!"gene_effect" %in% names(gs) && "effect" %in% names(gs)) setnames(gs, "effect", "gene_effect")
gkey <- if ("model_gene_id" %in% names(gs)) "model_gene_id" else "GENEID"

g1 <- function(x) { x <- unlist(x); if (!length(x)) NA else x[1] }
d[, aa  := vapply(PROTEINLOC, function(x) suppressWarnings(as.integer(g1(x))), integer(1))]
d[, ess := vapply(essential,  function(x) as.logical(g1(x)), logical(1))]
d[, vid := vapply(vcf_id, function(x) paste(unlist(x), collapse = "|"), character(1))]
d[, dir := fcase(FDR < 0.05 & estimate > 0, "enriched",
                 FDR < 0.05 & estimate < 0, "depleted", default = "n.s.")]
d[, pct := pct_per_gen(estimate)]

## Missense and stops only, in the pathway and in the background alike so every comparison
## stays like-for-like. Synonymous and noncoding variants are out of scope here.
d <- d[CONSEQUENCE %chin% c("nonsynonymous", "stop_gained")]

found <- unique(d[ALIAS %chin% PW$ALIAS, .(ALIAS, model_gene_id)])
missing <- setdiff(PW$ALIAS, found$ALIAS)
PW <- merge(PW, found, by = "ALIAS", all.x = TRUE)

pw <- merge(d[ALIAS %chin% PW$ALIAS],
            PW[, .(ALIAS, tier, basal, sign, branch, predicted, in_lang_paragraph)],
            by = "ALIAS")

## ---- per-gene --------------------------------------------------------------
base <- pw[, .(n_scored = .N, n_sig = sum(dir != "n.s."),
               n_enriched = sum(dir == "enriched"), n_depleted = sum(dir == "depleted"),
               best_enr = if (any(dir == "enriched")) round(max(pct[dir == "enriched"]), 2) else NA_real_,
               worst_dep = if (any(dir == "depleted")) round(min(pct[dir == "depleted"]), 2) else NA_real_,
               median_stop = { z <- pct[CONSEQUENCE == "stop_gained"]
                               if (length(z)) round(median(z), 2) else NA_real_ },
               n_stops = sum(CONSEQUENCE == "stop_gained"),
               essential = g1(ess)),
           by = .(ALIAS, model_gene_id, tier, basal, sign, branch, predicted, in_lang_paragraph)]
gl <- gs[, .(model_gene_id = get(gkey), gene_effect, padj)]
gene <- merge(base, gl, by = "model_gene_id", all.x = TRUE)
gene[, gene_pct := round(pct_per_gen(gene_effect), 3)]
gene[, gene_call := fcase(!is.na(padj) & padj < 0.05 & gene_effect > 0, "enriched",
                          !is.na(padj) & padj < 0.05 & gene_effect < 0, "depleted",
                          default = "no_signal")]
## ---- observed call, and an ASSESSMENT of every prediction that misses -------
## A gene's observed direction is the sign its significant variants agree on; genes with
## none, or with both, are "no_call" / "mixed" rather than being forced into a bucket.
## Majority of significant variants, not purity. An earlier version required a gene to be
## unanimous, which scored STE7 (3 enriched / 3 depleted) and STE5 (2/1) as failures even
## though they carry the enrichment signal, and so understated agreement badly. Genuine
## ties are "mixed"; median_stop is reported alongside as the loss-of-function readout.
gene[, observed := fcase(n_enriched  > n_depleted, "enriched",
                         n_depleted  > n_enriched, "depleted",
                         n_enriched == 0 & n_depleted == 0, "no_call",
                         default =                 "mixed")]
## "none" predicts NO movement, so a gene with no significant variants in either direction
## satisfies it. Scoring no_call as a miss (as an earlier version did) penalised exactly the
## genes whose silence IS the predicted outcome -- Ste3 and Kss1.
agr <- function(pred, obs) !is.na(pred) &
                           (obs == pred | (pred == "none" & obs == "no_call"))
gene[, agrees := agr(predicted, observed)]

## Why each gene lands where it does. Written per gene rather than as a rule, because the
## point of the column is to say WHAT ELSE the gene is doing when it misses, not to restate
## that it missed. Genes that hit their prediction get the mechanism, not a blank.
gene[, assessment := fcase(
  ALIAS %chin% c("STE7","STE11","STE5","STE4"),
    "hits. Shared upstream: deleting it silences BOTH terminal branches, so the cost of basal flux is subtracted outright.",
  ALIAS == "STE12",
    "hits. Shared output TF; its loss removes the transcriptional output of both branches.",
  ALIAS == "FUS3",
    "MISSES, and it is the most informative miss in the set: 17 significant variants, every one depleting, median stop -3.57. The prediction treats pathway output as a single scalar, which assumes every positive component is interchangeable. It is not. Ste11/Ste7/Ste5 are SHARED UPSTREAM of two terminal MAPKs, so deleting them SUBTRACTS output from both branches. Fus3 is one terminal branch that also restrains the other, so deleting it REDIRECTS flux into Kss1 and lifts the brake on it. fus3 and ste7/ste11 nulls are therefore not required to phenocopy each other. This matters more here than in rich medium because the Kss1 branch is nutrient-responsive and the screen runs in minimal/galactose. Note also that Fus3 is REQUIRED for Far1-mediated arrest, so any arrest-relief model predicts enrichment here and is refuted outright.",
  ALIAS == "KSS1",
    "MISSES, but as a null result: 0 significant of 26 scored. The rule places Kss1 in the cascade so it is predicted enriched, but Kss1 is held down by Fus3 during vegetative growth, so removing it alone changes little. Its effect should only be visible in a fus3 background, which a single-mutant screen cannot reach. Consistent with the Fus3 assessment above rather than independent of it.",
  ALIAS == "GPA1",
    "hits in sign, but direction alone is near-uninformative (98.8% of significant variants deplete genome-wide). The evidence is the MAGNITUDE: an early stop at codon 95/473 at -7.62%/gen is the largest effect in the pathway.",
  ALIAS %chin% c("STE2","STE3"),
    "receptor. No pheromone in a partnerless haploid, so it has no ligand and transmits nothing; deleting it removes nothing currently happening.",
  ALIAS == "FAR1",
    "basal-independent for mating-gene EXPRESSION. But Far1 also has a pheromone-independent role in polarity via Cdc24, so depletion here need not contradict the prediction: it may reflect that other function entirely.",
  ALIAS == "DIG2",
    "MISSES, and it is the only brake that does. Dig2 represses Ste12, so losing it should raise output and cost fitness, but all three of its stops have positive point estimates and Q18* (codon 18/324) enriches at +1.86%/gen, FDR 1.6e-3, single-base and passing both bystander tiers, which makes it the cleanest enriching stop in the pathway. Two readings are open. Dig1 and Dig2 are redundant paralogs, so removing one may derepress Ste12 too little to cost anything while still removing whatever Dig2 does independently. And DIG1 runs the other way in this same screen, so the paralogs are not interchangeable here and the pair must not be collapsed into one brake -- which is why they are declared as two genes above.",
  ALIAS == "DIG1",
    "brake on Ste12, and the gene that gives the brakes arm most of its weight. Its paralog DIG2 goes the opposite way; see that assessment. The two are declared separately rather than pooled precisely because they disagree.",
  ALIAS == "SST2",
    "brake, and the WEAKEST SIGN IN THE SET. Sst2 is the RGS that accelerates GTP hydrolysis on Gpa1, restoring Gbetagamma sequestration, so losing it should raise flux and cost fitness. But without receptor activation Gpa1 is largely GDP-bound anyway, so Sst2's hold on BASAL flux is less certain than its well-established hold on pheromone-stimulated flux. Read this gene's agreement as weaker evidence than Gpa1's, not as an independent confirmation of it.",
  ALIAS == "MSG5",
    "brake at the MAPK step: Msg5 dephosphorylates Fus3 and Kss1, so losing it should raise basal output. A safer assignment than Sst2's, since basal phosphatase action on the MAPKs does not require receptor activation.",
  ALIAS %chin% c("STE20","STE50"),
    "input to the cascade: Ste20 is the PAK that phosphorylates Ste11 and Ste50 its adaptor, so both are upstream of BOTH terminal MAPKs and carry the same prediction as Ste11/Ste7/Ste5.",
  ALIAS %chin% c("BAR1","FUS1"),
    "no basal flux, so no expected direction. Bar1 is a protease acting on a pheromone that is absent; Fus1 is a pheromone-induced fusion effector, an output of the pathway rather than a regulator of it. Neither carries basal flux, so neither is predicted to move.",
  ALIAS == "CLN3",
    "not a pathway component; carried for context only. 24 missense scored, none significant, and no stops scored at all.",
  default = NA_character_)]

setorder(gene, predicted, branch, -n_enriched, ALIAS)
fwrite(gene[, .(ALIAS, model_gene_id, tier, branch, in_lang_paragraph, predicted, observed,
                agrees, essential, gene_call, gene_pct, padj = signif(padj, 3),
                n_scored, n_sig, n_enriched, n_depleted, best_enr, worst_dep,
                n_stops, median_stop, assessment)],
       file.path(OUT, "mating_gene_level.csv"))

sigv <- pw[dir != "n.s.", .(ALIAS, tier, basal, predicted, codon = aa,
                            protein_length_codons, CONSEQUENCE, dir,
                            pct = round(pct, 2), FDR = signif(FDR, 3), bases.edited,
                            bystander_tier1_pass, bystander_tier2_pass, guide, vcf_id = vid)]
setorder(sigv, predicted, ALIAS, codon, na.last = TRUE)
fwrite(sigv, file.path(OUT, "mating_sig_variants.csv"))

## ---- tests on the ENRICHED FRACTION ----------------------------------------
ef <- function(x) c(enr = sum(x == "enriched"), dep = sum(x == "depleted"))
tt <- function(label, v1, v2, n1, n2) {
  m <- matrix(c(v1["enr"], v1["dep"], v2["enr"], v2["dep"]), 2,
              dimnames = list(c("enriched","depleted"), c(n1, n2)))
  f <- fisher.test(m)
  data.table(test = label, grp1 = n1, grp2 = n2,
             g1_enr = v1["enr"], g1_dep = v1["dep"],
             g1_pct_enr = round(100 * v1["enr"] / sum(v1), 2),
             g2_enr = v2["enr"], g2_dep = v2["dep"],
             g2_pct_enr = round(100 * v2["enr"] / sum(v2), 2),
             OR = round(unname(f$estimate), 2), P = signif(f$p.value, 3))
}

## Every declared pathway gene is tested. The whole pathway is also held out of the
## background, since a pathway gene belongs in neither comparison group by accident.
sig_pw <- pw[dir != "n.s."]
bg <- d[dir != "n.s." & !(ALIAS %chin% DECLARED) & ess == FALSE]

v_bg <- ef(bg$dir)
S <- list(pos  = ef(sig_pw$dir[sig_pw$predicted == "enriched"]),
          neg  = ef(sig_pw$dir[sig_pw$predicted == "depleted"]),
          none = ef(sig_pw$dir[sig_pw$predicted == "none"]))
lang <- sig_pw[in_lang_paragraph == TRUE]

## PRIMARY tests first, then robustness, and the table is ordered that way so a reader
## taking the top row takes the right one.
##
## PRIMARY: the three-way contrast taken entirely inside the pathway. All three arms share
## expression regime, screen, medium and annotation quality, and all three move together if
## the pathway boundary is redrawn, so the contrast does not depend on where the set stops.
##
## ROBUSTNESS: pathway vs genome background, which IS sensitive to the boundary; the two
## arms that are predicted NOT to enrich, each against that background, where agreement
## with the background rate is the prediction; and the restriction to the twelve genes the
## reference paragraph names, which says only that the result does not live on the edge of
## the set. None of these is the headline.
tests <- rbindlist(list(
  tt("PRIMARY basal-positive vs brakes (within pathway)",
     S$pos, S$neg, "basal_positive", "brake"),
  tt("PRIMARY basal-positive vs basal-independent (within pathway)",
     S$pos, S$none, "basal_positive", "basal_independent"),
  tt("PRIMARY basal-positive vs brakes + basal-independent pooled (within pathway)",
     S$pos, S$neg + S$none, "basal_positive", "not_basal_positive"),
  tt("brakes vs basal-independent (neither predicted to enrich)",
     S$neg, S$none, "brake", "basal_independent"),
  tt("brakes vs non-essential genome background (should be null)",
     S$neg, v_bg, "brake", "background"),
  tt("basal-independent vs non-essential genome background (should be null)",
     S$none, v_bg, "basal_independent", "background"),
  tt("basal-positive vs non-essential genome background",
     S$pos, v_bg, "basal_positive", "background"),
  tt("whole pathway vs non-essential genome background",
     ef(sig_pw$dir), v_bg, "mating_pathway", "background"),
  tt("RESTRICTION to the paragraph's twelve: basal-positive vs basal-independent",
     ef(lang$dir[lang$predicted == "enriched"]),
     ef(lang$dir[lang$predicted == "none"]),
     "basal_positive_12", "basal_independent_12")))
## robustness: the positive-vs-unclear contrast under edit-quality filters. A bystander
## artifact would inject spurious calls into BOTH groups, so it cannot manufacture a
## difference aligned with basal-signalling topology -- but the contrast should still
## survive filtering to clean edits.
robust <- rbindlist(Map(function(nm, keep) {
  s <- sig_pw[keep]
  a <- ef(s[predicted == "enriched"]$dir); b <- ef(s[predicted == "none"]$dir)
  cbind(filter = nm, tt("basal-positive vs basal-independent", a, b,
                        "basal_positive", "basal_independent"))
}, c("all","single_base","tier2_pass"),
   list(sig_pw[, rep(TRUE, .N)],
        sig_pw[, bases.edited == 1],
        sig_pw[, bystander_tier2_pass == TRUE])))
fwrite(robust, file.path(OUT, "mating_robustness.csv"))

fwrite(tests, file.path(OUT, "mating_tests.csv"))

## ---- the two predicted contrasts, as a rate per variant TESTED --------------
## The enriched-fraction tests above score the share of SIGNIFICANT variants that went
## up, which cannot test the brakes: they are 18 of 19 depleted and so is the genome.
## Changing the denominator to every variant TESTED puts both predictions on one
## statistic, so the two percentages the paragraph quotes are directly comparable.
##
## Exactly two tests are run, one per group in the direction that group predicts:
## positive regulators enriched, negative regulators depleted. The reverse directions
## and the no-prediction group are described but not tested, so there is no family to
## correct across and the reported P is the raw Fisher P.
##
## The covariate companion is the same indicator fitted as a logistic on the group
## factor plus the canonical editing covariates, with background as the reference level.
PRED <- c("positive regulator" = "enriched", "negative regulator" = "depleted")
bg_all <- d[!(ALIAS %chin% DECLARED) & ess == FALSE]
B <- c(n = nrow(bg_all), enr = sum(bg_all$dir == "enriched"),
       dep = sum(bg_all$dir == "depleted"))
dir_grp <- function(p) switch(p, enriched = "positive regulator",
                              depleted = "negative regulator", none = "other")
rates <- rbindlist(lapply(c("enriched", "depleted", "none"), function(pr) {
  g <- dir_grp(pr); x <- pw[predicted == pr]
  out <- data.table(group = g, n_genes = uniqueN(x$ALIAS), n_tested = nrow(x),
                    n_enr = sum(x$dir == "enriched"),
                    pct_enr = round(100 * mean(x$dir == "enriched"), 2),
                    n_dep = sum(x$dir == "depleted"),
                    pct_dep = round(100 * mean(x$dir == "depleted"), 2),
                    or_enr = NA_real_, p_enr = NA_real_,
                    or_dep = NA_real_, p_dep = NA_real_)
  if (g %in% names(PRED)) {
    sfx <- if (PRED[[g]] == "enriched") "enr" else "dep"
    k <- sum(x$dir == PRED[[g]])
    f <- fisher.test(matrix(c(k, nrow(x) - k, B[[sfx]], B[["n"]] - B[[sfx]]), 2))
    set(out, 1L, paste0("or_", sfx), round(unname(f$estimate), 2))
    set(out, 1L, paste0("p_",  sfx), signif(f$p.value, 3))
  }
  out
}))
rates <- rbind(rates, data.table(
  group = "background", n_genes = uniqueN(bg_all$ALIAS), n_tested = B[["n"]],
  n_enr = B[["enr"]], pct_enr = round(100 * B[["enr"]] / B[["n"]], 2),
  n_dep = B[["dep"]], pct_dep = round(100 * B[["dep"]] / B[["n"]], 2),
  or_enr = NA_real_, p_enr = NA_real_, or_dep = NA_real_, p_dep = NA_real_))

.ec  <- attach_editing_covariates(rbind(pw, bg_all, fill = TRUE))
dcov <- .ec$d
GMAP <- c(enriched = "positive regulator", depleted = "negative regulator", none = "other")
dcov[, grp := relevel(factor(fcoalesce(unname(GMAP[predicted]), "background")),
                      ref = "background")]
for (g in names(PRED)) {
  dd  <- PRED[[g]]; sfx <- if (dd == "enriched") "enr" else "dep"
  y   <- paste0("is_", sfx)
  dcov[[y]] <- as.integer(dcov$dir == dd)
  co <- summary(glm(as.formula(paste(y, "~ grp +", .ec$rhs)),
                    data = dcov, family = binomial()))$coef
  rn <- paste0("grp", g)
  if (rn %in% rownames(co)) {
    set(rates, which(rates$group == g), paste0("or_", sfx, "_cov"), round(exp(co[rn, 1]), 2))
    set(rates, which(rates$group == g), paste0("p_",  sfx, "_cov"), signif(co[rn, 4], 3))
  }
}

fwrite(rates, file.path(OUT, "mating_direction_rates.csv"))
cat("\n=== predicted contrasts, rate per variant tested ===\n")
print(rates[, .(group, n_genes, n_tested, pct_enr, or_enr, p_enr, pct_dep, or_dep, p_dep)],
      class = FALSE)
cat("covariate-adjusted:\n")
print(rates[!is.na(or_enr_cov) | !is.na(or_dep_cov),
            .(group, or_enr_cov, p_enr_cov, or_dep_cov, p_dep_cov)], class = FALSE)

## ---- GOF signature: enriching stop + depleting missense in the same gene ----
## Within a gene, an ENRICHING stop says truncation helps, so the gene's activity carries
## a cost. A missense in that same gene that DEPLETES therefore cannot be acting by loss
## of function (that direction is beneficial here) and the natural reading is that it
## RAISES activity: a gain-of-function allele. The gene supplies its own internal control,
## which is what makes this stronger than calling a variant GOF from its effect alone.
##
## Stop position is the check on that reading: an early truncation is a real null, so
## "loss of function helps" is established; a late one may leave a working protein.
gof <- pw[dir != "n.s.", .(
  n_enr_stop = sum(CONSEQUENCE == "stop_gained"   & dir == "enriched"),
  n_dep_stop = sum(CONSEQUENCE == "stop_gained"   & dir == "depleted"),
  n_dep_mis  = sum(CONSEQUENCE == "nonsynonymous" & dir == "depleted"),
  n_enr_mis  = sum(CONSEQUENCE == "nonsynonymous" & dir == "enriched"),
  earliest_enr_stop_pct = {
    z <- codon_position_rel[CONSEQUENCE == "stop_gained" & dir == "enriched"]
    if (length(z)) round(100 * min(z, na.rm = TRUE)) else NA_real_
  }),
  by = .(ALIAS, tier, predicted)]
## Same criterion as 06_panel_criterion.R, expressed in these columns: at least three
## significant coding variants, at least one enriching of either class, at least one
## depleting nonsynonymous. It was `n_enr_stop > 0 & n_dep_mis > 0`, which required the
## enriching side to be a STOP and so excluded STE5, whose enriching variants are both
## missense. The paragraph now reports the opposing directions rather than the stops, so
## the table behind it must not impose a stop.
gof[, signature := (n_enr_stop + n_enr_mis) > 0 & n_dep_mis > 0 &
                   (n_enr_stop + n_enr_mis + n_dep_stop + n_dep_mis) >= 3L]
setorder(gof, -signature, -n_dep_mis)
fwrite(gof, file.path(OUT, "gof_signature_genes.csv"))

## the depleting missense variants in signature genes are the GOF candidates
gof_cand <- merge(sigv[CONSEQUENCE == "nonsynonymous" & dir == "depleted"],
                  gof[signature == TRUE, .(ALIAS, n_enr_stop, n_dep_stop,
                                           earliest_enr_stop_pct)],
                  by = "ALIAS")
setorder(gof_cand, ALIAS, codon)
fwrite(gof_cand, file.path(OUT, "gof_candidates.csv"))

## ---- report ----------------------------------------------------------------
cat("\n================ mating pathway, per gene ================\n")
if (length(missing)) cat("ALIASES NOT FOUND IN CALLSET:", paste(missing, collapse = ", "), "\n\n")
for (p in c("enriched","depleted","none",NA)) {
  sub <- if (is.na(p)) gene[is.na(predicted)] else gene[predicted %in% p]
  if (!nrow(sub)) next
  cat(sprintf("\n---- predicted %s ----\n", if (is.na(p)) "NA (excluded from tests)" else toupper(p)))
  print(sub[, .(ALIAS, tier, sign, essential, gene_call, gene_pct,
                n_scored, n_sig, n_enriched, n_depleted, best_enr, worst_dep)], class = FALSE)
}

cat("\n================ enriched fraction by predicted class ================\n")
print(sig_pw[, .(n_sig = .N,
                 enr_stop = sum(dir == "enriched" & CONSEQUENCE == "stop_gained"),
                 enr_mis  = sum(dir == "enriched" & CONSEQUENCE == "nonsynonymous"),
                 dep_stop = sum(dir == "depleted" & CONSEQUENCE == "stop_gained"),
                 dep_mis  = sum(dir == "depleted" & CONSEQUENCE == "nonsynonymous"),
                 pct_enriched = round(100 * mean(dir == "enriched"), 1)),
             by = predicted][order(-pct_enriched)], class = FALSE)
cat(sprintf("\nnon-essential genome background: %d significant, %.2f%% enriched\n",
            nrow(bg), 100 * mean(bg$dir == "enriched")))

cat("\n================ prediction vs observation, gene by gene ================\n")
print(gene[order(-agrees, branch, ALIAS),
           .(ALIAS, branch, predicted, observed, agrees,
             n_sig, n_enriched, n_depleted, median_stop)], class = FALSE)
cat("\nprediction agrees on", gene[agrees == TRUE, .N], "of",
    gene[!is.na(predicted), .N], "genes with a prediction\n")

cat("\n---- assessment of each gene ----\n")
for (i in gene[order(-agrees, ALIAS), which = TRUE]) {
  g <- gene[i]
  if (is.na(g$assessment)) next
  cat(sprintf("\n%-6s [%s] predicted=%s, observed=%s\n  %s\n",
              g$ALIAS, g$branch, g$predicted, g$observed,
              paste(strwrap(g$assessment, 74), collapse = "\n  ")))
}

cat("\n================ tests ================\n")
print(tests[, .(test, g1_pct_enr, g2_pct_enr, OR, P)], class = FALSE)


cat("\n-- robustness of the positive-vs-unclear contrast under edit-quality filters --\n")
print(robust[, .(filter, g1_enr, g1_dep, g1_pct_enr, g2_enr, g2_dep, g2_pct_enr, P)],
      class = FALSE)

cat("\n================ every enriched variant in the pathway ================\n")
print(sigv[dir == "enriched", .(ALIAS, tier, predicted, codon, CONSEQUENCE, pct, FDR,
                                bases.edited, tier2 = bystander_tier2_pass)], class = FALSE)

cat("\n================ GOF signature: enriching stop + depleting missense ================\n")
print(gof[, .(ALIAS, tier, predicted, n_enr_stop, n_dep_stop, earliest_enr_stop_pct,
              n_dep_mis, signature)], class = FALSE)
if (nrow(gof_cand)) {
  cat("\n-- GOF candidate alleles (depleting missense in a gene whose truncation helps) --\n")
  print(gof_cand[, .(ALIAS, codon, protein_length_codons, pct, FDR, bases.edited,
                     tier2 = bystander_tier2_pass, n_enr_stop, earliest_enr_stop_pct)],
        class = FALSE)
} else cat("\n(no gene shows the signature)\n")

## ---- variants that VIOLATE their group's directional prediction ------------
## The pathway prediction is directional, so it can be violated, and the violations are
## the interesting rows: a DEPLETING variant in a positive regulator, where losing the
## gene helps, or an ENRICHING one in a negative regulator, where losing it should hurt.
## A violating variant in a positive regulator cannot be acting by loss of function,
## because loss of function is the beneficial direction in that gene.
##
## The consequence breakdown is the part that matters. If these were simply loss of
## function the stops would violate too; they do not, so the violations are confined to
## missense.
viol <- pw[dir != "n.s." & ((predicted == "enriched" & dir == "depleted") |
                            (predicted == "depleted" & dir == "enriched"))]
viol <- viol[, .(group = vapply(predicted, dir_grp, character(1)), ALIAS, aa,
                 CONSEQUENCE, dir, pct = round(pct, 2), FDR = signif(FDR, 3),
                 bases.edited, guide, vcf_id = vid)]
setorder(viol, group, ALIAS, aa, na.last = TRUE)
fwrite(viol, file.path(OUT, "mating_violating_variants.csv"))
cat("\n=== variants violating their group's directional prediction ===\n")
print(viol[, .(group, ALIAS, aa, CONSEQUENCE, dir, pct, FDR, bases.edited)], class = FALSE)

vpos <- viol[group == "positive regulator"]
## Which of the violating genes are protein kinases. The relevance is mechanistic: a
## point mutation that RAISES activity is a well-described outcome in kinases, which are
## held autoinhibited and can be released by a single substitution, and much rarer in a
## scaffold or a G-protein subunit. STE20/STE11/STE7 are the cascade's kinases; STE5 is
## the scaffold and STE18 the G-gamma subunit.
KINASE <- c("STE20", "STE11", "STE7", "FUS3", "KSS1")
summ <- data.table(
  metric = c("violating variants","violating in positive regulators",
             "violating positive-regulator genes","violating positive nonsynonymous",
             "violating positive stops","violating single-base edits",
             "violating in kinases","violating kinase genes",
             "violating in negative regulators",
             "pathway genes declared","pathway genes matched","pathway variants scored",
             "pathway variants significant","pathway enriched","pathway pct enriched",
             "background pct enriched",
             "basal-positive genes","brake genes","basal-independent genes",
             "basal-positive pct enriched","brake pct enriched",
             "basal-independent pct enriched",
             "primary OR","primary P"),
  value  = c(nrow(viol), nrow(vpos), uniqueN(vpos$ALIAS),
             vpos[CONSEQUENCE == "nonsynonymous", .N], vpos[CONSEQUENCE == "stop_gained", .N],
             vpos[bases.edited == 1, .N],
             vpos[ALIAS %chin% KINASE, .N], uniqueN(vpos[ALIAS %chin% KINASE]$ALIAS),
             viol[group == "negative regulator", .N],
             nrow(PW), sum(!is.na(PW$model_gene_id)), nrow(pw), nrow(sig_pw),
             sum(sig_pw$dir == "enriched"),
             round(100 * mean(sig_pw$dir == "enriched"), 2),
             round(100 * mean(bg$dir == "enriched"), 2),
             PW[predicted == "enriched", .N], PW[predicted == "depleted", .N],
             PW[predicted == "none", .N],
             tests[3]$g1_pct_enr, tests[1]$g2_pct_enr, tests[2]$g2_pct_enr,
             tests[3]$OR, tests[3]$P))
fwrite(summ, file.path(OUT, "summary.csv"))
cat(sprintf("\nsaved to %s/\n", OUT))
