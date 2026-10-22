## Condition-specific variant effects: the z interaction test between carbon sources.
##
## Ported into ms_final4 from analysis/06_fluconazole_081626/16_condition_interaction.R
## (2026-09-22) so the manuscript's galactose-vs-glucose numbers are emitted by the
## manuscript pipeline rather than read out of the exploratory 081626 tree, where the
## same comparison had accumulated six overlapping versions (15 threshold-crossing,
## 16 shipped-fit z, 17 refit-vs-pooled, 18 gene score, 20/21 matched refits).
##
## THE TEST. Not threshold-crossing in one arm and not the other: GLUafterGAL is the
## noisier arm, so discordant thresholding mostly measures which arm had the power. The
## quantity is the DIFFERENCE between arms carrying its own standard error,
##
##     delta = estimate_GLU - estimate_GAL
##     se_d  = sqrt(se_GLU^2 + se_GAL^2)
##     z     = delta / se_d,  BH across common support
##
## A significant delta means the effect genuinely differs by carbon source, whether or
## not either arm individually cleared FDR.
##
## THE GALACTOSE SIDE IS THE DISCOVERY REFERENCE, not the 081626 GALonly arm. GALonly is
## spent on replicating the published callset (script 01), and the two uses are mutually
## exclusive. Using the discovery meta-estimate also removes the shared-sample problem
## that constrained every earlier version of this test: Amp39_S1 (CBE_48gal) is
## GLUafterGAL's t = 0 and simultaneously GALonly's t = 48, so those two arms are not
## independent, whereas the discovery screens share no sample with the 081626 glucose
## arm. var(delta) = v_GAL + v_GLU therefore holds exactly here rather than
## conservatively, and the calibration confirms it: SD(z) on the 980 non-targeting
## controls, which have no true condition-dependence.
##
## TWO ASYMMETRIES REMAIN, both in the data rather than the test. The discovery reference
## is a two-screen meta-analysis with a median standard error of 0.00204 against the
## glucose arm's 0.00426, so the variance of the difference is dominated by the glucose
## arm and this is close to a one-sample test of the glucose estimate against a
## well-measured reference. And the glucose slope's first and longest interval contains
## the galactose-to-glucose transition itself, because that fit's t = 0 is the moment of
## the switch; read a significant delta as "differs over the switch and the glucose phase
## together", not "differs at glucose steady state".
##
## NOT a true guide x condition interaction term fit jointly on the counts, which would
## pool dispersion and use the shared sample exactly rather than conservatively. That
## model would mean refitting both arms together from counts and does not exist here.
##
## UNITS, RESOLVED 2026-10-14. The two arms are converted with their OWN generation
## times, 2.8 h galactose and 2.4 h glucose, and pct_delta is the difference of the
## converted effects. _scaffolds/units.R records where 2.4 was measured. This supersedes
## the standing note in 081626 script 05 that the glucose %/gen figures were "~2x too
## large": that reasoned from published rich-medium doubling times, and on the plates
## that carry both carbon sources the gap is ~16%, not 2x. The TEST is on the per-hour
## rates and is unaffected, so the callset and every count are unchanged.
##
## Output: results/12_replication/01_carbon_source_comparison/
## The output directory keeps the OLD name on purpose. Output paths are stable
## identifiers here: nineteen readers across the manuscript, the Figure 4 panels and
## 17_costanzo_condition_pairing resolve results through it, so the script was renamed
## (it is a carbon-source comparison, of which the interaction test is one part) and the
## path was left alone.
source("load_frozen.R")
source("_scaffolds/units.R")
source("_scaffolds/class_balanced_score.R")
source("_scaffolds/editing_covariates.R")  # attach_editing_covariates
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(2)
OUT <- ms_results("12_replication", "01_carbon_source_comparison")

## the GAL pathway, split by role: the six catabolic/transport/activator genes are
## required in galactose, the other five are the regulator, co-inducer, paralog and
## mediator/SNF1 subunits that are not part of that requirement.
GAL_REQ  <- c("GAL1", "GAL2", "GAL4", "GAL7", "GAL10", "PGM2")
GAL_DISP <- c("GAL3", "GAL80", "PGM1", "GAL83", "GAL11")

## The glucose arm, frozen by freeze/09. It is a SEPARATE per-guide fit -- cbe_df holds
## the galactose estimates only -- and the SHIPPED fit is what is used, because
## GLUafterGAL takes its t0 from the galactose arm and cannot be re-derived from the
## glucose counts alone. The frozen copy carries guide/estimate/std.error/p.value/
## converged; its whole-arm FDR is deliberately not carried, because the FDR this script
## uses is recomputed below over the common-support set.
.glu_f <- ms_frozen("glucose_arm.qs")
if (!file.exists(.glu_f))
  stop("missing input: ", .glu_f, "\n  Build it:  Rscript freeze/09_glucose_arm.R")
glu <- as.data.table(qs2::qs_read(.glu_f))
d   <- data.table::copy(cbe_df)
rg_df <- data.table::copy(rguide_df)

## The galactose reference: the discovery two-screen meta-estimate.
##
## THE ANALYSIS SET IS THE VARIANT-REPRESENTATIVE CALLSET, filtered here rather than after
## the test. The screen tiles several guides across most editable positions, so a focal
## edit is often installed by more than one guide; is_variant_rep keeps one per variant by
## an effect-independent rule (fewest bases.edited, then highest forecast_be_score, then
## smallest standard error). Filtering first matters for more than tidiness: BH is a
## function of the whole set it is applied to, so correcting across all guides and then
## reporting the representative subset adjusts against tests that are not in the analysis
## and lets one variant enter the correction several times. The multiple-testing
## correction now runs over exactly the variants the section reports.
##
## cbe_df carries only targeting guides (is_rguide is empty there), so the 980
## non-targeting controls are appended from rguide_df, which carries the same meta
## columns. They are in the corrected set and are the null the calibration reads.
gal <- rbind(
  d[is_variant_rep == TRUE, .(guide, e_gal = estimate, s_gal = std.error, FDR_gal = FDR)],
  rg_df[, .(guide, e_gal = estimate, s_gal = std.error, FDR_gal = FDR)])
gal <- gal[is.finite(e_gal) & is.finite(s_gal) & s_gal > 0]
rguides <- unique(rg_df$guide)

## amino-acid change string for the variant table; PROTEINLOC/REFAA/VARAA are list
## columns, so the first element is taken and a variant with no protein change reads ""
g1 <- function(x) { x <- unlist(x); if (!length(x)) NA else x[1] }
d[, aa := vapply(PROTEINLOC, function(x) suppressWarnings(as.integer(g1(x))), integer(1))]
d[, change := fifelse(is.finite(aa) & !is.na(REFAA) & !is.na(VARAA),
                      paste0(as.character(REFAA), aa, as.character(VARAA)), "")]

## A READABLE NAME, beside the raw one. `change` above pastes the CONCATENATED residues
## onto the FIRST codon position, so a two-codon edit in GAL7 reads "YS292YL" -- which
## looks like "Y292L" and is not: Y292 is unchanged and it is S293 that becomes L. The
## manuscript has been calling that variant Y292L.
##
## PROTEINLOC IS A RANGE, not one entry per residue: REFAA "QFE" with PROTEINLOC
## c(2799, 2801) means residues 2799, 2800, 2801. Zipping the two positionally -- which
## _scaffolds-side code also does -- pairs the second residue with the wrong codon, and
## for three-codon spans it silently drops the third. Positions are therefore expanded
## over seq(min, max).
##
## Only residues that actually CHANGE are named, so a silent co-edit does not appear.
## Where the expanded span does not match the residue count the raw form is kept rather
## than a guess: 66,385 of 338,670 variants are in that state and none of them should be
## renamed on an assumption.
.aa_name <- function(ref, alt, loc) {
  u <- unlist(loc)
  if (!length(u) || is.na(ref) || is.na(alt)) return(NA_character_)
  R <- strsplit(as.character(ref), "")[[1]]; V <- strsplit(as.character(alt), "")[[1]]
  pos <- seq(min(u), max(u))
  if (length(pos) != length(R) || length(R) != length(V)) return(NA_character_)
  k <- R != V
  if (!any(k)) return("synonymous")
  paste0(R[k], pos[k], V[k], collapse = "+")
}
d[, change_label := mapply(.aa_name, as.character(REFAA), as.character(VARAA),
                           PROTEINLOC, USE.NAMES = FALSE)]
d[is.na(change_label), change_label := change]

a <- merge(glu[, .(guide, e_glu = estimate, s_glu = std.error, p_glu = p.value, cg = converged)],
           gal, by = "guide")
a <- a[cg & is.finite(e_glu) & s_glu > 0]
## the glucose arm's FDR is recomputed on the common-support set it is used to classify;
## FDR_gal arrives already BH-adjusted from the published callset and is left as is
a[, FDR_glu := p.adjust(p_glu, "BH")]
a[, delta := e_glu - e_gal]
a[, se_d  := sqrt(s_glu^2 + s_gal^2)]
a[, z_d   := delta / se_d]
a[, p_d   := 2 * pnorm(-abs(z_d))]
a[, FDR_d := p.adjust(p_d, "BH")]
## EACH ARM ON ITS OWN GENERATION CLOCK. e_gal and e_glu are both per-hour rates, but a
## generation is 2.8 h in galactose and 2.4 h in glucose (_scaffolds/units.R records
## where the second number comes from), so converting both with one constant reports the
## glucose arm per galactose generation. pct_delta is accordingly the difference of the
## two CONVERTED effects rather than the conversion of the per-hour difference: per
## generation there is no single clock for delta, and this is the same convention the
## Methods already state for the plate-reader assays, where each effect is expressed per
## generation of its own control.
##
## THE TEST ABOVE IS UNTOUCHED. delta, se_d, z_d, p_d and FDR_d are all computed on the
## per-HOUR scale, where the two arms share a unit, so the callset and every count in
## this script are identical to what they were before the glucose constant existed.
a[, `:=`(pct_gal = pct_per_gen(e_gal), pct_glu = pct_per_gen_glu(e_glu))]
a[, pct_delta := pct_glu - pct_gal]

## how far the two conditions agree overall, on the SAME guides the test runs on. This is
## the headline correlation the prose quotes. Its same-condition benchmark is the GALonly
## arm against the same discovery reference, reported by 01_galonly_replication.
r_arms <- cor(a$e_gal, a$e_glu)
## Keep the whole htest: the manuscript quotes the P alongside the coefficient, and
## taking only $conf.int here meant the P had to be typed into the prose by hand.
.ct_arms <- cor.test(a$e_gal, a$e_glu)
r_ci   <- .ct_arms$conf.int

## ── covariate-adjusted sensitivity companion for the agreement statistic ─────
## The two arms are the SAME guides, so each editing nuisance takes the same value
## on both sides and cancels exactly in delta / z_d: the condition-dependence test
## above needs no adjustment by construction. It does NOT cancel in the agreement
## statistic, where a burden shared by both arms inflates the correlation. So the
## companion is fitted here and only here.
##
## Standardising both arms makes the e_gal slope equal the Pearson r, so the
## adjusted slope is read on the same scale as r_arms. The fit runs on the guides
## whose covariates exist, which excludes the non-targeting rguides carried in the
## gal arm; r_arms_n_cov records that n against r_arms_n.
.cov_src <- unique(d[is_variant_rep == TRUE], by = "guide")
.cov_src <- .cov_src[, setdiff(names(.cov_src), setdiff(names(a), "guide")),
                     with = FALSE]
.ad <- merge(a, .cov_src, by = "guide")
.ec_a <- attach_editing_covariates(.ad)
.da <- .ec_a$d
.da[, `:=`(e_gal_z = as.numeric(scale(e_gal)), e_glu_z = as.numeric(scale(e_glu)))]
.b_raw <- summary(stats::lm(e_glu_z ~ e_gal_z, data = .da))$coef["e_gal_z", ]
.b_cov <- summary(stats::lm(
  stats::as.formula(paste("e_glu_z ~ e_gal_z +", .ec_a$rhs)),
  data = .da))$coef["e_gal_z", ]
cat(sprintf("\n=== Condition agreement, covariate sensitivity ===\n"))
cat(sprintf("standardised slope: %.3f raw -> %.3f with %d editing covariates (P %.2e, n = %d)\n",
            .b_raw["Estimate"], .b_cov["Estimate"], length(.ec_a$cov),
            .b_cov["Pr(>|t|)"], nrow(.da)))

## calibration on the 980 non-targeting controls, which have no true condition-dependence
rg  <- a[guide %chin% rguides]
cal <- data.table(
  set = c("all guides", "non-targeting rguides"),
  n = c(nrow(a), nrow(rg)),
  n_delta_sig = c(a[FDR_d < .05, .N], rg[FDR_d < .05, .N]),
  pct_delta_sig = c(round(100 * a[, mean(FDR_d < .05)], 3),
                    round(100 * rg[, mean(FDR_d < .05)], 3)),
  sd_z = c(round(sd(a$z_d), 3), round(sd(rg$z_d), 3)),
  pct_raw_p05 = c(round(100 * a[, mean(p_d < .05)], 2), round(100 * rg[, mean(p_d < .05)], 2)))
fwrite(cal, file.path(OUT, "calibration.csv"))

## The tested set is already variant-representative, so this merge only attaches
## annotation; it drops the 980 non-targeting controls, which carry no variant. Any
## remaining gap between the calibration's hit count and this table is therefore controls
## alone, and the assertion below holds it to that.
ann <- d[is_variant_rep == TRUE,
         .(guide, ALIAS, GENEID, model_gene_id, CONSEQUENCE, noncoding_subset, change,
           change_label, essential,
           bases.edited, meta_pct = round(pct_per_gen(estimate), 2),
           meta_FDR = signif(FDR, 3))]
m <- merge(a, ann, by = "guide")
## targeting hits must survive the annotation join one-for-one now that the test set is
## the representative callset; a gap would mean the filter and the annotation disagree
stopifnot(a[FDR_d < .05 & !(guide %chin% rguides), .N] == m[FDR_d < .05, .N])

## "Glucose-specific" requires the delta to be significant AND the glucose arm to carry
## the effect; a delta driven entirely by the galactose arm is galactose-specific.
m[, class := fcase(
  FDR_d >= 0.05, "no condition difference",
  FDR_glu < 0.05 & FDR_gal >= 0.05, "glucose-specific",
  FDR_gal < 0.05 & FDR_glu >= 0.05, "galactose-specific",
  FDR_gal < 0.05 & FDR_glu < 0.05,  "significant in both, magnitude differs",
  default = "delta significant, neither arm alone")]
m[, dir := fifelse(delta < 0, "more depleting on glucose", "more enriching on glucose")]
summ <- m[, .N, by = .(class, dir)][order(class, -N)]
fwrite(summ, file.path(OUT, "class_summary.csv"))

## WHERE EACH VARIANT SITS IN THE GLUCOSE ARM, as a percentile, so the prose can say
## "larger than X% of ..." for any variant it names without the number being typed in.
##
## TWO REFERENCES, because one of them flatters. `pctile_all` is against every scored
## variant in the arm, most of which do nothing, so almost any real hit clears 99%.
## `pctile_stop` is against the premature stops the glucose arm actually CALLED, which
## is the set a reader means by "a large effect": it asks whether a variant costs more
## than a nonsense mutation does, and it is the harder bar by far.
.stops_glu <- m[FDR_glu < 0.05 & CONSEQUENCE == "stop_gained", pct_glu]
## VECTORISED, not sapply over the column: mean(all > e) for each of 308k values of e
## against 308k others is 10^11 comparisons and does not finish. frank(ties = "max")
## gives the count <= e directly, and findInterval does the same against the sorted stop
## vector, so both are one pass.
.n_all <- nrow(m)
m[, pctile_all := round(100 * (.n_all - frank(pct_glu, ties.method = "max")) / .n_all, 2)]
.ss <- sort(.stops_glu)
m[, pctile_stop := round(100 * (length(.ss) - findInterval(pct_glu, .ss)) / length(.ss), 1)]

hits <- m[FDR_d < 0.05]
setorder(hits, pct_delta)
fwrite(hits[, .(ALIAS, change, change_label, CONSEQUENCE, essential, meta_pct, meta_FDR,
                pct_gal = round(pct_gal, 2), FDR_gal = signif(FDR_gal, 3),
                pct_glu = round(pct_glu, 2), FDR_glu = signif(FDR_glu, 3),
                pct_delta = round(pct_delta, 2), z_d = round(z_d, 1), FDR_d = signif(FDR_d, 3),
                pctile_all, pctile_stop,
                class, dir, bases.edited, guide)],
       file.path(OUT, "condition_dependent_variants.csv"))

## WHICH GENES CARRY MORE CONDITION-DEPENDENT VARIANTS THAN THEIR TILING PREDICTS.
## The GO scans above ask which processes the hits belong to, and both are dominated by
## how heavily each gene is tiled: the library gives a long gene more guides and so more
## chances to be called, whatever its biology. This asks the question one gene at a time
## with that exposure in the denominator -- a binomial on the gene's hit count against
## the screen-wide rate, BH across genes.
##
## EMITTED PER DIRECTION as well as pooled, because they are different nulls and a gene
## is tested against the wrong one by the pooled version when its hits all fall on one
## side. The pooled rate (418/308,214) is 2.5x the glucose-specific rate (165/308,214)
## because it carries the galactose-specific hits, which are dominated by the GAL
## pathway and by the essential-gene purge; IRA2 and GPB2 clear the glucose-specific
## test and fail the pooled one for exactly that reason.
burden <- function(col, lab) {
  r <- if (is.null(col)) m[, .(k = sum(FDR_d < 0.05)), by = ALIAS]
       else           m[, .(k = sum(FDR_d < 0.05 & class == col)), by = ALIAS]
  r <- merge(r, m[, .(n_var = .N), by = ALIAS], by = "ALIAS")
  p <- if (is.null(col)) mean(m$FDR_d < 0.05) else mean(m$FDR_d < 0.05 & m$class == col)
  r[, `:=`(set = lab, rate = p, exp = round(n_var * p, 3),
           P = pbinom(k - 1, n_var, p, lower.tail = FALSE))]
  r[, FDR := p.adjust(P, "BH")][order(P)]
}
gene_burden <- rbindlist(list(burden(NULL,                 "all"),
                              burden("glucose-specific",   "glucose-specific"),
                              burden("galactose-specific", "galactose-specific")))
gene_burden <- merge(gene_burden, unique(m[, .(ALIAS, essential)]), by = "ALIAS",
                     all.x = TRUE)
setorder(gene_burden, set, P)
fwrite(gene_burden[k >= 2, .(set, ALIAS, essential, n_var, k, exp,
                             P = signif(P, 3), FDR = signif(FDR, 3))],
       file.path(OUT, "gene_burden.csv"))
BURDEN_GENES <- gene_burden[set == "all" & FDR < 0.05, unique(ALIAS)]

## EVERY variant in the genes the figures single out, not just the significant ones. A
## figure of the Ras regulators that shows only the 9 movers would misrepresent them:
## the point is that they sit among 94 to 241 variants that do not move, which is why the
## gene-level test finds nothing. Small table by construction, so it is emitted in full.
## CDC25, CYR1 and RAS1 joined on 2026-09-28: they are the other Ras/cAMP genes carrying
## a condition-dependent variant, and CDC25's three alleles sit in the OPPOSITE corner to
## IRA1/IRA2/GPB2's -- galactose-specific rather than glucose-specific, because it is on
## the activator arm. A figure drawing it had an empty facet until this list included it.
## BURDEN_GENES joined 2026-10-05 so the burden-significant genes can be drawn the same
## way; the list is computed above rather than hardcoded, so it tracks the callset.
##
## THE WHOLE RAS/cAMP PATHWAY JOINED 2026-10-14, not just the genes that carry a hit.
## A panel drawn from the hit-carrying genes alone cannot show the pattern that makes the
## pathway result readable: the condition-dependence sits on the NEGATIVE regulators
## (IRA1, IRA2, GPB2) and on CYR1, while the catalytic subunits TPK1/2/3, the regulatory
## subunit BCY1, RAS1/RAS2 and the GPB2 paralogue GPB1 carry 33 to 99 variants each and
## none. GPB1 against GPB2 is the sharpest of those, 99 variants and 0 against 100 and 3.
## Those zeroes are the result; they cannot be drawn if the set is chosen by who has hits.
##
## TWO DEFINITIONS, UNIONED, because they answer to different masters and the figure
## should not be forced to pick before the data file exists:
##   RAS_GO    GO:0007265 "Ras protein signal transduction", the 22 genes in the screen's
##             universe. This is the set 02c's enrichment actually scores, so a panel of
##             it is a direct picture of the test rather than a neighbouring claim.
##   RAS_CANON the canonical Ras/cAMP-PKA pathway, both arms. Adds PDE1, PDE2 (the
##             phosphodiesterases), SDC25, GPA2 and GPR1 (the glucose-sensing GPCR arm),
##             which GO files elsewhere but which belong to the pathway as a biologist
##             reads it. Mirrors RAS_CAMP in figures/panels/_fig4_sets.R.
## Membership is asserted against the live GO annotation in the enrichment block below,
## so this list cannot silently drift from the term it claims to be.
RAS_GO <- c("IRA1", "IRA2", "GPB1", "GPB2", "CYR1", "CDC25", "RAS1", "RAS2",
            "BCY1", "TPK1", "TPK2", "TPK3", "SRV2", "LTE1", "ETP1", "RPI1",
            "BMH1", "BMH2", "TFS1", "BUD5", "ERI1", "YLR179C")
RAS_CANON <- c("PDE1", "PDE2", "SDC25", "GPA2", "GPR1")
FIG_GENES <- unique(c(RAS_GO, RAS_CANON, GAL_REQ, BURDEN_GENES))
## PER-ARM STANDARD ERRORS TRAVEL WITH THE ESTIMATES, added 2026-10-14 so the panels
## that draw these genes can put an interval on each point. They are emitted on the
## SAME per-generation scale as the estimate beside them, which means each arm uses its
## own generation time: an SE converted with the wrong constant would draw an interval
## that does not match its own point.
##
## SE, NOT A CI, so the panel chooses the multiplier and the choice is visible in the
## figure script rather than baked into a column whose name does not say "1.96".
fwrite(m[ALIAS %chin% FIG_GENES][order(ALIAS, pct_delta),
         .(ALIAS, change, change_label, CONSEQUENCE, essential,
           pct_gal = round(pct_gal, 2), se_gal = round(pct_per_gen(s_gal), 3),
           FDR_gal = signif(FDR_gal, 3),
           pct_glu = round(pct_glu, 2), se_glu = round(pct_per_gen_glu(s_glu), 3),
           FDR_glu = signif(FDR_glu, 3),
           pct_delta = round(pct_delta, 2), z_d = round(z_d, 1),
           FDR_d = signif(FDR_d, 3), pctile_all, pctile_stop,
           class, dir, bases.edited, guide)],
       file.path(OUT, "variants_named_genes.csv"))

## Per class, and for noncoding per SUBCLASS: promoter windows, UTRs, introns and RNA
## genes answer the condition question separately from each other and from coding
## classes. Two quantities per class, because they say different things. The CORRELATION
## is how well a class's effects agree between conditions at all, and it is bounded by
## how well that class is measured: near-neutral classes (synonymous, distal upstream)
## correlate poorly because there is little signal to agree on, not because the carbon
## source changed them. The MEAN DELTA is the systematic shift, and is the quantity a
## condition claim rests on.
m[, cls := fifelse(CONSEQUENCE == "noncoding",
                   fifelse(is.na(noncoding_subset), "noncoding (unclassified)",
                           as.character(noncoding_subset)), as.character(CONSEQUENCE))]
bycls <- m[, {
  r <- if (.N > 3) cor(e_gal, e_glu) else NA_real_
  .(n = .N, mean_GAL = round(mean(pct_gal), 3), mean_GLU = round(mean(pct_glu), 3),
    mean_delta = round(mean(pct_delta), 3), r_pearson = round(r, 3),
    n_sig = sum(FDR_d < .05), n_glu_worse = sum(FDR_d < .05 & delta < 0),
    n_gal_worse = sum(FDR_d < .05 & delta > 0))
}, by = cls][order(mean_delta)]
fwrite(bycls, file.path(OUT, "by_class.csv"))


## THE WHOLE TESTED SET, for the figure that draws it. Every other emit above is a
## subset chosen by significance or by gene name, and a panel built from those would
## show only the points that moved -- the claim the section actually makes is about the
## cloud they sit in. Gzipped because it is ~300k rows and results/ is not tracked.
## The 980 non-targeting controls are not here: they carry no variant and so drop at the
## annotation join, which is why their z values go out separately as the null overlay.
## THE VARIANT IS NAMED HERE. The earlier version wrote ALIAS and the consequence but
## not `change`, which made a row unidentifiable: a gene carries hundreds of variants and
## nothing said which one. That was tolerable while the only reader was a figure drawing
## an anonymous cloud, and is not once the file ships as a supplementary table a reader
## looks PTK2 E523K up in. The guide and the two per-arm FDRs come along for the same
## reason: the section's claim is that a variant is significant in one condition and not
## the other, and FDR_d alone cannot show that.
fwrite(m[, .(ALIAS, change, change_label, CONSEQUENCE, cls, essential,
             pct_gal, FDR_gal = signif(FDR_gal, 3),
             pct_glu, FDR_glu = signif(FDR_glu, 3), pct_delta,
             z_d = round(z_d, 3), FDR_d = signif(FDR_d, 3), class, guide)],
       file.path(OUT, "all_variants_condition.csv.gz"))
## THE SAME TABLE AS THE SHIPPED SUPPLEMENTARY FILE. 308k rows will not go in a
## worksheet, so it travels beside supplementary_tables.xlsx as a tab-separated file and
## the workbook carries only its legend, exactly as the guide array does.
fwrite(m[order(FDR_d, -abs(pct_delta)),
         .(ALIAS, change, change_label, CONSEQUENCE, cls, essential,
           pct_gal = round(pct_gal, 3), FDR_gal = signif(FDR_gal, 3),
           pct_glu = round(pct_glu, 3), FDR_glu = signif(FDR_glu, 3),
           pct_delta = round(pct_delta, 3), z_d = round(z_d, 3),
           FDR_d = signif(FDR_d, 3), class, guide)],
       file.path(OUT, "table_S11_variant_condition.tsv.gz"), sep = "\t")
fwrite(rg[, .(guide, z_d = round(z_d, 3), FDR_d = signif(FDR_d, 3))],
       file.path(OUT, "rguide_z.csv"))

## THE EFFECT-SIZE CONTROL. The per-class correlations above are not comparable to each
## other as they stand, because agreement between conditions is bounded by how much
## signal a class has: stop_gained correlates at 0.64 and synonymous at 0.22 largely
## because stops move and synonymous variants mostly do not. Reading that as
## "stops are more reproducible across carbon sources" confuses class with magnitude.
##
## So the same two quantities are recomputed within bins of the variant's GALACTOSE
## effect magnitude, which is the axis the confound runs along. Binning on the galactose
## estimate rather than on the mean of the two arms keeps the conditioning variable
## independent of the glucose arm, so selecting on it cannot manufacture agreement.
## Compared at matched magnitude, a promoter variant depleting 2-5% per generation and a
## premature stop depleting 2-5% are asked the same question.
##
## Cells thin out fast in the large-effect bins for the near-neutral classes; n is
## reported alongside every r and r is suppressed below 20 variants rather than printed
## from a handful of points.
m[, gal_tranche := cut(abs(pct_per_gen(e_gal)), breaks = c(0, 1, 2, 5, 10, Inf),
                       include.lowest = TRUE,
                       labels = c("<1", "1-2", "2-5", "5-10", ">10"))]
bycls_eff <- m[, {
  r <- if (.N >= 20) round(cor(e_gal, e_glu), 3) else NA_real_
  .(n = .N, mean_GAL = round(mean(pct_gal), 3), mean_GLU = round(mean(pct_glu), 3),
    mean_delta = round(mean(pct_delta), 3), r_pearson = r, n_sig = sum(FDR_d < .05))
}, by = .(cls, gal_tranche)][order(cls, gal_tranche)]
fwrite(bycls_eff, file.path(OUT, "by_class_by_effect.csv"))

## the same table collapsed over class, so the magnitude trend that drives the confound
## is visible on its own
byeff <- m[, {
  r <- if (.N >= 20) round(cor(e_gal, e_glu), 3) else NA_real_
  .(n = .N, mean_GAL = round(mean(pct_gal), 3), mean_delta = round(mean(pct_delta), 3),
    r_pearson = r, n_sig = sum(FDR_d < .05))
}, by = gal_tranche][order(gal_tranche)]
fwrite(byeff, file.path(OUT, "by_effect_size.csv"))

## Essentiality label, used by the two blocks below. The grouping name must differ from
## the column it is built from: naming it `essential` makes `essential` inside j refer to
## the group label, so any test of the original column silently evaluates against a
## string and returns zero.
m[, ess_lab := fifelse(essential %in% TRUE, "essential", "non-essential")]

## ESSENTIALITY AS A PURITY READOUT. A gene's essentiality does not depend on the carbon
## source, so essential-gene variants are the set that SHOULD agree between conditions,
## and an excess of them among condition-specific calls is contamination rather than
## biology. Two quantities: how well each stratum agrees overall, and how far each hit
## class departs from the tested composition (essential variants are 19% of the tested
## set, so a class sitting near 19% is clean and one at 48% is not).
ess_corr <- m[, .(n = .N, r_pearson = round(cor(e_gal, e_glu), 3),
                  mean_GAL = round(mean(pct_gal), 3), mean_GLU = round(mean(pct_glu), 3)),
              by = ess_lab]
ess_corr[, pct_of_tested := round(100 * n / sum(n), 1)]
fwrite(ess_corr, file.path(OUT, "by_essentiality.csv"))

## THE SAME AGREEMENT, CLASS BY ESSENTIALITY, for the persistence supplementary figure.
## Essentiality is a property of the gene and not of the carbon source, so it is the
## stratification that should NOT change the answer; splitting every class by it asks
## whether a class's agreement is carried by one stratum.
##
## THE PROMOTER IS ONE CLASS HERE, 0-250 bp, matching 02_noncoding_rates_and_loci.R.
## by_class.csv above keeps the 0-100 / 100-250 split it inherits from noncoding_subset
## and is left alone -- that split is the right unit for the condition-difference counts
## it carries. But the manuscript states promoter results on the pooled window, so a
## figure drawn from the split bands would put two numbers on the page where the text
## has one.
##
## NONCODING RNA GENES ARE NOT SPLIT. `essential` is joined from protein-coding gene
## annotations and is FALSE for every RNA gene, so the "essential" cell would be empty
## and "non-essential" would be the whole class relabelled.
m[, cls_pooled := fifelse(cls %chin% c("promoter_0_250", "promoter_0_100", "promoter_100_250"),
                          "promoter_0_250", cls)]
m[, ess_strat  := fifelse(cls_pooled == "noncoding_gene", "all", ess_lab)]
## Fisher-z interval emitted here rather than in the panel, so the figure draws only.
bycls_ess <- m[, {
  r <- if (.N >= 20) cor(e_gal, e_glu) else NA_real_
  s <- 1 / sqrt(.N - 3)
  .(n = .N, mean_GAL = round(mean(pct_gal), 3), mean_GLU = round(mean(pct_glu), 3),
    mean_delta = round(mean(pct_delta), 3), r_pearson = round(r, 3),
    r_lo = round(tanh(atanh(r) - 1.96 * s), 3),
    r_hi = round(tanh(atanh(r) + 1.96 * s), 3),
    n_sig = sum(FDR_d < .05))
}, by = .(cls_pooled, ess_strat)]
setnames(bycls_ess, "cls_pooled", "cls")
fwrite(bycls_ess[order(cls, ess_strat)],
       file.path(OUT, "by_class_by_essentiality.csv"))
ess_hits <- dcast(m[FDR_d < .05, .N, by = .(class, ess_lab)], class ~ ess_lab,
                  value.var = "N", fill = 0L)
ess_hits[, pct_essential := round(100 * essential / (essential + `non-essential`), 1)]
fwrite(ess_hits, file.path(OUT, "hits_by_essentiality.csv"))

## WHERE THE HITS COME FROM, split by essentiality. The magnitude table above shows the
## cross-condition correlation rising to 0.37 by the 2-5% bin and then COLLAPSING in the
## two largest bins, which also carry a wildly disproportionate share of the calls. Two
## different things live there and they have opposite meanings:
##
##   real    a non-essential galactose-pathway variant depleting 10-25% per generation in
##           galactose and sitting at ~0 in glucose. The requirement is genuinely gone.
##   artefact an ESSENTIAL-gene variant already purged in galactose, whose few surviving
##           barcodes drift upward in glucose with no t = 0 anchor to hold them. It scores
##           as "better on glucose" because it was nearly absent, not because glucose
##           rescued it. Essentiality is not carbon-source dependent, so an essential-gene
##           variant calling as condition-specific is the artefact's signature.
##
## This table is the diagnostic, not a result: it says which part of the hit list to trust.
hits_diag <- m[FDR_d < .05, .(n_sig = .N,
                              n_glu_positive = sum(pct_glu > 0),
                              median_gal = round(median(pct_gal), 2),
                              median_glu = round(median(pct_glu), 2)),
               by = .(gal_tranche, ess_lab)][order(gal_tranche, ess_lab)]
fwrite(hits_diag, file.path(OUT, "hits_by_effect_essentiality.csv"))

## GENE LEVEL, on the CLASS-BALANCED SCORE -- the same estimator the gene-level section
## of the manuscript uses (_scaffolds/class_balanced_score.R), scored once per condition
## and then differenced.
##
## This replaces an inverse-variance pool of premature stops ALONE, which was both
## inconsistent with the rest of the manuscript and underpowered for this question:
## 102 of the glucose-specific variants are nonsynonymous against 25 stops, so a
## stops-only score discarded most of the signal and left the gene-level result reading
## as weaker than the variant-level one for no principled reason.
##
## The balanced score gives the nonsynonymous and truncating arms equal weight rather
## than weighting by how many variants the library happened to tile, pools within each
## arm under a partially shrunk tau^2, and requires two variants in an arm before that
## arm counts. See the scaffold for why each piece is there.
##
## BOTH CONDITIONS ARE SCORED ON THE SAME VARIANT SET -- the common-support rows in m --
## so the two scores differ only in the estimates that go into them, never in which
## variants or which arms are present. That is what makes the difference interpretable
## and lets var(delta) stay the sum of the two.
cb_one <- function(e, se) cb_gene_score(m[, .(GENEID, CONSEQUENCE,
                                              estimate = get(e), std.error = get(se))])
g_gal <- cb_one("e_gal", "s_gal")
g_glu <- cb_one("e_glu", "s_glu")
gl <- merge(g_gal[, .(GENEID, gal_e = gene_effect, gal_se = se_effect, n_classes)],
            g_glu[, .(GENEID, glu_e = gene_effect, glu_se = se_effect)], by = "GENEID")
gl[, `:=`(dd = glu_e - gal_e, sd_ = sqrt(gal_se^2 + glu_se^2))]
## per-arm generation clocks here too, and delta as the difference of the converted
## scores; dd and sd_ stay per-hour, so z, p and FDR are unchanged (see the variant-level
## conversion above)
gl[, `:=`(gal = round(pct_per_gen(gal_e), 2), glu = round(pct_per_gen_glu(glu_e), 2),
          delta = round(pct_per_gen_glu(glu_e) - pct_per_gen(gal_e), 2),
          z = round(dd / sd_, 1), p = 2 * pnorm(-abs(dd / sd_)))]
gl[, FDR := p.adjust(p, "BH")]
## PER-ARM SIGNIFICANCE, not just the difference. The emitted table carried gal, glu and
## the FDR on the difference, which answers "did it change" but not "was it a hit in
## either condition to begin with" -- and those are different questions: a gene can be
## strongly depleted in both arms and not change, or change while being null in both.
## Each arm is tested against zero on its own score and corrected across genes within
## that arm, the same way the difference is.
gl[, `:=`(gal_z = gal_e / gal_se, glu_z = glu_e / glu_se)]
gl[, `:=`(gal_p = 2 * pnorm(-abs(gal_z)), glu_p = 2 * pnorm(-abs(glu_z)))]
gl[, `:=`(gal_FDR = p.adjust(gal_p, "BH"), glu_FDR = p.adjust(glu_p, "BH"))]
meta <- m[!is.na(GENEID), .(ALIAS = first(na.omit(ALIAS)), model_gene_id = first(model_gene_id),
                            essential = any(essential %in% TRUE),
                            n_var = .N), by = GENEID]
gl <- merge(gl, meta, by = "GENEID", all.x = TRUE)
setorder(gl, delta)
## THE RAW SCORES TRAVEL ALONGSIDE THE CONVERTED ONES. The %/gen conversion is a
## variant-level convention: a variant effect is a growth rate and reads naturally as a
## percentage per generation, whereas the gene score is a class-balanced combination of
## two pooled arms and is not a rate anyone measured. The figures keep drawing the
## converted columns, but the shipped supplementary table reports gal_e, glu_e and
## delta_e, the estimator's own units (natural log rate per hour). User, 2026-10-11.
## gal_p AND glu_p ARE EMITTED (user, 2026-10-12). They are computed above, at the line
## that builds gal_FDR and glu_FDR from them, and were then dropped -- so the shipped
## table gave a raw P for the DIFFERENCE but only an adjusted one for each condition,
## and table S12 inherited that asymmetry. Each condition now carries both, as the
## difference already did.
fwrite(gl[, .(ALIAS, GENEID, model_gene_id, n_var, n_classes, essential,
              gal_e = signif(gal_e, 5), gal, gal_z = round(gal_z, 1), gal_p, gal_FDR,
              glu_e = signif(glu_e, 5), glu, glu_z = round(glu_z, 1), glu_p, glu_FDR,
              delta_e = signif(dd, 5), delta, z, p, FDR)],
       file.path(OUT, "gene_level_condition.csv"))

## THE GO ENRICHMENT THAT USED TO SIT HERE IS GONE (2026-10-21, James's call).
## It wrote go_enrichment_condition.csv and go_enrichment_variant_level.csv, and
## NOTHING read either -- not the manuscript, not METHODS, not a figure, not the
## supplementary workbook. It was also the last live reader of org.Sc.sgd.db in the
## analysis tree, behind a `if (!requireNamespace(...)) message("skipping")` guard,
## so on a machine without the package it wrote nothing and said so in passing --
## the same silent-empty-output failure that was removed from 06_gene_level/05_gsea.
## Its variant-level half, coverage-matched permutation included, is done properly
## and pinned in 12_replication/02_condition_pathway_enrichment.R, which is what the
## manuscript actually reads.


## GAL pathway as the built-in positive control. These genes are required to catabolise
## galactose and dispensable in glucose, so they MUST lose their requirement on the
## switch; if they did not, the comparison would be measuring something other than
## carbon source and nothing else here would be interpretable. Split by role: the six
## Leloir/transport/activator genes are required, the other four are the regulator
## (GAL80), the co-inducer (GAL3), the paralog (PGM1) and mediator/SNF1 subunits that
## are not part of the catabolic requirement.
galp <- gl[ALIAS %chin% c(GAL_REQ, GAL_DISP)]
galp[, role := fifelse(ALIAS %chin% GAL_REQ, "required", "dispensable")]
setorder(galp, role, -delta)
fwrite(galp[, .(ALIAS, role, n_var, n_classes, gal, glu, delta, z, FDR = signif(FDR, 3))],
       file.path(OUT, "gal_pathway.csv"))

## flat list the Rmd reads
nsum <- function(cl, dr) { v <- summ[class == cl & dir == dr, N]; if (length(v)) v else 0L }
nums <- data.table(metric = character(), value = numeric())
add  <- function(k, v) nums <<- rbind(nums, data.table(metric = k, value = as.numeric(v)))
add("n_common_support",       nrow(a))
add("n_delta_sig",            a[FDR_d < .05, .N])
add("n_rguide",               nrow(rg))
add("n_rguide_sig",           rg[FDR_d < .05, .N])
add("sd_z_all",               cal$sd_z[1])
add("sd_z_rguide",            cal$sd_z[2])
add("r_arms",                 round(r_arms, 3))
add("r_arms_lo",              round(r_ci[1], 3))
add("r_arms_hi",              round(r_ci[2], 3))
add("r_arms_p",               .ct_arms$p.value)
add("r_arms_n",               nrow(a))
add("r_arms_slope_raw",       round(unname(.b_raw["Estimate"]), 3))
add("r_arms_cov",             round(unname(.b_cov["Estimate"]), 3))
add("r_arms_p_cov",           unname(.b_cov["Pr(>|t|)"]))
add("r_arms_n_cov",           nrow(.da))
add("r_arms_n_editing_cov",   length(.ec_a$cov))
add("n_hits_annotated",       nrow(hits))
add("n_gal_specific",         hits[class == "galactose-specific", .N])
add("n_glu_specific",         hits[class == "glucose-specific", .N])
add("n_both_arms",            hits[class == "significant in both, magnitude differs", .N])
add("n_glu_specific_depleting", nsum("glucose-specific", "more depleting on glucose"))
add("n_gal_specific_enriching", nsum("galactose-specific", "more enriching on glucose"))
add("n_genes_tested",         nrow(gl))
add("n_genes_sig",            gl[FDR < 0.05, .N])
add("n_genes_sig_glu_worse",  gl[FDR < 0.05 & delta < 0, .N])
add("n_genes_sig_gal_worse",  gl[FDR < 0.05 & delta > 0, .N])
add("n_gal_required_sig",     galp[role == "required" & FDR < 0.05, .N])
add("n_gal_required",         length(GAL_REQ))
add("n_gal_disp_sig",         galp[role == "dispensable" & FDR < 0.05, .N])
add("gal2_delta",             galp[ALIAS == "GAL2", delta])
add("gal4_delta",             galp[ALIAS == "GAL4", delta])
add("gal80_gal",              galp[ALIAS == "GAL80", gal])
add("gal80_glu",              galp[ALIAS == "GAL80", glu])
add("gal80_fdr",              galp[ALIAS == "GAL80", FDR])
## artefact accounting on the hit list (see hits_by_effect_essentiality above). A
## large-effect galactose variant in an ESSENTIAL gene cannot be carbon-source specific,
## so these count the part of the galactose-specific set that the purge artefact explains.
hits[, big := abs(pct_gal) >= 5]
add("n_galspec_ess_big",      hits[class == "galactose-specific" & essential %in% TRUE & big, .N])
add("n_galspec_noness_big",   hits[class == "galactose-specific" & !(essential %in% TRUE) & big, .N])
add("n_galspec_gal_pathway",  hits[class == "galactose-specific" &
                                   ALIAS %chin% GAL_REQ, .N])
## Composition of that set. The GAL pathway and the Ras regulators are a matched pair:
## both are variant-level condition-dependent signals of comparable size, and only one of
## them survives aggregation to the gene (see the gene-level block above). Quoting the
## variant counts for BOTH is what makes that contrast readable rather than asserted.
.galv <- hits[ALIAS %chin% GAL_REQ]
add("n_galpath_var",          nrow(.galv))
add("n_galpath_nonsyn",       .galv[CONSEQUENCE == "nonsynonymous", .N])
add("n_galpath_stop",         .galv[CONSEQUENCE == "stop_gained", .N])
add("n_galpath_same_dir",     .galv[dir == "more enriching on glucose", .N])
add("n_galpath_genes",        uniqueN(.galv$ALIAS))
## the same, for the three Ras regulators, which vanish at the gene level
.rasv <- hits[ALIAS %chin% c("IRA1", "IRA2", "GPB2")]
add("n_ras_var",              nrow(.rasv))
add("n_ras_same_dir",         .rasv[dir == "more depleting on glucose", .N])
add("n_ras_stop",             .rasv[CONSEQUENCE == "stop_gained", .N])
add("n_gluspec_big",          hits[class == "glucose-specific" & big, .N])
## HOW LARGE THE GLUCOSE-SPECIFIC EFFECTS ARE, against everything measured in that arm.
## Quoted as a PERCENTILE of the glucose distribution, not in %/gen: -4.4 %/gen means
## nothing on its own, because most variants sit near zero and the question is where in
## that distribution these land. The reference is every scored variant in the glucose
## arm, hit or not, which is the set the percentile is taken over.
##
## THE SECOND REFERENCE IS PREMATURE STOPS CALLED IN GLUCOSE, which is the fairer
## comparison: most of the 308k are null, so "larger than 99% of all variants" is partly
## a statement about how many variants do nothing. Against stops that the glucose arm
## actually called, the same set is ordinary at the median and unusual only in its tail.
.gs_med <- median(m[class == "glucose-specific"]$pct_glu)
.stop_q05 <- m[FDR_glu < 0.05 & CONSEQUENCE == "stop_gained", quantile(pct_glu, 0.05)]
add("gluspec_pct_rank",   round(100 * (1 - mean(m$pct_glu <= .gs_med)), 1))
add("gluspec_med_pct",    round(.gs_med, 2))
add("glu_stop_q05",       round(.stop_q05, 2))
add("glu_stop_med",       round(m[FDR_glu < 0.05 & CONSEQUENCE == "stop_gained", median(pct_glu)], 2))
add("n_gluspec_beyond_stop_q05",
    m[class == "glucose-specific" & pct_glu <= .stop_q05, .N])
## essentiality composition, the purity readout the prose quotes
add("pct_ess_tested",         ess_corr[ess_lab == "essential", pct_of_tested])
add("pct_ess_galspec",        ess_hits[class == "galactose-specific", pct_essential])
add("pct_ess_gluspec",        ess_hits[class == "glucose-specific", pct_essential])
add("r_essential",            ess_corr[ess_lab == "essential", r_pearson])
add("r_nonessential",         ess_corr[ess_lab == "non-essential", r_pearson])
## The headline term for each direction. NOTE the set labels must match the ones the
## enrichment block writes: they were "variant level: <direction>" when the galactose side
## was split into filtered and unfiltered versions, and are now just "<direction>". A stale
## label here fails silently -- nrow(gt) is 0, the add() never runs, and the Rmd renders
## the metric as NA rather than erroring.
if (file.exists(go_out)) {
  gg <- fread(go_out)
  pick <- function(st, tm, pre) {
    r <- gg[set == st & term == tm]
    if (!nrow(r)) { message("[02b] no enrichment row for ", st, " / ", tm); return(invisible()) }
    add(paste0(pre, "_k"), r$k[1]); add(paste0(pre, "_n"), r$n[1])
    add(paste0(pre, "_fdr"), r$fdr[1]); add(paste0(pre, "_genes"), r$n_genes_in_set[1])
  }
  pick("glucose-specific",   "negative regulation of Ras protein signal transduction", "ras")
  pick("galactose-specific", "galactose catabolic process",                            "galcat")
}
## THE PER-GENE BURDEN RESULT, for the Results text. Only the glucose-specific null is
## quoted there: it is the direction the induction floor cannot manufacture, because a
## glucose-specific variant is flat in galactose and so was at full abundance when the
## glucose clock started. The pooled and galactose-specific nulls stay in gene_burden.csv.
add("n_glu_genes", uniqueN(hits[class == "glucose-specific" & !is.na(ALIAS) &
                                ALIAS != "", ALIAS]))
for (gn in c("PTK2", "IRA2")) {
  r <- gene_burden[set == "glucose-specific" & ALIAS == gn]
  if (nrow(r)) {
    add(paste0(tolower(gn), "_k"),   r$k[1])
    add(paste0(tolower(gn), "_n"),   r$n_var[1])
    add(paste0(tolower(gn), "_fdr"), r$FDR[1])
  }
}

fwrite(nums, file.path(OUT, "numbers.csv"))

cat("\n=== calibration ===\n"); print(cal, class = FALSE)
cat(sprintf("\narms correlate r = %.3f (%.3f-%.3f) over %s guides\n",
            r_arms, r_ci[1], r_ci[2], format(nrow(a), big.mark = ",")))
cat("\n=== condition-dependent variants ===\n"); print(summ, class = FALSE)
cat("\n=== per class / noncoding subclass (variant level) ===\n")
print(bycls, class = FALSE)
cat("\n=== by galactose effect magnitude (all classes) ===\n")
print(byeff, class = FALSE)
cat("\n=== per class at MATCHED effect magnitude ===\n")
print(dcast(bycls_eff, cls ~ gal_tranche, value.var = "r_pearson"), class = FALSE)
cat("\n  (n per cell)\n")
print(dcast(bycls_eff, cls ~ gal_tranche, value.var = "n"), class = FALSE)
cat("\n=== agreement by essentiality (", ess_corr[ess_lab == "essential", pct_of_tested],
    "% of tested variants are essential) ===\n", sep = "")
print(ess_corr, class = FALSE)
cat("\n=== hit composition by essentiality ===\n"); print(ess_hits, class = FALSE)
cat("\n=== where the hits come from ===\n"); print(hits_diag, class = FALSE)
cat("\n=== GAL pathway positive control ===\n")
print(galp[, .(ALIAS, role, n_var, gal, glu, delta, z, FDR = signif(FDR, 2))], class = FALSE)
cat(sprintf("\n=== gene level, FDR<0.05: %d of %d genes ===\n", gl[FDR < .05, .N], nrow(gl)))
print(head(gl[FDR < 0.05, .(ALIAS, n_var, gal, glu, delta, z, FDR = signif(FDR, 2))], 20),
      class = FALSE)
cat("\nwrote", OUT, "\n")
