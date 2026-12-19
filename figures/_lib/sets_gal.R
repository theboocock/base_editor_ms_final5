## Gene sets and colours shared by Figure 4's panels, so the same set cannot be drawn
## with two different memberships or two different colours across the figure.
##
## The Ras/cAMP set is the CANONICAL pathway, both arms, fixed before looking at any
## result -- the same 18 genes 02b's enrichment test uses. Restricting it to the genes
## that carry hits would make every statement about it circular.
RAS_CAMP <- c("IRA1", "IRA2", "GPB1", "GPB2", "PDE1", "PDE2", "BCY1",
              "CDC25", "SDC25", "RAS1", "RAS2", "CYR1", "TPK1", "TPK2", "TPK3",
              "GPA2", "GPR1", "SRV2")
## The Ras/cAMP genes that actually carry a condition-dependent variant: 6 of the 18.
## Panels B and D use this rather than the whole pathway. Selecting on variant-level hits
## is not circular for the claim those panels make, which is about the GENE level -- the
## point is that even the genes with movers have no gene-level effect (every FDR >= 0.31).
## Ordered repressor arm first, then activator, which is how they split by corner.
## CYR1 and RAS1 are excluded: one condition-dependent variant each, against 2 to 4 for
## the others. A single allele is an anecdote, and a main figure showing examples should
## show the ones with more than one.
RAS_FOCAL <- c("IRA1", "IRA2", "GPB2", "CDC25")
## the subset panel B draws one scatter each for: the three negative regulators the
## Results name, plus CDC25, which carries the activator arm's alleles in the opposite
## corner and is the reason B cannot be labelled "glucose-specific"
RAS_PANEL <- c("IRA1", "IRA2", "GPB2", "CDC25")
## The glucose-specific genes, from the burden test rather than from a pathway. 02b asks
## per gene whether it carries more glucose-specific variants than the number of variants
## tested in it predicts (binomial against the glucose-specific rate, BH across genes),
## which is the one selection rule here that is not circular: it is stated before the
## genes are looked at and it prices in tiling, so a gene cannot qualify by being long.
##   PTK2   5 of 109 variants, expected 0.058, FDR 3.1e-05
##   IRA2   4 of 252,          expected 0.135, FDR 0.038
## Two genes, not three. GPB2 is the next one (3 of 100, FDR 0.0503) and is left out: it
## does not clear the threshold, and its alleles do not hold up on their own either --
## two of its seven premature stops move and five do not, with R246* (-8.6 %/gen)
## contradicted by Q247* (-0.2) one codon away. A third facet would make the row sit
## better in the figure, which is not a reason to draw a gene.
##
## Why this direction and not the galactose one. The glucose arm's t = 0 is the carbon
## switch, so a variant already depleted during the 48 h induction has little abundance
## left to lose and its glucose estimate regresses toward zero -- which reads as
## galactose-specific. Glucose-specific calls are flat in galactose, so they were at full
## abundance when the clock started and that floor cannot produce them. The essentiality
## split says the same: galactose-specific hit genes are 48.4% essential against 19% of
## genes tested, glucose-specific are 15.2%, i.e. at background.
## No galactose facet. GAL7 and GAL4 were drawn here as a contrast and are dropped: they
## reach -26 %/gen in galactose while PTK2 and IRA2 sit within a few points of zero, and
## sharing one pair of axes across both -- which the identity line requires -- squeezed
## the glucose-specific clouds into a thin strip and left most of every facet empty. A
## signed-square-root scale fixes the squeeze and costs readable tick spacing. The
## galactose side is already carried by panels A, C and D, so B is the glucose-specific
## genes alone and its axes can fit them.
## EXPANDED 2026-10-14 (user) from PTK2 + IRA2 to the Ras/cAMP genes the Results name,
## with PTK2 last. The section now leads with the pathway enrichment rather than with
## two genes, so a two-facet panel showed less than the text claimed: IRA1, GPB2 and
## CYR1 carry the rest of the Ras signal and were invisible.
##
## Ordered as the text names them: the three negative regulators of the pathway, then
## the adenylate cyclase, then PTK2, which is a separate argument (the proton pump, via
## its own burden test) and sits at the end rather than among the Ras facets.
##
## Selecting on hits is not circular here, for the same reason it was not before: the
## panel's claim is about the variants, and every variant in each gene is drawn, movers
## and non-movers alike. The membership of the Ras pathway itself is GO:0007265's and
## is not chosen from this screen; the enrichment that the text quotes is tested on all
## 22 of its genes, of which these four are the ones carrying variants to show.
## The Ras genes that carry a glucose-specific variant: the ochre set, and the first four
## facets of panel B. Membership of the pathway itself is GO:0007265's, not this screen's.
## The three negative regulators, not all four Ras genes with hits (2026-10-14). The
## Results lead with GO:0051058, negative regulation of small GTPase mediated signal
## transduction, whose hit set is exactly these three. CYR1 is dropped: it is the
## adenylate cyclase, a POSITIVE effector that Ras activates, so a variant in it is
## expected to lower pathway activity rather than raise it. Keeping it in the ochre set
## meant the panel showed four genes under a claim that holds for three.
RAS_HITS <- c("IRA1", "IRA2", "GPB2")
## PTK2 is out of panel B (user, 2026-10-14). B is now the Ras result alone, three
## facets, one per negative regulator, matching the term the Results lead with. PTK2
## keeps its own colour in panel A, where it is marked among every scored variant, so
## the reader can still see where its alleles land; it simply has no facet of its own.
GLU_PANEL <- RAS_HITS
## The same pair, named separately because A, C and D mark gene sets against a background
## of every gene while B gives each one a facet. They are identical today; the two names
## keep a change to one panel from silently changing the others.
GLU_FOCAL <- c("PTK2", "IRA2")

## Galactose utilisation, split on redundancy. The split is PRIOR -- it comes from
## pathway biology, not from the screen -- which is what makes it worth drawing: it
## predicts before the fact which genes should move. Genes with no functional backup, plus
## PGM2 (PGM1 exists but carries little of the activity), should carry gene-level effects
## in galactose; the paralogue-covered ones and the repressor should not.
##   no backup          GAL7 GAL10 GAL1 GAL2 GAL4
##   major isoform      PGM2
##   paralogue-covered  GAL3 (of GAL1), PGM1 (of PGM2), GAL83 (of SIP1/SIP2)
##   dispensable        GAL80 (repressor, not needed once induced)
## Source: analysis/07_humanization_design/04_gal_pathway.R, which tests the same split
## against the class-balanced gene score. The two must not drift apart.
## Ordered along the pathway, not by gene name (2026-10-14). The facets read left to
## right as galactose enters the cell and reaches glycolysis: GAL2 imports it, GAL1
## phosphorylates it, GAL7 and GAL10 run the Leloir transfer and epimerisation, PGM2
## hands glucose-1-phosphate to glycolysis. GAL4 is last because it is the regulator and
## not a step: it switches the other five on. The previous order was GAL1 GAL2 GAL4 GAL7
## GAL10 PGM2, which is the gene names sorted and reads as nothing.
##
## Order only, membership unchanged, so the "must not drift apart" note above still
## holds: every other consumer tests membership with %chin% or intersect(), neither of
## which depends on this order.
GAL_NONRED <- c("GAL2", "GAL1", "GAL7", "GAL10", "PGM2", "GAL4")
## GAL83 dropped 2026-10-05: it is a SNF1 beta-subunit, not galactose metabolism, and
## panel C now draws this set, where "galactose utilisation, dispensable" has to mean
## genes of the pathway itself or the contrast with the required six says nothing.
GAL_RED    <- c("GAL3", "PGM1", "GAL80")
GAL_SET    <- c(GAL_NONRED, GAL_RED)

## Colour means one thing in this figure: which named gene set a point belongs to.
## Purple is galactose utilization and red is Ras/cAMP in A, C and D alike. Redundancy is
## therefore NOT a second colour -- it is fill vs no fill within the purple, so a hollow
## purple ring is still, unambiguously, a galactose gene.
##
## The condition CLASS is deliberately not a colour. Galactose-specific is the region
## above the diagonal and glucose-specific is the region below it, so colouring the
## classes restates the axes -- and doing it in purple and red, the only two sensible
## choices, would have made one hue mean both "this class" and "this gene set".
## Ras/cAMP is OCHRE. Nearly every hue in this manuscript already means something:
## _setup.R's DIR_COL has depleted #CA0020 (red) and enriched #2166AC (blue), ESS_COL
## and CLASS_COL take orange #FC8D62 (essential / nonsynonymous), teal-green #66C2A5
## (non-essential / premature stops) and pink #E78AC3 (synonymous), Figure 1's HDR
## tranches take a blue ramp, and Figure 8 takes red #D7191C for BSP1 M299I. Ochre is
## unused, separates cleanly from the purple that means galactose utilization, and is
## far enough from #FC8D62 at point size not to read as "essential".
## The second set is now PTK2 and IRA2, NOT Ras/cAMP. Same colour slot, new membership:
## the Results make no pathway claim, and the genes that survive the
## per-gene burden test are the ones the figure should mark. Ochre still separates
## cleanly from the galactose purple and from every hue _setup.R has already spent.
## Three sets since 2026-10-14 (user: "PTK2 needs to be colored differently"). The
## section makes two separate glucose-side claims and panel B now draws both in one row
## of facets: four Ras signalling genes, which rest on the pathway enrichment, and PTK2,
## which rests on its own per-gene burden test and is not a Ras gene. One colour across
## all five said they were one result.
##
## GREEN IS #66A61E, from Dark2, the same palette the purple and the ochre come from.
## Every other hue in the manuscript is spent: DIR_COL has #CA0020 and #2166AC, ESS_COL
## and CLASS_COL take #FC8D62, #66C2A5 and #E78AC3, Figure 1 has a blue ramp and Figure 8
## #D7191C. #66A61E is a saturated green that separates from the pale teal #66C2A5 at
## point size and from both of the other two sets here.
##
## The key names are the sets, not the genes, now that the ochre set is a pathway rather
## than two genes picked by a burden test. PTK2 keeps a gene name because it IS one gene.
## Back to two sets (user, 2026-10-14). PTK2 briefly had its own green, added when it
## had a facet in panel B. It no longer does, so the green marked a gene the figure said
## nothing else about: a third key in the caption, a third hue in the cloud, and no panel
## to look at. PTK2 is now a text-only result, carried by its burden test.
SET_COL <- c(`galactose utilization` = "#7570B3",
             `Ras signalling`        = "#E6AB02")


## Condition class as colour (user, 2026-10-14). Panel A marked GENE SETS until now, on
## the reasoning that class is already encoded by which side of the diagonal a point
## falls on, so colouring it would restate the axes. That held while the sets were large.
## It stopped holding when the ochre set shrank to the three Ras regulators: nine dots
## against the galactose set's fifty-one made the glucose side look like the smaller
## result, when it is 165 variants against 192.
##
## Same two hues, new meaning, and the meaning is now the same in both panels: every
## coloured point in B is glucose-specific, so ochre carries one definition across the
## figure instead of two.
COND_COL <- c(`galactose-specific` = "#7570B3", `glucose-specific` = "#E6AB02")

DIFF_COL <- "#2f3a37"    # differs between conditions, FDR_d < 0.05
BULK_COL <- "grey85"     # no condition difference; never given a legend key

## The ochre key is labelled with the gene names, not "glucose-specific". That phrase
## already names a VARIANT CLASS -- 165 variants over 145 genes, which on panel A is the
## region below the diagonal -- so using it as the key for a two-gene set made the legend
## and the axes say different things with one phrase. Purple keeps a category name
## because "galactose utilization" is a pathway, not a condition class.
