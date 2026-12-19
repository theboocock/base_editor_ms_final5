## scR1 constants, palette and variant naming -- shared definitions, not a panel.
##
## These lived at the top of fig2D_scr1_map.R, so six files that only wanted
## scr1_variant_names() or the colours had to source a 279-line panel to get them,
## and figS_scr1_conservation.R said as much in its own comment. Split out so the
## definitions can be sourced without the drawing.

## Figure 3C — scR1 (SRP RNA): every measured variant on the published domain model.
##
## The localisation panel. 25 variants were measured across the 522 nt transcript and 5
## deplete; they are not scattered. Four are in the S-domain and three of those inside
## domain IV, the Srp54p-binding loop, and the largest effect in the entire noncoding
## screen (22.2 %/gen) edits two of the four nucleotides the structural literature names
## as conserved in that loop.
##
## ONE ggplot, not a patchwork of stacked tracks. The domain schematic is drawn in a
## reserved band above the data with clip = "off", so the panel takes one tag letter and
## one x axis. Stacking it as a separate plot would give the schematic its own tag in the
## composed figure and its own axis to align.
##
## NO phyloP TRACK. The source script draws one; here it is the foil rather than
## evidence, and it does its work in 2D. phyloP gives its ceiling value of 20 to both
## nt 341-342 (22.2 %/gen) and nt 235 (0.59 %/gen, n.s.), so as a track it would say the
## two positions are equally constrained.
##
## Reads:  results/08_noncoding/05_scr1_structure_domains/{scr1_variants_annotated.csv,
##         domain_map.csv}  (written by analysis/08_noncoding/05_scr1_structure_domains.R)
## Returns: a ggplot. Writes nothing.

SCR1_LEN   <- 522L
SCR1_CHR   <- "chrV"
SCR1_START <- 441987L                # chrV:441,987-442,508, plus strand (YNCE0024W is W)
SRP54_SITE <- c(324L, 370L)          # domain IV, van Nues & Brown (2004)
## The two PARTS of the rod, van Nues & Brown (2004). The Alu-domain is in TWO ARMS, one
## either side of the S-domain -- collapsing the subdomain table by `part` with min/max
## merges them into a single 20-516 span that swallows the S-domain entirely, which is
## what the first simplified diagram did.
SCR1_PARTS <- data.table::data.table(
  part  = c("Alu", "S", "Alu"),
  start = c(1L, 228L, 395L),
  end   = c(227L, 394L, 522L))
## the two variants rebuilt as arrayed strains, scored in 2E; keyed by their edited
## positions because that is what both tables carry (see 12_replication/04_scr1_validation.R)
SCR1_STRAIN <- c(`341,342` = "SCR_1", `324,326,327` = "SCR_2")

## Name the variant, not the tube. SCR_1 and SCR_2 are our strain codes and mean nothing
## to a reader; every other variant in the paper is named by what it changes, and these
## should be too. One definition, shared by C and E, so the two panels cannot name the
## same variant differently -- the same reason fmt_variant() exists in _setup.R.
##
## scR1 is on the plus strand (YNCE0024W is a W gene), so transcript position t is
## genomic SCR1_START + t - 1 and the transcript base IS the reference base. A CBE edits
## a cytosine on whichever strand carries it, so a transcript C reads C>T and a
## transcript G reads G>A.
scr1_variant_names <- function() {
  b <- fread(file.path(ms_results("08_noncoding", "06_srpdb_global_alignment"),
                       "srpdb_per_base.csv"))[, .(tpos, base = chartr("U", "T", base))]
  rbindlist(lapply(names(SCR1_STRAIN), function(k) {
    t   <- sort(as.integer(strsplit(k, ",")[[1]]))
    ## chr:pos_REF/ALT, the notation used for every other variant in the paper. ONE
    ## multinucleotide variant spanning the first to the last edited base, with any
    ## unedited base inside the span carried identically into both alleles -- a guide
    ## installs a single haplotype, not a list of independent SNVs, so splitting it into
    ## entries at each edited position would name something that was never made.
    span <- min(t):max(t)
    sref <- b[match(span, tpos), base]
    salt <- sref
    ed   <- span %in% t
    salt[ed] <- fifelse(sref[ed] == "C", "T", "A")
    ## span / ref / alt / edited come back as list columns so the alignment panel can
    ## draw the allele base by base without recomputing this
    data.table(edit_idx_1based = k, strain = SCR1_STRAIN[[k]],
               ## No gene prefix: C, D and E are entirely about scR1, so naming it in
               ## every label is noise. Panel C, where this variant sits among other
               ## loci, adds the gene itself.
               ## Substitutions at transcript positions, which is how the Results name
               ## these ("G341A and G342A", "C324T, C326T, and C327T") and how the
               ## conservation is quoted ("G341 was invariant"). The genomic form was
               ## chr:pos_REF/ALT, and since SCR1_START is 441,987 the same base is
               ## 442,327 there and 341 here -- two numbers for one site, on panels whose
               ## axes are in transcript and domain coordinates. A reader had no way to
               ## see that chrV:442327_GG/AA is the G341A/G342A of the text. The genomic
               ## anchor is given once in the legend instead.
               name = paste(sprintf("%s%d%s", sref[ed], t, salt[ed]), collapse = "/"),
               name_genomic = sprintf("%s:%d_%s/%s", SCR1_CHR, SCR1_START + min(t) - 1L,
                              paste(sref, collapse = ""), paste(salt, collapse = "")),
               locus = sprintf("scR1 nt %s", paste(t, collapse = ",")),
               span = list(span), ref = list(sref), alt = list(salt),
               edited = list(ed))
  }))
}

## Palette for the scR1 BLOCK (C, D, E), chosen so that no hue in Figure 2 carries two
## meanings. 2A and 2B spend the Set2 ramp on variant classes -- #66C2A5 premature stops,
## #FC8D62 nonsynonymous, #8DA0CB noncoding, #E78AC3 synonymous -- so the domain fills
## cannot use them, and Figure 1's depleted orange #D95F02 is close enough to 2A's
## nonsynonymous to read as it at panel size.
##
## Structure is CONTEXT and takes neutral greys; the measurement takes the one saturated
## colour in the block, so the eye goes to the data and not to the schematic.
SCR1_HIT  <- "#B2182B"                                   # FDR < 0.05, C/D/E

## One colour per rebuilt variant, used in B, C and E so the same variant can be followed
## across the three panels. Keyed on the strain code rather than on the generated name,
## so renaming the variants cannot silently unmap the palette. Neither hue collides with
## 2A/2B's Set2 classes, Figure 1's Dark2 direction colours, or the HDR tranche blues.
## SCR_2 WAS #542788 AND HAD TO CHANGE. Its lightness was L* 27.1 -- identical, to one
## decimal place, to the grey25 the other significant variants take -- and at 1.4 pt
## lightness is what separates two marks; hue barely registers at that size. The two were
## indistinguishable on the map however different the hex codes looked in a palette
## swatch. #8156A7 is the same violet family at L* 44.4, a 17-point gap from grey25, and
## still clear of CLASS_COL's noncoding #8DA0CB at L* 65.8.
## Check lightness, not hue, when adding a colour to this figure.
SCR1_VAR_COL <- c(SCR_1 = "#B2182B", SCR_2 = "#8156A7")
SCR1_NULL <- "grey62"
## the Alu/S colour pair was removed with the Alu/S split itself -- see the schematic
## block below; the boxes are now one neutral grey with domain IV in the wash colour
SCR1_BOX  <- c(`FALSE` = "#DCDCDC", `TRUE` = "#EFC9CE")  # subdomain boxes, IV picked out
SCR1_WASH <- "#B2182B"                                   # domain IV shading, at low alpha
