## Paths, colours and the labelling rule shared by Figure 6's panels, so the two gene
## sets cannot be drawn with two different memberships or two different colours across
## the figure. Same job as _fig4_sets.R.

## Every table this figure reads lives under one results section, and each subdirectory
## has exactly one producing script. Named here so a missing table names its own command
## once rather than in four panels.
GOF_RES <- file.path(.MS5_ROOT, "results", "09_gof_biology")
GOF_MK  <- function(sub) file.path("analysis", "09_gof_biology",
                                   paste0(sub, ".R"))

## THE TWO SETS, and what each name means. UP_loose is the set the prose quotes; the
## 16-gene UP_strict is a subset of it and is carried only as a mark in panel A, because
## every enrichment the figure shows is computed on the loose set.
##
## NIC96 is in both sets and is drawn twice in panel A. It carries an enriched stop AND
## four depleted stops, so it qualifies under both rules. Dropping it from one side would
## be a choice the reader cannot see; drawn twice, the reader can see that the two
## quadrants are not exclusive.
SET6     <- c("UP_loose", "DOWN")
SET6_LAB <- c(UP_loose = "stop enriched, nonsynonymous depleted",
              DOWN     = "stop depleted, nonsynonymous enriched")

## Colour means one thing in this figure: which of the two GENE SETS a mark belongs to.
##
## NOT DIR_COL. The green/orange pair means ENRICHED / DEPLETED VARIANT everywhere else
## in the manuscript -- the Figure 1 volcano onward, and the protein track in this very
## figure uses it for exactly that. Spending the same two hues on the two gene sets made
## one colour mean two different things inside one figure: green was "enriched variant"
## in the track and "the set whose stops are enriched" two panels above it, and a reader
## moving between them has no way to know the switch happened.
##
## Purple and gold instead. Both are Dark2, so they sit in the same family as the rest of
## the manuscript without colliding with the direction pair, and neither carries a
## good/bad reading of its own -- which matters here, because a SET is not a direction:
## each set contains variants going both ways, that being what makes it bidirectional.
SET6_COL <- c(UP_loose = "#7570B3", DOWN = "#E6AB02")

## The genes the figure follows through to a protein track. Shared so panel A's labels
## and the track panels cannot drift apart when STE7/STE11 gain tracks of their own.
## None of the three is gene-level significant (IPL1 padj 0.93, STE11 0.38, STE7 0.062);
## they are marked by position and name only, never with a significance mark, because
## being invisible to a gene-level test is the point the section makes about them.
FIG6A_HIGHLIGHT <- c("IPL1", "STE7", "STE11")

## Essentiality is a SHAPE, not a colour, for the same reason: colour is spent on the
## set. The distinction is worth carrying because it is lopsided -- 3 of 25 UP_loose
## genes are essential against 21 of 35 DOWN genes -- and a reader who cannot see that
## will read the two quadrants as mirror images of one another.
ESS6_SHP <- c(essential = 21, `non-essential` = 1)

## The GO terms the Results name, one per set, with the file that holds the naive
## enrichment for each. Panel C labels these two points; panel A labels the genes behind
## them. Keyed by GO id rather than by term string, which is what the manuscript's
## gofcov() does -- the term text is a description and can be rewritten upstream.
FIG6_TERMS <- data.table(
  set  = SET6,
  GO   = c("GO:0006999", "GO:0006606"),
  file = c("go_UP_loose_vs_naive_loose.csv", "go_DOWN_vs_naive_loose.csv"))

## Which genes panel A names. Not the extremes of either axis -- naming the extremes says
## only "the biggest effects are big". The rule is: label exactly the genes that panels B
## and C name, so a reader who meets IPL1 in the kinase bar or NUP85 in the nuclear-import
## point can find it back in the definition plot. That is 10 genes of 25 on the UP side
## and 7 of 35 on the DOWN side, which ggrepel can place.
##
## Derived from the emitted tables rather than typed out, so the labels cannot drift from
## the enrichments they are meant to index. The two `genes` columns are separated
## differently (space in the functional-class table, comma in the GO tables), which is why
## the split pattern is permissive.
fig5_named_genes <- function() {
  cls <- ms_read(file.path(GOF_RES, "26_functional_class_enrichment",
                           "functional_class_enrichment.csv"),
                 GOF_MK("26_functional_class_enrichment"))[
                   p_perm < 0.05 & !is.na(genes) & genes != ""]
  go <- rbindlist(lapply(seq_len(nrow(FIG6_TERMS)), function(i) {
    g <- ms_read(file.path(GOF_RES, "15_go_enrichment", FIG6_TERMS$file[i]),
                 GOF_MK("15_go_enrichment"))
    g[GO == FIG6_TERMS$GO[i], .(set = FIG6_TERMS$set[i], genes)]
  }))
  src <- rbind(cls[, .(set, genes)], go)
  unique(rbindlist(lapply(seq_len(nrow(src)), function(i)
    data.table(set = src$set[i],
               ALIAS = trimws(strsplit(src$genes[i], "[ ,]+")[[1]])))))
}
