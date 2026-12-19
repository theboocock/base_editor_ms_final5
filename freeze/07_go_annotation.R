#!/usr/bin/env Rscript
## freeze/07_go_annotation.R -- pin the GO annotation so results do not move with the
## installed Bioconductor release.
##
## Why this is not like the other freezes. Everywhere else the risk is a path reaching
## outside the tree. Here the code is self-contained and the DATA still moves:
## org.Sc.sgd.db ships a new ORF->GO mapping with every Bioconductor release (twice a
## year), so the same script on the same input gives different enrichment results on a
## different machine. For a public, reproducible pipeline that is the difference between
## "runs" and "reproduces".
##
## The dump itself now lives in yeastannot. This script used to build the mapping here,
## and ms_final5 carried a reader for it in R/go_annotation.R. Both were a manuscript
## tree solving a problem that belongs to the annotation database: every consumer of
## org.Sc.sgd.db has it, not just this paper. yeastannot::snapshot_go_annotation() is
## that code, moved. R/go_annotation.R is deleted, and the two consumers call
## yeastannot::build_gene2go(..., annotation = <this file>).
##
## Verified before the switch: the package reproduces this snapshot exactly -- 94,359
## direct rows, 752,584 propagated, 8,162 terms -- and build_gene2go() returns identical
## results from either, across all eight ontology x propagate combinations.
##
## What remains this tree's business is the decision that a snapshot is taken at all,
## and where it is kept.
##
## Both forms are stored because build_gene2go() takes a `propagate` flag:
##   GO    / ONTOLOGY     direct annotations
##   GOALL / ONTOLOGYALL  propagated up the GO DAG
## and GO term names come from GO.db, which versions with it.
##
## Deduplication is the consumer's job, not this file's. select() returns one row per
## GO evidence code, so a gene annotated to a term by three methods yields three rows,
## and they are all kept: collapsing them changed the BP mapping from 1,654 entries to
## 1,222 on a 400-gene sample and would move every enrichment count. 07_panel_criterion_go
## takes unique() per gene; 02_condition_pathway_enrichment dedupes on (ORF, GO) and
## separately keeps one ontology label per term. The snapshot stays a faithful dump.
##
## Output: data/frozen/go_annotation.qs  (list: direct, propagated, terms, versions)

suppressPackageStartupMessages({ library(qs2) })

if (!requireNamespace("yeastannot", quietly = TRUE))
  stop("[freeze/07] yeastannot is not installed.\n",
       "  R CMD INSTALL <path to>/baseeditor/yeastannot", call. = FALSE)

HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
f <- file.path(OUT, "go_annotation.qs")

snap <- yeastannot::snapshot_go_annotation(path = f)
stopifnot(all(c("direct", "propagated", "terms", "versions") %in% names(snap)))

cat(sprintf("[freeze/07] direct %s rows | propagated %s rows | %s terms  (%.1f MB)\n",
            format(nrow(snap$direct), big.mark = ","),
            format(nrow(snap$propagated), big.mark = ","),
            format(nrow(snap$terms), big.mark = ","), file.size(f) / 1024^2))
cat("[freeze/07] pinned: ",
    paste(names(snap$versions), snap$versions, sep = " ", collapse = " | "), "\n")
