#!/usr/bin/env Rscript
## freeze/08_plate_imaging.R -- the UNG1-knockout red/white colony classification.
##
## THE ADE1 PLATE ASSAY. Colonies were imaged and classified red/white; a red colony has
## lost ADE1 function, so the red fraction under galactose is the editor's own on-target
## activity and the WT-vs-ung1d contrast is what says UNG1 loss suppresses it. The counts
## this produces are 662/748 and 168/978 under galactose -- 88.5% against 17.2%.
##
## WHY A FREEZE SCRIPT AND NOT A STRAIGHT COPY. The source is
## results/08_plate_imaging/UNG1_KO/colonies_classified.csv in the pipeline repo: 3,950
## colonies x 28 columns, 1.6 MB, most of it imaging geometry (centroids, radii, channel
## intensities, density corrections) that nothing downstream touches.
## 12_replication/06_ung1_editor_cost.R reads exactly three columns and immediately
## reduces them to a four-row count table. Three columns is 74 KB.
##
## THE AGGREGATION STAYS IN THE TREE. It would be smaller still to freeze the four
## counts, but then the Clopper-Pearson intervals the figure draws would be computed
## outside ms_final5 and could not be checked here. One colony per row is the smallest
## thing that keeps the statistics reproducible from the data.
##
## is_red is written as a logical; 10 accepts TRUE or the string "True" because earlier
## exports of this file used Python's spelling.
##
## Output: data/frozen/ung1_ko_colonies.csv

suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

src <- file.path(PIPE, "results", "08_plate_imaging", "UNG1_KO", "colonies_classified.csv")
if (!file.exists(src)) stop("[freeze/08] missing pipeline input: ", src)

x <- fread(src)
stopifnot(all(c("genotype", "carbon", "is_red") %in% names(x)))
y <- x[, .(genotype, carbon, is_red = as.logical(is_red))]

## The four cells the figure and the two Fisher tests are built from. Checked here so a
## change upstream fails at the freeze rather than silently moving a reported percentage.
chk <- y[, .(red = sum(is_red), total = .N), by = .(genotype, carbon)]
setorder(chk, genotype, carbon)
stopifnot(nrow(chk) == 4L, all(chk$total > 0))

dst <- file.path(OUT, "ung1_ko_colonies.csv")
fwrite(y, dst)

cat("[freeze/08] ung1_ko_colonies.csv  ", nrow(y), " colonies  ",
    sprintf("%.1f KB\n", file.size(dst) / 1024))
print(chk[, .(genotype, carbon, red, total,
              red_pct = round(100 * red / total, 1))], class = FALSE)
