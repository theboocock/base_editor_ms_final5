#!/usr/bin/env Rscript
## freeze/09_glucose_arm.R -- the glucose-arm per-guide fit.
##
## THE GLUCOSE ARM IS NOT IN cbe_df. That table carries the galactose (discovery)
## estimates; the only glucose-ish columns in it, costanzo_gal_fitness and
## gene_gal_2pct_log2_mean_fpkm, are external annotations, not screen measurements. The
## glucose arm is a SEPARATE per-guide ROBUST POISSON refit (the `fRP` in the filename;
## see analysis/01_preprocessing/robust_poisson_refit/ in the pipeline), shipped as
## data/081626_BE/CBE_GLU_afterGAL_min30min3fRP.qs, and 12_replication/
## 01_carbon_source_comparison.R is the only thing that reads it.
##
## THE STANDARD ERRORS ARE HC3 SANDWICH, not model-based: the refit is a guide-level
## summed Poisson tidied with broom::tidy(fm, vcov = "HC3")
## (analysis/01_preprocessing/robust_poisson_refit/shared/04_filter_and_refit.R:211).
## That matters here because std.error is carried through to se_d = sqrt(s_glu^2 +
## s_gal^2) and from there to every delta z and P in 02b -- the interval is robust to
## the overdispersion the Poisson mean-variance link would otherwise understate.
##
## THE SHIPPED FIT IS WHAT IS USED, deliberately. GLUafterGAL takes its t0 from the
## galactose arm, so the fit cannot be re-derived from the glucose counts alone without
## changing what it means. ms_final4 used the shipped fit and so does this.
##
## WHAT IS DROPPED. 14 columns become 5. term, statistic, dispersion, df, nbarcodes,
## Geff, top.share and totalCounts are never read. FDR is dropped too and NOT because it
## is unused -- 02b recomputes it with p.adjust(p_glu, "BH") over the common-support set
## it is about to classify, which is a different family from the whole-arm FDR this file
## ships. Freezing the shipped FDR would invite someone to use the wrong one.
##
## ROWS. 02b joins the glucose fit to the galactose set with an INNER merge on `guide`,
## so a glucose row whose guide is absent from the galactose side never survives. The
## galactose side is cbe_df's variant-representative guides PLUS rguide_df's 980
## non-targeting controls, which are the null the calibration reads -- miss those and
## the calibration silently loses its null. Keeping the union of both guide sets is
## therefore lossless for every downstream number.
##
## Output: data/frozen/glucose_arm.qs

suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

src <- file.path(PIPE, "data", "081626_BE", "CBE_GLU_afterGAL_min30min3fRP.qs")
if (!file.exists(src)) stop("[freeze/09] missing pipeline input: ", src)

x <- as.data.table(qs2::qs_read(src))
setnames(x, "gRNA", "guide")
stopifnot(all(c("guide", "estimate", "std.error", "p.value", "converged") %in% names(x)))

## the two galactose-side guide sets, read from the frozen tables this tree already has
cbe <- as.data.table(qs2::qs_read(file.path(OUT, "cbe_df.qs")))
rg  <- as.data.table(qs2::qs_read(file.path(OUT, "rguide_df.qs")))
keep <- union(unique(cbe$guide), unique(rg$guide))

y <- x[guide %chin% keep, .(guide, estimate, std.error, p.value, converged)]

## The join is on guide, so a duplicate would silently multiply rows downstream.
stopifnot(!anyDuplicated(y$guide))
## The non-targeting controls must survive: they are the calibration's null.
n_rg <- sum(unique(rg$guide) %chin% y$guide)
if (n_rg < 900L)
  stop("[freeze/09] only ", n_rg, " non-targeting controls carried over; expected ~980")

dst <- file.path(OUT, "glucose_arm.qs")
qs2::qs_save(y, dst)

cat(sprintf("[freeze/09] glucose_arm.qs  %s of %s rows  (%d non-targeting)  %.1f MB\n",
            format(nrow(y), big.mark = ","), format(nrow(x), big.mark = ","),
            n_rg, file.size(dst) / 1024^2))
cat(sprintf("[freeze/09] converged: %s  |  source was %.1f MB, 14 cols\n",
            format(sum(y$converged), big.mark = ","), file.size(src) / 1024^2))
