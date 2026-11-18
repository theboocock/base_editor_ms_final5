#!/usr/bin/env Rscript
## ms_final5/freeze/05_population_zygosity.R
##
## Freezes per-variant zygosity from the ~3,000-isolate population VCF.
##
## WHY THIS EXISTS. ms_final5's README says the 26 GB 1011-genomes VCF was dropped
## because "all three readers were dead to the manuscript". Two of them are:
## 10_natural_variants/24_bsp1_phylogeny.R and 26_bsp1_cis_haplotype.R, both from the
## BSP1 line that was pulled from Fig 4A. The third is not. 08_clean_edit_validation_
## targets.R shells out to bcftools and writes zygosity_all_population.tsv, which four
## analyses read and three of those reach the paper: the essential-LoF homozygote
## deficit (02c), the purifying-selection tables (01) and the stop examples (11).
##
## The claim it carries cannot be made from AC. AC counts alleles and the panel is not
## all haploid, so a variant at AC 40 carried only as heterozygotes and one carried by
## 20 homozygous isolates are the same AC and different facts. That distinction is the
## homozygote-deficit test.
##
## WHAT CHANGES. ms_final4 dumps every record (2,065,744 rows, 66 MB) and each consumer
## re-derives vcf_id and the zygosity columns from the raw AC_Het / AC_Hom pair. Here the
## dump is restricted to variants the screen can reach and the derived columns are
## computed once, which is both smaller and one definition instead of four.
##
## The VCF in the parent repo is a SYMLINK into projects/3000, which is exactly the kind
## of dependency the split exists to sever: it is not in this repo, not in git, and not
## reachable from a tarball of ms_final5. After this runs, nothing here needs it.
##
## Touches the parent repo. That is what freeze/ is for.
##
## Output: data/frozen/population_zygosity.tsv

suppressPackageStartupMessages({ library(data.table); library(qs2) })

HERE   <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
            commandArgs(FALSE), value = TRUE)[1]))))
source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PARENT <- PIPELINE_ROOT
VCF    <- file.path(PARENT, "data/3000/output_multi_allelic.vcf.gz")
## The variant universe comes from the manifest build's cbe_df, as in freeze/01, not
## 2025_jan's July cache (changed 2026-11-17; the reachable vcf_id set is the same).
BUILD  <- Sys.getenv("MS_FINAL5_BUILD",
                     file.path(dirname(PARENT), "base_editor_manifest", "build", "out"))
CBE    <- file.path(BUILD, "cbe_df.qs")
OUT    <- file.path(HERE, "data/frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(VCF), file.exists(CBE))
if (nzchar(Sys.which("bcftools")) == FALSE) stop("[freeze05] bcftools not on PATH")

## The screen's reachable universe. vcf_id is a LIST column, one element per edited
## base, so it is flattened rather than indexed: a multi-base guide contributes every
## base it edits, and restricting on the first element alone would drop the rest.
message("[freeze05] reading the screen variant universe...")
v <- unique(unlist(as.data.table(qs2::qs_read(CBE))$vcf_id))
v <- v[!is.na(v)]
message(sprintf("[freeze05] %s reachable vcf_ids", format(length(v), big.mark = ",")))

## One ALT per line in this file, so no normalisation is needed and AC_Het / AC_Hom are
## per-record. AC_Hom counts ALLELES in homozygotes, hence %/% 2 for isolate count.
tmp <- tempfile(fileext = ".tsv")
on.exit(unlink(tmp), add = TRUE)
message("[freeze05] bcftools query over the population VCF...")
st <- system(sprintf(
  "bcftools query -f '%%CHROM\t%%POS\t%%REF\t%%ALT\t%%INFO/AC_Het\t%%INFO/AC_Hom\t%%INFO/AN\n' %s > %s",
  shQuote(VCF), shQuote(tmp)))
if (st != 0) stop("[freeze05] bcftools query failed with status ", st)

z <- fread(tmp, header = FALSE,
           col.names = c("vchr", "pos", "ref", "alt", "AC_Het", "AC_Hom", "AN"))
message(sprintf("[freeze05] %s records dumped", format(nrow(z), big.mark = ",")))

## The VCF names chromosomes chromosome1..16; the screen uses chrI..chrXVI. Records on
## any other contig (mitochondrial, scaffolds) have no screen counterpart and are cut.
ROMAN <- c("I","II","III","IV","V","VI","VII","VIII","IX","X","XI","XII","XIII","XIV","XV","XVI")
z <- z[grepl("^chromosome[0-9]+$", vchr)]
z[, vcf_id := paste0("chr", ROMAN[as.integer(sub("chromosome", "", vchr))], ":", pos, ":", ref, ":", alt)]
z <- unique(z, by = "vcf_id")

z[, `:=`(AC_pop   = AC_Het + AC_Hom,   # alleles, het + hom
         n_het    = AC_Het,            # heterozygous isolates
         n_hom    = AC_Hom %/% 2L,     # homozygous isolates
         het_only = AC_Hom == 0)]      # every carrier heterozygous

keep <- z[vcf_id %chin% v, .(vcf_id, chr = sub(":.*", "", vcf_id), pos, ref, alt,
                             AC_Het, AC_Hom, AN, AC_pop, n_het, n_hom, het_only)]
setorder(keep, chr, pos)

f <- file.path(OUT, "population_zygosity.tsv")
fwrite(keep, f, sep = "\t")

message(sprintf("[freeze05] %s of %s nuclear records are screen-reachable (%.1f%%)",
                format(nrow(keep), big.mark = ","), format(nrow(z), big.mark = ","),
                100 * nrow(keep) / nrow(z)))
message(sprintf("[freeze05] carried (AC_pop > 0): %s | with a homozygote: %s",
                format(keep[AC_pop > 0, .N], big.mark = ","),
                format(keep[n_hom > 0, .N], big.mark = ",")))
message(sprintf("[freeze05] wrote %s (%.1f MB)", f, file.size(f) / 1024^2))
