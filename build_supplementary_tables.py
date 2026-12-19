#!/usr/bin/env python3
"""Build supplementary_tables.xlsx -- the supplementary tables.

One workbook, one tab per table, numbered to match stab() in manuscript.Rmd:
  S1 Strains      the strains the paper uses, from the validation-panel results
  S2 Plasmids     scaffold; only YLK3353 is identified anywhere in the repo or Methods
  S3 Primers      from the validation-panel Primer3 design output
  S4 Platform     the two platform-optimisation comparisons, from data/wetlab/
  S5 Array        legend only; the table itself ships as table_S5_guide_array.tsv.gz
  S7 Validation   the 20 reconstructed variants, their guides and both readouts
  S8 Sanger       per-colony genotyping of those strains
  S9 HDR          variants re-made by CRISPR-directed homologous recombination
  S10 AUROC       discrimination of each variant-effect predictor
  S11 Noncoding   each noncoding subclass against the nonsynonymous rate in the same genes

THE NUMBERS COME FROM THE TEXT, NOT FROM THIS FILE. stab() in manuscript.Rmd assigns
them lazily in order of first mention, and line 1893 cites strains, plasmids, primers
and platform optimisation as one group before anything else, so the array is S5 rather
than S4. The tab names were written when the platform table did not exist and were a
table out from S5 on: the workbook called the array S4 while the text called it S5, and
every "key to table S4" pointed at the platform tab. Renumbered 2026-10-11, and again on
2026-12-07 when the noncoding-vs-nonsynonymous comparison became table S11 and pushed the
five tables after it up by one. If a new table is cited earlier than an existing one,
these names move again -- check them against the rendered manuscript, not against this
list.

SCOPE: the STE7/STE11 bench panel is deliberately excluded from both the strain and
the primer tabs (the pz_plate_oct01 run and results/ste_validation/). That work is
kept out of this manuscript, so it does not belong in its tables.

Cells left blank in a yellow-filled column are for the user to complete: strain IDs,
backgrounds, full genotypes and most plasmid fields are not recorded in this repo,
and the parent-strain genotype is still a TODO in METHODS.Rmd.

Run:  python3 build_supplementary_tables.py        (needs openpyxl)

PORTED TO ms_final5, 2026-10-21. Nothing in the tree produced this workbook before,
while manuscript.Rmd and METHODS.Rmd both promise it to the reader -- the same shape as
guide_tally_summary.csv. Result paths follow the renumbered directories; ROOT is derived
from this file rather than hardcoded.
"""
import csv, glob, os, collections
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

## The tree root, however this is invoked. PD is gone: it named the plate-reader
## project and was never used -- S1 is built from the validation-panel results, as the
## comment above that block says, not by scraping strain_info.csv.
ROOT = os.path.dirname(os.path.abspath(__file__))
OUT  = f"{ROOT}/supplementary_tables.xlsx"

FONT   = "Arial"
HDR_F  = PatternFill("solid", fgColor="D9D9D9")
FILL_F = PatternFill("solid", fgColor="FFFF00")      # user must complete
TITLE  = Font(name=FONT, bold=True, size=12)
HDR    = Font(name=FONT, bold=True, size=10)
BODY   = Font(name=FONT, size=10)
NOTE   = Font(name=FONT, size=9, italic=True, color="595959")

wb = Workbook(); wb.remove(wb.active)

## Widest a column may be grown to fit a header word. 24 holds the longest single word
## any header currently uses ("Condition-dependent", 19) with room to spare, and is still
## narrower than the description columns the widths lists set by hand.
HDR_WMAX = 24

def sheet(name, title, legend, headers, rows, notes, widths, fill_cols=()):
    ws = wb.create_sheet(name)
    ws["A1"] = title; ws["A1"].font = TITLE
    ws["A2"] = legend; ws["A2"].font = NOTE
    r = 4
    for j, h in enumerate(headers, 1):
        c = ws.cell(r, j, h); c.font = HDR; c.fill = HDR_F
        c.alignment = Alignment(vertical="center", wrap_text=True)
    for row in rows:
        r += 1
        for j, v in enumerate(row, 1):
            c = ws.cell(r, j, v); c.font = BODY
            c.alignment = Alignment(vertical="top", wrap_text=(j in (2, 3, len(headers))))
            if (v in (None, "")) and headers[j-1] in fill_cols:
                c.fill = FILL_F
    r += 2
    for n in notes:
        ws.cell(r, 1, n).font = NOTE; r += 1
    ## COLUMN WIDTH FLOOR FOR THE HEADER. The widths passed in are chosen for the DATA,
    ## which in a statistics column is a short number, so several headers ended up wider
    ## than their column. Headers wrap, so a header of several short words is fine -- but
    ## a header whose LONGEST WORD exceeds the column cannot wrap at a space, and the word
    ## itself is clipped. No row height fixes that; only width does. Each column is
    ## therefore widened, where needed, to hold its longest header word.
    ##
    ## Capped at HDR_WMAX so one long word cannot push a numeric column to the width of a
    ## sentence and shove the rest of the sheet off screen. At the cap the word breaks
    ## mid-word, which is the lesser of the two evils.
    ##
    ## The header row height is deliberately NOT set. openpyxl leaving it unset means
    ## customHeight is false, so Excel and LibreOffice both auto-fit the row to however
    ## many lines the headers wrap to. Setting it here would freeze a guess.
    for j, w in enumerate(widths, 1):
        head = str(headers[j-1]) if j <= len(headers) and headers[j-1] else ""
        longest = max((len(t) for t in head.split()), default=0)
        ws.column_dimensions[get_column_letter(j)].width = max(w, min(longest + 2, HDR_WMAX))
    ws.freeze_panes = "A5"
    return ws

# One canonical identity for every panel strain: internal label -> variant name + gEdit.
# Emitted by analysis/11_validation_panel/06_panel_identity.R using the same derivation
# the figures use, so tables and figures cannot name the same strain differently, and
# gEdit lets any row be joined back to the guide array in table S5.
PI = f"{ROOT}/results/11_validation_panel/06_panel_identity/panel_identity.csv"
IDENT = {r["label"]: r for r in csv.DictReader(open(PI))}
def vname(label):   return IDENT.get(label, {}).get("variant", label)
def vgedit(label):  return IDENT.get(label, {}).get("gEdit", "")

# ---------------- S1 Strains ----------------
# DRIVEN BY WHAT THE PAPER USES, not by scraping every strain_info.csv on disk. The
# earlier version did the latter and got it exactly backwards: it dropped the aug24 run,
# whose rows have a blank genotype column, and aug24 is where the 20-strain arrayed panel
# comes from -- so the strains the paper reports were missing while pilot isolates
# ("IPL1 edit isolate 3", "THS1 het sites", "175-1") that appear nowhere were listed.
#
# The base strains, the editor/reporter strains, and nothing else.
#
# THE ARRAYED PANEL IS NOT LISTED, and YLK3371 onwards are gone with it (user,
# 2026-11-24): "i just transformed and did the experiment didn't save them". The editor-only
# controls and the 20 reconstructed variants were transformants assayed directly off the
# transformation plate, never archived, so there is no strain for a reader to request. A
# strain table that lists them implies a collection that does not exist, and the IDs
# YLK3371-YLK3392 were assigned here rather than in the lab's own records. What those
# cultures were is still recoverable: the panel is table S7 (guide, variant, gEdit) and
# table S8 genotypes individual colonies from it.

G3323 = "MATa met15\u0394 his3\u03941 leu2\u03940 ura3\u03940 nej1\u0394::randomer"
## G3353_CHR went with the panel rows: it existed only to write out the twenty
## near-identical intended genotypes (YLK3353's markers + the edited allele + the two
## plasmids), and nothing else referenced it.
##
## THE gEdit COLUMN WENT TOO. It was the key joining a panel row to the guide array in
## table S5; with the panel gone it is "-" in all seven remaining rows, and a column of
## dashes invites the reader to look for a key that is not there. gEdit still appears
## where it means something: tables S5, S7 and S8.
s1 = [
 ["YLK3323", "SP7", "BY4741", G3323, "-", "-", "Parent for the base-editing screen",
  "Nej1 deficient, so non-homologous end joining is disabled"],
 ["YLK3353", "YLC167", "YLK3323",
  "MATa met15\u0394 his3\u03941 leu2\u03940 [GG166 LEU2] ura3\u03940 nej1\u0394::randomer",
  "GG166", "-",
  "Base-editor strain: pooled screen and arrayed validation", "Editor carried on a plasmid, LEU2 selection"],
 ["YLK3332", "LY60", "YJbo428",
  "MATa met15\u0394 leu2\u03940 his3\u03941 ura3\u03940 5'Can1::HIS3MX "
  "nej1\u0394::randomer [PLK77 LEU2]",
  "PLK77 + GG203", "-",
  "Cas9 guide-depletion screen; CRISPR-directed homologous recombination validation "
  "screen (table S9)",
  "Galactose-inducible Cas9; separate lineage from YLK3323. The depletion screen carries "
  "the genome-wide GG203 library rather than the HDR guide set. User, 2026-11-11"],
 ["YLK3368", "YJbo496", "2525 (BY4741)", "2525 (BY4741)", "GG166 (BE3)",
  "none (no guide)",
  "Reference for both growth comparisons: the UNG1 group of ung1-delta vs UNG1, and the BE3 group of BE3 vs Cas9",
  "Carries the editor but no guide, so growth reflects the editor alone. The 496 in the plate-image filenames"],
 ["YLK3367", "YJbo526", "2525 (BY4741)", "2525 (BY4741) ung1\u0394", "GG166 (BE3)",
  "none (no guide)", "ung1-delta group of ung1-delta vs UNG1",
  "Also carries BE3: both sides of this comparison have the editor, so it isolates the effect of losing Ung1"],
 ["YLK3370", "YJbo554", "2525 (BY4741)", "2525 (BY4741)", "GG166 + GG204", "ADE1 stop",
  "ADE1 editing reporter, UNG1 wild-type group",
  "Wild-type counterpart of YLK3369 by symmetry; the source table gives no description for this strain"],
 ["YLK3369", "YJbo552", "2525 (BY4741)", "2525 (BY4741) ung1\u0394", "GG166 + GG204",
  "ADE1 stop", "ADE1 editing reporter, ung1-delta group",
  "Labelled UNG1_* in the plate images"],
]

sheet("S1 Strains", "Table S1. Yeast strains used in this study",
      "The archived strains used in this study: the screen parent and its base-editor "
      "derivative, the Cas9 strain, and the editor-only and ADE1-reporter strains behind "
      "the editor-cost and editing-rate comparisons. Cultures of the arrayed validation "
      "panel were assayed directly after transformation and not archived, so they are not "
      "listed here; the panel is given in table S7 and genotyped in table S8. Yellow cells "
      "are to be completed.",
      ["Strain ID", "Alias", "Parent", "Genotype", "Plasmid(s)", "Variant installed",
       "Used for", "Notes"],
      s1,
      ["Base-strain genotypes and plasmid identities: user, 2026-10-08.",
       "The UNG1 strains are in the 2525 (BY4741) background, which has NEJ1 intact, "
       "unlike the YLK3323 lineage the screen runs in.",
       "Two growth comparisons are made, and BOTH sides of each carry an editor. "
       "ung1-delta vs UNG1 (YLK3367 vs YLK3368) has BE3 on both sides and isolates the "
       "loss of Ung1. BE3 vs Cas9 (YLK3368 vs a Cas9 strain carrying no deaminase) "
       "isolates the deaminase, and that Cas9 comparator is not yet listed here. "
       "Neither pair carries a guide. The ADE1 reporter pair (YLK3369, YLK3370) adds "
       "GG204 to read out editing rather than growth.",
       "The arrayed panel's cultures, including the two editor-only controls, were "
       "transformants of YLK3353 assayed off the transformation plate and were not kept "
       "as strains (user, 2026-11-24), so no strain can be requested for them. Each is "
       "identified instead by the variant it carries: table S7 gives the guide and gEdit, "
       "and table S8 the genotype of individual colonies.",
       "Pilot and isolate-level cultures that appear in the plate-reader metadata but "
       "nowhere in the paper are deliberately not listed."],
      [12, 10, 12, 54, 22, 24, 44, 50],
      fill_cols=("Genotype", "Alias"))

# ---------------- S2 Plasmids ----------------
s2 = [["GG166",
       "Low-copy yeast plasmid carrying cytosine base editor BE3 under a galactose-inducible promoter",
       "MoClo yeast toolkit: ConLS-GalLow-BE3-tEno1-ConR1-LEU2-CEN/ARS-AmpR",
       "LEU2 (yeast); AmpR (E. coli)", "GalLow (galactose-inducible, low expression)",
       "BE3 (rAPOBEC1-nCas9-UGI), ENO1 terminator; CEN/ARS low-copy origin",
       "This study", "https://benchling.com/s/seq-KTSYDVGwvDS1PyYAjIAT?item_id=seq_k69A37B3&m=slm-aYbRGPqYMEOYJM9TrLem",
       "User, 2026-10-08. Carried in strain YLK3353; METHODS.Rmd previously mis-named the plasmid YLK3353, now corrected"],
      ["GG203",
       "Guide-expression acceptor: the oligonucleotide array is cloned into this",
       "MoClo yeast toolkit: ConLS-NoBSMB1-L101-ConR1-NoBSMB1-URA3-CEN/ARS-AmpR; "
       "golden-gate at BsmBI sites",
       "URA3 (yeast); AmpR (E. coli)", "L101 guide cassette",
       "357,244-guide Twist oligonucleotide library; CEN/ARS low-copy origin",
       "This study", "https://benchling.com/s/seq-LV869pvBvauXmuDcUZjD?m=slm-t03Zp6aAKDowwkot6buK",
       "User, 2026-10-08 (assembled 2025-09-30). BsmBI sites are removed from the "
       "connectors so the only BsmBI sites are the cloning site. Empty GG203 alongside "
       "GG166 is the editor-only control (GG203-1, GG203-2) used in the arrayed panel. "
       "URA3 here and LEU2 on GG166, so the library strain is under double selection"],
      ["PLK77", "p415 GalL-Cas9-Cyc1t: galactose-inducible Cas9 for the "
       "homologous-recombination validation screen",
       "p415 (CEN/ARS)", "LEU2 (yeast); AmpR (E. coli)", "GalL (galactose-inducible)",
       "Human codon-optimised S. pyogenes Cas9 (4,140 bp), CYC1 terminator",
       "DiCarlo et al. 2013, Nucleic Acids Res 41:4336", "Addgene #43804",
       "Deposited by the Church lab as p415-GalL-Cas9-CYC1t. Carried in strain YLK3332. "
       "Cas9 without a deaminase, so it is also the comparator for the base editor's "
       "own growth cost"],
      ["GG204", "GG203 carrying a single ADE1-targeting guide, used individually to "
       "report editing", "GG203 backbone", "URA3 (yeast); AmpR (E. coli)",
       "L101 guide cassette",
       "Guide TGCCCCAAGACATTGTCGAC: chrI:170216, ADE1 (YAR015W), installs P281L and Q282*",
       "This study", "https://benchling.com/s/seq-T0wNsDBhRkYPC6DeMTG5?m=slm-t5oGhD6l7AIhDGwmmsZS",
       "User, 2026-10-08. Used for the UNG1 experiments and supplementary note 1: "
       "ade1 colonies accumulate a red pigment, so the red fraction reports editing. The "
       "guide is a normal member of the genome-wide library, cloned out and used on its "
       "own here"]]
sheet("S2 Plasmids", "Table S2. Plasmids used in this study",
      "Yellow cells are to be completed. Only YLK3353 is identified anywhere in the "
      "analysis repository or Methods; the remaining rows are the plasmids the Methods "
      "implies, listed so they can be filled in. The first row is a completed example.",
      ["Plasmid ID", "Description", "Backbone / assembly", "Marker", "Promoter",
       "Insert", "Source", "Sequence", "Notes"],
      s2,
      ["Source: METHODS.Rmd, 'Base-editor plasmid and library design' and 'Library cloning'.",
       "Add or remove rows as needed; this is a scaffold, not a complete list."],
      [16, 46, 40, 24, 32, 44, 16, 46, 54],
      fill_cols=("Plasmid ID", "Marker", "Promoter", "Insert", "Source",
                 "Backbone / assembly", "Sequence"))

# ---------------- S3 Primers ----------------
s3 = []
vp = f"{ROOT}/results/11_validation_panel/02_primer_design/validation_primers.csv"
for rec in csv.DictReader(open(vp)):
    for d in ("fwd", "rev"):
        seq = rec[f"{d}_seq"]
        tm  = rec["left_tm"] if d == "fwd" else rec["right_tm"]
        gc  = rec["left_gc"] if d == "fwd" else rec["right_gc"]
        amp = rec["amplicon"]
        s3.append([rec[f"{d}_name"], "forward" if d == "fwd" else "reverse", seq,
                   len(seq), round(float(tm), 1), round(float(gc), 1),
                   vname(amp), vgedit(amp), amp, int(rec["product_size"]),
                   "Genotyping the reconstructed strain for this variant"])
## STE7/STE11 redesign primers are deliberately NOT included: that panel is bench work
## kept out of this manuscript, so it does not belong in its tables.
## LIBRARY-AMPLIFICATION AND SEQUENCING OLIGOS, supplied 2026-10-14. These two groups
## shipped as empty yellow rows until now, flagged as "described by the Methods but not
## recorded in the repository". Tm and GC are left as "-" rather than blank: both are
## undefined for a primer carrying a random run, and a blank would be highlighted as
## missing data.
##
## The two groups prime off the SAME 20 nt site, GCAGTGAAAGATAGGTGACC. The cloning
## forward primer reaches it behind a BsmBI tail, the sequencing forward primers behind
## a Nextera Read 1 adapter and the UMI.
ARRAY_FWD = "CGTAGTCCGTCTCTTCTCCGCAGTGAAAGATAGGTGACC"
ARRAY_REV = ("GGTACCCGTCTCCAAAC" + "N" * 30 +
             "CATAGCGTGGGGCCGGGTCCTCGGCATTTCGCTATATAAGCCCGATGACC"
             "AGACATAAAAAACAAAAAAAGCACCACCGACTC")
NEXTERA_R1 = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
NEXTERA_R2 = "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
AMP_SITE   = "GCAGTGAAAGATAGGTGACC"

def s3row(name, direction, seq, amplicon, purpose):
    return [name, direction, seq, len(seq), "-", "-", "-", "", amplicon, "-", purpose]

s3.append(s3row("FWD_BSMB1_BASEEDITOR", "forward", ARRAY_FWD, "library amplification",
                "Amplifying the Twist oligonucleotide library for cloning; BsmBI tail"))
s3.append(s3row("JB_BE_AMP", "reverse", ARRAY_REV, "library amplification",
                "Amplifying the Twist oligonucleotide library for cloning; KpnI and BsmBI "
                "sites, and the 30 nt random run that becomes the lineage barcode"))
## seven forward primers differing only in the length of the random run, which serves as
## both the UMI and the base-diversity stagger on the sequencer
for nm, k in (("F_AMP_NEW_ARRAY_MAY25", 6), ("F_AMP_N7_NEW_ARRAY_MAY25", 7),
              ("F_AMP_N8_NEW_ARRAY_MAY25", 8), ("F_AMP_N9_NEW_ARRAY_MAY25", 9),
              ("F_AMP_N10_NEW_ARRAY_MAY25", 10), ("F_N11", 11), ("F_N12", 12)):
    s3.append(s3row(nm, "forward", NEXTERA_R1 + "N" * k + AMP_SITE, "barcode sequencing",
                    f"Step 1 amplicon PCR; adds the Nextera Read 1 adapter and a {k} nt UMI"))
s3.append(s3row("REV_BE_1stAmp", "reverse",
                NEXTERA_R2 + "ATAGGGCGAATTGGTAGCTC", "barcode sequencing",
                "Step 1 amplicon PCR; adds the Nextera Read 2 adapter"))

## ---- the two IPL1 HDR repair templates ------------------------------------------
## NOT A TABLE OF THEIR OWN (user, 2026-12-07). Two rows do not earn a supplementary
## number, and this tab already carries eleven oligos that are not genotyping primers --
## the library-amplification and barcode-sequencing sets, which sit here with "-" in every
## primer-specific column. These extend that pattern. The title stays plain
## ("Oligonucleotides used in this study", user 2026-12-08: the longer one was too much);
## the legend is where the last two rows are explained as repair templates.
##
## THEY GO HERE RATHER THAN IN S2 because S2's "Sequence" column holds Benchling links
## while this one holds the sequence itself, and a reader who wants a repair template
## wants the 301 nt, not a link.
##
## WHICH DESIGN, AND WHY THE ASSERTION BELOW. `IPL1_W33X_gblock` names TWO DIFFERENT
## SEQUENCES in that directory: twist_order_301.csv (guide GGCGAATGGGATATTCTCCA, the stop
## installed as CC>TT at chrXVI 157495/157496, PAM left intact) and twist_order_FINAL.csv
## /FINAL_manifest.csv (guide GGTTTCTTTGCTGCGGCGAA, a single C>T at 157495 plus a
## PAM-killing G157486A). Sanger genotyping of the 2026-11-03 colonies settles it: all
## four W33* colonies read TT at 157495/157496 and an unchanged G at 157486, which only
## the 301 design can produce. Its matched control is IPL1_R34silent_CGT_gblock
## (twist_order_R34silent.csv, R34 AGA>CGT at 157492/157494) -- the same guide, and a
## block that FINAL_manifest.csv does not list at all. The guards below pin both
## sequences, so pointing this at the FINAL file stops the build rather than silently
## publishing the template that was designed instead of the one that was used.
GBK = f"{ROOT}/data/external/coupled_crispr/results/ipl1_gblocks"
def gblock(fname, name, must_contain):
    seq = next(r["Sequence"] for r in csv.DictReader(open(f"{GBK}/{fname}"))
               if r["Name"] == name).upper()
    if len(seq) != 301 or must_contain not in seq:
        raise SystemExit(f"S3: {name} in {fname} is not the design the IPL1 colonies "
                         f"carry (expected 301 nt containing {must_contain})")
    return seq
IPL1_GUIDE = "GGCGAATGGGATATTCTCCA"
for nm, fn, key, purpose in (
    ("IPL1_W33X_gblock", "twist_order_301.csv", "ATATTCTTTATGG",
     "CRISPR-HDR repair template installing IPL1 W33* (chrXVI 157495 C>T and 157496 C>T, "
     "codon 33 TGG>TAA); guide " + IPL1_GUIDE),
    ("IPL1_R34silent_CGT_gblock", "twist_order_R34silent.csv", "ATATACGCCATGG",
     "Matched synonymous control for IPL1_W33X_gblock on the same guide (chrXVI 157492 "
     "T>A and 157494 T>G, codon 34 AGA>CGT, no amino-acid change)")):
    s3.append(s3row(nm, "-", gblock(fn, nm, key), "IPL1 HDR repair template", purpose))

sheet("S3 Oligos",
      "Table S3. Oligonucleotides used in this study",
      "Primers are listed as forward/reverse pairs, one pair per amplicon, and each pair "
      "is named by the variant it genotypes rather than by the internal amplicon label. "
      "The final rows are the library-amplification and amplicon-sequencing oligonucleotides. "
      "N denotes a random base: 30 in the cloning reverse primer, which becomes the lineage "
      "barcode, and 6 to 12 in the seven sequencing forward primers, which are pooled so "
      "that the random run serves as both the unique molecular identifier and the "
      "base-diversity stagger. Melting temperature, GC content and product size are not "
      "defined for these and are given as a dash. The last two rows are not oligonucleotides "
      "but the two 301-nt synthetic DNA fragments used as CRISPR-HDR repair templates at "
      "IPL1, each carrying its guide and a 121-bp homology arm.",
      ["Name", "Direction", "Sequence (5'->3')", "Length (nt)", "Tm (°C)",
       "GC (%)", "Variant genotyped", "gEdit (key to table S5)", "Amplicon",
       "Product size (bp)", "Purpose"],
      s3,
      # The second source cited here was results/ste_validation/03_redesign_ste7_primers/
      # ste7_primer_order.csv, a path no tree contains and that nothing in this file ever
      # opened -- s3 is built from validation_primers.csv plus the hardcoded library and
      # sequencing oligos below. It was a reader-visible claim pointing at nothing, which
      # is the seventh of these found in this file; the other six went during the port.
      ["Source: results/11_validation_panel/02_primer_design/validation_primers.csv; the "
       "two repair templates from data/external/coupled_crispr/results/ipl1_gblocks/.",
       "Tm and GC are as reported by the Primer3 design run; all pairs were unique in the genome.",
       "The two repair templates share the guide GGCGAATGGGATATTCTCCA (protospacer "
       "chrXVI:157478-157497, PAM TGG at 157498-157500), so the allele and its synonymous "
       "control are cut at the same base pair and differ only in the template. Neither "
       "alters the PAM; each blocks re-cutting by recoding the seed. Their installed "
       "changes do not overlap: the W33* template alters protospacer positions 18 and 19 "
       "and the control positions 15 and 17."],
      [26, 10, 34, 11, 9, 9, 24, 24, 22, 13, 50],
      fill_cols=("Name", "Sequence (5'->3')", "Length (nt)", "Tm (°C)", "GC (%)",
                 "Product size (bp)"))

# ---------------- S4 Array (legend only; the table itself is a flat file) ----------------
# 357,244 rows would make this workbook tens of MB and slow to open, so S4 ships as a
# gzipped TSV and this tab carries its legend and column dictionary.
A = f"{ROOT}/results/02_screen_design/06_guide_array_table"
num = {r["metric"]: r["value"] for r in csv.DictReader(open(f"{A}/numbers.csv"))}
dic = list(csv.DictReader(open(f"{A}/column_dictionary.csv")))
s4 = [[d["column"], d["description"]] for d in dic]
ws = sheet("S5 Array", "Table S5. Designed guide array",
      "The table itself is table_S5_guide_array.tsv.gz (one row per guide, tab-separated, "
      "gzipped), shipped alongside this workbook. This tab is its legend. Every oligo is "
      f"the constant 5' flank {num['flank5']}, the 20 nt spacer given in the `spacer` "
      f"column, and the constant 3' scaffold {num['flank3']}.",
      ["Column", "Description"], s4,
      [f"Library: {int(num['n_library']):,} guides = {int(num['n_targeting']):,} targeting "
       f"+ {int(num['n_nontargeting_controls']):,} non-targeting controls.",
       f"{int(num['n_oligos_synthesised']):,} oligos were synthesised; the "
       f"{int(num['n_randomer_excluded'])} randomer controls and "
       f"{int(num['n_ade1_excluded'])} ADE1 base-editor control guides are not part of the "
       "screen library and are excluded.",
       f"{int(num['n_passed_activity_filter']):,} passed the activity filter; "
       f"{int(num['n_estimate_recovered']):,} returned a fitness estimate; "
       f"{int(num['n_representative_variants']):,} are representative variants.",
       "Built by analysis/02_screen_design/06_guide_array_table.R."],
      [30, 86])

# ---------------- S5 Arrayed validation panel ----------------
# The two readouts are merged on `label`: both cover the same 20 strains with no
# asymmetry, so splitting them would make a reader cross-reference two tabs to read one
# panel. Variant names come from the same derivation the figures use.
P5 = f"{ROOT}/results/12_replication/05_arrayed_validation_pooled/plate_vs_screen_pooled.csv"
C5 = f"{ROOT}/results/11_validation_panel/04_survival_vs_screen/survival_vs_screen.csv"
G5 = f"{ROOT}/results/11_validation_panel/01_guide_estimates/validation_guide_estimates.csv"
plate = {r["label"]: r for r in csv.DictReader(open(P5))}
col   = {r["label"]: r for r in csv.DictReader(open(C5))}
# The guide each strain was built with. One row per panel strain, so the spacer, its PAM
# and the strand it anneals to are the strain's own guide, not a guide chosen from the
# several the array may carry for the same edit.
guide = {r["label"]: r for r in csv.DictReader(open(G5))}
missing = set(plate) - set(guide)
if missing:
    raise SystemExit(f"panel strains with no guide record: {sorted(missing)}")

## THE SCREEN CALL IS DERIVED HERE, from the screen's own effect and FDR, rather than
## taken from survival_vs_screen.csv's screen_call. That column is the grouping variable
## of the survival Wilcoxon test, so it is binary by construction -- "significantly
## depleted" against "not depleted" -- and printing it in a table made the ten ENRICHED
## variants, every one of them at FDR < 0.05, read as though the screen had found nothing
## in them. The panel is ten depleted and ten enriched, and the table has to say so.
def screen_call(r):
    if float(r["screen_fdr"]) >= 0.05: return "not significant"
    return "significantly depleted" if float(r["screen_pct"]) < 0 else "significantly enriched"

def num(v, nd):
    try: return round(float(v), nd)
    except (TypeError, ValueError): return ""
## PER GENERATION, NOT THE PLATE'S OWN UNIT. plate_vs_screen_pooled.csv carries `rate`,
## `lo` and `hi` as a percentage difference in GROWTH RATE against the control; the
## manuscript quotes the same quantity per generation, which is that number times ln2
## (the generation time cancels), and plgen() in manuscript.Rmd does the conversion for
## the prose. This column was written raw under a "(%/gen)" header, so BEM2 read 7.94
## here against +5.5 in the text, and sat beside a screen column that IS per generation.
## Scaling is linear, so the interval bounds convert the same way.
LN2 = 0.6931471805599453
def gen(v, nd=2):
    try: return round(float(v) * LN2, nd)
    except (TypeError, ValueError): return ""
## FDRs ARE SIGNIFICANT DIGITS, NOT DECIMAL PLACES. Rounding them to four decimals
## printed every FDR below 5e-5 as a literal 0 -- fifteen of the twenty rows, including
## the 1.9e-17 that is the strongest call in the panel -- which reads as a missing value
## rather than as a small number. A string keeps the exponent.
def sig(v, nd=3):
    try: return f"{float(v):.{nd}g}"
    except (TypeError, ValueError): return ""
s5 = []
for lab in sorted(plate, key=lambda L: float(plate[L]["screen_pct"])):
    p_, c_, g_ = plate[lab], col.get(lab, {}), guide[lab]
    s5.append([vname(lab), vgedit(lab), c_.get("worst_conseq", ""), num(p_["screen_pct"], 2),
               sig(p_["screen_fdr"]), screen_call(p_),
               g_["guide"], g_["guidePAM"][len(g_["guide"]):], g_["gstrand"],
               gen(p_["rate"]), gen(p_["lo"]),
               gen(p_["hi"]), p_["n_clone"], sig(p_["p_adj"]),
               p_.get("agree", ""), num(c_.get("survival"), 3),
               num(c_.get("ci_lo"), 3), num(c_.get("ci_hi"), 3)])
# ---------------- S6 Sequenced samples ----------------
## THE TAB THE NUMBERING ALREADY RESERVED. Every sheet from S7 on was labelled one past its
## own citation order -- validation_panel is the sixth table cited and sat in a tab called
## S7 -- because S6 was left for the sequenced-sample table and never built, while
## build_sequencing_samples.py's docstring said it "Feeds the sequenced-samples tab of
## supplementary_tables.xlsx". Adding it here makes the labels and the manuscript's
## first-mention numbering agree again; it is cited where the screen's sequencing is
## described.
##
## THE DEPOSITED 17 ONLY (user, 2026-11-24: "i don't wanna report ones that i'm not
## uploading"). It was briefly built over all 45 pairs on the argument that a reader could
## then check nothing was missing; that was the wrong trade. The other 28 are material this
## paper does not use and is not depositing, so listing them in a supplementary table
## advertises data a reader cannot obtain and invites questions about runs that have
## nothing to do with the results. The full inventory stays in
## data/external/sequencing/sequencing_samples.csv for our own bookkeeping.
##
## Two columns are dropped with them: Deposition (every remaining row is deposited) and
## Notes (empty for all 17 -- it only ever carried the duplicate-run annotations).
SEQ = f"{ROOT}/data/external/sequencing/sequencing_samples.csv"
seqrows = [r for r in csv.DictReader(open(SEQ)) if r["run_accession"]]
if len(seqrows) != 17:
    raise SystemExit(f"S6: expected 17 deposited samples, found {len(seqrows)}")
s6 = [[r["run"], r["batch"], r["sample"], r["experiment"], r["label"], r["role"],
       r["fastq_r1"], r["fastq_r2"], r["bioproject"], r["biosample"], r["run_accession"]]
      for r in seqrows]
sheet("S6 Sequenced samples", "Table S6. Sequenced samples and their archive accessions",
      "The seventeen amplicon FASTQ pairs deposited for this paper: the two base-editor "
      "screen replicates, the Cas9 guide-depletion screen and the glucose transfer, with the "
      "experiment and timepoint each belongs to, its role in the analysis, and its "
      "BioProject, BioSample and SRA run accessions.",
      ["Sequencing run", "Batch", "Sample", "Experiment", "Timepoint", "Role in this paper",
       "FASTQ R1", "FASTQ R2", "BioProject", "BioSample", "SRA run"],
      s6,
      ["Source: data/external/sequencing/sequencing_samples.csv "
       "(build_sequencing_samples.py, from the FASTQ folders, screenprep's batch configs "
       "and reports/sra_submission/accessions.tsv).",
       "Accessions were returned by NCBI on 2026-11-24 under submission SUB16627970.",
       "Timepoint labels are screenprep's own (for example 72gal = 72 h after galactose "
       "induction, 72glu = the uninduced glucose reference), as used by the count model."],
      [14, 10, 20, 26, 12, 38, 30, 30, 14, 14, 14])

sheet("S7 Validation panel", "Table S7. Individually reconstructed variants: two independent readouts",
      "The 20 variants rebuilt one at a time, ordered by screen effect: ten significantly "
      "depleted and ten significantly enriched. The guide each strain was built with is "
      "given here, so a row carries the variant, the reagent that installs it and both "
      "readouts. Plate-reader growth rate and colony formation are separate assays of the "
      "same strains. Growth rate is contrasted against a control that itself carries the "
      "base editor, so the editor's own cost is not charged to the variant.",
      ["Variant", "gEdit (key to table S5)", "Consequence", "Screen effect (%/gen)", "Screen FDR",
       "Screen call", "Guide spacer (5'->3')", "PAM", "Guide strand",
       "Plate growth rate (%/gen)", "Rate 95% lo", "Rate 95% hi", "n wells",
       "Rate Padj", "Direction agrees", "Colony formation (induced/uninduced)",
       "Colony 95% lo", "Colony 95% hi"],
      s5,
      ["Sources: 12_replication/08_arrayed_validation_pooled/plate_vs_screen_pooled.csv; "
       "11_validation_panel/05_survival_vs_screen/survival_vs_screen.csv; "
       "11_validation_panel/01_guide_estimates/validation_guide_estimates.csv.",
       "Screen call is FDR < 0.05 and the sign of the effect, on the screen's own callset.",
       "The spacer is the 20 nt protospacer as synthesised; the PAM is genomic and is not "
       "part of the oligo. Each guide is cloned into GG203 (table S2); the constant flanks "
       "are in the table S5 legend.",
       "Rate Padj is the plate project's own Welch contrast against the editor-only control, "
       "adjusted across every contrast on the plate."],
      [24, 24, 16, 20, 12, 22, 24, 8, 12, 22, 12, 12, 9, 11, 15, 30, 13, 13])

# ---------------- S8 Sanger genotyping ----------------
SANGER = f"{ROOT}/results/11_validation_panel/05_sanger_genotyping/per_colony_calls.csv"
rows6 = list(csv.DictReader(open(SANGER)))
s6 = [[vname(r["label"]), vgedit(r["label"]), r["colony_id"], r["run"], r["call"], r["aa_change"],
       r["n_intended"], r["n_intended_scored"], num(r["edit_frac_mean"], 3),
       r["bystander_window"], r["bystander_proto"], r["bystander_pam"],
       num(r["mean_Q"], 1)]
      for r in sorted(rows6, key=lambda r: (r["label"], r["colony_id"]))]
sheet("S8 Sanger genotyping", "Table S8. Sanger genotyping of individual colonies",
      "One row per sequenced colony. Calls: EDITED = the complete programmed haplotype; "
      "PARTIAL_MULTI = some but not all intended bases; MIXED = not clonal; WILDTYPE = no "
      "edit; UNRESOLVED = read could not be scored.",
      ["Variant", "gEdit (key to table S5)", "Colony", "Run", "Call", "Amino-acid change", "Intended edits",
       "Intended edits scored", "Mean edit fraction", "Bystanders in window",
       "Bystanders in protospacer", "Bystanders in PAM", "Mean Phred Q"],
      s6,
      [f"Source: 11_validation_panel/06_sanger_genotyping/per_colony_calls.csv "
       f"({len(rows6)} colonies across {len({r['label'] for r in rows6})} targets).",
       "Four of the 20 panel guides are absent: ACT1, CYR1, RPO21 and SMC2 yielded under 3% "
       "of the colonies seen without induction, so there were too few to genotype. That is "
       "the result for those guides, not missing data."],
      [24, 24, 10, 12, 16, 18, 10, 12, 13, 13, 15, 13, 11])

# ---------------- S8 HDR reconstruction ----------------
# Both templates are per-HOUR natural-log rates, so both convert to % per generation with the
# same factor (_scaffolds/units.R: s_per_gen = estimate * 2.8). The HDR effect
# is `delta`, each variant against a synonymous template cutting at the same site, which
# is why it is a contrast and not a raw estimate.
HPG = 2.8
H7 = f"{ROOT}/results/12_replication/03_coupled_crispr/cch_vs_be_per_variant.csv"
rows7 = list(csv.DictReader(open(H7)))
BIN_ORDER = ["marginal", "weak", "moderate", "strong", "top10"]
def fnum(v):
    try: return float(v)
    except (TypeError, ValueError): return None
def pg(v):
    x = fnum(v); return "" if x is None else round(x * HPG * 100, 2)
s7 = []
for r in sorted(rows7, key=lambda r: (BIN_ORDER.index(r["be_tranche"])
                                      if r["be_tranche"] in BIN_ORDER else 99,
                                      r["gene"])):
    be, hd = fnum(r["be_est"]), fnum(r["delta"])
    agree = "" if (be is None or hd is None) else ((be > 0) == (hd > 0))
    s7.append([r["aa"] or r["gene"], r["gUID"], r["gene"], r["GENEID"], r["CONSEQUENCE"],
               r["essentiality"], r["be_tranche"],
               round(fnum(r["be_per_gen"]) * 100, 2) if fnum(r["be_per_gen"]) is not None else "",
               r["be_FDR_min"], r["n_be_guides"],
               pg(r["delta"]), pg(r["se.delta"]),
               round(fnum(r["z"]), 2) if fnum(r["z"]) is not None else "",
               r["p"], r["q"], agree, r["cch_rep"] == "TRUE"])
sheet("S9 HDR reconstruction", "Table S9. Variants re-made by CRISPR-directed homologous recombination",
      "The 109 depleted variants reconstructed from a repair template, which has no editing "
      "window and installs no bystander edits, so it tests the same variant by a route that "
      "shares none of base editing's failure modes. Each is contrasted against a synonymous "
      "template cutting at the same site. Both are reported as % per generation.",
      ["Variant", "gUID", "Gene", "Systematic", "Consequence", "Essentiality", "Effect-size bin",
       "Base-editing effect (%/gen)", "Base-editing FDR", "n BE guides",
       "HDR effect (%/gen)", "HDR SE (%/gen)", "HDR z", "HDR P", "HDR Padj",
       "Direction agrees", "Independently significant"],
      s7,
      ["Source: 12_replication/03_coupled_crispr/cch_vs_be_per_variant.csv.",
       "Effect-size bins run marginal < weak < moderate < strong < top10, sampled across the "
       "screen's range so that agreement can be read against effect size rather than pooled.",
       "Per-generation conversion is estimate x 2.8 h (_scaffolds/units.R), applied "
       "identically to both."],
      [20, 34, 12, 13, 16, 14, 14, 20, 16, 11, 18, 16, 9, 12, 12, 15, 20])

# ---------------- S9 Predictor AUROC ----------------
A8 = f"{ROOT}/results/07_coding_biology/04_predictor_auroc/auroc.csv"
rows8 = list(csv.DictReader(open(A8)))
SUBST = {"SIFT", "PROVEAN", "ESM1b", "Evo2", "FoldX \u0394\u0394G"}
STRAT = ["essential", "non-essential", "pooled"]
LAB = {"Evo2": "Evo 2", "alignment diversity": "amino-acid diversity"}
s8 = []
for st in STRAT:
    for r in sorted([x for x in rows8 if x["stratum"] == st],
                    key=lambda x: -float(x["auc"])):
        s8.append([st, LAB.get(r["label"], r["label"]), r["family"],
                   "substitution" if r["label"] in SUBST else "position",
                   r["predictor"], int(r["n"]), int(r["n_dep"]),
                   round(float(r["auc"]), 3), round(float(r["auc_lo"]), 3),
                   round(float(r["auc_hi"]), 3),
                   float(r["p_mwu"]), float(r["p_mwu_BH"])])
sheet("S10 Predictor AUROC",
      "Table S10. Discrimination of each variant-effect predictor, by gene essentiality",
      "Area under the ROC curve for separating depleted from non-depleted nonsynonymous "
      "variants, with DeLong 95% intervals; 0.5 is no discrimination. Within each "
      "stratum predictors are ordered by AUROC. Scored level distinguishes predictors "
      "that score the particular amino-acid substitution from those that score the "
      "residue and so cannot separate two substitutions at the same site.",
      ["Stratum", "Predictor", "Family", "Scored level", "Source column",
       "n variants", "n depleted", "AUROC", "AUROC 95% lo", "AUROC 95% hi",
       "Mann-Whitney P", "Mann-Whitney Padj"],
      s8,
      ["Source: 07_coding_biology/03g_predictor_auroc/auroc.csv.",
       "AUROC rather than a depletion rate in the most-damaging bin, because several of "
       "these predictors saturate: phyloP's top quartile is a single tied value, so a "
       "bin-based contrast would partly measure where the bin edge fell.",
       "Padj is Benjamini-Hochberg across the predictors within a stratum."],
      [14, 22, 20, 14, 22, 11, 11, 9, 13, 13, 16, 18])

## Numeric rounding that tolerates a blank cell. Used by S11 onward.
def f2(v, nd=2):
    try: return round(float(v), nd)
    except (TypeError, ValueError): return ""

# ---------------- S11 Noncoding subclass vs nonsynonymous ----------------
# THE TWELVE COMPARISONS BEHIND ONE SENTENCE. The noncoding section says promoter
# variants in essential genes are the only noncoding subclass depleted more often than
# nonsynonymous variants in the same genes; the second half of that claim is a statement
# about twelve tests at once, and until now eleven of them shipped nowhere.
#
# A TABLE RATHER THAN A FOREST PLOT (user, 2026-12-07). The figure that carried this
# until now, figS_nc_vs_nonsyn.R, showed odds ratios with intervals but no denominators,
# so a reader could not see that intron rests on 182 variants while the promoter row
# rests on 1,757 -- which is the whole reason intron's interval is wide. A table carries
# the counts and the test in the same place.
#
# THE REPORTED TEST ONLY. Fisher's exact on the subclass against the nonsynonymous
# reference within the same essentiality class, BH-adjusted across all twelve. The source
# CSV also carries an editing-covariate-adjusted LRT (`or_cov`, `wald_q_cov`); it is a
# sensitivity analysis the text does not quote, and it is deliberately not shown here
# (user, 2026-12-07). It disagrees with the Fisher test in one cell -- the non-essential
# promoter row clears the rule at Padj 0.031 under adjustment and not at all without it
# -- so printing it beside the sentence it qualifies would raise a question the paper
# does not take up.
NCVS = f"{ROOT}/results/08_noncoding/03_subclass_rate_adjustment/subclass_vs_nonsynonymous.csv"
NCVS_LAB = {"promoter \u2264250 bp": "promoter 0-250 bp"}
s11 = []
for r in sorted(csv.DictReader(open(NCVS)),
                key=lambda r: (r["essential"] != "TRUE", -float(r["or"]))):
    s11.append(["essential" if r["essential"] == "TRUE" else "non-essential",
                NCVS_LAB.get(r["label"], r["label"]),
                int(r["n"]), int(r["n_dep"]), f2(r["pct"]),
                int(r["ref_n"]), int(r["ref_dep"]), f2(r["ref_pct"]),
                f2(r["or"], 3), f2(r["lo"], 3), f2(r["hi"], 3),
                sig(r["p"]), sig(r["q"])])
if len(s11) != 12:
    raise SystemExit(f"S11: expected 12 comparisons, found {len(s11)}")
_up = [x for x in s11 if x[8] > 1 and float(x[12]) < 0.05]
if len(_up) != 1 or _up[0][1] != "promoter 0-250 bp" or _up[0][0] != "essential":
    raise SystemExit("S11: the legend says the essential promoter row is the only "
                     f"subclass above the nonsynonymous rate; found {[(x[0], x[1]) for x in _up]}")
sheet("S11 Noncoding vs nonsyn",
      "Table S11. Each noncoding subclass against the nonsynonymous rate in genes of the "
      "same essentiality class",
      "The twelve comparisons behind the statement that promoter variants in essential "
      "genes are the only noncoding subclass depleted more often than nonsynonymous "
      "variants in the same genes. Within each essentiality class every noncoding "
      "subclass is tested against the nonsynonymous variants in genes of that class, "
      "which is why the reference counts repeat down each block. Ordered by odds ratio, "
      "essential genes first.",
      ["Gene class", "Noncoding subclass", "n variants", "n depleted", "% depleted",
       "n nonsynonymous", "n nonsynonymous depleted", "% nonsynonymous depleted",
       "Odds ratio", "OR 95% lo", "OR 95% hi", "Fisher P", "Fisher Padj"],
      s11,
      ["Source: 08_noncoding/03_subclass_rate_adjustment/subclass_vs_nonsynonymous.csv, "
       "built by analysis/08_noncoding/03_subclass_rate_adjustment.R.",
       "Depleted means FDR < 0.05 and a negative effect, the same call the rest of the "
       "paper uses. Intervals are exact (Fisher) and unadjusted; Padj is "
       "Benjamini-Hochberg across all twelve comparisons.",
       "The promoter class is the pooled 0-250 bp class the noncoding section reports, "
       "not the 0-100 / 100-250 split the annotation carries. Functional RNA genes are "
       "absent because the essentiality annotation covers protein-coding genes only.",
       "Eight of the twelve are significant in the opposite direction, depleted less "
       "often than nonsynonymous variants in the same genes."],
      [14, 20, 11, 12, 12, 17, 24, 24, 11, 11, 11, 12, 13])

# ---------------- S12 Gene scores ----------------
# THE GENE SCORE ITSELF, which the gene-level section rests on and which shipped nowhere
# until now: the section quotes three counts and fig. S19 draws 20 of 5,919 genes.
#
# THIS IS THE UNFILTERED GALACTOSE FIT. The by-condition refit of this estimator is
# variants measured in BOTH conditions, which is a subset, so the two tables' galactose
# columns are not identical -- they agree to a median of 0.003 %/gen but 93 genes move
# more than 0.05 and ERG25 moves 5.5. That is why they are two tables and not one with
# two galactose columns: a reader looking up a gene should not have to decide which of
# two identically named columns to believe. Each table's legend says which fit it is.
#
# BOTH CLASSES ARE GIVEN. The score is a balanced combination of a nonsynonymous and a
# truncating class, so a gene with a surprising score is read by looking at which class
# carries it and on how many variants.
GS = f"{ROOT}/results/06_gene_level/02_gene_score/class_balanced_gene_score.csv"
s10 = []
for r in sorted(csv.DictReader(open(GS)), key=lambda r: float(r["gene_effect"])):
    s10.append([r["alias"], r["GENEID"], "yes" if r["essential"] == "TRUE" else "no",
                f2(r["pct_per_gen"]), f2(float(r["se_effect"]) * HPG * 100, 3),
                f2(r["z"], 1), sig(r["p"]), sig(r["padj"]),
                r["n_classes"], int(r["n_nonsynonymous"] or 0), f2(r["pct_nonsyn"]),
                int(r["n_stop_gained"] or 0), f2(r["pct_stop"])])
sheet("S12 Gene scores", "Table S12. Class-balanced gene scores in galactose",
      "One row per gene: the nonsynonymous variants and the premature stops in that gene "
      "pooled within each class and then combined with equal weight, so the score is not "
      "driven by how many variants of each kind the library happened to tile. Both classes "
      "are given beside the score. Fit on every scored variant in the galactose screen; "
      "the by-condition refit is emitted by 02b but no longer ships as a table.",
      ["Gene", "Systematic", "Essential", "Gene score", "SE", "z",
       "P", "Padj", "Classes scored", "n nonsynonymous", "Nonsynonymous score",
       "n premature stop", "Premature stop score"],
      s10,
      ["Source: 06_gene_level/09_class_balanced_gene_score/class_balanced_gene_score.csv.",
       "Scores are the fitted growth-rate difference, scaled as the figures scale it: "
       "the log rate per hour multiplied by 2.8 h and by 100. The score is an "
       "equal-weighted composite of a gene's nonsynonymous and premature-stop classes, not "
       "the growth rate of a strain, so it carries no unit.",
       "z and P test the gene score against zero, not against a typical gene. Padj is "
       "Benjamini-Hochberg across all genes scored.",
       "A class needs two variants to count; a gene with one class scored carries that class "
       "alone."],
      [12, 12, 10, 14, 12, 8, 12, 12, 11, 14, 18, 15, 18])

# ---------------- S13 Variant effects by condition (legend only) ----------------
# 308,214 rows, so it ships as a gzipped tab-separated file beside the workbook and this
# tab is its legend, the same arrangement the guide array uses. Written by
# 12_replication/02b_carbon_source_comparison.R, which is also what computes the
# section's counts, so the file and the prose cannot diverge.
VC = f"{ROOT}/results/12_replication/01_carbon_source_comparison"
vc_dict = [
  ("ALIAS", "Standard gene name; empty for variants outside a named gene"),
  ("change", "Amino-acid change, for coding variants"),
  ("change_label", "The change as the figures label it"),
  ("CONSEQUENCE", "nonsynonymous, stop_gained, synonymous or noncoding"),
  ("cls", "Consequence, with noncoding split into its regulatory subclass"),
  ("essential", "Whether the gene is essential"),
  ("pct_gal", "Fitness effect in galactose, % per generation"),
  ("FDR_gal", "Benjamini-Hochberg FDR in galactose"),
  ("pct_glu", "Fitness effect in glucose, % per generation"),
  ("FDR_glu", "Benjamini-Hochberg FDR in glucose"),
  ("pct_delta", "Glucose minus galactose, % per generation"),
  ("z_d", "z for the between-condition difference"),
  ("FDR_d", "Benjamini-Hochberg FDR for the between-condition difference"),
  ("class", "glucose-specific, galactose-specific, significant in both, or no condition difference"),
  ("guide", "Spacer of the guide that installs the variant, the key to table S5"),
]
vcn = {}
for r in csv.DictReader(open(f"{VC}/numbers.csv")):
    vcn[r["metric"]] = r["value"]
sheet("S13 Variant conditions", "Table S13. Variant effects in galactose and in glucose",
      "The table itself is table_S13_variant_condition.tsv.gz (one row per variant, "
      "tab-separated, gzipped), shipped alongside this workbook. This tab is its legend. "
      "Cells were grown in galactose for 48 h with the editor induced and then "
      "transferred to glucose, so both conditions measure the same installed variants and the "
      "difference is attributable to the carbon source rather than to editing.",
      ["Column", "Description"], [[c, d] for c, d in vc_dict],
      [f"{int(vcn['n_delta_sig']):,} variants differ significantly between conditions "
       f"(FDR < 0.05): {int(vcn['n_glu_specific']):,} with an effect in glucose and not "
       f"in galactose, {int(vcn['n_gal_specific']):,} the other way round.",
       "Effects are % per generation, each condition converted on its own generation time: 2.8 h "
       "in galactose and 2.4 h in glucose, the latter measured by plate reader on the "
       "editor-carrying control strain in each carbon source. The between-condition test "
       "is computed on the per-hour rates, where both conditions share a unit, so the callset "
       "does not depend on either constant.",
       "The 980 non-targeting controls carry no variant and are not in this file.",
       "Built by analysis/12_replication/01_carbon_source_comparison.R."],
      [18, 86])

# ---------------- S14 Pathways enriched for condition-dependent variants ----------------
#
# THREE SETS SHIP, not just the two the Results quote. The pooled set is the instrument an
# earlier draft used, and it FAILS on the Ras term (adjusted permutation P 0.159 against
# 0.0023 when the directions are split) because the galactose-specific hits run at 2.5x
# the glucose-specific rate and become most of the background a glucose term is tested
# against. Shipping it is what lets a reader check that the split was necessary rather
# than chosen.
#
# TWO NULLS PER ROW AND BOTH ARE KEPT. The hypergeometric draws variants as if they were
# independent and they are not: four genes supply the ten Ras variants, so it reads
# 1.4e-05 where the coverage-matched permutation reads 0.0023. It is in the table as the
# anticonservative comparison, never as the quoted value.
#
# THE HIT GENES ARE NAMED IN EVERY ROW because these sets NEST. Twenty-one glucose-specific
# terms carry only thirteen distinct gene sets, and the three that tie at the top are
# CYR1/GPB2/IRA1/IRA2, GPB2/IRA1/IRA2 and GPB2/IRA1/IRA2/SEC7. Without the gene column a
# reader counts twenty-one findings.
PW = f"{ROOT}/results/12_replication/02_condition_pathway_enrichment/pathway_enrichment.csv"
SETLBL = {"glucose-specific": "Glucose-specific", "galactose-specific": "Galactose-specific",
       "any direction": "Either direction (pooled)"}
pw_rows = []
for r in csv.DictReader(open(PW)):
    fold = float(r["pct"]) / float(r["pct_background"]) if float(r["pct_background"]) else ""
    pw_rows.append([SETLBL.get(r["set"], r["set"]), r["term"], r["GO"],
                    int(r["n_genes"]), int(r["n_var"]), int(r["k"]),
                    f2(r["exp_k"]), f2(fold, 1) if fold != "" else "",
                    int(r["n_genes_hit"]), r["genes_hit"],
                    sig(r["p_perm_k"]), sig(r["fdr_perm_k"]),
                    sig(r["p_hyper"]), sig(r["fdr_hyper"]), int(r["B_total"])])
pw_rows.sort(key=lambda x: (list(SETLBL.values()).index(x[0]) if x[0] in SETLBL.values() else 9,
                            # index 11 = "Permutation FDR (variants)". It was 12 until
                            # the gene-test columns came out on 2026-12-18; a positional
                            # sort key has to move with them or it silently sorts on the
                            # wrong column.
                            float(str(x[11]).replace("<", "").replace("×10", "e")
                                  if str(x[11])[:1].isdigit() else 1)))
sheet("S14 Condition pathways",
      "Table S14. Pathways enriched for condition-dependent variants",
      "Every Gene Ontology biological-process and molecular-function term carrying at least "
      "three condition-dependent variants in the set being tested, tested for an excess of "
      "condition-dependent protein-altering (missense and nonsense) variants; synonymous and noncoding variants are excluded from both the hits "
      "and the background. The null draws whole "
      "genes matched on how many scored variants the library tiles in them, so a pathway "
      "cannot qualify by being made of long genes. Terms nest, so a gene counts toward "
      "every ancestor of the term it is annotated to and rows are not independent findings; "
      "the genes carrying the variants are named in each row so the overlap is visible.",
      ["Variant set", "Pathway", "GO", "Genes in pathway", "Variants tested",
       "Condition-dependent variants", "Expected", "Fold enrichment",
       "Genes with a hit", "Genes carrying the variants",
       "Permutation P", "Permutation FDR",
       "Hypergeometric P", "Hypergeometric FDR", "Permutation draws"],
      pw_rows,
      ["Source: 12_replication/02_condition_pathway_enrichment.R.",
       "Quote the permutation columns. The hypergeometric treats variants within a gene as "
       "independent, which they are not, and overstates by up to two orders of magnitude.",
       "Genes with a hit is a count, not a test. A term whose variants fall in one or two "
       "genes rests on those genes however small its P, and the genes are named beside it.",
       "A permutation P cannot fall below 1/(draws + 1). Terms at the floor received a "
       "further 20,000 draws, pooled with the first 2,000, so the floor varies by row and "
       "the draw count is given.",
       "The pooled set is reported for comparison and is not the basis of any claim in the "
       "text: pooling the directions raises the background rate and loses the "
       "glucose-specific signal."],
      [24, 46, 12, 11, 11, 13, 10, 11, 11, 34, 13, 13, 13, 13, 11])

# ---------------- S15 Opposing-effect gene enrichment ----------------
# The functional enrichment of the 76 genes carrying variants with opposing effects.
#
# THE PERMUTATION IS THE REPORTED TEST, with the hypergeometric kept beside it as a
# column (user, 2026-10-12). A gene enters the candidate set only if the screen tiled
# enough variants in it to call effects in both directions, so the gene universe is not
# uniform in coverage and a hypergeometric P is optimistic for exactly the well-covered
# terms this analysis is about. 35_panel_criterion_go.R draws coverage-matched null sets;
# the expected count and the leading Padj come from those, and the hypergeometric Padj is
# shown so the difference between the two is visible rather than argued about.
GO = f"{ROOT}/results/09_gof_biology/07_panel_criterion_go/go_terms.csv"
ONT = {"BP": "biological process", "MF": "molecular function"}
s13, s13_sig = [], 0
for r in sorted(csv.DictReader(open(GO)), key=lambda r: float(r["q_perm_all"])):
    s13.append([r["GO"], r["term"], ONT.get(r["ontology"], r["ontology"]),
                int(r["fg_hits"]), int(r["fg_n"]), float(r["null_mean"]),
                int(r["bg_hits"]), int(r["bg_n"]),
                sig(r["q_perm_all"]), sig(r["q_hyper"]), r["genes"]])
    s13_sig += float(r["q_perm_all"]) < 0.05
sheet("S15 Opposing-effect terms",
      "Table S15. Functional enrichment of the genes carrying variants with opposing effects",
      "Gene Ontology terms tested against the 76 genes that carry three or more "
      "significant protein-altering variants including at least one in each direction. "
      "The expected count and the reported Padj come from coverage-matched permutations: "
      "a gene can only enter the candidate set if the screen tiled enough variants in it "
      "to see both directions, so the null is drawn from genes the screen could have "
      "called the same way rather than from the genome at large. The hypergeometric "
      "adjustment against the same background is given alongside.",
      ["GO ID", "Term", "Ontology", "Genes in set", "Candidate genes",
       "Expected (permutation)", "Genes in background", "Background genes",
       "Padj (permutation)", "Padj (hypergeometric)", "Genes"],
      s13,
      ["Source: 09_gof_biology/35_panel_criterion_go/go_terms.csv.",
       ## counted from the table rather than typed: this read "47 of the 129" for three
       ## ontology/annotation changes after it stopped being true
       f"Ordered by the permutation Padj, Benjamini-Hochberg across all terms tested. "
       f"{s13_sig} of the {len(s13)} terms reach Padj < 0.05 on that test.",
       "Where the two columns disagree, the permutation is the one to read: the "
       "hypergeometric treats every scored gene as equally likely to be a candidate, "
       "which the coverage of the screen does not support."],
      [12, 44, 18, 12, 14, 18, 17, 14, 16, 18, 60])

# ---------------- S-platform: base-editor platform optimisation ----------------
# Two independent comparisons read out on the same ADE1 reporter: plasmid origin
# (centromeric against 2-micron) and guide promoter (Pol III against a Pol III-tRNA
# hybrid). Both are red-fraction contrasts, so they belong in one table.
WL = f"{ROOT}/data/external/wetlab"
s9 = []
for r in csv.DictReader(open(f"{WL}/optimization_tests_origin.csv")):
    s9.append(["Plasmid origin", r["condition"],
               "centromeric (CEN/ARS)" if r["condition"] == "CEN" else "2-micron",
               int(r["gal_red"]), int(r["gal_white"]), int(r["gal_total"]),
               round(100 * float(r["red_fraction"]), 1), int(r["glu_total"])])
NAME = {"SP58_no_tRNA": "standard Pol III promoter",
        "GG204_tRNA": "Pol III-tRNA hybrid promoter"}
for r in csv.DictReader(open(f"{WL}/optimization_tRNA.csv")):
    s9.append(["Guide promoter", r["construct"], NAME.get(r["construct"], ""),
               int(r["red"]), int(r["white"]), int(r["total"]),
               round(100 * float(r["red_fraction"]), 1), ""])
sheet("S4 Platform optimisation",
      "Table S4. Base-editor platform optimisation",
      "Two comparisons made while building the platform, both read out as the fraction "
      "of red colonies using the ADE1 stop-codon reporter: the plasmid origin of "
      "replication, and the promoter driving the guide. Red fraction is scored on "
      "galactose, with the uninduced glucose plate counted alongside as the editor-off "
      "control where one was plated.",
      ["Comparison", "Construct", "Description", "Red colonies", "White colonies",
       "Total scored (galactose)", "Red (%)", "Total scored (glucose)"],
      s9,
      ["Sources: data/wetlab/optimization_tests_origin.csv; data/wetlab/optimization_tRNA.csv.",
       "The reporter is the ADE1 guide carried on GG204 (table S2); ade1 colonies "
       "accumulate a red pigment, so the red fraction reports editing.",
       "A centromeric backbone was chosen for the library to minimise cell-to-cell "
       "variation in copy number, despite the slightly higher red fraction on 2-micron."],
      [16, 18, 30, 14, 15, 22, 10, 20])

# ---------------- S17 Natural variants ----------------
# The 1,014 segregating variants the purifying-selection section counts: single focal
# edit, FDR < 0.05, both directions.
#
# NOT candidate_causal_variants.csv from the same results directory. That file is the
# all-guides stratum and depleted only, so it carries neither this count nor the 17
# enriched variants, and a reader sent there would not be able to reconcile it with the
# sentence. Built by the same script; the two files answer different questions.
#
# ONE EDITED BASE MEANS ONE CHANGED CODON, so the residue columns pair exactly here.
# Elsewhere REFAA/VARAA are concatenated across a multi-codon span and must not be read
# positionally.
NV = f"{ROOT}/results/10_natural_variants/01_purifying_selection/significant_natural_variants.csv"
NC_LAB = {"promoter_0_250": "promoter 0-250 bp", "five_prime_UTR": "5' UTR",
          "intron": "intron", "noncoding_gene": "noncoding RNA",
          "three_prime_UTR": "3' UTR", "downstream": "downstream",
          "upstream_distal": "upstream distal"}
def aa_change(r):
    ## NO RESIDUE CHANGE FOR SYNONYMOUS. 01_purifying_selection.R now writes REFAA and
    ## VARAA empty there, because the two are equal by definition and "L172L" states the
    ## definition rather than the variant. Guarding on both means the column is empty for
    ## synonymous and noncoding rows alike.
    if not r["aa_pos"] or not r["REFAA"] or not r["VARAA"]:
        return ""
    return f'{r["REFAA"]}{r["aa_pos"]}' + ("stop" if r["VARAA"] == "*" else r["VARAA"])
s14 = []
for r in sorted(csv.DictReader(open(NV)), key=lambda r: float(r["estimate"])):
    s14.append([r["ALIAS"], r["model_gene_id"], r["vcf_id"], r["CONSEQUENCE"],
                aa_change(r), NC_LAB.get(r["noncoding_subset"], r["noncoding_subset"]),
                f2(r["esm1b_score_min"], 3) if r["esm1b_score_min"] else "",
                f2(float(r["estimate"]) * HPG * 100),
                f2(float(r["std.error"]) * HPG * 100, 3),
                sig(r["FDR"]), sig(r["MAF"]), int(r["AC"]),
                int(r["n_het"]), int(r["n_hom"]),
                {"TRUE": "yes", "FALSE": "no"}.get(r["essential"], "")])
sheet("S17 Natural variants",
      "Table S17. Naturally occurring variants with significant fitness effects",
      "Every variant that segregates among the 3,034 sequenced isolates, was installed "
      "by a guide carrying exactly one cytosine in the canonical editing window, and "
      "reached FDR < 0.05 in the screen. Ordered by effect, most depleting first. "
      "Allele frequencies are from the sequenced panel, not from the screen.",
      ["Gene", "Systematic name", "Variant", "Consequence", "Residue change",
       "Noncoding subclass", "ESM1b", "Effect (%/gen)", "SE (%/gen)", "FDR", "MAF",
       "Allele count", "Heterozygous carriers", "Homozygous carriers", "Essential"],
      s14,
      [f"{len(s14):,} variants: "
       f"{sum(1 for x in s14 if x[7] < 0):,} reduced growth and "
       f"{sum(1 for x in s14 if x[7] > 0):,} increased it.",
       "ESM1b scores an amino-acid substitution, so it is given for nonsynonymous "
       "variants only, and no residue change is given for synonymous variants, where the "
       "two residues are equal by definition.",
       "Carrier counts are from the population call set and distinguish what the allele "
       "count cannot: a variant at the same allele count can be carried by heterozygotes "
       "alone or by homozygous isolates. The promoter subclass is the 0-250 bp class the "
       "noncoding section reports, not the 0-100 / 100-250 split the annotation carries.",
       "Restricting to a single cytosine in the editing window is what lets each "
       "guide's effect be attributed to one predicted C-to-T substitution; the "
       "all-guides set is larger and is not what the text counts.",
       "Gene is blank where the variant lies outside an annotated open reading frame "
       "and no alias is assigned.",
       "Built by analysis/10_natural_variants/01_purifying_selection.R."],
      [12, 16, 24, 16, 14, 18, 10, 13, 11, 11, 11, 12, 20, 20, 10])


# ---------------- S16 coupled-CRISPR IPL1 genotyping ----------------
# IT IS S16 AND NOT S17 BECAUSE OF WHERE IT IS FIRST CITED. Table numbers in this paper
# run in order of first citation -- S1-S4 at line 109, then 114, 132, 176, 181, 190, 265,
# 289, 338, 383, 387, 402, 427 -- with no exception. This table is first cited in the
# IPL1 paragraph of the results, which sits at line 414, between S15 (402) and the
# natural-variants table (427). So it takes 16 and natural variants moves to 17.
# Renumbering natural variants costs two edits in the document: its one body citation
# and its caption. Do not find-and-replace "S16" to do it -- FIGURE S16 is a different
# object, cited at lines 325 and 2116, and a blanket replace breaks it.
# A SEPARATE TABLE FROM S8, not extra rows in it. S8 is the base-edited panel: its
# columns are edit fractions, intended-edit counts and bystanders in the protospacer,
# all of which presuppose a base editor and an editing window. These colonies were
# repaired from a synthetic template after a Cas9 cut, so none of those columns mean
# anything for them and the only question is which of the two templates they carry.
# Forcing them into S8 would have put eight rows of blanks under half its headings.
HDRG = f"{ROOT}/results/11_validation_panel/11_ipl1_hdr_genotyping/per_colony_calls.csv"
rows17 = list(csv.DictReader(open(HDRG)))
CALL17 = {"NONSENSE_TEMPLATE": "W33* template",
          "SILENT_TEMPLATE": "synonymous template",
          "WILD_TYPE": "unedited", "LOW_QUALITY": "not scored", "OTHER": "other"}
ARM17 = {"nonsense": "W33* (TGG>TAA, codon 33)",
         "silent": "synonymous (AGA>CGT, codon 34)"}
s17 = [[r["sample"], ARM17.get(r["arm"], r["arm"]),
        "control" if r["is_control"] == "TRUE" else "colony",
        CALL17.get(r["call"], r["call"]),
        r["base_157492"], r["base_157494"], r["base_157495"], r["base_157496"],
        f"{r['aln_start']}-{r['aln_end']}", int(r["n_scored"]),
        int(float(r["q_min_programmed"])), int(r["n_other_mismatches"])]
       for r in sorted(rows17, key=lambda r: (r["arm"], r["sample"]))]
sheet("S16 IPL1 HDR genotyping",
      "Table S16. Sanger genotyping of the coupled-CRISPR IPL1 colonies",
      "One row per sequenced colony from the individual CRISPR-directed homologous "
      "recombination reconstruction of IPL1 W33*. Both repair templates were cut by the "
      "same guide, so the comparison between them isolates the stop codon. The four "
      "programmed positions are given as the base actually called in the trace; the "
      "sacCer3 reference reads T, T, C, C.",
      ["Colony", "Template transformed", "Type", "Genotype called",
       "chrXVI:157492", "chrXVI:157494", "chrXVI:157495", "chrXVI:157496",
       "Aligned span (chrXVI)", "Bases scored", "Minimum Phred at programmed positions",
       "Other differences from reference"],
      s17,
      [f"{sum(1 for r in rows17 if r['is_control'] != 'TRUE')} colonies and "
       f"{sum(1 for r in rows17 if r['is_control'] == 'TRUE')} untransformed controls. "
       "Every colony carried the template it was given and the controls read wild type.",
       "Other differences counts high-quality positions across the aligned amplicon that "
       "disagree with sacCer3, excluding the four programmed positions and a 15-base "
       "margin at each end of the read. The margin matters: without it two traces, the "
       "only two reaching chrXVI:157262, each report a difference at that position and "
       "no other colony scores it at all, which is trace-start noise rather than a "
       "variant.",
       "Built by analysis/11_validation_panel/11_ipl1_hdr_genotyping.R from the traces "
       "in data/external/sanger/nov0326_ipl1_hdr, which are deposited, with a manifest, "
       "as table_S16_sanger_traces.zip."],
      [18, 28, 10, 20, 14, 14, 14, 14, 20, 12, 18, 18])


## S15 and S16 (occurrence-by-effect and present-vs-absent) were removed on
## 2026-10-19: the manuscript no longer cites either, and an uncited supplementary
## table is an orphan. 01_purifying_selection.R and 01b_natural_occurrence_by_effect.R
## still emit the CSVs they were built from.
## TAB ORDER IS TABLE ORDER. The platform-optimisation tab is built last because its
## inputs are the wet-lab CSVs, but it is table S4: manuscript.Rmd cites strains,
## plasmids, primers and platform optimisation together at the top of the results, so
## those four are minted S1-S4 before the guide array is first mentioned. Sorting on the
## tab name puts it where its number says it goes.
wb._sheets.sort(key=lambda ws: int(ws.title.split()[0][1:]))

wb.save(OUT)
print("wrote", OUT)
for ws in wb:
    print(f"  {ws.title:<14} rows={ws.max_row:<5} cols={ws.max_column}")
