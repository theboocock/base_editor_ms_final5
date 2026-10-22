"""Ray-traced render of the Srp54p-helix 8 interface, from the 2V3C coordinates.

STRUCTURE: PDB 2V3C, Hainzl, Huang & Sauer-Eriksson (2007) PNAS 104:14911-14916 --
cited as @hainzl_2007. The Srp54-Srp19-7S.S RNA core of M. jannaschii at 2.5 A.

WHY THIS REPLACED THE GGPLOT PANEL. Figure 3F used to be a projected Ca/P backbone trace
drawn in ggplot, because no molecular renderer was installed. That was the wrong tool for
the job: a trace of line segments cannot show a helix, a stacked base, or a contact, so
the panel could only say "these two things are near each other" and it said it as a
tangle. PyMOL is now installed (conda env `pymol`, pymol-open-source 3.1.0) and this
draws the same deposited coordinates properly. The panel still rebuilds from a script,
which was the only real argument for the ggplot version.

WHAT THE PANEL IS FOR, and what set the zoom. D and E show the two halves of the
interface as alignments; they establish that each half is conserved but cannot show the
halves are in contact. This shows WHERE on the particle the edited bases sit. An earlier
draft zoomed onto the five contact side chains: at panel size that is five unlabelled
sticks in an empty frame, unplaceable by any reader. Framing the whole RNA plus Srp54
instead lets the red mark mean something -- it lands at the join between helix 8 and the
protein, and the reader can see it is a join.

CONSEQUENTLY THE 4 A CONTACTS ARE NOT DRAWN AS DASHES. At 3.75 in wide a 4 A dash is
under a point and reads as noise. The five residues are drawn as sticks, which at this
scale read as one knot against the red bases; their identities are E's job, not this
panel's. This is deliberate division of labour between D/E and F, not an omission.

CONTACTS ARE NOT HAND-PICKED. The five residues are exactly the rows of contacts.csv
with touches_edited == TRUE, i.e. every Srp54 residue with an atom within 4 A of chain M
204/205. They are listed as a literal here so the figure and the table cannot drift;
07_srp54_interface.R is what computes them, and it prints the same five.

THE ORIENTATION IS CHOSEN, and was chosen by looking. `orient` on the RNA plus Srp54
lays both elongated bodies in the plane of the page; six candidate rotations off that
were rendered and compared, and +45 degrees about x is the one that separates the chains
instead of stacking the protein in front of the RNA. It also happens to put the edited
bases at the top left, away from the panel tag.

TWO RENDERS, NOT ONE. The panel shows the particle whole and then the interface close
up, which is the only way to answer both questions a reader has: where on the molecule is
this, and what does the contact actually look like. Neither zoom answers both -- the whole
particle makes the two edited bases a speck, and the close-up could be anywhere.

RUN IT HEADLESS (what the figure uses):
    conda run -n pymol pymol -cq analysis/08_noncoding/08_render_interface.py

OR OPEN IT IN THE GUI, to try a different view:
    conda activate pymol
    pymol analysis/08_noncoding/08_render_interface.py
The same scene is built either way; without -c the script stops before rendering and hands
you the viewer. Rotate and zoom to taste, then type

    get_view

in the PyMOL prompt and paste the 18 numbers back -- cmd.set_view(...) with them replaces
the orient/turn/zoom block below and makes the view exactly reproducible.

Out:  results/08_noncoding/08_render_interface/interface_overview.png
      results/08_noncoding/08_render_interface/interface_zoom.png   (RGBA)
"""
import pymol
from pymol import cmd

PDB = "data/external/pdb/2v3c.pdb"
RES = "results/08_noncoding/08_render_interface"
OUT_OVERVIEW = f"{RES}/interface_overview.png"
OUT_ZOOM     = f"{RES}/interface_zoom.png"

# scR1 341/342 == chain M 204/205, and the five chain C residues within 4 A of them
# (K371, V375, R401, G402, S403 -> yeast K381, Y385, K414, G415, S416)
EDITED   = "204+205"
CONTACTS = "371+375+401+402+403"
# THE TWO THE CLAIM RESTS ON. All five are within 4 A of the edited bases and all five are
# drawn -- that is a fact about the coordinates and dropping three would hide it. But only
# G415 and S416 are conserved (98% and 82% of 379 SRP54s); the other three sit at the
# interface median, so the panel would be overstating if it marked all five alike.
# = chain C 402 and 403.
CONSERVED = "402+403"
# the same five in YEAST numbering, which is what the figure is labelled in and what E's
# axis carries. Mapping from 07_srp54_interface.R's contacts.csv.
YEAST_LABEL = {371: "K381", 375: "Y385", 401: "K414", 402: "G415", 403: "S416"}
# and the two edited bases, in scR1 transcript numbering: chain M 204/205 = scR1 341/342.
# Labelled individually rather than left to the key's "G341A/G342A", because the contact
# dashes go to specific bases and the reader has no way to tell which is which otherwise.
BASE_LABEL = {204: "G341", 205: "G342"}

# ASPECT must track the panel's slot in figures/supp/figS_srp54.R (it was figure 3F
# when this was written): 6/12 of 9 in over rows 3+4
# (1.7 + 1.7 in) = 4.5 x 3.4 in, aspect 1.324. Rendering AT the slot's aspect is the
# whole reason this is easier than the ggplot version, where coord_equal turned any
# mismatch into white margin and the fix was a crop window.
# ASPECTS must track fig3F's two sub-frames. F's slot is 6/12 of 9 in over rows 3+4
# (1.7 + 1.7 in) = 4.5 x 3.4 in; the close-up fills it and the overview is an inset.
W,  H  = 2250, 1700     # close-up, 1.324 -- the panel's own aspect
WO, HO = 1200, 1000     # overview inset, 1.2

# The close-up is framed on the SITE -- the two edited bases and the five residues that
# hold them -- with this many angstrom of padding around it, so the site lands in the
# middle of the panel. It used to be framed on "everything within 18 A of the edited
# bases", which centres the bounding box of that shell rather than the site, and left the
# interface in the top-left corner with the bottom right full of RNA doing nothing.
#
# NOTE complete=0 ON THAT ZOOM, and it matters: with complete=1 PyMOL expands the
# selection to whole OBJECTS, so "edited or grip" became the entire RNA plus the entire
# Srp54 and every buffer gave the same picture.
#
# 10/16/22 were rendered and compared; 12 keeps the gold spheres and the red bases large
# and central while still showing the helix they sit in. The whole particle is on the
# panel already, as the inset, so the close-up does not also have to carry the context.
ZOOM_PAD = 9

# the scR1 block's palette (STRUCT_COL / SCR1_VAR_COL in the panel scripts)
cmd.set_color("c_rna",   [0x2F/255, 0x4B/255, 0x5C/255])
cmd.set_color("c_srp54", [0xC0/255, 0x85/255, 0x52/255])
cmd.set_color("c_srp19", [0xA9/255, 0xB4/255, 0xBC/255])
cmd.set_color("c_edit",  [0xB2/255, 0x18/255, 0x2B/255])
# THE CONTACT RESIDUES NEED THEIR OWN COLOUR. Drawn in Srp54p's tan they were sticks on a
# tan cartoon and could not be seen at all. Gold is far enough from the tan to separate at
# panel size, and it is checked against every hue this figure already spends: SCR1_VAR_COL
# (#B2182B, #542788), STRUCT_COL and CLASS_COL. Only the carbons take it -- N and O stay
# element-coloured, so the side chains still read as chemistry rather than as blocks.
cmd.set_color("c_grip",  [0xE8/255, 0xB4/255, 0x1F/255])

# AUTO_ZOOM OFF, FIRST THING. cmd.create() re-frames the view on whatever it just made,
# so building the marker object for the label pass silently threw away the chosen zoom and
# rendered a extreme close-up. It also fires for the three chain objects below. Nothing in
# this script wants an automatic view; every framing decision here is explicit.
cmd.set("auto_zoom", 0)

cmd.load(PDB, "full")
cmd.hide("everything")
cmd.remove("solvent or not polymer")

# ONE copy of the complex. 2V3C's asymmetric unit holds two: A/C/M and B/D/N. Drawing
# both would double every feature in the panel for no gain.
# THE RNA IS SPLIT IN TWO so the filled rings can be restricted to the edited bases.
# cartoon_ring_mode is an object-level setting, so "rings here but not there" needs two
# objects. With rings on the whole chain the RNA is a solid blue mass that fills half the
# panel and the two bases the figure is about are lost in it; with rings only on 341/342
# they are the only filled rings on the panel and everything else is a backbone ladder.
# Compared against rings-everywhere, rings-nowhere and rings-within-14 A before choosing.
cmd.create("rna_near", "full and chain M and resi " + EDITED)
cmd.create("rna_far",  "full and chain M and not resi " + EDITED)
cmd.create("srp54", "full and chain C")
cmd.create("srp19", "full and chain A")
cmd.delete("full")

cmd.show("cartoon", "rna_near or rna_far or srp54 or srp19")
cmd.color("c_rna", "rna_near or rna_far")
cmd.color("c_srp54", "srp54")
cmd.color("c_srp19", "srp19")
# Srp19 is context, not subject: it binds the other end of the RNA and is in the panel
# only so the particle is recognisable as SRP. It is pushed back, not removed.
cmd.set("cartoon_transparency", 0.72, "srp19")

# filled rings on the RNA -- the reason for using a renderer at all. The reader can see
# helix 8 IS a helix and that 204/205 are bases stacked in it.
cmd.set("cartoon_ring_finder", 1)
cmd.set("cartoon_nucleic_acid_mode", 4)
cmd.set("cartoon_ring_mode", 3, "rna_near")   # filled rings: the two edited bases only
cmd.set("cartoon_ring_mode", 0, "rna_far")    # everything else, backbone ladder

cmd.select("edited", f"rna_near and resi {EDITED}")
cmd.select("grip",   f"srp54 and resi {CONTACTS}")

# the two edited bases, as sticks. They had a sphere on each phosphate as a locator; the
# spheres read as objects in their own right rather than as a mark, so the bases are now
# drawn the same way in both renders and the red is what finds them.
cmd.show("sticks", "edited")
cmd.color("c_edit", "edited")
# SPHERE SIZE IS PER RENDER, set below. A locator that survives the overview, where the
# two bases are a few pixels across, is grossly oversized in the close-up, where the base
# rings are resolved and the spheres only have to mark which two they are.

# THE FIVE RESIDUES AS SPHERES, and the choice was made by looking: six treatments were
# rendered side by side (sticks, translucent surface, spheres, contact dashes, PyMOL
# labels, and a spotlight fade) and kept in _options/ next to the renders. Sticks are too
# thin to find behind the cartoon; the surface reads as a pale smudge; the dashes are
# legible only at a zoom the panel will never use; the fade makes the whole image chalky
# and costs the structural context that is the reason for showing a structure. Spheres are
# the only mark still unambiguous at the panel's real printed size.
#
# ALL GOLD, not coloured by element. util.cnc() put a blue nitrogen on the most prominent
# sphere, which reads as a third highlight colour and carries no information here.
# ALL FIVE AS STICKS, whole residue including backbone -- G415 is a glycine and has no
# side chain at all, so a sidechain-only selection draws nothing for it. Which is also the
# biology: G415 and S416 are conserved BECAUSE they are small enough to pack flush against
# the RNA, and anything bulkier would not fit. There is a limit to how much of a glycine
# can be made visible, and it is the glycine's.
cmd.show("sticks", "grip")
cmd.util.cnc("grip")
cmd.color("c_grip", "grip and elem C")
cmd.set("stick_radius", 0.36)
# G415 AND S416 ARE HIGHLIGHTED BY LETTING THE OTHER THREE RECEDE, not by being drawn in
# a different representation. They were spheres for a round: a sphere hides the residue
# inside it, which defeats the point of showing the residues at all, and every contact
# dash then ended somewhere under a ball instead of on the atom it was measured to.
#
# So all five stay sticks and the difference is carried by saturation within the one gold:
# the three that are no more conserved than the interface average step back to a muted
# tone, and the two the claim rests on keep the full colour. No sixth hue in a figure that
# has spent its palette, and nothing is hidden.
cmd.select("conserved", f"srp54 and resi {CONSERVED}")
cmd.set_color("c_grip_dim", [0xC6/255, 0xA9/255, 0x76/255])
cmd.color("c_grip_dim", "grip and elem C")
cmd.color("c_grip", "conserved and elem C")
# THE CONTACTS, AS DASHES -- POLAR PAIRS ONLY. cmd.distance with mode=0 draws EVERY
# heavy-atom pair under the cutoff, and between two edited bases and five residues that is
# 31 of them, mostly carbon-to-carbon van der Waals pairs crossing the same small volume:
# a thicket, not a diagram. Counted before changing it, per residue: K381 6, Y385 7, K414
# 1, G415 9, S416 8.
#
# Restricting both ends to N and O leaves 10 -- the hydrogen bonds and polar contacts,
# which are what "contact" means in the claim anyway -- and every one of the five residues
# still keeps at least one, so none of them is silently dropped from the picture.
#
# NOTE THIS DOES NOT CHANGE WHICH RESIDUES ARE DRAWN. The five are still every residue
# with any heavy atom within 4 A of the edited bases, which is what 07_srp54_interface.R
# computes and what E's alignment is built on. Only the dashes are filtered.
#
# Grey, not gold: a contact belongs to neither side of the interface.
cmd.distance("contacts", "edited and elem N+O", "grip and elem N+O", 4.0, mode=0)
cmd.set("dash_color", "grey10", "contacts")
cmd.set("dash_width", 3.0)
cmd.set("dash_radius", 0.06)
cmd.set("dash_gap", 0.30)
cmd.hide("labels", "contacts")
# Srp54p's ribbon pushed back so the residues read out of it rather than against it: gold
# on tan is a hue difference, and hue is the first thing to go at printed size.
cmd.set("cartoon_transparency", 0.45, "srp54")

# SET THE VIEWPORT TO THE OUTPUT ASPECT BEFORE ZOOMING. cmd.zoom fits the selection to
# the CURRENT viewport, which headless defaults to 640x480; the png() call then re-renders
# at a different aspect, so the fit was computed for the wrong frame and the molecule came
# out about two thirds of the width whatever the output size was.
# OUTLINED CARTOONS (ray_trace_mode 1), not smooth shading. At panel size the shaded
# version's chains bleed into one another; a thin dark outline keeps them separable after
# the journal's reduction, which is the same reason the rest of the figure uses flat fills
# with strokes.
cmd.set("ray_opaque_background", 0)
cmd.set("ray_shadows", 0)
cmd.set("ray_trace_mode", 1)
cmd.set("ray_trace_color", "grey20")
cmd.set("ray_trace_gain", 0.10)
cmd.set("antialias", 2)
cmd.set("ambient", 0.24)
cmd.set("specular", 0.12)
cmd.set("orthoscopic", 1)
cmd.set("cartoon_fancy_helices", 1)

# TWO ORIENTATIONS, BECAUSE THE TWO RENDERS ANSWER DIFFERENT QUESTIONS.
#
# The overview answers "where on the particle", so it is oriented on the PARTICLE: six
# candidate rotations off `orient` were rendered and compared, and +45 degrees about x is
# the one that separates the chains instead of stacking the protein in front of the RNA.
#
# The close-up answers "what does the contact look like", and the particle view is a bad
# view of it -- the bases, the residues and the 4 A contacts all stack in depth and the
# interaction is edge-on. Orienting on the SITE puts its principal axes in the plane of
# the page, which is what makes the geometry readable; site/site+y90/site+x90 were
# compared and plain `orient` on the site wins (the two rotations bury it in the RNA).
#
# The price is that the inset is no longer the same view pulled back. That is the usual
# arrangement for an inset and it is the right trade here: the inset says WHERE, and the
# red bases mark the spot in it, while the close-up says WHAT.
def view_particle():
    cmd.orient("rna_near or rna_far or srp54")
    cmd.turn("x", 45)

def view_site():
    cmd.orient("edited or grip")
    # -20 ABOUT Y, AND IT WAS MEASURED. Plain `orient` on the site leaves Y385 almost
    # completely behind the other side chains -- 11 visible pixels against K414's 51 -- so
    # the panel names a residue the reader cannot find. A sweep of x in [-20, +20] and y in
    # [-40, +10] was rendered with one marker sphere per residue drawn INTO the full scene,
    # scoring each view on its WORST residue rather than its total: x 0 / y -20 lifts the
    # worst from 11 px to 22 and costs no other residue. Rotating the other way hides Y385
    # and S416 entirely.
    cmd.turn("y", -20)

# Stop here when there is a viewer to hand it to. `pymol <this file>` gives you the scene;
# `pymol -cq <this file>` renders. See the header for the get_view round trip.
if not pymol.invocation.options.no_gui:
    view_site()
    cmd.zoom("rna_near or rna_far or srp54", -12, complete=1)
    print("scene built. rotate, then `get_view` and paste the numbers back.")
else:
    import os
    os.makedirs(RES, exist_ok=True)

    # SET THE VIEWPORT TO THE OUTPUT ASPECT BEFORE ZOOMING. cmd.zoom fits the selection to
    # the CURRENT viewport, which headless defaults to 640x480; png() then re-renders at a
    # different aspect, so the fit was computed for the wrong frame and the molecule came
    # out about two thirds of the width whatever the output size was.
    #
    # BUFFER IS NEGATIVE, AND CALIBRATED. cmd.zoom leaves about 28% of the frame empty at
    # buffer 0 whatever the viewport is; -12 A brings the particle to 94% of the frame
    # width with complete=1 still guaranteeing nothing is clipped. Measured by rendering
    # buffers -30/-20/-12/-6/0 and reading the alpha bounding box of each.
    cmd.viewport(WO // 2, HO // 2)
    # heavier sticks for the inset only: at 1.2 in wide the two bases are a few pixels and
    # the red has to survive that without becoming a blob
    cmd.set("stick_radius", 0.75, "edited")
    view_particle()
    cmd.zoom("rna_near or rna_far or srp54", -12, complete=1)
    cmd.png(OUT_OVERVIEW, width=WO, height=HO, dpi=300, ray=1)
    print("wrote", OUT_OVERVIEW)

    # The close-up deliberately runs off the frame. A particle cropped at the edges reads
    # as a piece of something larger, which is what it is, and the inset says what that
    # larger thing looks like.
    cmd.viewport(W // 2, H // 2)
    cmd.set("stick_radius", 0.36, "edited")
    view_site()
    cmd.zoom("edited or grip", ZOOM_PAD)
    # LABEL POSITIONS, MEASURED FROM A MARKER PASS rather than computed.
    #
    # The first version projected each residue through get_view() by hand -- rotation,
    # camera offset, field of view, aspect. It put the anchors visibly off the residues,
    # and every field it depends on is one I would have to re-derive to trust again
    # (v[17] is the field of view here, but the orthographic scale, the sign conventions
    # and which dimension cmd.zoom fits are all assumptions the formula hides).
    #
    # So the view reports its own answer instead: hide everything, put one sphere on each
    # residue in a colour used nowhere else, render THE SAME VIEW at low resolution, and
    # take each colour's centroid. Exact by construction, and it cannot drift from the
    # picture because it IS the picture. Costs one 450 px render.
    import csv
    ## THE MARKER PASS RENDERS AT THE CLOSE-UP'S OWN SIZE. It was 450x340 -- the same
    ## aspect, which ought to be enough -- but the anchors it produced were systematically
    ## off the residues in the 2250x1700 render. Matching the size removes the question.
    MARK_W, MARK_H = W, H
    # SATURATED COLOURS THAT EXIST NOWHERE IN THE SCENE. An earlier set was generated as
    # a ramp and swept straight through the browns -- the marker for G415 came out at
    # (165,110,90), which is Srp54p's tan, so a visibility check matched cartoon pixels
    # instead of the marker and reported it 250x more visible than it is.
    PURE = [(255, 0, 255), (0, 255, 255), (0, 255, 0), (128, 0, 255), (255, 0, 128),
            (255, 128, 0), (0, 128, 255)]
    labelled = [("srp54", r, lab) for r, lab in sorted(YEAST_LABEL.items())] + \
               [("rna_near", r, lab) for r, lab in sorted(BASE_LABEL.items())]
    marks = {(o, r): PURE[k] for k, (o, r, _) in enumerate(labelled)}
    cmd.disable("all")
    cmd.create("marker", " or ".join(f"({o} and resi {r})" for o, r, _ in labelled))
    cmd.enable("marker")
    cmd.hide("everything", "marker")
    for (o, r, lab), rgb in ((x, marks[(x[0], x[1])]) for x in labelled):
        cmd.set_color(f"m_{r}", [c / 255 for c in rgb])
        # CB for a residue (CA where there is none -- glycine); N1/N9 for a base, which
        # sits in the ring rather than on the backbone
        for nm in ("CB", "CA", "N1"):
            sel = f"marker and resi {r} and name {nm}"
            if cmd.count_atoms(sel):
                break
        cmd.show("spheres", sel)
        cmd.color(f"m_{r}", sel)
    cmd.set("sphere_scale", 0.6, "marker")
    cmd.set("ray_trace_mode", 0)
    cmd.png(f"{RES}/_markers.png", width=MARK_W, height=MARK_H, dpi=300, ray=1)
    cmd.delete("marker")
    cmd.enable("all")
    cmd.set("ray_trace_mode", 1)

    import numpy as np
    from PIL import Image
    im = np.array(Image.open(f"{RES}/_markers.png").convert("RGB")).astype(int)
    rows = []
    for o, r, lab in labelled:
        hit = (np.abs(im - np.array(marks[(o, r)])).sum(2) < 40)
        if not hit.any():
            print(f"  WARNING: marker for {lab} not visible in this view")
            continue
        ys, xs = np.nonzero(hit)
        rows.append({"resi": r, "label": lab,
                     "kind": "base" if o == "rna_near" else "residue",
                     "fx": round(xs.mean() / MARK_W, 5),
                     "fy": round(1 - ys.mean() / MARK_H, 5)})
    with open(f"{RES}/label_positions.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["resi", "label", "kind", "fx", "fy"])
        w.writeheader(); w.writerows(rows)
    print(f"wrote {RES}/label_positions.csv ({len(rows)}/{len(marks)} markers found)")

    cmd.png(OUT_ZOOM, width=W, height=H, dpi=300, ray=1)
    print(f"drawn: {len(cmd.get_model('edited and name P').atom)} edited bases, "
          f"{len(cmd.get_model('grip and name CA').atom)} contact residues")
    print("wrote", OUT_ZOOM)
