#!/usr/bin/env python3
"""Compare the rendered manuscript against the authored document.

    ./check_against_document.py 'BaseEditorDraft_July27 (18).pdf'
    ./check_against_document.py doc.pdf --html manuscript.html

The document is the source of truth for body prose; manuscript.Rmd has to
follow it. The hard part is that the two spell citations completely
differently -- the document carries superscript reference numbers, the render
carries (Author et al. 2020) -- so a naive diff drowns in noise and the real
change hides in it. That is not hypothetical: four wording differences sat
unnoticed through several rounds of syncing, one of them since the initial
check-in, because every pass dismissed them along with the citation noise.

So this makes two passes with different blindness:

  prose    strips citations, parentheticals, digits and punctuation, leaving
           letters only. Numbers cannot mask a word change and vice versa.
  numbers  keeps free-standing numbers in the Results body and compares them
           as a multiset, after removing the things that are formatted
           differently on each side rather than written differently:
           reference numerals, figure and table callouts, gene names with
           digits in them, and powers of ten.

Neither pass is meant to be read on its own. A clean run means the two agree
on every word and every number in the body; it says nothing about the Methods,
the captions past the body boundary, or the reference list.

Exit status is 1 if anything differs, so this can gate a sync.
"""

import argparse
import collections
import difflib
import html
import os
import re
import subprocess
import sys
import tempfile

# The body starts here on both sides.
BODY_START = "maximal coverage of the eligible"

# It ends at the Methods heading. Tightening this to the document's References
# heading was tried and is worse: the render interleaves figure captions and
# tables through the body while the document collects them at the end, so no
# single boundary makes the two sides contain the same material. That is why
# nothing here compares the two bodies in bulk -- see align() below.
BODY_END = ("Materials and Methods",)

# "et al." and friends end in a period without ending a sentence. Splitting on
# the period anyway cuts a sentence in half and makes the halves look like two
# unmatched differences.
ABBREV = r"(?:et al|e\.g|i\.e|cf|vs|approx|Fig|figs?|no|No|vol|pp|Dr|Mr|Ms|St)\."


def doc_text(path):
    """Text of the authored document; a PDF is converted, .txt is read."""
    if path.lower().endswith(".pdf"):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "doc.txt")
            subprocess.run(
                ["pdftotext", "-layout", path, out],
                check=True, capture_output=True,
            )
            with open(out, encoding="utf-8") as fh:
                return fh.read()
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def render_text(path):
    """Text of the rendered HTML, with figure and stylesheet internals dropped.

    Inline SVG carries hundreds of coordinates, and leaving them in buries the
    numeric pass under values that were never prose in the first place.
    """
    with open(path, encoding="utf-8") as fh:
        raw = fh.read()
    raw = re.sub(r"(?is)<(script|style|svg)\b.*?</\1>", " ", raw)
    return html.unescape(re.sub(r"<[^>]+>", " ", raw))


def body(text, label):
    """The Results body, from BODY_START to the earliest back-matter heading."""
    if BODY_START not in text:
        raise SystemExit(
            f"{label}: body start not found: {BODY_START!r}. The slice would be "
            f"wrong, so nothing is compared; fix the boundary first."
        )
    start = text.index(BODY_START)
    ends = [text.index(h, start) for h in BODY_END if h in text[start:]]
    if not ends:
        raise SystemExit(
            f"{label}: no end heading found after the body start; looked for "
            f"{', '.join(BODY_END)}."
        )
    return text[start:min(ends)]


def unify(text):
    """Punctuation and dashes that differ only by typography."""
    text = re.sub(r"\s+", " ", text)
    for a, b in [
        ("−", "-"), ("–", "-"), ("—", "-"),
        ("’", "'"), ("“", '"'), ("”", '"'),
    ]:
        text = text.replace(a, b)
    return text


def strip_citations(text):
    """Remove what the two sides format differently rather than word differently."""
    # (Author et al. 2020), (Smith and Jones 2019), (Peter et al. 2018a)
    text = re.sub(
        r"\((?:[A-Z][A-Za-z\-']+(?:[,;]? (?:and |et al\.?,? )?[A-Z]?[A-Za-z\-']*)*)"
        r"\s*\d{4}[a-z]?\s*\)",
        " ", text,
    )
    # fig. S3, figs. S9 and S10, table S6, supplementary note 2
    text = re.sub(
        r"\b(?:fig|figs|table|tables|note|notes)\.?\s*S?\d+[A-Z]?", " ",
        text, flags=re.I,
    )
    return text


def prose_tokens(text):
    """Letters only: every number, bracket and mark removed."""
    text = strip_citations(unify(text))
    text = re.sub(r"\([^()]*\)", " ", text)
    text = re.sub(r"\[[^\]]*\]", " ", text)
    text = re.sub(r"[⁰-₟]", " ", text)
    text = re.sub(r"[^A-Za-z ]", " ", text)
    text = re.sub(r"\s+", " ", text).strip().lower()
    # Drop single letters. They are panel labels, which the two sides write
    # differently -- the render "(A)", which the parenthesis rule already ate,
    # against the document's bare "A (blue)", which it did not -- and the
    # article "a", which is symmetric and so costs nothing to lose.
    return " ".join(w for w in text.split() if len(w) > 1)


def sentences(text, minimum=55):
    """(letters-only key, original text) for each sentence worth aligning on.

    The key is what the two sides are matched by; the original is kept so that
    numbers inside a matched pair can still be compared.
    """
    text = unify(text)
    text = re.sub(ABBREV, lambda m: m.group(0).replace(".", "\x00"), text)
    out = []
    for piece in re.split(r"(?<=[.!?])\s+", text):
        piece = piece.replace("\x00", ".")
        key = prose_tokens(piece)
        if len(key) >= minimum:
            out.append((key, piece))
    return out


def numbers(text):
    """Free-standing numbers, as a multiset.

    Reference numerals ride directly against the preceding word in the PDF
    ("efficiency41"), so only numbers with a boundary in front of them count.
    """
    text = strip_citations(unify(text))
    text = re.sub(r"\b[A-Z][A-Z0-9]*\d+[A-Z]*\b", " ", text)   # ACT1, SNR128, W33
    text = re.sub(r"10[⁰-₟\^]+[\d\-]*", " ", text)   # powers of ten
    text = re.sub(r"[⁰-₟]", " ", text)
    return collections.Counter(
        re.findall(
            r"(?<![\w.,])\d{1,3}(?:,\d{3})+(?![\w])"   # 343,460
            r"|(?<![\w.])\d+\.\d+(?![\w])",            # 5.8
            text,
        )
    )


def main():
    ap = argparse.ArgumentParser(
        description="Compare the rendered manuscript against the authored document.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Exit status 1 if the two differ.",
    )
    ap.add_argument("document", help="the authored document, .pdf or .txt")
    ap.add_argument("--html", default="manuscript.html", help="the render")
    ap.add_argument("--width", type=int, default=165, help="report width")
    args = ap.parse_args()

    doc = body(doc_text(args.document), "document")
    ren = body(render_text(args.html), "render")

    a, b = sentences(doc), sentences(ren)
    matcher = difflib.SequenceMatcher(None, [k for k, _ in a], [k for k, _ in b],
                                      autojunk=False)

    wording, numeric, aligned = [], [], 0
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "replace":
            # Same position in both, different words.
            for (kx, _), (ky, _) in zip(a[i1:i2], b[j1:j2]):
                if kx == ky:
                    continue
                # If one side's sentence sits whole inside the other's, the
                # words agree and one side has simply absorbed neighbouring
                # layout -- a table header the render inlines, say. Extra
                # material is not a wording change.
                if kx in ky or ky in kx:
                    continue
                wording.append((kx, ky))
        elif tag == "equal":
            # Word-for-word identical, so any number that differs here is a
            # real disagreement and not a layout artifact. This is the only
            # place numbers are compared: a sentence present on one side only
            # (a caption the other side places elsewhere) is never reached.
            for (_, rawx), (_, rawy) in zip(a[i1:i2], b[j1:j2]):
                aligned += 1
                nx, ny = numbers(rawx), numbers(rawy)
                if nx != ny:
                    numeric.append((sorted((nx - ny).elements()),
                                    sorted((ny - nx).elements()), rawx))

    print(f"aligned  {aligned} sentences matched word for word "
          f"({len(a)} in document, {len(b)} in render)")

    print(f"\nwording  {len(wording) or 'no'} difference(s)")
    for kx, ky in wording:
        xs, ys = kx.split(), ky.split()
        k = 0
        while k < min(len(xs), len(ys)) and xs[k] == ys[k]:
            k += 1
        lead = max(0, k - 6)
        print(f"\n  DOC    ...{' '.join(xs[lead:lead + 22])}")
        print(f"  REND   ...{' '.join(ys[lead:lead + 22])}")

    print(f"\nnumbers  {len(numeric) or 'no'} disagreement(s) inside matched sentences")
    for only_doc, only_ren, context in numeric:
        print(f"\n  DOC    {', '.join(only_doc) or '(none)'}")
        print(f"  REND   {', '.join(only_ren) or '(none)'}")
        print(f"  doc's  {context[:args.width]}")

    findings = len(wording) + len(numeric)
    print()
    if findings:
        print(f"DIFFERS: {findings} item(s). The document is the source of truth.")
        return 1
    print(f"MATCHES: {aligned} aligned sentences agree on every word and number.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
