#!/usr/bin/env python3
"""Regenerate _manifest/zenodo_deposit.md from the working tree.

WHY THIS EXISTS. `data/` is gitignored -- 233 MB, and not reproducible from anything
in the tree -- so the repository alone cannot tell you what the Zenodo deposit is
supposed to contain. Nothing here validates it either: the four checks under
_manifest/ all run against code and results, not against inputs that are not in git.
This script is the record. Run it after adding, replacing or removing any input, and
commit the regenerated .md, so a reader comparing a download against the repo has
something to compare it to.

IT DESCRIBES, IT DOES NOT UPLOAD. Depositing is a manual step; so is minting the DOI
that the manuscript's availability statement cites.

CHECKSUMS convention, matched from the directories that already had one: MD5, one
`hash  path` line per file, paths relative to that directory, excluding CHECKSUMS
itself and README.md. The table below pins the MD5 *of each CHECKSUMS file*, so the
manifests are themselves covered.

Usage:  python3 _manifest/build_zenodo_manifest.py [--check]
        --check exits 1 if the committed .md is stale, and prints nothing on success.
"""
import datetime
import hashlib
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "_manifest", "zenodo_deposit.md")
SKIP = ("CHECKSUMS", "README.md")


def walk(path):
    for r, _, fs in os.walk(path):
        for f in fs:
            yield os.path.join(r, f)


def size_mb(path):
    return sum(os.path.getsize(p) for p in walk(path)) / 1048576


def n_files(path):
    return sum(1 for p in walk(path) if os.path.basename(p) not in SKIP)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build():
    ext_root = os.path.join(ROOT, "data", "external")
    frozen = os.path.join(ROOT, "data", "frozen")
    if not os.path.isdir(ext_root):
        sys.exit("data/external/ is not present; nothing to describe. "
                 "Fetch the deposit first.")

    rows = []
    for d in sorted(os.listdir(ext_root)):
        p = os.path.join(ext_root, d)
        if not os.path.isdir(p):
            continue
        ck = os.path.join(p, "CHECKSUMS")
        # A directory with no CHECKSUMS is a hole in the deposit, not a detail to
        # paper over: say so in the table rather than emitting a tidy-looking row.
        rows.append((d, n_files(p), size_mb(p), md5(ck) if os.path.isfile(ck) else None))

    fz_n, fz_mb = n_files(frozen), size_mb(frozen)
    ex_n = sum(r[1] for r in rows)
    ex_mb = sum(r[2] for r in rows)

    L = ["# The Zenodo deposit — what ships alongside this repository", ""]
    L += [f"Generated {datetime.date.today().isoformat()} by "
          "`_manifest/build_zenodo_manifest.py` from the working tree.", ""]
    L += ["`data/` is excluded from git (see `.gitignore`): it is "
          f"{fz_mb + ex_mb:.0f} MB and, unlike everything else here, it is not",
          "reproducible from the tree. It is the one thing that genuinely has to be "
          "distributed, so it",
          "goes to Zenodo and the manuscript's availability statement cites that DOI. "
          "A clone",
          "without it will not run.", ""]
    L += ["## Contents", "",
          "| part | files | size | notes |", "|---|---|---|---|",
          f"| `data/frozen/` | {fz_n} | {fz_mb:.1f} MB | built by `freeze/*.R` from the "
          "pipeline repo; registry tables |",
          f"| `data/external/` | {ex_n} | {ex_mb:.1f} MB | vendored published data, never "
          "regenerated |",
          f"| **total** | **{fz_n + ex_n}** | **{fz_mb + ex_mb:.1f} MB** | |", ""]
    L += ["## `data/external/`, by source", "",
          "Every directory carries a `CHECKSUMS` file (MD5, one line per file, paths "
          "relative to",
          "that directory). The right-hand column is the MD5 *of the CHECKSUMS file "
          "itself*, so this",
          "table pins the manifests the way the manifests pin the data.", "",
          "| directory | files | size | MD5 of CHECKSUMS |", "|---|---|---|---|"]
    for d, n, s, h in rows:
        L.append(f"| `{d}/` | {n} | {s:.1f} MB | "
                 f"{'`' + h + '`' if h else '**MISSING**'} |")
    L += ["", "## Verifying a download", "", "```sh",
          'for d in data/external/*/; do ( cd "$d" && md5sum -c --quiet CHECKSUMS ) '
          '|| echo "FAILED $d"; done',
          "```", "",
          "Silence means every file matches.", ""]
    return "\n".join(L)


if __name__ == "__main__":
    text = build()
    if "--check" in sys.argv:
        old = open(OUT).read() if os.path.exists(OUT) else ""
        # The generated date changes every day; compare everything else.
        strip = lambda s: "\n".join(l for l in s.splitlines()
                                    if not l.startswith("Generated "))
        if strip(old) != strip(text):
            sys.exit("STALE: _manifest/zenodo_deposit.md does not match data/. "
                     "Re-run _manifest/build_zenodo_manifest.py and commit it.")
        sys.exit(0)
    open(OUT, "w").write(text)
    print(f"wrote {os.path.relpath(OUT, ROOT)}")
