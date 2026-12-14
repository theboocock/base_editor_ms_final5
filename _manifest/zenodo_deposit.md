# The Zenodo deposit — what ships alongside this repository

Generated 2026-12-09 by `_manifest/build_zenodo_manifest.py` from the working tree.

`data/` is excluded from git (see `.gitignore`): it is 232 MB and, unlike everything else here, it is not
reproducible from the tree. It is the one thing that genuinely has to be distributed, so it
goes to Zenodo and the manuscript's availability statement cites that DOI. A clone
without it will not run.

## Contents

| part | files | size | notes |
|---|---|---|---|
| `data/frozen/` | 18 | 185.9 MB | built by `freeze/*.R` from the pipeline repo; registry tables |
| `data/external/` | 195 | 46.5 MB | vendored published data, never regenerated |
| **total** | **213** | **232.4 MB** | |

## `data/external/`, by source

Every directory carries a `CHECKSUMS` file (MD5, one line per file, paths relative to
that directory). The right-hand column is the MD5 *of the CHECKSUMS file itself*, so this
table pins the manifests the way the manifests pin the data.

| directory | files | size | MD5 of CHECKSUMS |
|---|---|---|---|
| `coupled_crispr/` | 12 | 0.0 MB | `ad9c4e86edf3b721673ac0386c19658f` |
| `pdb/` | 1 | 1.0 MB | `609e0b8e20acaabe8bcdbb80c689ccbe` |
| `plate_reader/` | 9 | 0.2 MB | `9e0d087978a1ada4296b1e79ecb6ab31` |
| `sanger/` | 162 | 33.1 MB | `2347efd41bba90ad5e6a8068b37fd629` |
| `schubert_2022/` | 1 | 0.5 MB | `d4647cb97b61dd17e337a34e8080ad0f` |
| `sequencing/` | 2 | 0.0 MB | `1740f982eac73a8d66b1c7325c4ae686` |
| `sgd_R64-5-1_20240529/` | 4 | 10.2 MB | `08af6961c458122f5b61f633dba61141` |
| `srpdb/` | 2 | 1.5 MB | `3b68dac9babfae6731c53a6390c805e0` |
| `wetlab/` | 2 | 0.0 MB | `80f0664af8e336cada3c474dec276914` |

## Verifying a download

```sh
for d in data/external/*/; do ( cd "$d" && md5sum -c --quiet CHECKSUMS ) || echo "FAILED $d"; done
```

Silence means every file matches.
