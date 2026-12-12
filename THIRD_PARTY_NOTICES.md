# Third-party notices

This project's own code is MIT (see `LICENSE`). It bundles and uses other
software under their own licences; the ones shipped in the repository are listed
here, with their full texts in `LICENSES/`.

## Shipped in this repository

| Component | Version | Licence | Where |
| --- | --- | --- | --- |
| AutoDock Vina | 1.2.7 | Apache-2.0 | `bin/vina_win.exe`, `bin/vina_linux_x86_64`, `bin/vina_mac_x86_64`, `bin/vina_mac_aarch64` — `LICENSES/AutoDock-Vina.txt` |
| smina | 2026.10.16 (built from the October 2026 source) | GPL-2.0-or-later | `bin/smina_win/` (Windows bundle) — `LICENSES/smina.txt` |
| OpenBabel | 3.1.1 | GPL-2.0 | inside `bin/smina_win/`: `libopenbabel-7.dll`, `openbabel/lib/pdbqtformat.obf`, `openbabel/data/` — `LICENSES/OpenBabel.txt` |
| JSMe | 2024-04-29 | BSD-3-Clause | `ligand_docking/viewer/jsme/` — `LICENSES/JSMe.txt` |
| Ketcher | 3.21.0 (built as a self-contained page) | Apache-2.0 | `ligand_docking/viewer/ketcher/` — `LICENSES/Ketcher.txt` |
| NGL | 2.x (bundled build) | MIT | `ligand_docking/viewer/ngl.js` — `LICENSES/NGL.txt` |

Notes on the GPL parts (smina and OpenBabel): they are separate programs that
this project runs as a subprocess, not parts of the MIT code. Their binaries and
data stay under GPL-2.0, and their sources are available from
<https://sourceforge.net/projects/smina/> and <https://github.com/openbabel/openbabel>.
The Windows smina bundle was compiled for this project from that source with the
MSYS2 CLANG64 toolchain; the PDBQT OpenBabel plugin it needs (`pdbqtformat.obf`)
was built from the same OpenBabel release.
On 2026-12-12 the Windows smina executable was modified to replace local
build directory names in diagnostic strings with a generic path.

Ketcher is bundled as a prebuilt page (the `ketcher-standalone` package includes
the Indigo chemistry toolkit compiled to WebAssembly, which Ketcher's UI calls for
layout and format conversion). It runs entirely in the browser, offline.

## Installed at run time (not shipped here)

| Component | Licence |
| --- | --- |
| RDKit (`rdkit`) | BSD-3-Clause — `LICENSES/RDKit.txt` |
| Meeko (`meeko`) | LGPL-2.1 — `LICENSES/Meeko.txt` |
| gemmi (`gemmi`) | MPL-2.0 |
| NumPy (`numpy`) | BSD-3-Clause |
| SciPy (`scipy`) | BSD-3-Clause |
| Pillow (`pillow`, pulled in by RDKit) | HPND (the Pillow licence) |

Meeko is called as a separate program (`python -m meeko.cli...`) and is not part
of this project's code, which stays MIT.

## Bundled for offline installs (`wheels/`)

The Linux wheels in `wheels/linux-x86_64-py38/` are redistribution copies of the
packages above (numpy, scipy, RDKit, gemmi, Pillow, plus Meeko), taken from PyPI
unmodified — except Meeko: `meeko-0.6.1` there is rebuilt with the four small
Python 3.8 compatibility changes described in `wheels/README.md`. That modified
copy is still LGPL-2.1: its licence travels inside the wheel (`meeko-0.6.1.dist-
info/LICENSE`) and also sits in `LICENSES/Meeko.txt`; the complete source of the
modification is the published Meeko 0.6.1 sdist plus `tools/build-meeko38.py` in
this repository, which reproduces the wheel byte for byte from
<https://pypi.org/project/meeko/0.6.1/>. Nothing chemical was changed. Each other
wheel keeps its own licence file inside it; `wheels/README.md` lists the versions.
