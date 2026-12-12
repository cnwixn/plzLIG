# plzLIG

Dock a small molecule into a protein with **AutoDock Vina** or **smina** and look
at the result in 3D in your browser. Everything runs on your own machine: one
launcher sets up the Python environment, the docking engines are already in the
repository, and the page needs no internet.

![Docking view](preview.png)

## What it does

- **Structure builder** (the tab the page opens on): draw in a JSMe or Ketcher
  editor, switch between them whenever you like, or import SMILES, InChI, molblock,
  SDF text or a structure file by picking it or dropping it on the card. RDKit adds
  the hydrogens, builds a 3D conformation and reports formula, mass, logP, TPSA,
  QED and the rest.
- **Two engines**: AutoDock Vina and smina side by side, with the version each one
  reports. A run records which engine made it.
- **Three linked views**: ligand alone, receptor with the search box, and the
  complex; click a pose in the score table and all three follow it.
- **Every run is kept**: a project folder holds its inputs, output, box and engine,
  and reopening it puts the files back into the Run panel for a re-run.
- **Your work survives a restart**: the drawing in the builder is saved as you go,
  and a docking result can be exported to one zip and imported back unchanged —
  poses, scores, box, receptor and ligand.
- **Cross-platform**: Windows, macOS and Linux, one launcher script each.

![Structure builder](preview-builder.png)

## Install

Windows: double-click `start.bat`.
macOS: double-click `start.command`.
Linux: `sh start.sh`.

The launcher creates `.venv`, installs `numpy`, `rdkit`, `meeko`, `scipy` and
`gemmi`, starts the page and opens <http://127.0.0.1:8766>. Python 3.8 or newer is
required. A minimal Debian/Ubuntu installation also needs the venv package for
that Python (for example, `sudo apt install python3-venv`). Starting the launcher a
second time reopens the page that is already running.

**Without a network** put the wheel bundles that ship in `wheels/` to work: when a
folder matches the machine and Python (`wheels/linux-x86_64-py38` for 64-bit Linux
with Python 3.8), the launcher installs from it with `--no-index` and downloads
nothing. `wheels/README.md` lists what is inside; the Linux set is built for glibc
2.17+ (Ubuntu 16.04 and later) and is the one to use on an older distribution whose
system Python is 3.8.

Docking engines are separate programs. Vina is bundled for Windows, macOS (Intel
and Apple silicon) and Linux in `bin/`. smina is bundled for Windows in
`bin/smina_win/` (built from the October 2026 source together with the OpenBabel
PDBQT plugin it needs); on macOS and Linux install smina yourself and put it in
`bin/` as `smina` or point `SMINA_EXE` at it. An engine that cannot be found is
greyed out in the page instead of failing mid-run.

Use `python launch.py --empty` to open a blank workspace. The launcher also
starts empty when the demo pair is missing. For custom data supply both
`--receptor` and `--poses`. A custom pair uses a reference only when you pass
`--crystal`. The approximate reference RMSD compares the first pose in atom
order and does not account for symmetry.

Use the repository checkout or source archive for the bundled engines, editors
and wheels. Installing the Python package alone does not install the engines.
A first launch without a matching wheel bundle needs access to a package index.

Without the launcher:

```
pip install -r requirements.txt
python -m ligand_docking serve --receptor examples/1iep/receptor.pdb \
    --poses examples/1iep/vina_out.pdbqt --open
```

On Python 3.8 `requirements.txt` pins the last release of each library that still
has a 3.8 wheel, and takes Meeko from `wheels/` (the published 0.6.1 cannot be
imported on 3.8), so run that command from the repository root.

## Use

**Open an example.** The default launcher loads **1IEP** into *Docking → Setup*
and shows the local paths of the receptor and ligand. Use `--empty` for a
blank Docking tab. In *Docking → Projects → Examples*, select **1IEP** or
**1S63** to see the bundled results. Each opens with its own structures,
scores and box settings. The examples are read-only. Your projects appear
separately under *Saved runs*.

**Build or import a ligand.** In the *Structure builder* tab draw the molecule, or
paste a SMILES / InChI / molblock / SDF into the Import card, or drop a file on it.
Press *Build 3D* to see the structure and its properties. Use *Save SDF*,
*Save PDB* or *Copy SMILES* to export it. *Send to docking* opens the other tab
with this structure selected. *Clear the drawing* keeps a copy that *Restore
the drawing* puts back.

Choose *Edit ligand in Structure builder* in Setup, or drop a ligand `.pdbqt`
on the Import card. The editor opens the first model. Embedded SMILES and
atom mappings let it recover the chemical structure and coordinates. If
those records are missing, check the inferred bonds, charges and stereochemistry
against the original molecule. Use the source SDF when available.

**Inspect the 3D structure.** Drag to rotate the preview or scroll to zoom.
The *Spin* checkbox beside *3D structure* controls automatic rotation in this
preview independently of the Docking views. *Reset view* stops rotation,
restores the original orientation and fits the structure back in the centre.

**Set the box and run.** In *Docking → Setup*, choose a receptor (`.pdb`, `.cif`,
`.pdbqt`) and a ligand (`.pdbqt`, `.sdf`, `.mol`, `.mol2`, `.smi`, `.pdb`), adjust
centre, size and effort, pick Vina or smina, and press *Run docking*. *Centre box*
frames the box in the receptor view. *Box around the ligand* fits the box to the
pose on screen.

**Inspect a result.** Select a row in *Docking modes* to change the pose. The
complex occupies the large view, with the ligand and receptor alongside it.
Click the expand icon in a view to focus on it. Press Esc to restore the three
views. *Hide panels* frees the sidebar space for the viewer. On narrow screens,
scroll below the views for the score table and controls.

**Keep the result.** *Export results* downloads one ZIP containing all poses,
regardless of the selected row. The `cif/` directory contains mmCIF coordinates.

| File | Contents |
| --- | --- |
| `receptor.cif` and `ligand.cif` | The receptor and original input ligand, when available |
| `poses/pose_001.cif`, ... | One ligand pose per row in the score table |
| `complexes/complex_001.cif`, ... | The receptor and the matching pose in the same coordinate frame |

The CIFs describe coordinates. Keep the original PDBQT files for docking-specific
atom types and charges. Saved projects also include these files, scores and settings.
To reopen a ZIP, use *Projects → Import results* or drop it on the Docking tab.
Exporting an older ZIP generates the CIF copies too. *Quit* stops the local server.

From the command line:

```
python -m ligand_docking dock --receptor rec.pdbqt --ligand lig.pdbqt \
    --center 15.19 53.90 16.92 --size 20 20 20 --engine smina
python -m ligand_docking view --receptor rec.pdb --poses out.pdbqt -o result.html
python -m ligand_docking engines
```

`python -m ligand_docking dock --help` lists every option; `--html` also writes a
standalone viewer page.

## Licence

The code in this repository is MIT (`LICENSE`). It bundles other software under
its own terms — AutoDock Vina (Apache-2.0), smina and OpenBabel (GPL-2.0), JSMe
(BSD-3-Clause), Ketcher (Apache-2.0), NGL (MIT) and RDKit (BSD-3-Clause).
`THIRD_PARTY_NOTICES.md` lists what is shipped with version and licence, and
`LICENSES/` holds the full texts.

## Verification

Run `python -m unittest discover -s tests -v` from the project root. Tests use
temporary directories and mocked engine output. Imported archives are opened
in memory. Keep the original ZIP to reopen an import after restarting.
