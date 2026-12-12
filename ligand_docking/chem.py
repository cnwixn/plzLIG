"""Turn a SMILES string, a 2D drawing or a structure file into a 3D molecule.

RDKit does the chemistry: it sanitises the input, adds hydrogens, generates a
conformer (ETKDGv3) and optimises it with MMFF94. The results are returned as
plain strings so the browser can show the 3D structure, download it, or hand it
straight to the docking tab.
"""

from __future__ import annotations

import io
import re
from typing import Optional

SEED = 0xC0FFEE


class ChemError(RuntimeError):
    """Raised when a structure cannot be read or built."""


def _rdkit():
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
    except ImportError as exc:  # pragma: no cover - depends on the machine
        raise ChemError(
            "RDKit is not installed. Install it with:  pip install rdkit"
        ) from exc
    RDLogger.DisableLog("rdApp.*")
    return Chem, AllChem, Descriptors, rdMolDescriptors


def _note(notes: list[str], text: str) -> None:
    if text not in notes:
        notes.append(text)


def largest_fragment(mol, notes: list[str]):
    """Keep the biggest connected piece; salts and solvents are dropped."""
    Chem, _, _, _ = _rdkit()
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(fragments) <= 1:
        return mol
    biggest = max(fragments, key=lambda item: item.GetNumHeavyAtoms())
    _note(notes, f"{len(fragments) - 1} small fragment(s) removed, keeping the largest one")
    return biggest


def molecule_from_smiles(text: str):
    Chem, _, _, _ = _rdkit()
    smiles = (text or "").strip()
    if not smiles:
        raise ChemError("Type a SMILES string first.")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ChemError("That SMILES string could not be read. Check the brackets and the ring closures.")
    return mol


def molecule_from_inchi(text: str):
    Chem, _, _, _ = _rdkit()
    inchi = (text or '').strip()
    if not inchi.lower().startswith('inchi='):
        raise ChemError("An InChI string starts with 'InChI='.")
    mol = Chem.MolFromInchi(inchi)
    if mol is None:
        raise ChemError('That InChI string could not be read.')
    return mol


def molecule_from_molblock(block: str):
    Chem, _, _, _ = _rdkit()
    if not (block or "").strip():
        raise ChemError("The drawing is empty; add at least one atom.")
    mol = Chem.MolFromMolBlock(block, removeHs=False, sanitize=True)
    if mol is None:
        raise ChemError(
            "The drawing could not be interpreted. Every atom needs a sensible "
            "number of bonds (carbon 4, nitrogen 3, oxygen 2, halogen 1)."
        )
    return mol


def molecule_from_mol2(text: str):
    """Read the first molecule of a Tripos .mol2 file (a file may hold several)."""
    Chem, _, _, _ = _rdkit()
    block = (text or "").strip()
    if not block:
        raise ChemError("The file is empty.")
    chunks = [part for part in re.split(r"(?m)^(?=@<TRIPOS>MOLECULE)", block) if part.strip()]
    for chunk in chunks or [block]:
        # RDKit's mol2 reader wants a newline after the last record
        mol = Chem.MolFromMol2Block(chunk.rstrip() + "\n", removeHs=False, sanitize=True)
        if mol is not None:
            return mol
    raise ChemError("That mol2 file could not be read as a small molecule.")


def _from_pdbqt(text, notes):
    from .pdbqt import pdbqt_to_pdb

    first, end, remaining = text.partition("ENDMDL")
    if end and remaining.strip():
        notes.append("Only the first PDBQT model was opened.")
    atoms = [line for line in first.splitlines() if line.startswith(("ATOM", "HETATM"))]
    if not atoms or (len(atoms) > 1 and "ROOT" not in first and "REMARK SMILES" not in first
                     and len({line[21:27] for line in atoms}) > 1):
        raise ChemError("Choose a ligand PDBQT with coordinates, or use an SDF file.")
    smiles = re.findall(r"(?m)^REMARK SMILES (?!IDX\b)(\S+)", first)
    if len(smiles) > 1:
        raise ChemError("Choose a single ligand for editing.")
    if smiles:
        try:
            from meeko import PDBQTMolecule, RDKitMolCreate
            source = PDBQTMolecule(first + end + "\n", skip_typing=True)
            molecules = RDKitMolCreate.from_pdbqt_mol(source)
            if len(molecules) == 1 and molecules[0] is not None:
                return molecules[0]
        except Exception:
            # Older writers may omit the SMILES-to-coordinate mapping.
            pass
        notes.append("Read the embedded SMILES. Coordinates were rebuilt.")
        return molecule_from_smiles(smiles[0])
    Chem, _, _, _ = _rdkit()
    mol = Chem.MolFromPDBBlock(pdbqt_to_pdb(first), removeHs=False, sanitize=True)
    if mol is None or not mol.GetNumAtoms():
        raise ChemError("Could not recover the ligand from this PDBQT. Try SDF or SMILES.")
    notes.append("No embedded SMILES. Check inferred bonds, charges and stereochemistry before editing.")
    return mol


def molecule_from_text(text: str, filename: str = "", notes=None):
    """Read SMILES, molblock, SDF, MOL, MOL2, PDBQT or PDB content."""
    Chem, _, _, _ = _rdkit()
    lower = (filename or "").lower()
    stripped = (text or "").strip()
    if not stripped:
        raise ChemError("The file is empty.")

    if lower.endswith(".pdbqt") or re.search(r"(?m)^ROOT\s*$", stripped):
        return _from_pdbqt(text, notes if notes is not None else [])

    if lower.endswith((".smi", ".smiles")):
        return molecule_from_smiles(stripped.splitlines()[0])

    if lower.endswith(".mol2"):
        return molecule_from_mol2(stripped)

    if lower.endswith((".sdf", ".sd")):
        # SDMolSupplier wants the records terminated by a newline after "$$$$"
        block = text if text.endswith("\n") else text + "\n"
        supplier = Chem.SDMolSupplier()
        supplier.SetData(block, sanitize=True, removeHs=False)
        for mol in supplier:
            if mol is not None:
                return mol
        raise ChemError("No readable molecule in that SDF file.")

    if lower.endswith((".mol", ".mdl", ".molblock")):
        return molecule_from_molblock(stripped)

    if lower.endswith((".pdb", ".ent")):
        mol = Chem.MolFromPDBBlock(stripped, removeHs=False, sanitize=True)
        if mol is None:
            raise ChemError("That PDB file could not be read as a small molecule.")
        return mol

    if stripped.lower().startswith("inchi="):
        return molecule_from_inchi(stripped)

    if "V2000" in stripped or "V3000" in stripped:
        return molecule_from_molblock(stripped)

    if "M  END" in stripped:
        return molecule_from_molblock(stripped)

    if "@<TRIPOS>MOLECULE" in stripped:
        return molecule_from_mol2(stripped)

    return molecule_from_smiles(stripped)


def has_3d_coordinates(mol) -> bool:
    if mol.GetNumConformers() == 0:
        return False
    conf = mol.GetConformer()
    if not conf.Is3D():
        return False
    zs = [conf.GetAtomPosition(i).z for i in range(mol.GetNumAtoms())]
    return max(zs) - min(zs) > 0.5


def _coordinates_sane(mol) -> bool:
    """True when every atom sits inside the box the heavy atoms span.

    Files built from a crystal structure often carry a few atoms without a
    position (RDKit puts them at the origin), which stretches the 3D view into a
    useless needle. Those structures are rebuilt instead of kept.
    """
    if mol.GetNumConformers() == 0:
        return False
    conf = mol.GetConformer()
    heavy = [conf.GetAtomPosition(atom.GetIdx()) for atom in mol.GetAtoms()
             if atom.GetAtomicNum() > 1]
    if not heavy:
        return False
    low = [min(point[i] for point in heavy) for i in range(3)]
    high = [max(point[i] for point in heavy) for i in range(3)]
    span = max(high[i] - low[i] for i in range(3))
    margin = max(3.0, span * 0.3)
    for atom in mol.GetAtoms():
        point = conf.GetAtomPosition(atom.GetIdx())
        for axis in range(3):
            if point[axis] < low[axis] - margin or point[axis] > high[axis] + margin:
                return False
    return True


def make_3d(mol, seed: int = SEED, notes: Optional[list[str]] = None, relax: bool = True):
    """Add hydrogens and, when the input has no usable 3D shape, embed and optimise one.

    A structure that arrives with sensible 3D coordinates (an exported SDF, a
    PDB, a mol2 file) keeps them, so a file this page writes can be imported back
    unchanged. Coordinates that are partly missing are rebuilt: keeping them would
    draw the molecule as a long empty needle.
    """
    Chem, AllChem, _, _ = _rdkit()
    notes = notes if notes is not None else []

    already_3d = has_3d_coordinates(mol)
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() == 0:
        raise ChemError("The structure has no atoms.")

    if already_3d and _coordinates_sane(mol):
        # read the stereocentres out of the geometry, so a structure that came
        # from an exported file keeps exactly the same parity when written again
        try:
            Chem.AssignStereochemistryFrom3D(mol)
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        except Exception:  # noqa: BLE001
            pass
        _note(notes, "the 3D coordinates in the input were kept as they were")
        return mol

    if already_3d:
        _note(notes, "some atoms in the input had no position, so the 3D shape was rebuilt")
        mol.RemoveAllConformers()

    if not has_3d_coordinates(mol):
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        params.useSmallRingTorsions = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            params.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, params) != 0:
                raise ChemError("RDKit could not generate a 3D conformation for this structure.")

    if not relax:
        return mol

    try:
        result = AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
        if result == 1:
            _note(notes, "MMFF did not fully converge; the geometry is still usable")
    except Exception:  # noqa: BLE001 - fall back to UFF when MMFF has no parameters
        try:
            AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
            _note(notes, "MMFF parameters were unavailable, so UFF was used")
        except Exception:  # noqa: BLE001
            _note(notes, "Geometry optimisation was skipped")
    return mol


def _safe(function, default=None):
    try:
        return function()
    except Exception:  # noqa: BLE001 - a descriptor that is missing must not break the build
        return default


def to_sdf(mol) -> str:
    Chem, _, _, _ = _rdkit()
    mol = Chem.Mol(mol)
    mol.SetProp("_MolFileChiralFlag", "1")
    return Chem.MolToMolBlock(mol) + "$$$$\n"


def to_pdb(mol) -> str:
    Chem, _, _, _ = _rdkit()
    return Chem.MolToPDBBlock(mol)


def to_smiles(mol) -> str:
    Chem, _, _, _ = _rdkit()
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def describe(mol) -> dict:
    """Every property the page shows, with plain numbers (no RDKit objects)."""
    Chem, _, Descriptors, rdMolDescriptors = _rdkit()
    heavy = Chem.RemoveHs(mol)

    def number(value, digits=2):
        return None if value is None else round(float(value), digits)

    def whole(value):
        return None if value is None else int(value)

    mass = _safe(lambda: Descriptors.MolWt(heavy))
    logp = _safe(lambda: Descriptors.MolLogP(heavy))
    donors = _safe(lambda: rdMolDescriptors.CalcNumHBD(heavy))
    acceptors = _safe(lambda: rdMolDescriptors.CalcNumHBA(heavy))
    violations = 0
    if mass is not None and mass > 500:
        violations += 1
    if logp is not None and logp > 5:
        violations += 1
    if donors is not None and donors > 5:
        violations += 1
    if acceptors is not None and acceptors > 10:
        violations += 1

    properties = {
        "smiles": Chem.MolToSmiles(heavy),
        "formula": rdMolDescriptors.CalcMolFormula(heavy),
        "mass": number(mass),
        "exact_mass": number(_safe(lambda: Descriptors.ExactMolWt(heavy))),
        "charge": int(Chem.GetFormalCharge(heavy)),
        "heavy_atoms": heavy.GetNumHeavyAtoms(),
        "atoms": mol.GetNumAtoms(),
        "bonds": mol.GetNumBonds(),
        "heteroatoms": _safe(lambda: sum(
            1 for atom in heavy.GetAtoms() if atom.GetSymbol() not in ("C", "H"))),
        "rotatable": whole(_safe(lambda: rdMolDescriptors.CalcNumRotatableBonds(heavy))),
        "donors": whole(donors),
        "acceptors": whole(acceptors),
        "rings": whole(_safe(lambda: rdMolDescriptors.CalcNumRings(heavy))),
        "aromatic_rings": whole(_safe(lambda: rdMolDescriptors.CalcNumAromaticRings(heavy))),
        "aliphatic_rings": whole(_safe(lambda: rdMolDescriptors.CalcNumAliphaticRings(heavy))),
        "saturated_rings": whole(_safe(lambda: rdMolDescriptors.CalcNumSaturatedRings(heavy))),
        "heterocycles": whole(_safe(lambda: rdMolDescriptors.CalcNumHeterocycles(heavy))),
        "stereocenters": whole(_safe(lambda: rdMolDescriptors.CalcNumAtomStereoCenters(heavy))),
        "unspecified_stereo": whole(
            _safe(lambda: rdMolDescriptors.CalcNumUnspecifiedAtomStereoCenters(heavy))),
        "logp": number(logp),
        "tpsa": number(_safe(lambda: rdMolDescriptors.CalcTPSA(heavy))),
        "molar_refractivity": number(_safe(lambda: Descriptors.MolMR(heavy))),
        "fraction_csp3": number(_safe(lambda: rdMolDescriptors.CalcFractionCSP3(heavy)), 3),
        "qed": None,
        "lipinski_violations": violations,
        "inchi": _safe(lambda: Chem.MolToInchi(heavy)),
        "inchikey": _safe(lambda: Chem.MolToInchiKey(heavy)),
        "formal_charges": _safe(lambda: sum(
            atom.GetFormalCharge() for atom in heavy.GetAtoms())),
    }
    try:
        from rdkit.Chem import QED
        properties["qed"] = number(QED.qed(heavy), 3)
    except Exception:  # noqa: BLE001
        pass
    return properties


def molecule_2d_block(mol) -> str:
    """A clean 2D depiction for the editor: no explicit hydrogens, absolute stereo.

    The MDL chiral flag is set so editors (Ketcher) show the centres as plain
    stereocentres instead of hanging an "AND Enantiomer" group on them; the flag
    stays 0 when it is not set, which is what made the group appear.
    """
    Chem, AllChem, _, _ = _rdkit()
    flat = Chem.Mol(mol)
    if has_3d_coordinates(flat):
        try:
            Chem.AssignStereochemistryFrom3D(flat)
        except Exception:  # noqa: BLE001 - keep whatever stereo it already had
            pass
    flat = Chem.RemoveHs(flat)
    flat.RemoveAllConformers()
    AllChem.Compute2DCoords(flat)
    try:
        Chem.AssignStereochemistry(flat, cleanIt=False, force=True)
    except Exception:  # noqa: BLE001
        pass
    flat.SetProp("_MolFileChiralFlag", "1")
    return Chem.MolToMolBlock(flat)


def warm_up() -> dict:
    """Import RDKit and build one small molecule so the first real click is fast."""
    Chem, _, _, _ = _rdkit()
    from rdkit import rdBase
    mol = Chem.MolFromSmiles("CCO")
    return {"rdkit": rdBase.rdkitVersion, "atoms": mol.GetNumAtoms()}


def build(
    *,
    smiles: Optional[str] = None,
    inchi: Optional[str] = None,
    molblock: Optional[str] = None,
    text: Optional[str] = None,
    filename: str = "",
    seed: int = SEED,
    strip_salts: bool = True,
) -> dict:
    """Read one structure and return its 3D form plus a few properties."""
    Chem, _, _, _ = _rdkit()
    notes: list[str] = []

    if molblock:
        mol = molecule_from_molblock(molblock)
        source = "drawing"
    elif inchi:
        mol = molecule_from_inchi(inchi)
        source = "InChI"
    elif smiles:
        mol = molecule_from_smiles(smiles)
        source = "SMILES"
    elif text is not None:
        mol = molecule_from_text(text, filename, notes)
        source = filename or "text"
    else:
        raise ChemError("Give a SMILES string, a drawing or a structure file.")

    if strip_salts:
        mol = largest_fragment(mol, notes)

    mol = make_3d(mol, seed=seed, notes=notes)
    try:
        # the geometry is the reference from here on, so the properties, the SDF
        # and a later re-import all describe the same stereocentres
        Chem.AssignStereochemistryFrom3D(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    except Exception:  # noqa: BLE001
        pass
    properties = describe(mol)
    depiction = molecule_2d_block(mol)

    return {
        "source": source,
        "smiles": properties["smiles"],
        "sdf": to_sdf(mol),
        "molblock_2d": depiction,
        "pdb": to_pdb(mol),
        "properties": properties,
        "notes": notes,
    }
