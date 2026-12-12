"""Coordinate-only mmCIF copies for result archives, in the original reference frame."""

from __future__ import annotations

from .pdbqt import pdbqt_to_pdb


def _read(text, ext):
    import gemmi

    if ext == "cif":
        structure = gemmi.make_structure_from_block(gemmi.cif.read_string(text).sole_block())
    else:
        if ext in ("sdf", "mol2"):
            from .chem import molecule_from_text, to_pdb
            text = to_pdb(molecule_from_text(text, "structure." + ext))
        structure = gemmi.read_pdb_string(text)
    if not len(structure) or not structure[0].count_atom_sites():
        raise ValueError("No coordinates available for CIF export.")
    return structure


def _write(structure, name):
    structure.name = name
    structure.setup_entities()
    structure.assign_label_seq_id()
    structure.assign_serial_numbers()
    return structure.make_mmcif_document().as_string()


def _ligand(structure, chain_id):
    """Assign a distinct chain and unique atom labels, even for repeated PDBQT names."""
    import gemmi

    result = gemmi.Structure()
    for index, model in enumerate(structure, 1):
        residue = gemmi.Residue()
        residue.name = "LIG"
        residue.seqid = gemmi.SeqId(1, " ")
        residue.het_flag = "H"
        for site in model.all():
            atom = site.atom.clone()
            atom.name = atom.element.name + str(len(residue) + 1)
            residue.add_atom(atom)
        chain = gemmi.Chain(chain_id)
        chain.add_residue(residue)
        result.add_model(gemmi.Model(str(index)))
        result[-1].add_chain(chain)
    return result


def cif_files(receptor, poses, ligand_pdbqt=""):
    """Yield one entry at a time to avoid keeping all complexes in memory."""
    protein = _read(receptor["text"], receptor["ext"]) if receptor.get("text", "").strip() else None
    used = {chain.name for model in protein for chain in model} if protein else set()
    chain_id = "L"
    while chain_id in used:
        chain_id += "L"

    if protein:
        if sum(m.count_atom_sites() for m in protein) * len(poses) > 2_000_000:
            raise ValueError("Too many atoms across complexes for a single CIF archive.")
        yield "cif/receptor.cif", _write(protein.clone(), "receptor")
    if ligand_pdbqt:
        ligand = _ligand(_read(pdbqt_to_pdb(ligand_pdbqt), "pdb"), chain_id)
        yield "cif/ligand.cif", _write(ligand, "ligand")
    for index, pose in enumerate(poses, 1):
        ligand = _ligand(_read(pose["pdb"], pose.get("ext", "pdb")), chain_id)
        name = f"pose_{index:03d}"
        yield f"cif/poses/{name}.cif", _write(ligand.clone(), name)
        if protein:
            combined = protein.clone()
            for i, model in enumerate(combined):
                model.add_chain(ligand[min(i, len(ligand) - 1)][0])
            name = f"complex_{index:03d}"
            yield f"cif/complexes/{name}.cif", _write(combined, name)
