"""Poses of docking programs, which drop hydrogens, rename or reorder atoms and may move the receptor."""

import json

import numpy as np
import parmed as pmd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from go_builder.poses import fit, import_pose, read_poses


def _ligand(directory, smiles, seed=7):
    """Amber files of a molecule with arbitrary terms; equivalent atoms get equal charges."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))
    structure, types, count = pmd.Structure(), {}, {}
    for atom, rank in zip(mol.GetAtoms(), ranks, strict=True):
        symbol = atom.GetSymbol()
        if symbol not in types:
            types[symbol] = pmd.AtomType(symbol.lower(), None, atom.GetMass(), atom.GetAtomicNum())
            types[symbol].set_lj_params(0.1, 1.0 if symbol == "H" else 1.8)
        count[symbol] = count.get(symbol, 0) + 1
        new = pmd.Atom(name=f"{symbol}{count[symbol]}", type=symbol.lower(), atomic_number=atom.GetAtomicNum(),
                       mass=atom.GetMass(), charge=0.01 * rank)
        new.atom_type = types[symbol]
        new.solvent_radius, new.screen = 1.5, 0.8
        structure.add_atom(new, "LIG", 1)
    kind = pmd.BondType(300.0, 1.4)
    structure.bond_types.append(kind)
    for bond in mol.GetBonds():
        structure.bonds.append(pmd.Bond(structure.atoms[bond.GetBeginAtomIdx()], structure.atoms[bond.GetEndAtomIdx()], type=kind))
    structure.coordinates = mol.GetConformer().GetPositions()
    parm = pmd.amber.AmberParm.from_structure(structure)
    top, crd = directory / "lig.parm7", directory / "lig.rst7"
    parm.save(str(top))
    parm.save(str(crd))
    return mol, top, crd


def _turned(xyz, seed=3, shift=(4.0, -3.0, 9.0)):
    q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return xyz @ q + shift


def _pdb(rows):
    return "".join(
        f"HETATM{i:5d} {name:<4s} LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}\n"
        for i, (name, element, (x, y, z)) in enumerate(rows, 1)
    )


def _rows(mol, xyz, heavy_only=False, order=None, names=True):
    count, rows = {}, []
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol()
        count[symbol] = count.get(symbol, 0) + 1
        rows.append((f"{symbol}{count[symbol]}" if names else symbol, symbol, xyz[atom.GetIdx()]))
    rows = [rows[i] for i in (order if order is not None else range(len(rows)))]
    return [row for row in rows if not heavy_only or row[1] != "H"]


LACTIC = "C[C@@H](O)C(=O)NCc1ccccc1"


@pytest.mark.parametrize("names", [True, False])
def test_reordered_pose_without_hydrogens_is_completed(tmp_path, names):
    mol, top, crd = _ligand(tmp_path, LACTIC)
    xyz = _turned(mol.GetConformer().GetPositions())
    order = np.random.default_rng(0).permutation(mol.GetNumAtoms()).tolist()
    (tmp_path / "pose.pdb").write_text(_pdb(_rows(mol, xyz, True, order, names)))
    result = import_pose(tmp_path / "pose.pdb", top, tmp_path / "pose.rst7", reference_coordinates=crd)
    assert result["atoms_matched_by"] == ("names" if names else "distances")
    assert result["rigid_ligand"] and result["hydrogens_from_pose"] == 0
    back = pmd.load_file(str(top), xyz=str(tmp_path / "pose.rst7")).coordinates
    # The phenyl may be matched either way round: only its symmetric partners may differ.
    gaps = np.linalg.norm(back - xyz, axis=1)
    ranks = np.array(list(Chem.CanonicalRankAtoms(mol, breakTies=False)))
    for i in np.flatnonzero(gaps > 0.01):
        assert np.linalg.norm(back[i] - xyz[ranks == ranks[i]], axis=1).min() < 0.01
    assert (gaps[[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1 and not a.GetIsAromatic()]] < 0.01).all()


def test_flexible_pose_gets_hydrogens_with_the_right_hand(tmp_path):
    mol, top, crd = _ligand(tmp_path, LACTIC)
    other = Chem.Mol(mol)
    AllChem.EmbedMolecule(other, randomSeed=99)
    xyz = _turned(other.GetConformer().GetPositions())
    (tmp_path / "pose.pdb").write_text(_pdb(_rows(mol, xyz, heavy_only=True)))
    result = import_pose(tmp_path / "pose.pdb", top, tmp_path / "pose.rst7", reference_coordinates=crd)
    assert not result["rigid_ligand"]
    assert result["hydrogens_placed"] == 13 and result["hydrogens_placed_with_free_torsion"] == 4  # CH3 and OH
    back = pmd.load_file(str(top), xyz=str(tmp_path / "pose.rst7")).coordinates
    fixed = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1
             and a.GetNeighbors()[0].GetIsAromatic() or a.GetAtomicNum() == 1 and a.GetNeighbors()[0].GetIdx() == 1]
    assert np.linalg.norm(back[fixed] - xyz[fixed], axis=1).max() < 0.25
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            parent = atom.GetNeighbors()[0].GetIdx()
            assert 0.85 < np.linalg.norm(back[atom.GetIdx()] - back[parent]) < 1.2


def test_mirror_image_is_refused(tmp_path):
    mol, top, crd = _ligand(tmp_path, LACTIC)
    xyz = mol.GetConformer().GetPositions() * [1, 1, -1]
    (tmp_path / "pose.pdb").write_text(_pdb(_rows(mol, xyz)))
    with pytest.raises(ValueError, match="inverted"):
        import_pose(tmp_path / "pose.pdb", top, tmp_path / "pose.rst7", reference_coordinates=crd)
    assert not (tmp_path / "pose.rst7").exists()


def test_same_names_in_another_order_are_not_trusted(tmp_path):
    """A program that renumbers C1, C2, ... leaves the same set of names on other atoms."""
    mol, top, crd = _ligand(tmp_path, LACTIC)
    xyz = _turned(mol.GetConformer().GetPositions())
    order = np.random.default_rng(1).permutation(mol.GetNumAtoms()).tolist()
    rows, count = [], {}
    for name, symbol, point in _rows(mol, xyz, order=order):
        count[symbol] = count.get(symbol, 0) + 1
        rows.append((f"{symbol}{count[symbol]}", symbol, point))
    (tmp_path / "pose.pdb").write_text(_pdb(rows))
    result = import_pose(tmp_path / "pose.pdb", top, tmp_path / "pose.rst7", reference_coordinates=crd)
    assert result["atoms_matched_by"] == "distances"
    back = pmd.load_file(str(top), xyz=str(tmp_path / "pose.rst7")).coordinates
    assert np.linalg.norm(back[:5] - xyz[:5], axis=1).max() < 0.01


def _receptor(tmp_path, periodic=False):
    rng = np.random.default_rng(5)
    xyz = np.column_stack([rng.uniform(0, 30, 80), rng.uniform(0, 30, 80), rng.uniform(-1, 1, 80)]).round(3)
    rows = [(f"C{i}", "C" if i % 4 else "O", p) for i, p in enumerate(xyz)]
    rows += [("H1", "H", xyz[3] + [0, 0, 1.0])]
    (tmp_path / "receptor.pdb").write_text(_pdb(rows))
    document = {"receptor_pdb": "receptor.pdb", "boxes": [{"center": [15, 15, 0], "size": [30, 30, 20]}]}
    if periodic:
        document["periodic"] = {"axes": ["x", "y"], "copies_reach_beyond_boxes_angstrom": 12.0}
    (tmp_path / "boxes.json").write_text(json.dumps(document))
    return rows


@pytest.mark.parametrize("ligand_first", [False, True])
def test_receptor_moved_by_the_program_is_brought_back(tmp_path, ligand_first):
    mol, top, crd = _ligand(tmp_path, LACTIC)
    receptor = _receptor(tmp_path)
    ligand = _rows(mol, _turned(mol.GetConformer().GetPositions(), shift=(15, 15, 5)))
    rows = ligand + receptor if ligand_first else receptor + ligand
    moved = _turned(np.array([row[2] for row in rows]), seed=8, shift=(-20, 5, 1))
    (tmp_path / "complex.pdb").write_text(_pdb([(n, e, p) for (n, e, _), p in zip(rows, moved, strict=True)]))
    result = import_pose(tmp_path / "complex.pdb", top, tmp_path / "pose.rst7", boxes=tmp_path / "boxes.json",
                         reference_coordinates=crd)
    assert result["receptor_in_pose"] and result["receptor_moved_back"]
    back = pmd.load_file(str(top), xyz=str(tmp_path / "pose.rst7")).coordinates
    assert back == pytest.approx(np.array([row[2] for row in ligand]), abs=5e-3)
    with pytest.raises(ValueError, match="--boxes"):
        import_pose(tmp_path / "complex.pdb", top, tmp_path / "other.rst7", reference_coordinates=crd)
    # PatchDock can leave the END record of the receptor between the two molecules.
    half = len(ligand) if ligand_first else len(receptor)
    turned = [(n, e, p) for (n, e, _), p in zip(rows, moved, strict=True)]
    (tmp_path / "ended.pdb").write_text(_pdb(turned[:half]) + "END\n" + _pdb(turned[half:]) + "END\n")
    ended = import_pose(tmp_path / "ended.pdb", top, tmp_path / "ended.rst7", boxes=tmp_path / "boxes.json",
                        reference_coordinates=crd)
    assert ended["poses_in_file"] == 1
    assert (tmp_path / "ended.rst7").read_text() == (tmp_path / "pose.rst7").read_text()
    broken = [(n, e, np.asarray(p) * [1.1, 1, 1]) for n, e, p in rows]
    (tmp_path / "broken.pdb").write_text(_pdb(broken))
    with pytest.raises(ValueError, match="not the one"):
        import_pose(tmp_path / "broken.pdb", top, tmp_path / "other.rst7", boxes=tmp_path / "boxes.json",
                    reference_coordinates=crd)


def test_pose_on_the_rim_of_a_copied_sheet_is_refused(tmp_path):
    mol, top, crd = _ligand(tmp_path, LACTIC)
    _receptor(tmp_path, periodic=True)
    for name, shift, good in (("inside", (15, 15, 5), True), ("rim", (39, 15, 5), False)):
        xyz = _turned(mol.GetConformer().GetPositions(), shift=shift)
        (tmp_path / f"{name}.pdb").write_text(_pdb(_rows(mol, xyz)))
        arguments = (tmp_path / f"{name}.pdb", top, tmp_path / f"{name}.rst7")
        if good:
            import_pose(*arguments, boxes=tmp_path / "boxes.json", reference_coordinates=crd)
        else:
            with pytest.raises(ValueError, match="edge of the copied sheet"):
                import_pose(*arguments, boxes=tmp_path / "boxes.json", reference_coordinates=crd)


def test_formats_and_pose_numbers(tmp_path):
    mol, top, crd = _ligand(tmp_path, "CCO")
    first = mol.GetConformer().GetPositions()
    rows = [_rows(mol, first), _rows(mol, first + 5)]
    types = {"C": "C.3", "O": "O.3", "H": "H"}
    bonds = "".join(f"{b.GetIdx() + 1} {b.GetBeginAtomIdx() + 1} {b.GetEndAtomIdx() + 1} 1\n" for b in mol.GetBonds())
    (tmp_path / "p.mol2").write_text("".join(
        f"@<TRIPOS>MOLECULE\nx\n9 8\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n"
        + "".join(f"{i} {n} {x} {y} {z} {types[e]} 1 LIG 0.0\n" for i, (n, e, (x, y, z)) in enumerate(pose, 1))
        + "@<TRIPOS>BOND\n" + bonds for pose in rows
    ))
    pdbqt = [line[:66] + f"    +0.000 {'OA' if line[76:78].strip() == 'O' else line[76:78].strip()}\n"
             for line in _pdb([r for r in rows[1] if r[1] != "H"]).splitlines()]
    (tmp_path / "p.dlg").write_text("header\n" + "".join(
        "DOCKED: " + line for line in ["MODEL        1\n", *pdbqt, "ENDMDL\n"]) + "ATOM      1  X   XXX\n")
    (tmp_path / "p.dok").write_text("REMARK Cluster 1\n" + _pdb(rows[0]) + "END\nREMARK Cluster 2\n" + _pdb(rows[1]) + "END\n")
    assert [len(read_poses(tmp_path / f"p.{kind}")) for kind in ("mol2", "dlg", "dok")] == [2, 1, 2]
    for kind, model in (("mol2", 2), ("dlg", 1), ("dok", 2)):
        import_pose(tmp_path / f"p.{kind}", top, tmp_path / f"{kind}.rst7", model=model, reference_coordinates=crd)
        back = pmd.load_file(str(top), xyz=str(tmp_path / f"{kind}.rst7")).coordinates
        assert back[:3] == pytest.approx(first[:3] + 5, abs=2e-3)
    with pytest.raises(ValueError, match="2 poses"):
        import_pose(tmp_path / "p.dok", top, tmp_path / "x.rst7", model=3, reference_coordinates=crd)
    with pytest.raises(ValueError, match="lacks hydrogens"):
        import_pose(tmp_path / "p.dlg", top, tmp_path / "x.rst7")


def test_fit_is_a_proper_rotation():
    xyz = np.random.default_rng(2).normal(size=(6, 3))
    rotation, shift, rmsd = fit(xyz, _turned(xyz))
    assert rmsd < 1e-9 and np.linalg.det(rotation) == pytest.approx(1.0)
    assert xyz @ rotation + shift == pytest.approx(_turned(xyz))
    assert np.linalg.det(fit(xyz, xyz * [1, 1, -1])[0]) == pytest.approx(1.0)


def _angles(mol, xyz):
    values = []
    for atom in mol.GetAtoms():
        around = [xyz[p.GetIdx()] - xyz[atom.GetIdx()] for p in atom.GetNeighbors()]
        if len(around) == 4:
            values += [np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))
                       for i, a in enumerate(around) for b in around[:i]]
    return values


@pytest.mark.parametrize("smiles", [
    "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O",  # the methyls of an isopropyl are not interchangeable in space
    "C[C@H](O)[C@@H](C)O",
    "O=C(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",  # millions of matches when counted one by one
])
def test_exchanged_prochiral_groups_keep_tetrahedral_carbons(tmp_path, smiles):
    mol, top, crd = _ligand(tmp_path, smiles)
    for seed in range(6):
        xyz = _turned(mol.GetConformer().GetPositions(), seed)
        order = np.random.default_rng(seed).permutation(mol.GetNumAtoms()).tolist()
        (tmp_path / "pose.pdb").write_text(_pdb(_rows(mol, xyz, True, order, False)))
        import_pose(tmp_path / "pose.pdb", top, tmp_path / f"{seed}.rst7", reference_coordinates=crd)
        back = pmd.load_file(str(top), xyz=str(tmp_path / f"{seed}.rst7")).coordinates
        assert min(_angles(mol, back)) > min(_angles(mol, xyz)) - 1.0


def test_neutral_acid_from_an_sdf_pose_keeps_its_proton(tmp_path):
    mol, top, crd = _ligand(tmp_path, "OC(=O)c1ccccc1O")
    order = np.random.default_rng(2).permutation(mol.GetNumAtoms()).tolist()
    turned = Chem.RenumberAtoms(mol, order)
    xyz = _turned(turned.GetConformer().GetPositions())
    for i, point in enumerate(xyz):
        turned.GetConformer().SetAtomPosition(i, point.tolist())
    Chem.MolToMolFile(turned, str(tmp_path / "pose.sdf"))
    result = import_pose(tmp_path / "pose.sdf", top, tmp_path / "pose.rst7", reference_coordinates=crd)
    assert result["hydrogens_placed"] == 0
    back = pmd.load_file(str(top), xyz=str(tmp_path / "pose.rst7")).coordinates
    assert back[order] == pytest.approx(xyz, abs=2e-3)


def test_wrong_protonation_state_is_refused(tmp_path):
    mol, top, crd = _ligand(tmp_path, "CC(=O)[O-]")
    acid = Chem.AddHs(Chem.MolFromSmiles("CC(=O)O"))
    AllChem.EmbedMolecule(acid, randomSeed=1)
    (tmp_path / "pose.pdb").write_text(_pdb(_rows(acid, acid.GetConformer().GetPositions())))
    with pytest.raises(ValueError, match="protonation"):
        import_pose(tmp_path / "pose.pdb", top, tmp_path / "pose.rst7", reference_coordinates=crd)


def test_mirror_image_without_hydrogens_on_carbon_is_refused(tmp_path):
    mol, top, crd = _ligand(tmp_path, "C[C@](F)(Cl)C(=O)O")
    xyz = mol.GetConformer().GetPositions() * [1, 1, -1]
    (tmp_path / "pose.pdb").write_text(_pdb(_rows(mol, xyz, heavy_only=True)))
    with pytest.raises(ValueError, match="inverted"):
        import_pose(tmp_path / "pose.pdb", top, tmp_path / "pose.rst7", reference_coordinates=crd)


def test_ligand_hydrogens_before_its_heavy_atoms_are_found_beside_the_receptor(tmp_path):
    mol, top, crd = _ligand(tmp_path, LACTIC)
    receptor = _receptor(tmp_path)
    ligand = _rows(mol, _turned(mol.GetConformer().GetPositions(), shift=(15, 15, 12)))
    ordered = [row for row in ligand if row[1] == "H"] + [row for row in ligand if row[1] != "H"]
    (tmp_path / "complex.pdb").write_text(_pdb(receptor + ordered))
    result = import_pose(tmp_path / "complex.pdb", top, tmp_path / "pose.rst7", boxes=tmp_path / "boxes.json",
                         reference_coordinates=crd)
    assert result["hydrogens_placed"] == 0
    back = pmd.load_file(str(top), xyz=str(tmp_path / "pose.rst7")).coordinates
    assert back == pytest.approx(np.array([row[2] for row in ligand]), abs=5e-3)


def test_ligand_hydrogen_nearer_to_the_sheet_than_to_its_own_atom(tmp_path):
    mol, top, crd = _ligand(tmp_path, LACTIC)
    xyz = _turned(mol.GetConformer().GetPositions(), shift=(15, 15, 12))
    hydrogen = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 1)
    away = xyz[hydrogen.GetIdx()] - xyz[hydrogen.GetNeighbors()[0].GetIdx()]
    receptor = _receptor(tmp_path)
    # A clash, as rigid docking leaves them: one sheet atom 0.8 A from a hydrogen of the ligand.
    receptor[7] = ("C7", "C", (xyz[hydrogen.GetIdx()] + 0.8 * away / np.linalg.norm(away)).round(3))
    (tmp_path / "receptor.pdb").write_text(_pdb(receptor))
    (tmp_path / "complex.pdb").write_text(_pdb(receptor + _rows(mol, xyz)))
    result = import_pose(tmp_path / "complex.pdb", top, tmp_path / "pose.rst7", boxes=tmp_path / "boxes.json",
                         reference_coordinates=crd)
    assert result["hydrogens_placed"] == 0
    back = pmd.load_file(str(top), xyz=str(tmp_path / "pose.rst7")).coordinates
    assert back == pytest.approx(xyz, abs=5e-3)


def test_carbon_called_cl_in_a_pose_without_elements(tmp_path):
    """FireDock writes no elements, and GO has carbons called CL."""
    mol, top, crd = _ligand(tmp_path, LACTIC)
    receptor = _receptor(tmp_path)
    receptor[1] = ("CL", *receptor[1][1:])
    (tmp_path / "receptor.pdb").write_text(_pdb(receptor).replace(" LIG ", " GGG "))
    ligand = _rows(mol, _turned(mol.GetConformer().GetPositions(), shift=(15, 15, 12)), heavy_only=True)
    text = _pdb(receptor[:-1]).replace(" LIG ", " GGG ") + _pdb(ligand)
    (tmp_path / "complex.pdb").write_text("\n".join(line[:66] for line in text.splitlines()) + "\n")
    result = import_pose(tmp_path / "complex.pdb", top, tmp_path / "pose.rst7", boxes=tmp_path / "boxes.json",
                         reference_coordinates=crd)
    assert result["receptor_in_pose"] and result["hydrogens_from_pose"] == 0


def test_macrocycle_atoms_of_meeko(tmp_path):
    """Meeko opens large rings: CG0 is a carbon, G0 a point that holds the ring closed."""
    from go_builder.docking import _read_pdb_atoms

    mol, top, crd = _ligand(tmp_path, "CCO")
    rows = _pdb(_rows(mol, mol.GetConformer().GetPositions(), heavy_only=True)).splitlines()
    kinds = ["CG0", "C", "OA"]
    lines = [row[:66] + f"    +0.000 {kind}\n" for row, kind in zip(rows, kinds, strict=True)]
    lines.append(lines[0].replace("CG0", "G0"))
    (tmp_path / "p.pdbqt").write_text("MODEL 1\n" + "".join(lines) + "ENDMDL\n")
    import_pose(tmp_path / "p.pdbqt", top, tmp_path / "pose.rst7", reference_coordinates=crd)
    assert len(_read_pdb_atoms(tmp_path / "p.pdbqt", pdbqt=True)) == 3
