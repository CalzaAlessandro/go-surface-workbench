"""A periodic sheet as docking receptor, the assembled pose, and its finite form for MM/GBSA."""

import json

import numpy as np
import parmed as pmd
import pytest
from scipy.spatial import cKDTree
from test_complexes import methane

from go_builder.build import build_sheet
from go_builder.complexes import assemble_complex
from go_builder.periodic_gbsa import prepare_periodic_gbsa
from go_builder.periodic_topology import export_periodic_amber
from go_builder.snapshot import prepare_docking_receptor

SHEET = {
    "nx": 8, "ny": 10, "seed": 3, "pbc": [True, True, False], "vacuum": 30, "faces": "both",
    "groups": {"OH": 6, "epoxide": 3},
}


@pytest.fixture(scope="module")
def sheet(tmp_path_factory):
    directory = tmp_path_factory.mktemp("sheet")
    files = export_periodic_amber(build_sheet(SHEET), directory / "dry", preset="gaff2_v3.0.1")
    top = next(p for p in map(str, files.values()) if p.endswith((".prmtop", ".parm7")))
    crd = next(p for p in map(str, files.values()) if p.endswith((".inpcrd", ".rst7")))
    return top, crd


def _pdb(path):
    atoms = [line for line in open(path) if line.startswith(("ATOM", "HETATM"))]
    return np.array([[float(line[i:i + 8]) for i in (30, 38, 46)] for line in atoms]), [
        (line[12:16].strip(), line[22:27]) for line in atoms
    ]


def _neighbours(points, atoms, radius, lengths=None):
    """Sorted distances from each point to the atoms, over all lattice copies when a cell is given."""
    if lengths is not None:
        n = [int(np.ceil(radius / length)) + 1 for length in lengths]
        atoms = np.vstack([
            atoms + [i * lengths[0], j * lengths[1], 0]
            for i in range(-n[0], n[0] + 1) for j in range(-n[1], n[1] + 1)
        ])
    tree = cKDTree(atoms)
    return [np.sort(np.linalg.norm(atoms[tree.query_ball_point(p, radius)] - p, axis=1)) for p in points]


@pytest.mark.parametrize("wrapped", [False, True])
def test_receptor_of_a_periodic_sheet_has_no_edge_inside_the_boxes(tmp_path, sheet, wrapped):
    top, crd = sheet
    source = pmd.load_file(top, xyz=crd)
    if wrapped:  # a frame drifted by a fraction of the cell, each atom in its nearest cell
        moved = (source.coordinates + [7.3, -11.1, 4.0]) % source.box[:3]
        restart = pmd.amber.Rst7(natom=len(source.atoms))
        restart.box, restart.coordinates = source.box, moved
        crd = tmp_path / "wrapped.rst7"
        restart.write(str(crd))
    result = prepare_docking_receptor(top, crd, tmp_path / "dock", box_size=[20, 20, 20])
    assert result["periodic"]["axes"] == ["x", "y"]
    kept = pmd.load_file(result["topology"], xyz=result["coordinates"])
    assert kept.box[:3] == pytest.approx(source.box[:3], abs=1e-4)
    assert len(kept.atoms) == len(source.atoms) and len(kept.bonds) == len(source.bonds)

    patch, names = _pdb(tmp_path / "dock/receptor.pdb")
    lengths = np.array(kept.box[:3])
    rng = np.random.default_rng(1)
    middle = kept.coordinates[:, 2].mean()
    points = np.column_stack([
        rng.uniform(0, lengths[0], 40), rng.uniform(0, lengths[1], 40), rng.uniform(middle - 6, middle + 6, 40)
    ])
    corners = np.array([[x, y, middle + 3] for x in (0, lengths[0]) for y in (0, lengths[1])])
    points = np.vstack([points, corners])
    for near, true in zip(
        _neighbours(points, patch, 9.0), _neighbours(points, kept.coordinates, 9.0, lengths), strict=True
    ):
        assert len(near) == len(true)
        assert near == pytest.approx(true, abs=2e-3)
    # The boxes cover the whole cell, and no residue is cut.
    for corner in corners:
        assert any(
            np.all(np.abs(corner - b["center"]) <= np.array(b["size"]) / 2 + 1e-6) for b in result["boxes"]
        )
    sizes = {}
    for _, residue in names:
        sizes[residue] = sizes.get(residue, 0) + 1
    assert set(sizes.values()) <= {len(r.atoms) for r in kept.residues}


def test_ribbon_is_repeated_along_its_axis_only(tmp_path):
    model = build_sheet({**SHEET, "pbc": [False, True, False], "vacuum": 20})
    files = [str(p) for p in export_periodic_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1").values()]
    top = next(p for p in files if p.endswith((".prmtop", ".parm7")))
    crd = next(p for p in files if p.endswith((".inpcrd", ".rst7")))
    result = prepare_docking_receptor(top, crd, tmp_path / "dock", box_size=[20, 20, 20])
    assert result["periodic"]["axes"] == ["y"]
    kept = pmd.load_file(result["topology"], xyz=result["coordinates"])
    patch, _ = _pdb(tmp_path / "dock/receptor.pdb")
    assert np.ptp(patch[:, 0]) == pytest.approx(np.ptp(kept.coordinates[:, 0]), abs=2e-3)
    assert np.ptp(patch[:, 1]) > kept.box[1] + 20


def _pose(sheet, tmp_path, shift=(0, 0), **options):
    """Methane 3.6 A above the highest atom, near a corner of the cell, moved by whole cells."""
    top, crd = sheet
    source = pmd.load_file(top, xyz=crd)
    height = source.coordinates[:, 2].max() + 3.6
    place = [1.0 + shift[0] * source.box[0], 1.0 + shift[1] * source.box[1], height]
    ligand, coordinates = methane(tmp_path, "lig", place, radii="mbondi2")
    return source, assemble_complex(top, crd, [ligand], [coordinates], tmp_path / "complex", **options)


def test_pose_returns_to_the_periodic_sheet_with_its_cell(tmp_path, sheet):
    source, result = _pose(sheet, tmp_path, shift=(-1, 2))
    assert result["periodic"]["axes"] == ["x", "y"]
    complex_ = pmd.load_file(str(tmp_path / "complex/compl.parm7"), xyz=str(tmp_path / "complex/compl.rst7"))
    assert complex_.box[:2] == pytest.approx(source.box[:2], abs=1e-4)
    n = len(source.atoms)
    assert len(complex_.bonds) == len(source.bonds) + 4
    # The shift is a lattice translation, and the molecule ends beside the stored sheet.
    lengths = np.array(source.box[:2])
    offset = (complex_.coordinates[n, :2] - [1.0, 1.0]) / lengths
    assert offset == pytest.approx(np.rint(offset), abs=1e-4)
    assert np.all(np.abs(complex_.coordinates[n, :2] - source.coordinates[:, :2].mean(axis=0)) <= lengths / 2 + 1e-3)
    assert result["gbsa"]["ready"] is False
    assert any("periodic-gbsa" in blocker for blocker in result["gbsa"]["blockers"])


def test_templates_for_a_finite_solute_are_refused_on_a_periodic_sheet(tmp_path, sheet):
    with pytest.raises(ValueError, match="periodic-gbsa"):
        _pose(sheet, tmp_path, write_solvent_templates=True)
    assert not (tmp_path / "complex").exists()


@pytest.mark.parametrize("reach", [5.0, 40.0])
def test_finite_form_for_gbsa_keeps_every_contact(tmp_path, sheet, reach):
    source, _ = _pose(sheet, tmp_path)
    base = pmd.load_file(str(tmp_path / "complex/compl.parm7"), xyz=str(tmp_path / "complex/compl.rst7"))
    n, lengths = len(source.atoms), np.array(base.box[:3])
    frames = [base.coordinates, (base.coordinates + [9.0, 5.0, 3.0]) % lengths]
    trajectory = tmp_path / "md.nc"
    writer = pmd.amber.NetCDFTraj.open_new(str(trajectory), natom=len(base.atoms), box=True)
    for number, xyz in enumerate(frames):
        writer.add_coordinates(xyz)
        writer.add_box(base.box)
        writer.add_time(number)
    writer.close()
    result = prepare_periodic_gbsa(
        tmp_path / "complex/compl.parm7", trajectory, tmp_path / "gb", ligand_mask=":MET", reach=reach
    )
    assert result["frames"] == [1, 2]
    assert all(cells % 2 == 1 for cells in result["cells"])
    assert min(result["reach_angstrom"]) >= reach
    parts = {name: pmd.load_file(str(tmp_path / f"gb/{name}.parm7")) for name in ("compl", "rec", "lig")}
    copies = result["cells"][0] * result["cells"][1]
    assert len(parts["rec"].atoms) == n * copies and len(parts["lig"].atoms) == 5
    assert all(part.box is None for part in parts.values())
    assert [a.charge for a in parts["rec"].atoms[:n]] == pytest.approx([a.charge for a in source.atoms], abs=1e-6)
    assert all(b.type.k == 0 for b in parts["rec"].bonds) and all(b.type.k > 0 for b in parts["lig"].bonds)

    dry = pmd.amber.NetCDFTraj.open_old(str(tmp_path / "gb/dry.nc")).coordinates
    assert dry.shape == (2, n * copies + 5, 3)
    radius = min(reach, 11.0) - 2  # the methane is 2 A wide
    for frame, xyz in zip(dry, frames, strict=True):
        guest = frame[-5:]
        assert guest.mean(axis=0) == pytest.approx([0, 0, 0], abs=1e-3)
        assert np.linalg.norm(guest[1:] - guest[0], axis=1) == pytest.approx([1.0895] * 4, abs=1e-3)
        around = _neighbours(guest, frame[:-5], radius)
        whole = np.vstack([xyz[:n] + [0, 0, k * lengths[2]] for k in (-1, 0, 1)])
        true = _neighbours(xyz[n:], whole, radius, lengths[:2])
        for near, expected in zip(around, true, strict=True):
            assert near == pytest.approx(expected, abs=2e-3)
    assert "-y dry.nc" in json.loads((tmp_path / "gb/periodic_gbsa.json").read_text())["command"]


def test_gbsa_refuses_a_mask_of_the_sheet_and_a_finite_system(tmp_path, sheet):
    _pose(sheet, tmp_path)
    top, crd = tmp_path / "complex/compl.parm7", tmp_path / "complex/compl.rst7"
    with pytest.raises(ValueError, match="sheet|whole molecules"):
        prepare_periodic_gbsa(top, crd, tmp_path / "gb", ligand_mask=":1")
    ligand, coordinates = methane(tmp_path, "other")
    with pytest.raises(ValueError, match="no cell|repeats"):
        prepare_periodic_gbsa(ligand, coordinates, tmp_path / "gb", ligand_mask=":1")
    assert not (tmp_path / "gb").exists()


def _pdbqt(path):
    return [
        (line[12:16].strip(), line[17:20].strip(), [float(line[i:i + 8]) for i in (30, 38, 46)],
         float(line[68:76]), line[77:].strip())
        for line in open(path) if line.startswith("ATOM")
    ]


def test_pdbqt_receptor_is_the_pdb_one_with_types_from_the_topology(tmp_path, sheet):
    from go_builder.docking import _validate_receptor_identity

    result = prepare_docking_receptor(*sheet, tmp_path / "dock", box_size=[20, 20, 20])
    _validate_receptor_identity(tmp_path / "dock/receptor.pdb", tmp_path / "dock/receptor.pdbqt")
    kept = pmd.load_file(result["topology"])
    rows = _pdbqt(tmp_path / "dock/receptor.pdbqt")
    first = rows[:len(kept.atoms)]  # the cell comes first; this sheet has no hydrogen on carbon
    assert [row[0] for row in first] == [a.name for a in kept.atoms]
    assert [row[3] for row in first] == pytest.approx([a.charge for a in kept.atoms], abs=5.1e-4)
    for atom, row in zip(kept.atoms, first, strict=True):
        expected = {8: "OA", 1: "HD"}.get(atom.atomic_number)
        if atom.atomic_number == 6:
            expected = "C" if len(atom.bond_partners) == 4 else row[4]
        assert row[4] == expected
    flat = [row[4] for atom, row in zip(kept.atoms, first, strict=True)
            if atom.atomic_number == 6 and len(atom.bond_partners) == 3]
    assert flat.count("A") > 0.9 * len(flat)


def test_mol2_receptor_keeps_every_atom_bond_and_charge(tmp_path, sheet):
    result = prepare_docking_receptor(*sheet, tmp_path / "dock", box_size=[20, 20, 20])
    kept = pmd.load_file(result["topology"])
    patch, _ = _pdb(tmp_path / "dock/receptor.pdb")
    text = (tmp_path / "dock/receptor.mol2").read_text()
    atoms = [line.split() for line in text.split("@<TRIPOS>ATOM\n")[1].split("@<TRIPOS>BOND")[0].splitlines()]
    bonds = [line.split() for line in text.split("@<TRIPOS>BOND\n")[1].splitlines()]
    xyz = np.array([[float(v) for v in atom[2:5]] for atom in atoms])
    assert xyz == pytest.approx(patch, abs=6e-4)
    assert [float(a[8]) for a in atoms[:len(kept.atoms)]] == pytest.approx([a.charge for a in kept.atoms], abs=1e-5)
    pairs = np.array([[int(b[1]), int(b[2])] for b in bonds]) - 1
    assert np.linalg.norm(xyz[pairs[:, 0]] - xyz[pairs[:, 1]], axis=1).max() < 1.8
    # Atoms of the cell have all their bonds; only the outer rim of the copies lacks some.
    degree = np.bincount(pairs.ravel(), minlength=len(atoms))[:len(kept.atoms)]
    assert degree.tolist() == [len(a.bond_partners) for a in kept.atoms]
    assert {a[5] for a in atoms} <= {"C.ar", "C.2", "C.3", "O.3", "H"}


def test_autodock_types_of_grafts_and_edges():
    from rdkit import Chem

    from go_builder.snapshot import autodock_types

    structure = pmd.Structure()
    #        aromatic amide N,    amine, ammonium, acid, thioether, pyridine N, methyl
    smiles = "CC(=O)Nc1ccc(CN(C)C)cc1.C[NH3+].CC(=O)O.CSC.c1ccncc1"
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    for atom in mol.GetAtoms():
        kind = "n4" if atom.GetFormalCharge() and atom.GetSymbol() == "N" else atom.GetSymbol().lower()
        structure.add_atom(pmd.Atom(name="X", type=kind, atomic_number=atom.GetAtomicNum(), charge=0.1), "X", 1)
    for bond in mol.GetBonds():
        structure.bonds.append(pmd.Bond(structure.atoms[bond.GetBeginAtomIdx()], structure.atoms[bond.GetEndAtomIdx()]))
    kinds, charges = autodock_types(structure)
    by = [(a.GetSymbol(), a.GetIsAromatic(), a.GetFormalCharge(), kinds[a.GetIdx()]) for a in mol.GetAtoms()]
    assert [k for s, _, _, k in by if s == "N"] == ["N", "NA", "N", "NA"]
    assert {k for s, _, _, k in by if s == "O"} == {"OA"} and {k for s, _, _, k in by if s == "S"} == {"SA"}
    assert {k for s, ring, _, k in by if s == "C" and ring} == {"A"}
    assert {k for s, ring, _, k in by if s == "C" and not ring} == {"C"}
    assert kinds.count("HD") == 5 and sum(charges) == pytest.approx(0.1 * len(kinds))


@pytest.mark.parametrize("size", [[20, 20, 20], [46, 60, 20]])
def test_copies_reach_beyond_boxes_of_any_size(tmp_path, sheet, size):
    result = prepare_docking_receptor(*sheet, tmp_path / "dock", box_size=size)
    patch, _ = _pdb(tmp_path / "dock/receptor.pdb")
    for box in result["boxes"]:
        low, high = (np.array(box["center"]) + sign * np.array(box["size"]) / 2 for sign in (-1, 1))
        assert np.all(patch[:, :2].min(axis=0) < low[:2] - 10.5) and np.all(patch[:, :2].max(axis=0) > high[:2] + 10.5)


def test_residue_numbers_start_again_after_9999(sheet):
    from go_builder.snapshot import sheet_with_copies

    top, crd = sheet
    source = pmd.load_file(top, xyz=crd)
    model = sheet_with_copies(source, source.coordinates, source.box[:3], (0, 1), 85.0)
    model = model[0] if isinstance(model, tuple) else model
    numbers = [atom["resid"] for atom in model["atoms"]]
    assert max(numbers) == 9999 and min(numbers) == 1
    assert max(atom["metadata"]["residue"] for atom in model["atoms"]) > 9999


def test_nothing_is_left_after_a_failure(tmp_path, sheet, monkeypatch):
    from go_builder import snapshot

    def fail(*_, **__):
        raise ValueError("late")

    monkeypatch.setattr(snapshot, "write_receptor_mol2", fail)
    with pytest.raises(ValueError, match="late"):
        prepare_docking_receptor(*sheet, tmp_path / "dock", box_size=[20, 20, 20])
    assert not (tmp_path / "dock").exists()


def _trajectory(path, frames, box):
    writer = pmd.amber.NetCDFTraj.open_new(str(path), natom=len(frames[0]), box=True)
    for number, xyz in enumerate(frames):
        writer.add_coordinates(xyz)
        writer.add_box(box)
        writer.add_time(number)
    writer.close()
    return path


def test_sheet_stays_in_one_piece_when_the_molecule_is_in_the_water(tmp_path, sheet):
    source, _ = _pose(sheet, tmp_path)
    base = pmd.load_file(str(tmp_path / "complex/compl.parm7"), xyz=str(tmp_path / "complex/compl.rst7"))
    n, frames = len(source.atoms), []
    middle = source.coordinates[:, 2].mean()
    for z in (0.5, 0.5):  # half a cell from the sheet, and the same frame wrapped
        xyz = base.coordinates.copy()
        xyz[n:, 2] += middle + z * base.box[2] - xyz[n:, 2].mean()
        frames.append(xyz)
    frames[1] = (frames[1] + [3.0, 2.0, -middle]) % base.box[:3]
    result = prepare_periodic_gbsa(
        tmp_path / "complex/compl.parm7", _trajectory(tmp_path / "md.nc", frames, base.box), tmp_path / "gb",
        ligand_mask=":MET", reach=10.0,
    )
    dry = pmd.amber.NetCDFTraj.open_old(str(tmp_path / "gb/dry.nc")).coordinates
    for frame in dry:
        assert np.ptp(frame[:-5, 2]) == pytest.approx(np.ptp(source.coordinates[:, 2]), abs=1e-2)
    assert any("2 of 2 frames" in warning for warning in result["warnings"])


def test_reach_counts_from_the_edge_of_the_molecule_in_every_frame(tmp_path, sheet):
    source, _ = _pose(sheet, tmp_path)
    base = pmd.load_file(str(tmp_path / "complex/compl.parm7"), xyz=str(tmp_path / "complex/compl.rst7"))
    result = prepare_periodic_gbsa(tmp_path / "complex/compl.parm7", tmp_path / "complex/compl.rst7",
                                   tmp_path / "gb", ligand_mask=":MET", reach=25.0)
    frame = pmd.amber.NetCDFTraj.open_old(str(tmp_path / "gb/dry.nc")).coordinates[0]
    host, guest = frame[:-5, :2], frame[-5:, :2]
    room = np.minimum(host.max(axis=0) - guest.max(axis=0), guest.min(axis=0) - host.min(axis=0))
    assert min(result["reach_angstrom"]) >= 25 and np.all(room >= np.array(result["reach_angstrom"]) - 1.0)
    for stop in (0, -1, 1.5):
        with pytest.raises(ValueError, match="stop"):
            prepare_periodic_gbsa(tmp_path / "complex/compl.parm7", tmp_path / "complex/compl.rst7",
                                  tmp_path / "bad", ligand_mask=":MET", stop=stop)
    assert len(base.atoms) == len(source.atoms) + 5


def test_periodic_receptor_given_as_pdb_uses_its_cell(tmp_path, sheet):
    top, crd = sheet
    source = pmd.load_file(top, xyz=crd)
    source.save(str(tmp_path / "sheet.pdb"))
    ligand, coordinates = methane(tmp_path, "lig", [1.0, 1.0, source.coordinates[:, 2].max() + 3.6], radii="mbondi2")
    result = assemble_complex(top, tmp_path / "sheet.pdb", [ligand], [coordinates], tmp_path / "complex")
    assert result["periodic"]["axes"] == ["x", "y"]


def test_ribbons_do_not_send_the_user_in_circles(tmp_path):
    model = build_sheet({**SHEET, "pbc": [False, True, False], "vacuum": 20})
    files = [str(p) for p in export_periodic_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1").values()]
    top = next(p for p in files if p.endswith((".prmtop", ".parm7")))
    crd = next(p for p in files if p.endswith((".inpcrd", ".rst7")))
    source = pmd.load_file(top, xyz=crd)
    place = [*source.coordinates[:, :2].mean(axis=0), source.coordinates[:, 2].max() + 3.6]
    ligand, coordinates = methane(tmp_path, "lig", place, radii="mbondi2")
    result = assemble_complex(top, crd, [ligand], [coordinates], tmp_path / "complex")
    assert any("not supported" in blocker for blocker in result["gbsa"]["blockers"])
    with pytest.raises(ValueError, match="not supported"):
        prepare_periodic_gbsa(tmp_path / "complex/compl.parm7", tmp_path / "complex/compl.rst7", tmp_path / "gb",
                              ligand_mask=":MET")


def test_nitrogen_types_without_a_lone_pair_to_give():
    from rdkit import Chem

    from go_builder.snapshot import autodock_types

    def kinds(smiles):
        mol, structure = Chem.AddHs(Chem.MolFromSmiles(smiles)), pmd.Structure()
        for atom in mol.GetAtoms():
            structure.add_atom(pmd.Atom(name="X", type=atom.GetSymbol().lower(), atomic_number=atom.GetAtomicNum(),
                                        charge=0.0), "X", 1)
        for bond in mol.GetBonds():
            structure.bonds.append(pmd.Bond(structure.atoms[bond.GetBeginAtomIdx()], structure.atoms[bond.GetEndAtomIdx()]))
        found = autodock_types(structure)[0]
        return [found[a.GetIdx()] for a in mol.GetAtoms() if a.GetSymbol() == "N"]

    assert kinds("CC#N") == ["NA"]
    assert kinds("c1ccccc1[N+](=O)[O-]") == ["N"]
