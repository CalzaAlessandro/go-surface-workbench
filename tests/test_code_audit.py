"""Files that were written without a warning and described another system."""

import json

import numpy as np
import parmed as pmd
import pytest
from parmed.tools.changeradii import ChRad
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from test_complexes import methane
from test_periodic_docking import _pose, sheet  # noqa: F401
from test_poses import _ligand, _pdb, _rows
from test_solvate import water_templates  # noqa: F401

from go_builder.build import build_sheet
from go_builder.complexes import assemble_complex
from go_builder.decomposition import atom_groups
from go_builder.lammps_export import export_lammps
from go_builder.periodic_gbsa import prepare_periodic_gbsa
from go_builder.periodic_topology import build_v3_parmed_structure
from go_builder.poses import import_pose, read_poses
from go_builder.snapshot import prepare_docking_receptor
from go_builder.solvate import restore_solute, solvate_existing
from go_builder.topology import export_gromacs, export_openmm, prepare_amber


def _save(structure, stem, radii="mbondi2"):
    parm = pmd.amber.AmberParm.from_structure(structure)
    ChRad(parm, radii)
    parm.box = structure.box
    parm.save(f"{stem}.parm7")
    parm.save(f"{stem}.rst7")
    return f"{stem}.parm7", f"{stem}.rst7"


# Amber files of a periodic sheet, or of a molecule cut by the cell


@pytest.mark.parametrize("export, options", [
    (export_openmm, {"nonbonded_method": "PME", "cutoff_nm": 0.8}), (export_lammps, {"cutoff_ang": 8.0}),
])
def test_open_space_formats_refuse_a_periodic_sheet_and_a_cut_molecule(tmp_path, sheet, export, options):  # noqa: F811
    with pytest.raises(ValueError, match="own images along x, y.*--model"):
        export(*sheet, tmp_path / "sheet", **options)
    top, crd = methane(tmp_path, "whole", (0.3, 10.0, 10.0))
    molecule = pmd.load_file(str(top), xyz=str(crd))
    for name, gamma in (("cube", 90.0), ("skew", 75.0)):
        molecule.box = [24.0, 24.0, 24.0, 90.0, 90.0, gamma]
        whole, cut = _save(molecule, tmp_path / name), tmp_path / f"{name}_cut.rst7"
        export(*whole, tmp_path / f"{name}_out", **options)
        wrapped = molecule.copy(pmd.Structure)
        cell = np.array(molecule.box_vectors.value_in_unit(pmd.unit.angstrom))
        xyz = np.array(molecule.coordinates)
        xyz[2] += cell[1]
        wrapped.coordinates = xyz
        wrapped.save(str(cut))
        with pytest.raises(ValueError, match="cross the cell"):
            export(whole[0], cut, tmp_path / f"{name}_cut_out", **options)


def test_gromacs_files_say_whether_molecules_are_periodic(tmp_path, sheet):  # noqa: F811
    assert export_gromacs(*sheet, tmp_path / "sheet")["periodic_molecules"].startswith("yes: ")
    finite = export_gromacs(*methane(tmp_path, "finite"), tmp_path / "finite_out")
    assert finite["periodic_molecules"].startswith("no")


def test_water_is_declared_flexible_or_refused(tmp_path, water_templates):  # noqa: F811
    wet = solvate_existing(*methane(tmp_path, "lig"), tmp_path / "wet", water="tip3p", buffer=10.0, ion_molar=0.0,
                           template_dir=water_templates)["files"]
    exported = export_openmm(wet["prmtop"], wet["inpcrd"], tmp_path / "wet.xml", nonbonded_method="PME", cutoff_nm=0.8)
    assert "rigidWater=True" in exported["water_notice"]
    assert "water_notice" not in export_openmm(*methane(tmp_path, "dry"), tmp_path / "dry.xml")
    with pytest.raises(ValueError, match="system in water"):
        export_lammps(wet["prmtop"], wet["inpcrd"], tmp_path / "wet_lammps", cutoff_ang=8.0)


# Terms and exclusions


def _chain(amplitude, phase=0.0, offset=0.0):
    structure = pmd.Structure()
    kind = pmd.AtomType("c3", 1, 12.0, 6)
    kind.set_lj_params(0.1, 1.9)
    for number, charge in enumerate((0.2, -0.2, -0.2, 0.2), 1):
        atom = pmd.Atom(name=f"C{number}", type="c3", mass=12.0, atomic_number=6, charge=charge)
        atom.atom_type = kind
        structure.add_atom(atom, "LIG", 1)
    bond, angle = pmd.BondType(300.0, 1.5), pmd.AngleType(50.0, 110.0)
    torsion = pmd.DihedralType(amplitude, 3, phase, scee=1.2, scnb=2.0)
    structure.bond_types.append(bond)
    structure.angle_types.append(angle)
    structure.dihedral_types.append(torsion)
    atoms = structure.atoms
    structure.bonds.extend(pmd.Bond(*atoms[i : i + 2], type=bond) for i in range(3))
    structure.angles.extend(pmd.Angle(*atoms[i : i + 3], type=angle) for i in range(2))
    structure.dihedrals.append(pmd.Dihedral(*atoms, type=torsion))
    structure.coordinates = np.array([[0, 0, 0], [1.5, 0, 0], [2.0, 1.4, 0], [3.1, 1.6, 1.0]]) + [0, 0, offset]
    return structure


@pytest.mark.parametrize("second, types", [((1.0, 0.0), 1), ((3.0, 0.0), 2), ((1.0, 180.0), 2)])
def test_molecules_with_the_same_names_keep_their_own_torsions(tmp_path, water_templates, second, types):  # noqa: F811
    files = _save(_chain(1.0) + _chain(*second, offset=6.0), tmp_path / "two")
    wet = solvate_existing(*files, tmp_path / "wet", water="tip3p", buffer=12.0, ion_molar=0.0,
                           template_dir=water_templates)
    text = open(wet["files"]["top"]).read()
    rows = [line.split() for block in text.split("[ dihedrals ]")[1:] for line in block.split("[")[0].splitlines()]
    found = sorted((float(row[6]), float(row[5])) for row in rows if len(row) >= 8 and row[0].isdigit())
    assert len(found) == types
    expected = {(1.0, 0.0), second}
    np.testing.assert_allclose(found, sorted((k * 4.184, phase) for k, phase in expected))


def test_exclusions_that_do_not_follow_from_the_bonds_are_refused(tmp_path, water_templates):  # noqa: F811
    first, second = methane(tmp_path, "one", (1, 1, 1)), methane(tmp_path, "two", (5, 1, 1))
    pair = assemble_complex(first[0], first[1], [second[0]], [second[1]], tmp_path / "pair")
    files = pair["complex_topology"], pair["complex_coordinates"]
    prepare_docking_receptor(*files, tmp_path / "ordinary")
    source = pmd.load_file(files[0], xyz=files[1])
    source.atoms[0].exclude(source.atoms[5])
    source.remake_parm()
    top = tmp_path / "excluded.parm7"
    source.write_parm(str(top))
    assert 6 in pmd.load_file(str(top)).parm_data["EXCLUDED_ATOMS_LIST"][:5]
    for action in (
        lambda out: prepare_docking_receptor(top, files[1], out),
        lambda out: solvate_existing(top, files[1], out, template_dir=water_templates, water="tip3p"),
        lambda out: assemble_complex(top, files[1], [second[0]], [second[1]], out),
    ):
        with pytest.raises(ValueError, match="do not follow from its bonds.*atoms 1 and 6"):
            action(tmp_path / "refused")
        assert not (tmp_path / "refused").exists()
    # The pair does not concern a receptor without its second atom.
    prepare_docking_receptor(top, files[1], tmp_path / "part", receptor_mask=":1")
    box = pmd.load_file(files[0], xyz=files[1])
    box.box = [30.0, 30.0, 30.0, 90.0, 90.0, 90.0]
    with pytest.raises(ValueError, match="do not follow"):
        restore_solute(top, *_save(box, tmp_path / "leap"), tmp_path / "restored")


# Receptor


def test_distance_mask_is_refused_in_a_cell(tmp_path):
    first, second = methane(tmp_path, "one", (1, 1, 1)), methane(tmp_path, "two", (5, 1, 1))
    pair = assemble_complex(first[0], first[1], [second[0]], [second[1]], tmp_path / "pair")
    system = pmd.load_file(pair["complex_topology"], xyz=pair["complex_coordinates"])
    open_space = prepare_docking_receptor(pair["complex_topology"], pair["complex_coordinates"], tmp_path / "open",
                                          receptor_mask=":1<:5.0")
    assert len(open_space["source_atom_ids"]) == 10
    system.box = [20.0, 20.0, 20.0, 90.0, 90.0, 90.0]
    system.save(str(tmp_path / "cell.rst7"))
    with pytest.raises(ValueError, match="periodic image"):
        prepare_docking_receptor(pair["complex_topology"], tmp_path / "cell.rst7", tmp_path / "no",
                                 receptor_mask=":1<:5.0")


def test_no_carbon_of_the_mol2_receptor_has_five_bonds(tmp_path):
    model = build_sheet({"nx": 5, "ny": 6, "seed": 1, "clar": True, "groups": {"carbonyl": 8}})
    structure, _, _ = build_v3_parmed_structure(model, allow_finite=True, preset="gaff2_v3.1.1")
    top, crd = tmp_path / "go.parm7", tmp_path / "go.rst7"
    structure.save(str(top))
    structure.save(str(crd))
    prepare_docking_receptor(top, crd, tmp_path / "snap")
    text = (tmp_path / "snap/receptor.mol2").read_text()
    kinds = {}
    for row in text.split("@<TRIPOS>BOND\n")[1].splitlines():
        _, first, second, kind = row.split()
        kinds[int(first) - 1, int(second) - 1] = kind
    orders = np.zeros((len(structure.atoms), 2))
    for pair, kind in kinds.items():
        for atom in pair:
            orders[atom] += (kind == "ar", {"2": 2, "ar": 0}.get(kind, 1))
    carbon = np.array([a.atomic_number == 6 for a in structure.atoms])
    assert np.all(orders[carbon] @ [1, 1] <= 4)
    carbonyl = {b.atom1.idx if b.atom2.atomic_number == 8 else b.atom2.idx for b in structure.bonds
                if {b.atom1.atomic_number, b.atom2.atomic_number} == {6, 8}}
    adjacent = [kind for pair, kind in kinds.items() if carbonyl.issuperset(pair)]
    assert adjacent and set(adjacent) == {"1"}


def test_skewed_gro_cell_is_read_and_a_rotated_one_refused(tmp_path):
    top, crd = methane(tmp_path, "lig", (10, 10, 10))
    molecule = pmd.load_file(str(top), xyz=str(crd))
    molecule.box = [30.0, 30.0, 30.0, 90.0, 90.0, 75.0]
    path = tmp_path / "skew.gro"
    molecule.save(str(path))
    cell = prepare_docking_receptor(top, path, tmp_path / "skew")["source_cell"]
    assert cell == pytest.approx([30, 30, 30, 90, 90, 75], abs=1e-3)
    lines = path.read_text().splitlines()
    for place in (3, 4, 6):  # a_y, a_z and b_z
        values = lines[-1].split()
        values[place] = "0.50000"
        (tmp_path / "bad.gro").write_text("\n".join([*lines[:-1], " ".join(values)]) + "\n")
        with pytest.raises(ValueError, match="standard GROMACS vector"):
            prepare_docking_receptor(top, tmp_path / "bad.gro", tmp_path / "bad")


# Poses


@pytest.mark.parametrize("named", [True, False])
def test_pose_whose_drawn_bonds_differ_is_refused(tmp_path, named):
    _, top, crd = _ligand(tmp_path, "CCCCCC")
    ring = Chem.AddHs(Chem.MolFromSmiles("C1CCCCC1"))
    AllChem.EmbedMolecule(ring, randomSeed=7)
    ring = Chem.RemoveHs(ring)
    if named:
        ring.SetProp("GO_BUILDER_ATOM_NAMES", json.dumps([f"C{i}" for i in range(1, 7)]))
    with Chem.SDWriter(str(tmp_path / "ring.sdf")) as writer:
        writer.write(ring)
    with pytest.raises(ValueError, match="bonds between heavy atoms differ"):
        import_pose(tmp_path / "ring.sdf", top, tmp_path / "out.rst7", reference_coordinates=crd)


@pytest.mark.parametrize("kept", [1, 2])
def test_a_methyl_with_some_hydrogens_keeps_their_torsion(tmp_path, kept):
    mol, top, crd = _ligand(tmp_path, "CCO")
    xyz = mol.GetConformer().GetPositions()
    hydrogens = [a.GetIdx() for a in mol.GetAtomWithIdx(0).GetNeighbors() if a.GetAtomicNum() == 1]
    axis = xyz[0] - xyz[1]
    turn = Rotation.from_rotvec(axis / np.linalg.norm(axis) * np.pi / 3)
    xyz[hydrogens] = xyz[0] + turn.apply(xyz[hydrogens] - xyz[0])
    rows = [row for i, row in enumerate(_rows(mol, xyz)) if i not in hydrogens[kept:]]
    (tmp_path / "pose.pdb").write_text(_pdb(rows))
    report = import_pose(tmp_path / "pose.pdb", top, tmp_path / "out.rst7", reference_coordinates=crd)
    result = pmd.load_file(str(top), xyz=str(tmp_path / "out.rst7")).coordinates
    gaps = np.linalg.norm(result[hydrogens][:, None] - xyz[hydrogens][None], axis=2)
    assert gaps[:, :kept].min(axis=0) == pytest.approx(0, abs=1e-3)  # those of the pose
    assert gaps.min(axis=0) == pytest.approx(0, abs=0.1)  # the others, 120 degrees away
    assert sorted(gaps.argmin(axis=0)) == [0, 1, 2]
    assert (report["hydrogens_from_pose"], report["hydrogens_placed"]) == (3 + kept, 3 - kept)
    assert report["hydrogens_placed_with_free_torsion"] == 0


# MM/GBSA of a periodic sheet


def _frames(path, frames, boxes, times):
    writer = pmd.amber.NetCDFTraj.open_new(str(path), natom=len(frames[0]), box=True)
    for xyz, box, time in zip(frames, boxes, times, strict=True):
        writer.add_coordinates(xyz)
        writer.add_box(box)
        writer.add_time(time)
    writer.close()
    return path


def test_periodic_gbsa_keeps_times_and_refuses_a_skewed_frame_and_edited_radii(tmp_path, sheet):  # noqa: F811
    _pose(sheet, tmp_path)
    top = tmp_path / "complex/compl.parm7"
    base = pmd.load_file(str(top), xyz=str(tmp_path / "complex/compl.rst7"))
    box, skew = list(base.box), [*base.box[:5], 87.0]
    xyz, options = base.coordinates, {"ligand_mask": ":MET", "reach": 5.0}
    good = _frames(tmp_path / "good.nc", [xyz] * 4, [box] * 4, [500.0, 550.0, 600.0, 650.0])
    result = prepare_periodic_gbsa(top, good, tmp_path / "gb", start=2, stride=2, **options)
    assert (result["frames"], result["times_ps"]) == ([2, 4], [550.0, 650.0])
    assert pmd.amber.NetCDFTraj.open_old(str(tmp_path / "gb/dry.nc")).time == pytest.approx([550.0, 650.0])

    bad = _frames(tmp_path / "bad.nc", [xyz] * 3, [box, box, skew], [0.0, 1.0, 2.0])
    with pytest.raises(ValueError, match="Frame 3 has no orthogonal cell"):
        prepare_periodic_gbsa(top, bad, tmp_path / "no", **options)

    carbon = next(a for a in base.atoms if a.residue.name == "MET")
    carbon.solvent_radius = 1.2
    label = pmd.load_file(str(top)).parm_data["RADIUS_SET"]
    base.remake_parm()
    base.parm_data["RADIUS_SET"] = label
    base.write_parm(str(tmp_path / "edited.parm7"))
    with pytest.raises(ValueError, match="do not match declared radii"):
        prepare_periodic_gbsa(tmp_path / "edited.parm7", good, tmp_path / "no", **options)
    assert not (tmp_path / "no").exists()


@pytest.mark.parametrize("height", [44.3, 36.0, 60.0])
def test_molecule_on_a_tall_graft_stays_beside_it(tmp_path, sheet, height):  # noqa: F811
    source = pmd.load_file(sheet[0], xyz=sheet[1])
    chain, last = source.copy(pmd.Structure), source.atoms[0].idx
    base, points = source.coordinates[0], []
    for number in range(1, 14):
        atom = pmd.Atom(name="CT", type=source.atoms[0].type, atomic_number=6, mass=12.01, charge=0.0)
        atom.atom_type = source.atoms[0].atom_type
        chain.add_atom(atom, f"G{number:02d}", len(chain.residues) + 1)
        chain.bonds.append(pmd.Bond(chain.atoms[last], atom, type=chain.bond_types[0]))
        last = atom.idx
        points.append(base + [0, 0, 1.5 * number])
    chain.coordinates = np.vstack([source.coordinates, points])
    chain.box = [*source.box[:2], 32.0, 90.0, 90.0, 90.0]
    files = _save(chain, tmp_path / "chain")
    parm = pmd.amber.AmberFormat(files[0])
    parm.parm_data["RADIUS_SET"] = ["H(N)-modified Bondi radii (mbondi2)"]
    parm.write_parm(files[0])
    ligand = methane(tmp_path, "lig", points[-1] + [0, 0, 3.8], radii="mbondi2")
    built = assemble_complex(*files, [ligand[0]], [ligand[1]], tmp_path / "tall")
    xyz = pmd.load_file(built["complex_topology"], xyz=built["complex_coordinates"]).coordinates
    frames = _frames(tmp_path / "md.nc", [xyz, (xyz + [3, 4, 11]) % [*source.box[:2], height]],
                     [[*source.box[:2], height, 90, 90, 90]] * 2, [0, 1])
    prepare_periodic_gbsa(built["complex_topology"], frames, tmp_path / "gb", ligand_mask=":MET", reach=15.0)
    top = pmd.load_file(str(tmp_path / "gb/compl.parm7"))
    tips = [a.idx for a in top.atoms if a.residue.name == "G13"]
    steps = {f"G{number:02d}" for number in range(1, 14)}
    links = np.array([(b.atom1.idx, b.atom2.idx) for b in top.bonds
                      if steps.issuperset((b.atom1.residue.name, b.atom2.residue.name))])
    for frame in pmd.amber.NetCDFTraj.open_old(str(tmp_path / "gb/dry.nc")).coordinates:
        assert np.linalg.norm(frame[tips] - frame[-5], axis=1).min() == pytest.approx(3.8, abs=2e-3)
        assert np.abs(frame[links[:, 0], 2] - frame[links[:, 1], 2]) == pytest.approx(1.5, abs=2e-3)


def test_copies_of_the_sheet_have_no_bonded_pair_in_their_repulsion(tmp_path, sheet):  # noqa: F811
    _pose(sheet, tmp_path)
    result = prepare_periodic_gbsa(tmp_path / "complex/compl.parm7", tmp_path / "complex/compl.rst7", tmp_path / "gb",
                                   ligand_mask=":MET", reach=30.0)
    assert max(result["cells"]) > 1
    frame = pmd.amber.NetCDFTraj.open_old(str(tmp_path / "gb/dry.nc")).coordinates[0]
    for name in ("compl", "rec"):
        data = pmd.load_file(str(tmp_path / f"gb/{name}.parm7")).parm_data
        counts, listed = data["NUMBER_EXCLUDED_ATOMS"], np.array(data["EXCLUDED_ATOMS_LIST"]) - 1
        assert data["POINTERS"][10] == sum(counts) == len(listed)
        excluded = set(zip(np.repeat(np.arange(len(counts)), counts).tolist(), listed.tolist(), strict=True))
        assert all(i < j for i, j in excluded if j >= 0)
        close = cKDTree(frame[: len(counts)]).query_pairs(1.7)
        assert close and close <= excluded
        assert name == "rec" or not any(i < len(frame) - 5 <= j for i, j in excluded)


# Elements, names and distances


def test_elements_of_atom_types(tmp_path):
    kinds = {"Zn": "Zn", "ZN": "Zn", "Na": "Na", "NA": "N", "Fe": "Fe", "Se": "Se", "A": "C", "OA": "O", "Cl": "Cl",
             "CL": "Cl", "HD": "H", "CG0": "C"}
    row = "ATOM      1  X   LIG A   1       1.000   2.000   3.000  1.00  0.00     0.000 {}\n"
    (tmp_path / "p.pdbqt").write_text("".join(row.format(kind) for kind in kinds))
    [(atoms, _)] = read_poses(tmp_path / "p.pdbqt")
    assert [atom[1] for atom in atoms] == list(kinds.values())
    kinds = {"C.ar": "C", "ca": "C", "os": "O", "nb": "N", "cl": "Cl", "Ca": "Ca", "Se": "Se", "N.4": "N"}
    rows = "".join(f"{i} X{i} 0.0 0.0 {i}.0 {kind} 1 LIG 0.0\n" for i, kind in enumerate(kinds, 1))
    (tmp_path / "p.mol2").write_text(f"@<TRIPOS>MOLECULE\nx\n@<TRIPOS>ATOM\n{rows}")
    [(atoms, _)] = read_poses(tmp_path / "p.mol2")
    assert [atom[1] for atom in atoms] == list(kinds.values())


def test_peptide_pose_is_matched_by_residue_and_name(tmp_path):
    peptide = Chem.AddHs(Chem.MolFromSequence("FFF"), addResidueInfo=True)
    AllChem.EmbedMolecule(peptide, randomSeed=3)
    _, top, crd = _ligand(tmp_path, Chem.MolToSmiles(peptide))  # atom types
    structure, xyz, seen = pmd.Structure(), peptide.GetConformer().GetPositions(), {}
    kinds = {a.atomic_number: a for a in pmd.load_file(str(top)).atoms}
    order = sorted(range(peptide.GetNumAtoms()),
                   key=lambda i: peptide.GetAtomWithIdx(i).GetPDBResidueInfo().GetResidueNumber())
    for index in order:
        info, like = peptide.GetAtomWithIdx(index).GetPDBResidueInfo(), kinds[peptide.GetAtomWithIdx(index).GetAtomicNum()]
        atom = pmd.Atom(name=info.GetName().strip(), type=like.type, atomic_number=like.atomic_number, mass=like.mass,
                        charge=0.001 * len(seen))
        atom.atom_type = like.atom_type
        seen[index] = atom
        structure.add_atom(atom, info.GetResidueName(), info.GetResidueNumber())
    kind = pmd.BondType(300.0, 1.4)
    structure.bond_types.append(kind)
    for bond in peptide.GetBonds():
        structure.bonds.append(pmd.Bond(seen[bond.GetBeginAtomIdx()], seen[bond.GetEndAtomIdx()], type=kind))
    structure.coordinates = xyz[order]
    files = _save(structure, tmp_path / "pep")
    names = [a.name for a in structure.atoms if a.atomic_number > 1]
    assert len(set(names)) < len(names)
    moved = structure.coordinates + [5.0, 0.0, 0.0]
    rows = [f"ATOM  {i:5d} {a.name:<4s} {a.residue.name:3s} B{a.residue.idx + 41:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00\n"
            for i, (a, (x, y, z)) in enumerate(zip(structure.atoms, moved, strict=True), 1) if a.atomic_number > 1]
    (tmp_path / "pose.pdb").write_text("".join(rows))
    report = import_pose(tmp_path / "pose.pdb", files[0], tmp_path / "out.rst7", reference_coordinates=files[1])
    assert report["atoms_matched_by"] == "names"
    result = pmd.load_file(files[0], xyz=str(tmp_path / "out.rst7")).coordinates
    np.testing.assert_allclose(result, moved, atol=0.01)


def test_receptor_hydrogen_turned_by_the_program_is_not_given_to_the_ligand():
    from go_builder.poses import _split_receptor

    receptor = [("C1", "C", [0, 0, 0]), ("C2", "C", [1.5, 0, 0]), ("C3", "C", [0, 1.5, 0]), ("O1", "O", [0, 0, 1.4]),
                ("H1", "H", [0.9, 0, 1.7])]
    ligand = [("C1", "C", [1.9, 0, 2.75]), ("H1", "H", [2.8, 0, 3.35])]
    turned = [*receptor[:4], ("H1", "H", [0.75, 0.2, 1.95])]
    assert np.linalg.norm(np.subtract(turned[4][2], ligand[0][2])) < 1.6
    atoms, _ = _split_receptor(turned + ligand, receptor, 1)
    assert [atom[2] for atom in atoms] == [pytest.approx(atom[2], abs=1e-6) for atom in ligand]


def test_overlap_across_the_cell_is_found(tmp_path, sheet):  # noqa: F811
    source = pmd.load_file(sheet[0], xyz=sheet[1])
    xyz, lengths = source.coordinates, np.array(source.box[:3])
    hydrogen = next(a for a in source.atoms if a.name == "HL" and xyz[a.idx, 2] > np.median(xyz[:, 2]))
    # The nearest atom of the molecule is stored on the other side of the cell.
    moved = xyz - xyz[hydrogen.idx] + [lengths[0] - 0.05, lengths[1] / 2, 0]
    moved[:, :2] %= lengths[:2]
    source.coordinates = moved
    files = _save(source, tmp_path / "moved")
    parm = pmd.amber.AmberFormat(files[0])
    parm.parm_data["RADIUS_SET"] = ["H(N)-modified Bondi radii (mbondi2)"]
    parm.write_parm(files[0])
    ligand = methane(tmp_path, "lig", (0.0, 0.0, 0.0), radii="mbondi2")
    offsets = pmd.load_file(str(ligand[0]), xyz=str(ligand[1])).coordinates
    first = 1 + int(np.argmin(offsets[1:, 0]))
    place = moved[hydrogen.idx] + [0.55 - lengths[0], 0, 0] - offsets[first]
    near = methane(tmp_path, "near", place, radii="mbondi2")
    raw = cKDTree(moved).query(pmd.load_file(str(near[0]), xyz=str(near[1])).coordinates)[0].min()
    assert raw > 0.6
    with pytest.raises(ValueError, match=r"Severe cross-component overlap/contact \(0\.5"):
        assemble_complex(*files, [near[0]], [near[1]], tmp_path / "no")


# Names with another meaning elsewhere


def test_free_molecule_called_like_a_graft_stays_whole(tmp_path):
    _, top, _ = _ligand(tmp_path, "Oc1ccccc1")
    structure = pmd.load_file(str(top))
    structure.residues[0].name = "MOL"
    assert set(atom_groups(structure)[0]) == {"MOL"}


def test_leap_input_quotes_names_that_leap_can_know(tmp_path):
    prepare_amber(build_sheet({"nx": 3, "ny": 3, "seed": 1, "groups": {"OH": 1}}), tmp_path / "dry", run=False)
    text = (tmp_path / "dry/tleap.in").read_text()
    assert 'createAtom "CL" "' in text and "createAtom CL" not in text
