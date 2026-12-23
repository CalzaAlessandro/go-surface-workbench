"""Files that were written without a warning and described another system."""

from pathlib import Path

import numpy as np
import parmed as pmd
import pytest
from parmed.tools.changeradii import ChRad
from test_complexes import methane
from test_solvate import AMBERTOOLS, FINITE, water_templates  # noqa: F401

from go_builder.build import build_sheet
from go_builder.complexes import assemble_complex
from go_builder.decomposition import atom_groups
from go_builder.lammps_export import export_lammps
from go_builder.periodic_topology import export_periodic_amber
from go_builder.snapshot import prepare_docking_receptor
from go_builder.solvate import solvate_amber
from go_builder.topology import export_gromacs, export_openmm, prepare_amber


@pytest.fixture(scope="module")
def sheet(tmp_path_factory):
    files = export_periodic_amber(
        build_sheet({"nx": 8, "ny": 14, "pbc": [True, True, False], "seed": 1, "groups": {"OH": 4}}),
        tmp_path_factory.mktemp("sheet") / "dry",
    )
    return files["topology"], files["coordinates"]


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
    wet = solvate_amber(*methane(tmp_path, "lig"), tmp_path / "wet", water="tip3p", buffer=10.0, ion_molar=0.0,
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
    wet = solvate_amber(*files, tmp_path / "wet", water="tip3p", buffer=12.0, ion_molar=0.0,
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
        lambda out: solvate_amber(top, files[1], out, template_dir=water_templates, water="tip3p"),
        lambda out: assemble_complex(top, files[1], [second[0]], [second[1]], out),
    ):
        with pytest.raises(ValueError, match="do not follow from its bonds.*atoms 1 and 6"):
            action(tmp_path / "refused")
        assert not (tmp_path / "refused").exists()
    # The pair does not concern a receptor without its second atom.
    prepare_docking_receptor(top, files[1], tmp_path / "part", receptor_mask=":1")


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


def _top_molecules(top):
    """[(name, atoms, bonds)] of the solute molecule types and the [ molecules ] list."""
    types, order, section, current = {}, [], None, None
    for line in Path(top).read_text().splitlines():
        line = line.split(";")[0].strip()
        if line.startswith("["):
            section = line.strip("[] ")
            continue
        parts = line.split()
        if not parts or line.startswith("#"):
            continue
        if section == "moleculetype":
            current = types.setdefault(parts[0], ([], {}))
        elif section == "atoms":
            current[0].append((float(parts[6]), float(parts[7])))
        elif section == "bonds" and len(parts) >= 5:
            current[1][int(parts[0]) - 1, int(parts[1]) - 1] = (float(parts[3]) * 10, float(parts[4]) / 836.8)
        elif section == "molecules":
            order.append((parts[0], int(parts[1])))
    return types, order


@pytest.mark.skipif(not AMBERTOOLS, reason="AmberTools unavailable")
def test_every_molecule_of_a_complex_keeps_its_parameters_in_gromacs(tmp_path, water_templates):
    """Atom numbers restart in each molecule type: a ligand must not receive the numbers of the sheet."""
    dry = prepare_amber(build_sheet(FINITE), tmp_path / "dry", preset="gaff2_v3", run=True)
    small = prepare_amber(build_sheet({"nx": 2, "ny": 2, "seed": 1, "groups": {"OH": 1}}), tmp_path / "small",
                          preset="gaff2_v3", run=True)
    sheet = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    ligand = pmd.load_file(small["topology"], xyz=small["coordinates"])
    system = sheet.copy(pmd.Structure)
    for n in (1, 2):
        copy = ligand.copy(pmd.Structure)
        copy.coordinates = np.array(ligand.coordinates) + [0, 0, 8.0 * n]
        system = system + copy
    system = pmd.amber.AmberParm.from_structure(system)
    system.box = None
    system.save(str(tmp_path / "all.prmtop"))
    system.save(str(tmp_path / "all.rst7"))
    wet = solvate_amber(tmp_path / "all.prmtop", tmp_path / "all.rst7", tmp_path / "wet", water="tip3p",
                           template_dir=water_templates)
    types, order = _top_molecules(wet["files"]["top"])
    assert [count for _, count in order[:2]] == [1, 2]
    reference = pmd.load_file(wet["files"]["prmtop"])
    bonds = {(b.atom1.idx, b.atom2.idx): (b.type.req, b.type.k) for b in reference.bonds}
    bonds |= {(j, i): value for (i, j), value in bonds.items()}
    first = 0
    for name, count in order[:2]:
        atoms, own = types[name]
        for _ in range(count):
            expected = [(a.charge, a.mass) for a in reference.atoms[first : first + len(atoms)]]
            np.testing.assert_allclose(atoms, expected, atol=1e-5)
            assert own
            for (i, j), value in own.items():
                np.testing.assert_allclose(value, bonds[first + i, first + j], atol=1e-4)
            first += len(atoms)
    assert first == len(system.atoms)


def test_free_molecule_called_like_a_graft_stays_whole():
    structure = _chain(1.0)
    structure.residues[0].name = "MOL"
    assert set(atom_groups(structure)[0]) == {"MOL"}


def test_leap_input_quotes_names_that_leap_can_know(tmp_path):
    prepare_amber(build_sheet({"nx": 3, "ny": 3, "seed": 1, "groups": {"OH": 1}}), tmp_path / "dry", run=False)
    text = (tmp_path / "dry/tleap.in").read_text()
    assert 'createAtom "CL" "' in text and "createAtom CL" not in text
