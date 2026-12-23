"""Equilibrated conformations keep their graph and receive full 3D box coverage."""

import json
from itertools import product

import numpy as np
import parmed as pmd
import pytest
from test_complexes import methane

from go_builder.snapshot import cover_boxes, gather_molecules, make_whole, prepare_docking_receptor


def test_wrapped_finite_receptor_is_made_whole_without_flattening_or_retyping(tmp_path):
    top, coordinates = methane(tmp_path, "source", (9.7, 0, 0))
    original = pmd.load_file(str(top), xyz=str(coordinates))
    restart = pmd.amber.Rst7(natom=5)
    restart.box = [10, 10, 10, 90, 90, 90]
    restart.coordinates = np.mod(original.coordinates, 10)
    wrapped = tmp_path / "wrapped.rst7"
    restart.write(str(wrapped))
    output = tmp_path / "docking"
    result = prepare_docking_receptor(
        top, wrapped, output, receptor_mask=":1", box_size=[12, 12, 12], overlap=4, padding=3
    )
    receptor = pmd.load_file(result["topology"], xyz=result["coordinates"])
    assert receptor.coordinates == pytest.approx(original.coordinates, abs=1e-6)
    assert [a.charge for a in receptor.atoms] == pytest.approx([-0.4, 0.1, 0.1, 0.1, 0.1])
    assert len(receptor.bonds) == 4
    assert (output / "receptor.pdb").read_text().count("CONECT") == 5
    assert json.loads((output / "boxes.json").read_text())["receptor_pdb"] == "receptor.pdb"
    assert result["flattened"] is False


def test_selection_cannot_cut_a_covalent_graft_or_surface_bond(tmp_path):
    top, coordinates = methane(tmp_path, "source")
    output = tmp_path / "rejected"
    with pytest.raises(ValueError, match="covalent|bond|cut"):
        prepare_docking_receptor(top, coordinates, output, receptor_mask="@1")
    assert not output.exists()


def test_3d_boxes_cover_folded_extent_including_z_and_padding():
    xyz = np.asarray([[-10, 0, 0], [0, 20, 15], [10, 0, 30]], dtype=float)
    boxes = cover_boxes(xyz, box_size=[12, 12, 12], overlap=3, padding=2)
    assert len({round(b["center"][2], 6) for b in boxes}) > 1
    for point in product([-12, 12], [-2, 22], [-2, 32]):
        assert any(
            np.all(np.abs(np.asarray(point) - b["center"]) <= np.asarray(b["size"]) / 2 + 1e-8)
            for b in boxes
        )


def test_covalently_winding_graph_cannot_be_unwrapped_as_finite():
    xyz = np.asarray([[0, 0, 0], [3.333333, 0, 0], [6.666667, 0, 0]])
    with pytest.raises(ValueError, match="winding|infinite|periodic"):
        make_whole(xyz, [(0, 1), (1, 2), (0, 2)], np.diag([10.0, 10.0, 10.0]))


def test_netcdf_frame_is_one_based_and_preserves_actual_three_dimensional_pose(tmp_path):
    from netCDF4 import Dataset

    top, coordinates = methane(tmp_path, "source")
    original = pmd.load_file(str(top), xyz=str(coordinates))
    trajectory = tmp_path / "production.nc"
    with Dataset(trajectory, "w") as nc:
        nc.createDimension("frame", 2)
        nc.createDimension("atom", 5)
        nc.createDimension("spatial", 3)
        nc.createVariable("coordinates", "f8", ("frame", "atom", "spatial"))[:] = [
            original.coordinates,
            original.coordinates + [0, 0, 7],
        ]
        nc.createVariable("time", "f8", ("frame",))[:] = [10, 20]
        for name, value, units in (("cell_lengths", 20, "angstrom"), ("cell_angles", 90, "degree")):
            var = nc.createVariable(name, "f8", ("frame", "spatial"))
            var.units = units
            var[:] = value
    result = prepare_docking_receptor(top, trajectory, tmp_path / "frame2", frame=2)
    receptor = pmd.load_file(result["topology"], xyz=result["coordinates"])
    assert receptor.coordinates == pytest.approx(original.coordinates + [0, 0, 7], abs=1e-6)
    assert result["source_frame"] == 2
    assert result["source_time_ps"] == 20
    with pytest.raises(ValueError, match="frame"):
        prepare_docking_receptor(top, trajectory, tmp_path / "badframe", frame=3)


@pytest.mark.parametrize(
    "options", [{"overlap": 12}, {"padding": -1}, {"box_size": [0, 12, 12]}, {"max_boxes": 1}]
)
def test_invalid_or_excessive_box_requests_are_explicit(options):
    with pytest.raises(ValueError):
        cover_boxes(
            np.asarray([[0, 0, 0], [40, 40, 40]]),
            box_size=options.pop("box_size", [12, 12, 12]),
            **options,
        )


def _go_flake(periodic=False):
    from go_builder.build import build_sheet

    return build_sheet(dict(
        nx=5, ny=8, seed=431, clar=True, pbc=[periodic, periodic, False],
        groups={"OH": 4, "epoxide": 4, **({} if periodic else {"COO": 1})},
    ))


def _epoxide(model):
    return next(g for g in model["metadata"]["groups"] if g["type"] == "epoxide")


@pytest.mark.parametrize("periodic", [False, True])
def test_direct_topology_rejects_stretched_epoxide_even_with_correct_graph(periodic):
    from go_builder.periodic_topology import build_v3_parmed_structure

    model = _go_flake(periodic)
    ep = _epoxide(model)
    atom = next(a for a in model["atoms"] if a["id"] == ep["oxygen_id"])
    atom["position"][2] += ep["face"] * 1.25
    with pytest.raises(ValueError, match="Implausible.*bond"):
        build_v3_parmed_structure(model, preset="gaff2_v3.0.1", allow_finite=True)


def test_finite_amber_preparation_checks_bonds_even_without_cell(tmp_path):
    from go_builder.topology import prepare_amber

    model = _go_flake()
    model["cell"] = None
    ep = _epoxide(model)
    atom = next(a for a in model["atoms"] if a["id"] == ep["oxygen_id"])
    atom["position"][2] -= ep["face"] * 1.25
    with pytest.raises(ValueError, match="Implausible.*bond"):
        prepare_amber(model, tmp_path / "bad", preset="gaff2_v3.0.1")
    assert not (tmp_path / "bad").exists()


def test_go_snapshot_preserves_finite_epoxides_and_rejects_bad_frame(tmp_path):
    from go_builder.periodic_topology import build_v3_parmed_structure

    model = _go_flake()
    p, _, meta = build_v3_parmed_structure(model, preset="gaff2_v3.0.1", allow_finite=True)
    top = tmp_path / "go.parm7"
    p.save(str(top))
    crd = tmp_path / "go.rst7"
    p.save(str(crd))
    frame = prepare_docking_receptor(top, crd, tmp_path / "good")
    reread = pmd.load_file(frame["topology"], xyz=frame["coordinates"])
    assert reread.coordinates == pytest.approx(p.coordinates, abs=1e-6)
    assert frame["net_charge"] == pytest.approx(-1, abs=1e-6)
    assert [a.type for a in reread.atoms] == [a.type for a in p.atoms]
    assert [a.charge for a in reread.atoms] == pytest.approx([a.charge for a in p.atoms], abs=1e-7)
    assert frame["source_atom_ids"] == list(range(1, len(p.atoms) + 1))
    ep = _epoxide(model)
    idx = list(meta["topology_index_to_model_id"]).index(ep["oxygen_id"])
    xyz = p.coordinates.copy()
    xyz[idx, 2] += ep["face"] * 1.25
    p.coordinates = xyz
    bad = tmp_path / "stretched.rst7"
    p.save(str(bad))
    with pytest.raises(ValueError, match="Implausible.*bond"):
        prepare_docking_receptor(top, bad, tmp_path / "rejected")
    assert not (tmp_path / "rejected").exists()


def test_periodic_go_reimaged_epoxide_valid_for_md_but_not_finite_docking(tmp_path):
    from go_builder.periodic_topology import build_v3_parmed_structure

    model = _go_flake(periodic=True)
    original, _, _ = build_v3_parmed_structure(model, preset="gaff2_v3.0.1")
    oxygen = _epoxide(model)["oxygen_id"]
    atom = next(a for a in model["atoms"] if a["id"] == oxygen)
    atom["position"][0] += model["cell"][0][0]
    for bond in model["bonds"]:
        bond["image"][0] += int(bond["a"] == oxygen) - int(bond["b"] == oxygen)
    moved, _, _ = build_v3_parmed_structure(model, preset="gaff2_v3.0.1")
    assert [a.charge for a in moved.atoms] == pytest.approx([a.charge for a in original.atoms])
    assert [a.type for a in moved.atoms] == [a.type for a in original.atoms]
    top, crd = tmp_path / "periodic.parm7", tmp_path / "periodic.rst7"
    moved.save(str(top))
    moved.save(str(crd))
    with pytest.raises(ValueError, match="winding"):
        prepare_docking_receptor(top, crd, tmp_path / "rejected")
    assert not (tmp_path / "rejected").exists()


@pytest.mark.parametrize("field", ["coordinates", "cell_lengths", "cell_angles", "time"])
@pytest.mark.parametrize("problem", ["masked", "units"])
def test_snapshot_rejects_missing_or_mislabelled_frame_data(tmp_path, field, problem):
    from netCDF4 import Dataset

    top, crd = methane(tmp_path, "source")
    xyz = pmd.load_file(str(top), xyz=str(crd)).coordinates
    path = tmp_path / "source.nc"
    with Dataset(path, "w") as nc:
        nc.createDimension("frame", 1)
        nc.createDimension("atom", len(xyz))
        nc.createDimension("spatial", 3)
        for name, dims, value, units, wrong in (
            ("coordinates", ("atom", "spatial"), xyz, "angstrom", "nm"),
            ("cell_lengths", ("spatial",), [20, 20, 20], "angstrom", "nm"),
            ("cell_angles", ("spatial",), [90, 90, 90], "degree", "radian"),
            ("time", (), 10, "picosecond", "fs"),
        ):
            # A missing value can be numerically indistinguishable from a valid one.
            masked = name == field and problem == "masked"
            fill = float(np.asarray(value).flat[0]) if masked else None
            var = nc.createVariable(name, "f8", ("frame", *dims), fill_value=fill)
            var.units = wrong if name == field and problem == "units" else units
            var[0] = value
    with pytest.raises(ValueError, match="NetCDF"):
        prepare_docking_receptor(top, path, tmp_path / "rejected")
    assert not (tmp_path / "rejected").exists()


@pytest.mark.parametrize("suffix", ["pdb", "gro"])
def test_ordered_frame_without_elements_or_bonds_uses_topology(tmp_path, suffix):
    top, crd = methane(tmp_path, "input")
    mol = pmd.load_file(str(top), xyz=str(crd))
    mol.box = [30, 30, 30, 90, 90, 90]
    path = tmp_path / f"trjconv.{suffix}"
    if suffix == "pdb":
        mol.save(str(path))
        records = [s[:66] for s in path.read_text().splitlines() if s.startswith(("ATOM", "HETATM"))]
        index = 1
    else:
        pmd.gromacs.GromacsGroFile.write(mol, str(path), combine=True)
        records = path.read_text().splitlines()
        index = 3
    path.write_text("\n".join(records) + "\n")
    result = prepare_docking_receptor(top, path, tmp_path / "out")
    out = pmd.load_file(result["topology"], xyz=result["coordinates"])
    assert out.coordinates == pytest.approx(mol.coordinates, abs=0.0051)
    assert len(out.bonds) == len(mol.bonds)
    assert "CONECT" in (tmp_path / "out" / "receptor.pdb").read_text()
    records[index:index+2] = reversed(records[index:index+2])
    path.write_text("\n".join(records) + "\n")
    with pytest.raises(ValueError, match="order"):
        prepare_docking_receptor(top, path, tmp_path / "bad")


def test_go_frame_to_qm_and_complex_uses_assigned_chemistry(tmp_path):
    from go_builder.cli import main
    from go_builder.complexes import assemble_complex
    from go_builder.model import load_model, save_model
    from go_builder.qm import prepare_qm
    from go_builder.topology import prepare_amber

    direct = prepare_amber(_go_flake(), tmp_path / "go", run=True, preset="gaff2_v3.0.1")
    top, crd = direct["topology"], tmp_path / "frame.rst7"
    mol = pmd.load_file(top, xyz=direct["coordinates"])
    mol.coordinates = mol.coordinates + [0, 0, 2]
    mol.save(str(crd))
    plain = prepare_docking_receptor(top, crd, tmp_path / "plain")
    with pytest.raises(ValueError, match="known bond orders"):
        prepare_qm(load_model(plain["model"]), tmp_path / "unknown")
    template = direct["assigned_model"]
    assigned = load_model(template)
    dest = tmp_path / "snapshot"
    assert main("snapshot", ["--topology", str(top), "--coordinates", str(crd),
                              "--assigned-model", str(template), "--output-dir", str(dest)]) == 0
    restored = load_model(dest / "receptor.json")
    assert sum(a["formal_charge"] for a in restored["atoms"]) == -1
    assert [a["metadata"]["assigned_model_id"] for a in restored["atoms"]] == [
        a["id"] for a in assigned["atoms"]
    ]
    assert np.asarray([a["position"] for a in restored["atoms"]]) == pytest.approx(mol.coordinates, abs=1e-6)
    assert main("qm", ["--model", str(dest / "receptor.json"), "--output-dir", str(tmp_path / "qm")]) == 0
    assert "\n-1 1\n" in (tmp_path / "qm" / "reference.gjf").read_text()
    lig, pose = methane(tmp_path, "probe", (9, 9, 9), radii="mbondi2")
    result = assemble_complex(dest / "receptor.parm7", dest / "receptor.rst7",
                              [lig], [pose], tmp_path / "complex")
    reread = pmd.load_file(result["complex_topology"], xyz=result["complex_coordinates"])
    n = len(mol.atoms)
    assert reread.coordinates[:n] == pytest.approx(mol.coordinates, abs=1e-6)
    assert len(reread.bonds) == len(mol.bonds) + 4
    assert all((b.atom1.idx < n) == (b.atom2.idx < n) for b in reread.bonds)
    assigned["atoms"][0]["charge"] += 0.1
    wrong = tmp_path / "wrong.json"
    save_model(assigned, wrong)
    with pytest.raises(ValueError, match="charge mismatch"):
        prepare_docking_receptor(top, crd, tmp_path / "bad", assigned_model=wrong)
    assert not (tmp_path / "bad").exists()


def test_pdb_alias_only_allowed_in_discarded_component(tmp_path):
    from go_builder.complexes import assemble_complex

    rec, rc = methane(tmp_path, "receptor")
    lig, lc = methane(tmp_path, "probe", (6, 0, 0))
    merged = assemble_complex(rec, rc, [lig], [lc], tmp_path / "complex")
    top = merged["complex_topology"]
    structure = pmd.load_file(top, xyz=merged["complex_coordinates"])
    pdb = tmp_path / "frame.pdb"
    structure.atoms[6].name = "H"
    structure.save(str(pdb))
    with pytest.raises(ValueError, match="order"):
        prepare_docking_receptor(top, pdb, tmp_path / "all")
    result = prepare_docking_receptor(top, pdb, tmp_path / "selected", receptor_mask=":1")
    assert result["source_atom_ids"] == [1, 2, 3, 4, 5]
    structure.atoms[1].name = "H"
    structure.save(str(pdb), overwrite=True)
    with pytest.raises(ValueError, match="order"):
        prepare_docking_receptor(top, pdb, tmp_path / "bad", receptor_mask=":1")


def test_four_site_water_does_not_block_a_dry_receptor(tmp_path):
    """OPC carries its charge on a massless site; only the solvent has it."""
    top, coordinates = methane(tmp_path, "dry")
    system = pmd.load_file(str(top), xyz=str(coordinates))
    n = len(system.atoms)
    loose = pmd.Structure.copy(system, pmd.Structure)
    xyz = [list(p) for p in system.coordinates]
    lj = {"OW": (16.0, 8, 0.0, 0.21, 1.78), "EP": (0.0, 0, -1.36, 0.0, 0.0), "HW": (1.008, 1, 0.68, 0.0, 0.0)}
    made = []
    for name, kind, p in (("O", "OW", (12, 0, 0)), ("H1", "HW", (12.87, 0, 0)), ("H2", "HW", (11.8, 0.85, 0)),
                          ("EPW", "EP", (12.1, 0.1, 0))):  # fmt: skip
        mass, z, charge, epsilon, rmin = lj[kind]
        atom = pmd.Atom(name=name, type=kind, mass=mass, atomic_number=z, charge=charge)
        atom.atom_type = pmd.AtomType(kind, None, mass, z)
        atom.atom_type.set_lj_params(epsilon, rmin)
        loose.add_atom(atom, "WAT", 2)
        made.append(atom)
        xyz.append(list(p))
    stiff = pmd.BondType(553.0, 0.8724)
    loose.bond_types.append(stiff)
    loose.bond_types.claim()
    for k in (1, 2):
        loose.bonds.append(pmd.Bond(made[0], made[k], type=stiff))
    loose.coordinates = np.asarray(xyz, dtype=float)
    wet = pmd.amber.AmberParm.from_structure(loose)
    pair = tmp_path / "wet.prmtop", tmp_path / "wet.inpcrd"
    for path in pair:
        wet.save(str(path))
    result = prepare_docking_receptor(*pair, tmp_path / "receptor", receptor_mask="!:WAT")
    assert len(pmd.load_file(result["topology"]).atoms) == n
    with pytest.raises(ValueError, match="dry receptor"):
        prepare_docking_receptor(*pair, tmp_path / "wrong", receptor_mask=":WAT")


@pytest.mark.parametrize("cell", [np.diag([30.0, 30.0, 40.0]), np.array([[30.0, 0, 0], [10, 28, 0], [-10, 9, 27]])])
def test_molecules_return_to_the_image_next_to_the_largest_one(cell):
    rng = np.random.default_rng(3)
    big = np.array([[1.4 * i, 1.4 * j, 0.0] for i in range(8) for j in range(8)])
    near, stacked = np.array([[5.0, 5, 3.4], [6.4, 5, 3.4]]), np.array([[5.0, 5, 6.8], [6.4, 5, 6.8]])
    xyz = np.vstack([near, big, stacked])
    bonds = [(0, 1), *((2 + i, 3 + i) for i in range(63)), (66, 67)]
    kept, moved = gather_molecules(xyz, bonds, cell)
    assert not moved
    np.testing.assert_array_equal(kept, xyz)
    for _ in range(5):
        shifted = xyz.copy()
        shifted[:2] += rng.integers(-2, 3, 3) @ cell
        shifted[66:] += rng.integers(-2, 3, 3) @ cell
        back, _ = gather_molecules(shifted, bonds, cell)
        np.testing.assert_allclose(back, xyz, atol=1e-9)


def test_images_along_a_periodic_sheet_are_left_alone():
    cell = np.diag([12.0, 12.0, 40.0])
    sheet = np.array([[1.5 * i, 1.5 * j, 0.0] for i in range(8) for j in range(8)])
    bonds = [(i, i + 1) for i in range(63)] + [(64, 65)]
    xyz = np.vstack([sheet, [[14.0, 5, -3.4 + 40], [15.0, 5, -3.4 + 40]]])
    back, moved = gather_molecules(xyz, bonds, cell, periodic_axes=[0, 1])
    assert moved == [64]
    np.testing.assert_allclose(back[64:], xyz[64:] - [0, 0, 40], atol=1e-9)
