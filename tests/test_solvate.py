"""Explicit-solvent boxes: geometry helpers, assembly with a synthetic water template, AmberTools runs."""

import json
import re
import shutil
from pathlib import Path

import numpy as np
import parmed as pmd
import pytest
from scipy.spatial import cKDTree

from go_builder.build import build_sheet
from go_builder.cli import main
from go_builder.periodic_topology import export_periodic_amber
from go_builder.pmemd_periodic import FROZEN_MASS, crosses_boundary, write_pmemd_periodic_inputs
from go_builder.solvate import (
    _OFF_CENTRE,
    CUTOFF_FACTOR_PMEMD_CUDA,
    SHRINK_PERIODIC_WATER_Z,
    WATER_MODELS,
    _box_warnings,
    _place_virtual_sites,
    _template_molecule,
    _water_itp,
    add_gromacs_water,
    choose_ion_sites,
    covalent_repeats,
    engine_limits,
    ion_counts,
    make_water_templates,
    periodic_cell_xy,
    plan_box,
    remove_overlaps,
    restore_solute,
    solvate_amber,
    solvate_existing,
    tile_water,
    validate_solvation_request,
)
from go_builder.topology import prepare_amber
from go_builder.water_definitions import WATER_DEFINITIONS

PERIODIC = {
    "nx": 12, "ny": 14, "seed": 3, "pbc": [True, True, False], "vacuum": 30, "faces": "both",
    "groups": {"OH": 10, "epoxide": 6},
}
FINITE = {"nx": 6, "ny": 6, "seed": 17, "groups": {"OH": 5, "epoxide": 3, "COO": 2}}
AMBERTOOLS = shutil.which("tleap") is not None


def _template_atom(name, kind, number, charge, mass, rmin, epsilon):
    atom = pmd.Atom(name=name, type=kind, charge=charge, mass=mass, atomic_number=number)
    atom.atom_type = pmd.AtomType(kind, None, mass, number)
    atom.atom_type.set_lj_params(epsilon, rmin)
    return atom


def _write(structure, directory, stem):
    amber = pmd.amber.AmberParm.from_structure(structure)
    amber.save(str(directory / f"{stem}.prmtop"))
    amber.save(str(directory / f"{stem}.inpcrd"), format="rst7")


@pytest.fixture(scope="module")
def water_templates(tmp_path_factory):
    """A rigid three-site water lattice and Na+/Cl-, so assembly runs without AmberTools."""
    directory = tmp_path_factory.mktemp("water")
    box = pmd.Structure()
    oh, hh = pmd.BondType(553.0, 0.9572), pmd.BondType(553.0, 1.5136)
    box.bond_types.extend([oh, hh])
    box.bond_types.claim()
    n, spacing = 6, 3.1
    coordinates = []
    for i, index in enumerate(np.ndindex(n, n, n)):
        atoms = [
            _template_atom("O", "OW", 8, -0.834, 16.0, 1.7683, 0.152),
            _template_atom("H1", "HW", 1, 0.417, 1.008, 0.0, 0.0),
            _template_atom("H2", "HW", 1, 0.417, 1.008, 0.0, 0.0),
        ]
        for atom in atoms:
            box.add_atom(atom, "WAT", i + 1)
        for a, b, kind in ((0, 1, oh), (0, 2, oh), (1, 2, hh)):
            box.bonds.append(pmd.Bond(atoms[a], atoms[b], type=kind))
        origin = (np.array(index) + 0.5) * spacing
        coordinates += [origin, origin + [0.7569, 0.5859, 0.0], origin + [-0.7569, 0.5859, 0.0]]
    box.coordinates = np.array(coordinates)
    box.box = [n * spacing] * 3 + [90.0] * 3
    _write(box, directory, "box")
    ions = pmd.Structure()
    ions.add_atom(_template_atom("Na+", "Na+", 11, 1.0, 22.99, 1.369, 0.0874), "Na+", 1)
    ions.add_atom(_template_atom("Cl-", "Cl-", 17, -1.0, 35.45, 2.513, 0.0356), "Cl-", 2)
    ions.coordinates = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]])
    ions.box = [20.0] * 3 + [90.0] * 3
    _write(ions, directory, "ions")
    return directory


def test_plan_box_keeps_the_periodic_cell_and_buffers_only_z():
    xyz = np.array([[1.0, 2.0, 14.0], [49.0, 28.0, 16.0]])
    dims, shift, notes = plan_box(xyz, periodic_cell=[51.12, 29.51], buffer=10.0)
    np.testing.assert_allclose(dims, [51.12, 29.51, 22.0])
    np.testing.assert_allclose(shift, [0.0, 0.0, -4.0 + _OFF_CENTRE])
    assert notes == []
    with pytest.raises(ValueError, match="in-plane"):
        plan_box(xyz, periodic_cell=[51.12, 29.51], box=[60.0, 29.51, 30.0])


def test_pmemd_cut_raises_z_and_rejects_small_cells():
    xyz = np.array([[1.0, 2.0, 14.0], [49.0, 33.0, 16.0]])
    dims, _, notes = plan_box(xyz, periodic_cell=[51.12, 34.43], buffer=10.0, pmemd_cut=9.0)
    assert dims[2] > 22.0 and notes and "pmemd.cuda" in notes[0]
    after = 2.0 + (dims[2] - 2.0) * (1.0 - SHRINK_PERIODIC_WATER_Z)
    assert after >= CUTOFF_FACTOR_PMEMD_CUDA * 9.0
    with pytest.raises(ValueError, match="pmemd.cuda refuses this cell"):
        plan_box(xyz, periodic_cell=[51.12, 25.0], buffer=10.0, pmemd_cut=9.0)


def test_finite_box_is_a_cube_of_diameter_plus_twice_the_buffer():
    xyz = np.array([[0.0, 0.0, 0.0], [30.0, 0.0, 0.0], [30.0, 40.0, 2.0]])
    dims, shift, _ = plan_box(xyz, buffer=10.0)
    diameter = np.sqrt(30.0**2 + 40.0**2 + 2.0**2)
    np.testing.assert_allclose(dims, [diameter + 20.0] * 3)
    np.testing.assert_allclose((xyz + shift).min(0) + (xyz + shift).max(0), dims + 2 * _OFF_CENTRE)
    dims, _, _ = plan_box(xyz, box=[60.0, 60.0, 30.0])
    np.testing.assert_allclose(dims, [60.0, 60.0, 30.0])
    with pytest.raises(ValueError, match="too small"):
        plan_box(xyz, box=[32.0, 60.0, 30.0])


def test_engine_limits_follow_the_measured_rules():
    finite = engine_limits([40.0, 40.0, 40.0], [20.0, 20.0, 4.0], periodic=False)
    assert finite["smallest_edge_after_equilibration_A"] == pytest.approx(38.8)
    periodic = engine_limits([68.0, 34.0, 24.0], [68.0, 34.0, 4.0], periodic=True)
    assert periodic["smallest_edge_after_equilibration_A"] == pytest.approx(21.4)
    assert periodic["max_cutoff_gromacs_openmm_A"] == pytest.approx(10.7)
    assert periodic["max_cut_pmemd_cuda_A"] == pytest.approx(6.4)  # rounded down


def test_tiled_water_has_no_overlap_across_the_cell_seams():
    spacing = 3.1
    oxygens = (np.array(list(np.ndindex(4, 4, 4))) + 0.5) * spacing
    molecules = oxygens[:, None, :] + np.array([[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [0.0, 0.96, 0.0]])
    dims = np.array([20.0, 25.0, 18.0])
    solute = np.array([[10.0, 12.0, 9.0]])
    kept = remove_overlaps(tile_water(molecules, [4 * spacing] * 3, dims), solute, [False], dims)
    wrapped = np.mod(kept[:, 0, :], dims)
    tree = cKDTree(wrapped, boxsize=dims)
    assert not tree.query_pairs(2.4)
    assert tree.query(np.mod(solute, dims))[0][0] >= 2.6


def test_ion_counts_neutralize_and_add_salt():
    assert ion_counts(1108, -4.0, 0.15) == (7, 3)
    assert ion_counts(1108, 2.0, 0.0) == (0, 2)
    with pytest.raises(ValueError, match="not an integer"):
        ion_counts(100, -0.4, 0.15)
    with pytest.raises(ValueError, match="Could only place"):
        choose_ion_sites(np.random.default_rng(0).uniform(0, 8, (20, 3)), [[4.0, 4.0, 4.0]], [8.0] * 3, 10)


@pytest.mark.parametrize(
    "request_kwargs",
    [{"water": "spc"}, {"buffer": 10.0, "box": [40, 40, 40]}, {"ion_molar": -0.1}, {"box": [40, 40]}],
)
def test_invalid_solvation_requests_are_rejected(request_kwargs):
    with pytest.raises(ValueError):
        validate_solvation_request(**request_kwargs)


@pytest.mark.parametrize("periodic", [True, False])
def test_assembly_is_neutral_ordered_and_matches_gromacs_files(tmp_path, water_templates, periodic):
    model = build_sheet(PERIODIC if periodic else FINITE)
    if periodic:
        dry = export_periodic_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1")
    else:
        dry = prepare_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1", run=True)
    top, crd = dry["topology"], dry["coordinates"]
    cell = periodic_cell_xy(model) if periodic else None
    result = solvate_amber(
        top, crd, tmp_path / "solv", water="tip3p", periodic_cell=cell, template_dir=water_templates
    )
    solute = pmd.load_file(top, xyz=crd)
    full = pmd.load_file(result["files"]["prmtop"], xyz=result["files"]["inpcrd"])
    assert solute.ptr("IFBOX") == int(periodic)
    assert full.ptr("IFBOX") == 1
    assert result["periodic_sheet"] == periodic
    np.testing.assert_allclose(full.box[:3], result["box_angstrom"], atol=1e-4)
    n = len(solute.atoms)
    assert len(full.atoms) == result["n_atoms"] == n + result["n_na"] + result["n_cl"] + 3 * result["n_water"]
    assert abs(sum(a.charge for a in full.atoms)) < 0.01
    assert [a.name for a in full.atoms[:n]] == [a.name for a in solute.atoms]
    if periodic:
        np.testing.assert_allclose(full.box[:2], cell, atol=1e-4)
        np.testing.assert_allclose(full.coordinates[:n, :2], solute.coordinates[:, :2], atol=1e-5)
    gro = Path(result["files"]["gro"]).read_text().splitlines()
    assert int(gro[1]) == result["n_atoms"] and len(gro) == result["n_atoms"] + 3
    molecules = Path(result["files"]["top"]).read_text().split("[ molecules ]")[1]
    assert f"{'SOL':<18s} {result['n_water']}" in molecules
    assert json.loads((tmp_path / "solv" / "solvation.json").read_text())["n_water"] == result["n_water"]


@pytest.mark.parametrize("periodic", [True, False])
def test_bond_by_bond_terms_survive_solvation_and_decomposition(tmp_path, water_templates, periodic):
    """gaff2_v4-candidate with every edge group: the solute terms of the dry, wet and decomposed files agree."""
    from test_bond_rules import _mixed

    from go_builder.decomposition import write_view

    model, preset = _mixed(periodic), "gaff2_v4-candidate"
    dry = (export_periodic_amber(model, tmp_path / "dry", preset=preset) if periodic
           else prepare_amber(model, tmp_path / "dry", preset=preset, run=True))
    wet = solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "wet", water="tip3p", template_dir=water_templates,
                        periodic_cell=periodic_cell_xy(model) if periodic else None)["files"]["prmtop"]
    write_view(wet, tmp_path / "view.prmtop")
    n = len(model["atoms"])

    def terms(path):
        parm = pmd.load_file(str(path))
        out = [("q", a.idx, a.type, a.charge) for a in parm.atoms[:n]]
        out += [(b.atom1.idx, b.atom2.idx, b.type.k, b.type.req) for b in parm.bonds if b.atom1.idx < n]
        out += [(a.atom1.idx, a.atom2.idx, a.atom3.idx, a.type.k, a.type.theteq) for a in parm.angles if a.atom1.idx < n]
        out += [(d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx, d.type.phi_k, d.type.per, d.type.phase, d.improper,
                 d.ignore_end) for d in parm.dihedrals]
        return sorted(out, key=str), {r.name for r in parm.residues}

    (before, _), (after, _), (split, names) = (terms(p) for p in (dry["topology"], wet, tmp_path / "view.prmtop"))
    assert after == before and split == before
    assert {"PHC", "PHO", "ETO", "LCO", "LLH", "LOR", "HYO", "EPO", "CXH"} <= names


def _terms(system):
    yield from ((b.atom1.idx, b.atom2.idx, b.type.k) for b in system.bonds)
    yield from ((a.atom1.idx, a.atom2.idx, a.atom3.idx, a.type.k) for a in system.angles)
    yield from ((d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx, d.type.phi_k) for d in system.dihedrals)


@pytest.mark.parametrize("mode", ["strip", "rigid"])
def test_pmemd_inputs_remove_exactly_the_boundary_terms_and_freeze_their_atoms(tmp_path, water_templates, mode):
    model = build_sheet(PERIODIC)
    dry = export_periodic_amber(model, tmp_path / "dry")
    wet = solvate_amber(
        dry["topology"], dry["coordinates"], tmp_path / "solv", water="tip3p",
        periodic_cell=periodic_cell_xy(model), template_dir=water_templates,
    )
    n = dry["atom_count"]
    result = write_pmemd_periodic_inputs(
        wet["files"]["prmtop"], wet["files"]["inpcrd"], n, tmp_path / "pm", mode=mode
    )
    before = pmd.load_file(wet["files"]["prmtop"], xyz=wet["files"]["inpcrd"])
    after = pmd.load_file(str(tmp_path / "pm" / "go_solv_pmemd.prmtop"), xyz=wet["files"]["inpcrd"])
    frozen = {i - 1 for i in result["frozen_atom_indices_1based"]}
    xyz, box = np.array(before.coordinates), np.array(before.box[:3])
    crossing = [t for t in _terms(before) if max(t[:-1]) < n and crosses_boundary(xyz, box, t[:-1])]
    kept = [t for t in _terms(before) if not (max(t[:-1]) < n and crosses_boundary(xyz, box, t[:-1]))]
    assert crossing and all(frozen.issuperset(t[:-1]) for t in crossing)
    assert sum(result["removed_terms"].values()) == len(crossing)
    for old, new in zip(kept, _terms(after), strict=True):
        assert old[:-1] == new[:-1] and new[-1] == pytest.approx(old[-1])
    assert [a.mass == pytest.approx(FROZEN_MASS) for a in after.atoms] == [i in frozen for i in range(len(after.atoms))]
    assert [a.charge for a in after.atoms] == pytest.approx([a.charge for a in before.atoms])
    assert (len(frozen) == n) is (mode == "rigid")
    assert "noshakemask='@ZC,ZH'" in (tmp_path / "pm" / "npt.in").read_text()
    assert "baroscalingdir=3" in (tmp_path / "pm" / "npt.in").read_text()


def test_pmemd_inputs_refuse_a_finite_solute(tmp_path, water_templates):
    model = build_sheet(PERIODIC)
    dry = export_periodic_amber(model, tmp_path / "dry")
    wet = solvate_amber(
        dry["topology"], dry["coordinates"], tmp_path / "solv", water="tip3p",
        periodic_cell=periodic_cell_xy(model), template_dir=water_templates,
    )
    with pytest.raises(ValueError, match="not covalently periodic"):
        # Declaring no solute atoms leaves no bond that could cross the boundary.
        write_pmemd_periodic_inputs(wet["files"]["prmtop"], wet["files"]["inpcrd"], 0, tmp_path / "pm")


@pytest.mark.skipif(not AMBERTOOLS, reason="AmberTools unavailable")
@pytest.mark.parametrize("water", ["opc", "tip3p", "tip4pew"])
@pytest.mark.parametrize("periodic", [True, False])
def test_ambertools_water_gives_a_neutral_system_sander_can_read(tmp_path, water, periodic):
    if periodic:
        model = build_sheet(PERIODIC)
        dry = export_periodic_amber(model, tmp_path / "dry")
        cell = periodic_cell_xy(model)
    else:
        dry = prepare_amber(build_sheet(FINITE), tmp_path / "dry", run=True)
        cell = None
    result = solvate_amber(
        dry["topology"], dry["coordinates"], tmp_path / "solv", water=water, periodic_cell=cell
    )
    assert result["n_water"] > 500
    assert result["n_na"] - result["n_cl"] == -round(result["solute_net_charge"])
    full = pmd.load_file(result["files"]["prmtop"])
    assert full.ptr("IFBOX") == 1
    assert full.ptr("NUMEXTRA") == (0 if water == "tip3p" else result["n_water"])


def test_four_site_water_keeps_the_site_distance_in_gromacs():
    """TIP4P-Ew geometry of frcmod.tip4pew: O-H 0.9572, H-H 1.5136, O-site 0.1250 A."""
    assert WATER_MODELS["tip4pew"][:2] == ("leaprc.water.tip4pew", "TIP4PEWBOX")
    water = [_template_atom("O", "OW", 8, 0.0, 16.0, 1.775931, 0.16275),
             _template_atom("H1", "HW", 1, 0.52422, 1.008, 0.0, 0.0),
             _template_atom("H2", "HW", 1, 0.52422, 1.008, 0.0, 0.0),
             _template_atom("EPW", "EP", 0, -1.04844, 0.0, 0.0, 0.0)]
    bonds = [(0, 1, 553.0, 0.9572), (0, 2, 553.0, 0.9572), (0, 3, 553.0, 0.125), (1, 2, 553.0, 1.5136)]

    def ion(name, number, charge):
        return name, [_template_atom(name, name, number, charge, 1.0, 1.0, 0.1)], []

    types, text = _water_itp("tip4pew", ("WAT", water, bonds), ion("Na+", 11, 1.0), ion("Cl-", 17, -1.0))
    assert [t.split()[0] for t in types] == ["OW_tip4pew", "HW_tip4pew", "EP_tip4pew", "Na_tip4pew", "Cl_tip4pew"]
    a, b = map(float, re.search(r"4 1 2 3 1 (\S+) (\S+)", text).groups())
    height = np.sqrt(0.9572**2 - (1.5136 / 2) ** 2)
    assert a == b and 2 * a * height == pytest.approx(0.125, abs=1e-8)

    # TIP4PEWBOX of AmberTools holds the site at 0.150 A; a site already in place is not touched
    stored = np.array([[[0, 0, 0], [0.7568, height, 0], [-0.7568, height, 0], [0, 0.150, 0]]]) + 3.0
    moved = _place_virtual_sites(stored, ("WAT", water, bonds))
    np.testing.assert_allclose(moved[0, 3] - moved[0, 0], [0, 0.125, 0], atol=1e-8)
    np.testing.assert_array_equal(moved[:, :3], stored[:, :3])
    assert _place_virtual_sites(moved, ("WAT", water, bonds)) is moved


@pytest.mark.skipif(not AMBERTOOLS, reason="AmberTools unavailable")
def test_tip4pew_files_carry_the_ambertools_parameters(tmp_path):
    """Charges, geometry, virtual site and ions against the frcmod files that tleap loads."""
    folder = Path(shutil.which("tleap")).resolve().parents[1] / "dat" / "leap" / "parm"

    def row(name, pattern):
        # the last match: ion names also occur under MASS, before NONBON
        found = re.findall(rf"(?m)^[ \t]*{pattern}[ \t]+([-\d.]+)[ \t]+([-\d.]+)", (folder / name).read_text())
        return tuple(map(float, found[-1]))

    model = build_sheet({**FINITE, "groups": {"OH": 2, "COO": 2}})
    dry = prepare_amber(model, tmp_path / "dry", run=True)
    result = solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "wet", water="tip4pew")
    assert result["ion_parameters"].endswith("for TIP4P-Ew")
    full = pmd.load_file(result["files"]["prmtop"], xyz=result["files"]["inpcrd"])
    assert sum(a.charge for a in full.atoms) == pytest.approx(0.0, abs=1e-3)
    assert result["n_na"] == result["n_cl"] + 2

    water = next(r for r in full.residues if r.name == "WAT")
    oxygen, h1, h2, site = water.atoms
    assert (oxygen.rmin, oxygen.epsilon) == pytest.approx(row("frcmod.tip4pew", "OW"), abs=1e-5)
    assert [oxygen.charge, h1.charge, site.charge] == pytest.approx([0.0, 0.52422, -1.04844], abs=1e-5)
    lengths = {frozenset((b.atom1.name, b.atom2.name)): b.type.req for b in full.bonds if b.atom1.residue is water}
    for (a, b), pattern in {("O", "H1"): "OW-HW", ("H1", "H2"): "HW-HW", ("O", "EPW"): "OW-EP"}.items():
        assert lengths[frozenset((a, b))] == pytest.approx(row("frcmod.tip4pew", pattern)[1], abs=1e-4)
    for ion in ("Na+", "Cl-"):
        atom = next(a for a in full.atoms if a.type == ion)
        assert (atom.rmin, atom.epsilon) == pytest.approx(row("frcmod.ionsjc_tip4pew", re.escape(ion)), abs=1e-5)

    text = Path(result["files"]["top"]).read_text()
    d_oh, d_hh = (10 * float(v) for v in re.search(r"\[ settles \]\n1 1 (\S+) (\S+)", text).groups())
    weights = [float(v) for v in re.search(r"\[ virtual_sites3 \]\n4 1 2 3 1 (\S+) (\S+)", text).groups()]
    assert (d_oh, d_hh) == pytest.approx((0.9572, 1.5136), abs=1e-4)
    # the GROMACS site must fall where the Amber coordinates put it, 0.125 A from the oxygen
    xyz = np.array(full.coordinates)[[a.idx for a in water.atoms]]
    built = xyz[0] + weights[0] * (xyz[1] - xyz[0]) + weights[1] * (xyz[2] - xyz[0])
    np.testing.assert_allclose(built, xyz[3], atol=2e-3)
    assert np.linalg.norm(built - xyz[0]) == pytest.approx(0.125, abs=1e-3)
    ions = {r[0]: (float(r[-2]) * 10 * 2 ** (1 / 6) / 2, float(r[-1]) / 4.184) for r in
            (line.split() for line in text.splitlines()) if r and r[0] in ("Na_tip4pew", "Cl_tip4pew")
            and len(r) > 5 and r[4] == "A"}  # fmt: skip
    assert ions["Na_tip4pew"] == pytest.approx(row("frcmod.ionsjc_tip4pew", r"Na\+"), abs=1e-5)
    assert ions["Cl_tip4pew"] == pytest.approx(row("frcmod.ionsjc_tip4pew", "Cl-"), abs=1e-5)


def test_solvation_refuses_to_change_periodic_seam_bonds(tmp_path, water_templates):
    model = build_sheet(PERIODIC)
    dry = export_periodic_amber(model, tmp_path / "periodic", preset="gaff2_v3.0.1")
    for cell in (None, periodic_cell_xy(model) + [2.0, 0.0]):
        with pytest.raises(ValueError, match="periodic_cell"):
            solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "wet",
                          periodic_cell=cell, water="tip3p", template_dir=water_templates)
        assert not (tmp_path / "wet").exists()


RIBBONS = {
    "x": {"name": "ribbon_x", "nx": 6, "ny": 4, "pbc": [True, False, False], "seed": 3, "groups": {"OH": 3}},
    "y": {"name": "ribbon_y", "nx": 4, "ny": 10, "pbc": [False, True, False], "seed": 3, "groups": {"OH": 3}},
}


def test_ribbon_box_fixes_the_repeat_and_leaves_room_to_roll():
    xyz = np.array([[1.0, 2.0, 14.0], [30.0, 14.0, 19.0], [12.0, 8.0, 16.0]])
    dims, shift, notes = plan_box(xyz, periodic_cell=[34.08, np.nan], buffer=10.0)
    np.testing.assert_allclose(dims, [34.08, 33.0, 33.0])  # cross-section 12 x 5 A, diameter 13 A
    moved = xyz + shift
    assert shift[0] == 0.0 and notes == []
    np.testing.assert_allclose(moved[:, 1:].min(0) + moved[:, 1:].max(0), dims[1:] + 2 * _OFF_CENTRE)
    dims, _, _ = plan_box(xyz, periodic_cell=[34.08, np.nan], box=[34.08, 50.0, 40.0])
    np.testing.assert_allclose(dims, [34.08, 50.0, 40.0])
    with pytest.raises(ValueError, match="fixes the x edge"):
        plan_box(xyz, periodic_cell=[34.08, np.nan], box=[36.0, 50.0, 40.0])
    with pytest.raises(ValueError, match="too small for a ribbon"):
        plan_box(xyz, periodic_cell=[34.08, np.nan], box=[34.08, 14.0, 40.0])
    thin = xyz * [1.0, 0.2, 0.2]
    dims, _, notes = plan_box(thin, periodic_cell=[34.08, np.nan], pmemd_cut=9.0)
    assert dims[0] == 34.08 and min(dims) > CUTOFF_FACTOR_PMEMD_CUDA * 9.0 and len(notes) == 2
    with pytest.raises(ValueError, match="Build a longer ribbon"):
        plan_box(xyz, periodic_cell=[29.5, np.nan], pmemd_cut=9.0)


@pytest.mark.parametrize("along", ["x", "y"])
def test_ribbon_in_water_keeps_its_bonds_and_repeat(tmp_path, water_templates, along):
    model = build_sheet(RIBBONS[along])
    axis = "xy".index(along)
    cell = periodic_cell_xy(model)
    assert np.isnan(cell[1 - axis]) and cell[axis] == pytest.approx(model["cell"][axis][axis])
    dry = export_periodic_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1")
    result = solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "wet", water="tip3p",
                           periodic_cell=cell, template_dir=water_templates)
    assert result["periodic_axes"] == [along] and result["padding_per_axis_angstrom"][axis] is None
    solute = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    full = pmd.load_file(result["files"]["prmtop"], xyz=result["files"]["inpcrd"])
    n = len(solute.atoms)
    assert full.box[axis] == pytest.approx(cell[axis], abs=1e-4)
    np.testing.assert_allclose(full.coordinates[:n, axis], solute.coordinates[:, axis], atol=1e-5)
    crossing = 0
    for bond in full.bonds:
        if max(bond.atom1.idx, bond.atom2.idx) < n:
            delta = full.coordinates[bond.atom2.idx] - full.coordinates[bond.atom1.idx]
            images = np.rint(delta / full.box[:3])
            assert images[1 - axis] == images[2] == 0
            crossing += images[axis] != 0
            assert np.linalg.norm(delta - images * full.box[:3]) < 1.8
    assert crossing > 0
    assert any("periodic ribbon" in text for text in result["warnings"])
    # A free axis given as periodic would leave the vacuum of the dry cell in the wet box.
    with pytest.raises(ValueError, match="periodic_cell"):
        solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "wrong", water="tip3p",
                      periodic_cell=cell + 2.0, template_dir=water_templates)


def test_flat_sheet_is_not_placed_exactly_at_half_the_box(tmp_path, water_templates):
    model = build_sheet({**PERIODIC, "groups": {}})
    dry = export_periodic_amber(model, tmp_path / "dry")
    wet = solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "wet", water="tip3p",
                        periodic_cell=periodic_cell_xy(model), template_dir=water_templates)
    full = pmd.load_file(wet["files"]["prmtop"], xyz=wet["files"]["inpcrd"])
    z = full.coordinates[: len(model["atoms"]), 2] / full.box[2]
    assert np.all(np.abs(z - 0.5) > 1e-5) and np.all(np.abs(z - 0.5) < 1e-2)


def test_covalent_repeats_tells_a_sheet_from_a_molecule_cut_in_two():
    ring = [(0, 1), (1, 2), (2, 0)]
    around = [[0.5, 5, 5], [3.5, 5, 5], [6.5, 5, 5]]
    assert covalent_repeats(around, ring, [9.0, 9.0, 9.0])[:2] == ([0], [0, 1, 2])
    together = np.array([[1.0, 1, 1], [2.0, 1, 1], [1.5, 2, 1]])
    axes, members, images = covalent_repeats(together, ring, [9.0, 9.0, 9.0])
    assert (axes, members) == ([], []) and not np.any(images)
    cut = np.array([[0.5, 1, 1], [8.5, 1, 1], [0.0, 2, 1]])
    axes, members, images = covalent_repeats(cut, ring, [9.0, 9.0, 9.0])
    whole = cut + images * 9.0
    assert (axes, members) == ([], [])
    assert max(np.linalg.norm(whole[i] - whole[j]) for i, j in ring) < 2.0
    # A repeating molecule stored in two halves along z: only z is repaired.
    halves = np.array([[0.5, 5, 0.1], [3.5, 5, 8.9], [6.5, 5, 0.1]])
    axes, members, images = covalent_repeats(halves, ring, [9.0, 9.0, 9.0])
    assert axes == [0] and not np.any(images[:, :2])
    assert np.ptp((halves + images * 9.0)[:, 2]) < 0.3


@pytest.mark.parametrize("kind", ["flake", "x", "y", "sheet"])
def test_existing_system_gets_the_same_box_as_the_builder_and_reads_its_periodicity(tmp_path, water_templates, kind):
    model = build_sheet({"flake": FINITE, "sheet": PERIODIC, **RIBBONS}[kind])
    if kind == "flake":
        dry, cell = prepare_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1", run=True), None
    else:
        dry, cell = export_periodic_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1"), periodic_cell_xy(model)
    direct = solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "a", water="tip3p", periodic_cell=cell,
                           template_dir=water_templates)
    later = solvate_existing(dry["topology"], dry["coordinates"], tmp_path / "b", water="tip3p",
                             template_dir=water_templates)
    for name in ("prmtop", "inpcrd", "top", "gro"):
        first, second = (
            [line for line in Path(r["files"][name]).read_text().splitlines()[1:] if not line.startswith(";")]
            for r in (direct, later)
        )
        assert first == second and len(first) > 100
    assert later["periodic_axes"] == {"flake": [], "sheet": ["x", "y"]}.get(kind, [kind])
    assert later["n_periodic_atoms"] == (0 if kind == "flake" else len(model["atoms"]))
    with pytest.raises(ValueError, match="already contains water"):
        solvate_existing(later["files"]["prmtop"], later["files"]["inpcrd"], tmp_path / "c", water="tip3p",
                         template_dir=water_templates)


def test_existing_periodic_sheet_keeps_the_cell_of_its_restart(tmp_path, water_templates):
    model = build_sheet(PERIODIC)
    dry = export_periodic_amber(model, tmp_path / "dry")
    relaxed = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    scale = np.array([1.01, 0.995, 1.0])
    relaxed.coordinates = relaxed.coordinates * scale
    relaxed.box = [*(np.asarray(relaxed.box[:3]) * scale), 90.0, 90.0, 90.0]
    restart = tmp_path / "relaxed.rst7"
    relaxed.save(str(restart))
    wet = solvate_existing(dry["topology"], restart, tmp_path / "wet", water="tip3p", template_dir=water_templates)
    np.testing.assert_allclose(wet["box_angstrom"][:2], relaxed.box[:2], atol=1e-4)


def test_ribbon_strip_freezes_only_the_seam(tmp_path, water_templates):
    model = build_sheet({**RIBBONS["x"], "nx": 10})
    dry = export_periodic_amber(model, tmp_path / "dry")
    wet = solvate_existing(dry["topology"], dry["coordinates"], tmp_path / "wet", water="tip3p", buffer=12.0,
                           pmemd_periodic="strip", template_dir=water_templates)
    result = write_pmemd_periodic_inputs(wet["files"]["prmtop"], wet["files"]["inpcrd"], wet["n_periodic_atoms"],
                                         tmp_path / "pm")
    x = pmd.load_file(wet["files"]["prmtop"], xyz=wet["files"]["inpcrd"]).coordinates[:, 0]
    held = np.array(result["frozen_atom_indices_1based"]) - 1
    edge = np.minimum(x[held] % wet["box_angstrom"][0], -x[held] % wet["box_angstrom"][0])
    assert 0 < result["frozen_fraction"] < 0.5 and edge.max() < 6.0


def test_small_cell_warning_names_the_repeat_and_not_the_water_layer():
    limits = engine_limits([19.7, 50.0, 50.0], [19.7, 12.0, 5.0], periodic=True)
    text = " ".join(_box_warnings([19.7, 50.0, 50.0], [19.7, 12.0, 5.0], [0], limits, False))
    assert "in-plane repeat is 19.7 A" in text and "larger periodic model" in text and "thin box" not in text
    limits = engine_limits([68.0, 34.0, 24.0], [68.0, 34.0, 4.0], periodic=True)
    text = " ".join(_box_warnings([68.0, 34.0, 24.0], [68.0, 34.0, 4.0], [0, 1], limits, False))
    assert "thin box: the z edge" in text and "--buffer" in text


def test_solvation_refuses_restart_that_redefines_the_cell(tmp_path, water_templates):
    model = build_sheet(PERIODIC)
    dry = export_periodic_amber(model, tmp_path / "periodic")
    restart = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    restart.box = restart.box + [2.0, 0, 0, 0, 0, 0]
    wrong = tmp_path / "wrong.rst7"
    restart.save(str(wrong))
    with pytest.raises(ValueError, match="different cells"):
        solvate_amber(dry["topology"], wrong, tmp_path / "wet", periodic_cell=restart.box[:2],
                      water="tip3p", template_dir=water_templates)
    assert not (tmp_path / "wet").exists()


def test_pmemd_periodic_checks_the_restart_and_solute_partition(tmp_path):
    model = build_sheet(PERIODIC)
    dry = export_periodic_amber(model, tmp_path / "periodic")
    restart = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    restart.box = restart.box + [2.0, 0, 0, 0, 0, 0]
    wrong = tmp_path / "wrong.rst7"
    restart.save(str(wrong))
    n = len(model["atoms"])
    with pytest.raises(ValueError, match="different cells"):
        write_pmemd_periodic_inputs(dry["topology"], wrong, n, tmp_path / "wrong")
    with pytest.raises(ValueError, match="first molecule"):
        write_pmemd_periodic_inputs(dry["topology"], dry["coordinates"], n - 1, tmp_path / "split")


@pytest.mark.parametrize("mode", ["strip", "rigid"])
def test_pmemd_periodic_releases_the_exclusions_that_cross_the_cell(tmp_path, mode):
    """Such pairs are stored a cell edge apart: CPU pmemd returned NaN and sander could crash."""
    recipe = dict(nx=8, ny=13, pbc=[True, True, False], seed=425, groups={"OH": 12, "epoxide": 8}, clar=True)
    model = build_sheet(recipe)
    dry = export_periodic_amber(model, tmp_path / "periodic")
    result = write_pmemd_periodic_inputs(dry["topology"], dry["coordinates"], len(model["atoms"]),
                                         tmp_path / "pm", cut=8.0, mode=mode)
    assert result["charged_exclusions_across_cell"] == 10 < result["exclusions_across_cell_released"]
    old = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    new = pmd.load_file(str(tmp_path / "pm" / "go_solv_pmemd.prmtop"))
    xyz, box = old.coordinates, np.array(old.box[:3])

    def excluded(parm):
        data, start, pairs = parm.parm_data, 0, set()
        for i, count in enumerate(data["NUMBER_EXCLUDED_ATOMS"]):
            pairs |= {(i, k - 1) for k in data["EXCLUDED_ATOMS_LIST"][start:start + count] if k}
            start += count
        assert start == len(data["EXCLUDED_ATOMS_LIST"]) == data["POINTERS"][10]
        return pairs

    def coefficients(parm):
        data = parm.parm_data
        n, types = data["POINTERS"][1], np.array(data["ATOM_TYPE_INDEX"]) - 1
        index = np.array(data["NONBONDED_PARM_INDEX"]).reshape(n, n)[np.ix_(types, types)] - 1
        assert len(data["LENNARD_JONES_ACOEF"]) == n * (n + 1) // 2
        return [np.array(data[f"LENNARD_JONES_{k}COEF"])[index] for k in "AB"]

    before, after = excluded(old), excluded(new)
    released = before - after
    assert after < before and len(released) == result["exclusions_across_cell_released"]
    assert released == {pair for pair in before if crosses_boundary(xyz, box, pair)}
    frozen = np.zeros(len(xyz), dtype=bool)
    frozen[np.array(result["frozen_atom_indices_1based"]) - 1] = True
    for a, b in zip(coefficients(old), coefficients(new), strict=True):
        assert all(b[i, j] == 0.0 for i, j in released)
        changed = np.argwhere(a != b)
        assert len(changed) and frozen[changed].all()  # nothing that a mobile atom feels


def test_solvated_topology_keeps_the_name_of_the_gb_radii(tmp_path, water_templates):
    dry = prepare_amber(build_sheet(FINITE), tmp_path / "dry", preset="gaff2_v3.0.1", radii="mbondi2", run=True)
    wet = solvate_existing(dry["topology"], dry["coordinates"], tmp_path / "wet", water="tip3p",
                           template_dir=water_templates)
    label = pmd.load_file(wet["files"]["prmtop"]).parm_data["RADIUS_SET"]
    assert "mbondi2" in " ".join(label)


def test_dry_gromacs_topology_accepts_water_definitions(tmp_path):
    dry = export_periodic_amber(build_sheet(RIBBONS["x"]), tmp_path / "dry")
    from go_builder.periodic_topology import export_periodic_gromacs

    out = export_periodic_gromacs(build_sheet(RIBBONS["x"]), tmp_path / "gmx" / "go")
    for number, water in enumerate(("opc", "tip3p", "tip4pew")):
        top = tmp_path / "gmx" / f"w{number}.top"
        top.write_text(Path(out["top"]).read_text().replace('"go.itp"', f'"w{number}.itp"'))
        steps = add_gromacs_water(top, water)["gromacs_steps"]
        text = top.read_text()
        assert text.index(f"OW_{water}") < text.index("#include") < text.index("SOL  2") < text.index("[ system ]")
        assert "SOL" not in text.split("[ molecules ]")[1] and "genion" in steps[2]
        with pytest.raises(ValueError, match="Unexpected layout"):
            add_gromacs_water(top, water)
    assert dry["atom_count"]


@pytest.mark.skipif(not AMBERTOOLS, reason="AmberTools unavailable")
@pytest.mark.parametrize("water", ["opc", "tip3p", "tip4pew"])
def test_stored_water_definitions_are_those_of_ambertools(tmp_path, water):
    make_water_templates(tmp_path, water)
    box, ions = (pmd.load_file(str(tmp_path / f"{name}.prmtop")) for name in ("box", "ions"))
    ion = {round(r.atoms[0].charge): _template_molecule(r) for r in ions.residues}
    types, molecules = _water_itp(water, _template_molecule(box.residues[0]), ion[1], ion[-1])
    assert WATER_DEFINITIONS[water] == ("\n".join(types) + "\n", molecules)


def test_solute_parameters_are_restored_in_a_system_built_elsewhere(tmp_path, water_templates):
    dry = prepare_amber(build_sheet(FINITE), tmp_path / "dry", preset="gaff2_v4-candidate", run=True)
    wet = solvate_existing(dry["topology"], dry["coordinates"], tmp_path / "wet", water="tip3p",
                           template_dir=water_templates)
    exact = pmd.load_file(dry["topology"])
    n = len(exact.atoms)
    # What LEaP loses: here every bond and torsion of the solute is altered on purpose.
    changed = pmd.load_file(wet["files"]["prmtop"], xyz=wet["files"]["inpcrd"])
    altered = {id(b.type): b.type for b in changed.bonds if b.atom1.idx < n}
    altered |= {id(d.type): d.type for d in changed.dihedrals}
    for kind in altered.values():
        if hasattr(kind, "req"):
            kind.req += 0.02
        else:
            kind.phi_k *= 1.5
    changed.remake_parm()
    changed.save(str(tmp_path / "leap.prmtop"))
    result = restore_solute(dry["topology"], tmp_path / "leap.prmtop", wet["files"]["inpcrd"], tmp_path / "back")
    back = pmd.load_file(result["files"]["prmtop"], xyz=result["files"]["inpcrd"])
    first = pmd.load_file(wet["files"]["prmtop"], xyz=wet["files"]["inpcrd"])
    assert list(_terms(back)) == [pytest.approx(term, abs=1e-6) for term in _terms(first)]
    np.testing.assert_allclose([b.type.req for b in back.bonds], [b.type.req for b in first.bonds], atol=1e-6)
    np.testing.assert_allclose(back.coordinates, first.coordinates, atol=1e-5)
    np.testing.assert_allclose(back.box, first.box, atol=1e-4)
    with pytest.raises(ValueError, match="not the atoms of this topology"):
        other = prepare_amber(build_sheet({**FINITE, "seed": 5}), tmp_path / "other", preset="gaff2_v4-candidate",
                              run=True)
        restore_solute(other["topology"], tmp_path / "leap.prmtop", wet["files"]["inpcrd"], tmp_path / "bad")
    assert not (tmp_path / "bad").exists()


def test_solvate_command_refuses_mixed_requests(tmp_path, capsys):
    common = ["--topology", "a", "--output-dir", str(tmp_path / "x")]
    assert main("solvate", common) == 1
    assert "--coordinates is required" in capsys.readouterr().err
    assert main("solvate", [*common, "--leap-topology", "b", "--leap-coordinates", "c", "--water", "opc"]) == 1
    assert "no other solvation option" in capsys.readouterr().err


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
    dry = prepare_amber(build_sheet(FINITE), tmp_path / "dry", preset="gaff2_v3.0.1", run=True)
    small = prepare_amber(build_sheet({"nx": 2, "ny": 2, "seed": 1, "groups": {"OH": 1}}), tmp_path / "small",
                          preset="gaff2_v3.0.1", run=True)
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
    wet = solvate_existing(tmp_path / "all.prmtop", tmp_path / "all.rst7", tmp_path / "wet", water="tip3p",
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


def test_molecule_stored_across_the_cell_comes_back_to_the_sheet(tmp_path, water_templates):
    dry = export_periodic_amber(build_sheet(PERIODIC), tmp_path / "dry", preset="gaff2_v3.0.1")
    sheet = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    adsorbed = pmd.Structure()
    adsorbed.add_atom(_template_atom("CH", "c3", 6, 0.0, 16.0, 1.9, 0.1), "MET", 1)
    adsorbed.atoms[0].atom_type.number = 6
    system = pmd.amber.AmberParm.from_structure(sheet.copy(pmd.Structure) + adsorbed)
    low = np.array(sheet.coordinates)[:, 2].min() - 3.5
    height = sheet.box[2]
    results = []
    for z in (low, low + height):
        xyz = np.vstack([sheet.coordinates, [[8.0, 8.0, z]]])
        system.coordinates, system.box = xyz, sheet.box
        folder = tmp_path / f"z{len(results)}"
        folder.mkdir()
        system.save(str(folder / "a.prmtop"))
        system.save(str(folder / "a.rst7"))
        results.append(solvate_existing(folder / "a.prmtop", folder / "a.rst7", folder / "wet", water="tip3p",
                                        template_dir=water_templates))
    assert results[0]["box_angstrom"] == results[1]["box_angstrom"]
    assert results[0]["n_water"] == results[1]["n_water"]
    assert not results[0]["notes"] and "moved by whole cells" in results[1]["notes"][0]
