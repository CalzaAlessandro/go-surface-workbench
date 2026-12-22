"""gaff2_v3.0.1, v3.1.1 and v3.2.1: released presets with label-independent bonded terms."""

import json
import math
import re
import shutil
from collections import defaultdict
from pathlib import Path

import numpy as np
import parmed as pmd
import pytest

from go_builder.build import build_sheet
from go_builder.cli import main
from go_builder.ff_v3 import (
    BOND_RULE_PRESETS,
    PATCH_PARENTS,
    resolve_force_field_preset,
    verify_v3_bundle,
    verify_v31_bundle,
    verify_v32_bundle,
)
from go_builder.periodic_topology import (
    _average_impropers,
    build_v3_parmed_structure,
    export_periodic_amber,
    load_v3_frcmod_parameters,
)
from go_builder.solvate import periodic_cell_xy, solvate_amber
from go_builder.topology import prepare_amber

PATCHED = sorted(set(PATCH_PARENTS) - set(BOND_RULE_PRESETS))  # the others: test_bond_rules.py
VERIFY = {"gaff2_v3": verify_v3_bundle, "gaff2_v3.1": verify_v31_bundle, "gaff2_v3.2": verify_v32_bundle}
COLOURS = ("gx", "gy", "gz", "ge")
THREE_EPOXIDE = (83.1076, 109.82109)  # provisional
EPOXIDE_GA = (64.2771, 118.01853)
SHEET = {"nx": 8, "ny": 8, "groups": {"epoxide": 20, "OH": 10}, "seed": 3, "clar": False}
EDGES = {"nx": 9, "ny": 9, "seed": 4, "clar": False,
         "groups": {"phenol": 3, "ether": 1, "lactone": 1, "OH": 6, "epoxide": 6, "COO": 2}}


def _tables(preset):
    return load_v3_frcmod_parameters(preset=preset)


@pytest.mark.parametrize("preset", PATCHED)
def test_patch_bundle_changes_only_the_sixteen_angle_rows(preset):
    parent = PATCH_PARENTS[preset]
    new, old = _tables(preset), _tables(parent)
    for section in ("masses", "bonds", "dihe_specific", "dihe_wildcard", "impropers", "nonbon"):
        assert new[section] == old[section], section
    changed = {k: v for k, v in new["angles"].items() if v != old["angles"][k]}
    assert new["angles"].keys() == old["angles"].keys()
    three = {k: v for k, v in changed.items() if k[1] in COLOURS}
    ga = {k: v for k, v in changed.items() if k[1] == "ga"}
    assert (len(three), len(ga), len(changed)) == (12, 4, 16)
    assert set(three.values()) == {THREE_EPOXIDE} and set(ga.values()) == {EPOXIDE_GA}
    # every row of the two classes now carries one value, whatever the colours
    for (a, b, c), value in new["angles"].items():
        if a in COLOURS and c in COLOURS and b == "ga":
            assert value == EPOXIDE_GA
        if a in COLOURS and c in COLOURS and b in COLOURS and b not in (a, c):
            assert value == THREE_EPOXIDE

    new_dir, old_dir = (VERIFY[parent](preset=name)["reference_dir"] for name in (preset, parent))
    old_bundle = VERIFY[parent](preset=parent)
    new_bundle = VERIFY[parent](preset=preset)
    assert new_bundle["l0_v2_bytes"] == old_bundle["l0_v2_bytes"]
    assert {n.replace(preset, parent): raw for n, raw in new_bundle["lib_bytes"].items()} == \
        old_bundle["lib_bytes"]
    assert new_dir != old_dir
    conventions = new_bundle["provenance"]["conventions"]
    assert conventions["improper_convention"] == "I2_full_average"
    assert "improper_convention" not in old_bundle["provenance"]["conventions"]
    assert new_bundle["provenance"]["bonded_angle_patches"][0]["status"] == "PROVISIONAL"


@pytest.mark.parametrize("preset", PATCHED)
def test_patch_engine_files_carry_the_frcmod_angles(preset):
    from pathlib import Path

    directory = Path(VERIFY[PATCH_PARENTS[preset]](preset=preset)["reference_dir"])
    angles = _tables(preset)["angles"]
    itp = (directory / f"GO_{preset}_ffbonded.itp").read_text().split("[ angletypes ]")[1]
    itp = itp.split("[ dihedraltypes ]")[0]
    rows = [line.split() for line in itp.splitlines() if line and not line.startswith(";")]
    assert len(rows) >= len(angles)
    for a, b, c, _, theta, k in rows:
        k_amber, theta0 = angles[(min(a, c), b, max(a, c))]
        assert float(theta) == pytest.approx(theta0, abs=1e-6)
        assert float(k) == pytest.approx(2 * k_amber * 4.184, abs=1e-6)
    xml = (directory / f"GO_{preset}_openmm.xml").read_text()
    rows = re.findall(r'<Angle class1="(\w+)" class2="(\w+)" class3="(\w+)" angle="([\d.]+)" k="([\d.]+)"', xml)
    assert len(rows) >= len(angles)
    for a, b, c, theta, k in rows:
        k_amber, theta0 = angles[(min(a, c), b, max(a, c))]
        assert float(theta) == pytest.approx(math.radians(theta0), abs=1e-9)
        assert float(k) == pytest.approx(2 * k_amber * 4.184, abs=1e-6)


@pytest.mark.parametrize("preset", PATCHED)
def test_patch_preset_is_selectable_and_labelled(preset, tmp_path):
    short = preset.removeprefix("gaff2_")
    assert resolve_force_field_preset(short) == preset
    assert resolve_force_field_preset(None) == "gaff2_v3.0.1"
    result = prepare_amber(build_sheet(SHEET), tmp_path / "amber", preset=preset)
    assert result["preset"] == preset
    assert "order-dependent" in result["improper_limitation"]
    bundle = VERIFY[PATCH_PARENTS[preset]](preset=preset)
    for path in (tmp_path / "amber" / "tleap.in", Path(bundle["reference_dir"]) / f"leaprc.go_{preset}"):
        assert not re.search(r"(?im)^\s*source\s", path.read_text())
    leap = (tmp_path / "amber" / "tleap.in").read_text()
    assert f"loadAmberParams GO_{preset}.frcmod" in leap
    assert "saveamberparm" not in leap.lower()
    _, assigned, _ = build_v3_parmed_structure(build_sheet(SHEET), preset=preset, allow_finite=True)
    _, parent, _ = build_v3_parmed_structure(
        build_sheet(SHEET), preset=PATCH_PARENTS[preset], allow_finite=True)
    meta = assigned["metadata"]["force_field"]
    assert (meta["preset"], meta["version"]) == (preset, short.removeprefix("v"))
    key = ("atom_type", "charge", "resname", "name")
    assert [[a[k] for k in key] for a in assigned["atoms"]] == [[a[k] for k in key] for a in parent["atoms"]]


@pytest.mark.parametrize("preset", [*PATCHED, *sorted(PATCH_PARENTS.values())])
def test_amber_cli_summary_warns_about_leap_impropers(preset, tmp_path, capsys):
    model = tmp_path / "model.json"
    model.write_text(json.dumps(build_sheet(SHEET)))
    argv = ["--model", str(model), "--output-dir", str(tmp_path / "amber"), "--preset", preset]
    assert main("amber", argv) == 0
    assert "order-dependent improper" in capsys.readouterr().out


def _impropers_by_centre(parm):
    out = defaultdict(list)
    for term in parm.dihedrals:
        if term.improper:
            out[term.atom3.idx].append(term)
    return out


@pytest.mark.parametrize("preset", PATCHED)
def test_averaged_impropers_keep_the_force_constant(preset):
    model = build_sheet(SHEET)
    new, _, meta = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    old, _, _ = build_v3_parmed_structure(model, preset=PATCH_PARENTS[preset], allow_finite=True)
    averaged, single = _impropers_by_centre(new), _impropers_by_centre(old)
    assert averaged.keys() == single.keys() and single
    sizes = set()
    for centre, terms in averaged.items():
        (reference,) = single[centre]
        sizes.add(len(terms))
        assert sum(t.type.phi_k for t in terms) == pytest.approx(reference.type.phi_k)
        assert {(t.type.per, t.type.phase) for t in terms} == {(reference.type.per, reference.type.phase)}
    assert sizes <= {2, 4, 6} and 6 in sizes
    assert meta["improper_dihedral_count"] == sum(map(len, averaged.values()))


@pytest.mark.parametrize("preset", ["gaff2_v3.1.1", "gaff2_v3.2.1"])
def test_ketone_carbon_keeps_the_rule_precedence(preset):
    # X-X-gk-gq (14.45933) precedes the X-X-gk-{g2,g5,g8,gv} rules (10.5) in the frcmod
    model = build_sheet({"nx": 9, "ny": 9, "seed": 2, "clar": False,
                         "groups": {"carbonyl": 6, "phenol": 6}})
    parm, _, _ = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    contested = 0
    for centre, terms in _impropers_by_centre(parm).items():
        types = {a.type for a in parm.atoms[centre].bond_partners}
        if parm.atoms[centre].type == "gk" and types & {"g2", "g5", "g8", "gv"}:
            contested += 1
            assert sum(t.type.phi_k for t in terms) == pytest.approx(14.45933)
            assert len(terms) == 2 and {t.atom4.type for t in terms} == {"gq"}
    assert contested


def test_averaging_rejects_other_wildcard_patterns():
    with pytest.raises(ValueError, match="X-X-t3-t4"):
        _average_impropers(0, [1, 2, 3], ["ga"] * 4, [("ga", "X", "ga", "ga", 1.0, 180.0, 2)])


@pytest.mark.parametrize("preset", PATCHED)
def test_atom_zero_as_centre_and_neighbour_survives_the_prmtop(preset, tmp_path):
    openmm = pytest.importorskip("openmm")
    from openmm import app, unit

    model = build_sheet({"nx": 3, "ny": 3, "seed": 1})
    rng = np.random.default_rng(1)
    for atom in model["atoms"]:  # 0.03 A stays inside the bond-length screen of the writers
        atom["position"] = (np.asarray(atom["position"]) + rng.normal(0.0, 0.03, 3)).tolist()
    parm, _, _ = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    centres = _impropers_by_centre(parm)
    assert 0 in centres
    assert any(centre != 0 and any(0 in (t.atom1.idx, t.atom2.idx, t.atom3.idx, t.atom4.idx) for t in terms)
               for centre, terms in centres.items())
    parm.save(str(tmp_path / "a.prmtop"))
    parm.save(str(tmp_path / "a.inpcrd"))
    reloaded = pmd.load_file(str(tmp_path / "a.prmtop"), xyz=str(tmp_path / "a.inpcrd"))
    # prmtop marks impropers by the sign of the 4th index, so atom 0 is moved out of slots 3 and 4
    assert all(0 not in (d.atom3.idx, d.atom4.idx) for d in reloaded.dihedrals)
    assert sum(d.improper for d in reloaded.dihedrals) == sum(d.improper for d in parm.dihedrals)

    def evaluate(structure):
        system = structure.createSystem(nonbondedMethod=app.NoCutoff)
        context = openmm.Context(system, openmm.VerletIntegrator(0.001),
                                 openmm.Platform.getPlatformByName("Reference"))
        context.setPositions(parm.positions)
        state = context.getState(getEnergy=True, getForces=True)
        return (state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole),
                state.getForces(asNumpy=True).value_in_unit(
                    unit.kilocalorie_per_mole / unit.angstrom))

    energy, forces = evaluate(parm)
    energy_reloaded, forces_reloaded = evaluate(reloaded)
    assert energy_reloaded == pytest.approx(energy, abs=1e-5)
    assert np.abs(forces_reloaded - forces).max() < 1e-4


@pytest.mark.parametrize("preset", PATCHED)
def test_finite_patch_writes_averaged_impropers_without_a_periodic_cell(preset, tmp_path):
    sheet = build_sheet(SHEET)
    result = prepare_amber(sheet, tmp_path / "finite", preset=preset, run=True, tleap="not-installed")
    assert result["writer"] == "direct" and not result["direct_periodic"]
    assert result["improper_convention"] == "I2_full_average"
    assert result["ifbox"] == 0 and not result["periodic_lattice_correction"]["applied"]
    parm = pmd.load_file(result["topology"], xyz=result["coordinates"])
    assert parm.box is None
    # Amber may reverse a quartet so index zero never occupies a signed slot.
    centres = defaultdict(int)
    for d in parm.dihedrals:
        if d.improper:
            atoms = (d.atom1, d.atom2, d.atom3, d.atom4)
            centre, = [a for a in atoms if all(b in a.bond_partners for b in atoms if b is not a)]
            centres[centre.idx] += 1
    assert min(centres.values()) >= 2
    assert sum(d.improper for d in parm.dihedrals) == result["improper_dihedral_count"]
    assert set(a.type for a in parm.atoms) <= set(_tables(preset)["masses"])
    assert not (tmp_path / "finite" / "tleap.in").exists()


@pytest.mark.parametrize("row", [b"ga-ca 100 1.4", b"ca-ca 100 1.4"])
def test_foreign_types_are_rejected_even_in_bonded_rows(row):
    bundle = verify_v3_bundle()
    bundle["frcmod_bytes"] = bundle["frcmod_bytes"].replace(b"\nBOND\n", b"\nBOND\n"+row+b"\n")
    with pytest.raises(ValueError, match="dedicated GO"):
        load_v3_frcmod_parameters(verified_bundle=bundle, preset="gaff2_v3")


def test_patch_requires_averaged_improper_convention():
    bundle = verify_v3_bundle(preset="gaff2_v3.0.1")
    del bundle["provenance"]["conventions"]["improper_convention"]
    with pytest.raises(ValueError, match="improper convention"):
        load_v3_frcmod_parameters(verified_bundle=bundle, preset="gaff2_v3.0.1")


@pytest.mark.skipif(shutil.which("tleap") is None, reason="AmberTools tleap not installed")
def test_solvation_keeps_the_averaged_impropers(tmp_path):
    model = build_sheet({"lx_nm": 2.5, "ly_nm": 2.5, "pbc": [True, True, False], "vacuum": 40.0,
                         "groups": {"epoxide": 12, "OH": 6}, "seed": 5, "clar": False})
    dry = export_periodic_amber(model, tmp_path / "dry", preset="gaff2_v3.0.1")
    solvated = solvate_amber(dry["topology"], dry["coordinates"], tmp_path / "wet",
                             water="tip3p", periodic_cell=periodic_cell_xy(model))
    before = pmd.load_file(dry["topology"])
    after = pmd.load_file(str(solvated["files"]["prmtop"]))

    def impropers(parm):
        return sorted((d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx, d.type.phi_k)
                      for d in parm.dihedrals if d.improper)

    assert impropers(after) == impropers(before) and len(impropers(before)) > len(before.atoms)


@pytest.mark.parametrize("internal,theta,k", [(True, 114.6, 60.), (False, 59.1, 60.), (True, 60., 0.)])
def test_reject_wrong_epoxide_angle(monkeypatch, internal, theta, k):
    from go_builder import periodic_topology as writer

    preset = PATCHED[0]
    table = _tables(preset)
    for key in table["angles"]:
        i, j, m = key
        if j in COLOURS and "gp" in (i, m) and ((j in (i, m)) == internal):
            table["angles"][key] = (k, theta)
    monkeypatch.setattr(writer, "load_v3_frcmod_parameters", lambda **kwargs: table)
    with pytest.raises(ValueError, match="epoxide angle"):
        build_v3_parmed_structure(build_sheet(SHEET), preset=preset, allow_finite=True)


@pytest.mark.parametrize("duplicate", [True, False])
def test_epoxide_angles_must_occur_exactly_once(duplicate):
    from go_builder.periodic_topology import _verify_epoxide_angles

    parm, _, _ = build_v3_parmed_structure(build_sheet(SHEET), preset=PATCHED[0], allow_finite=True)
    term = next(a for a in parm.angles if a.atom2.type == "gp")
    if duplicate:
        parm.angles.append(term)
    else:
        parm.angles.remove(term)
    with pytest.raises(ValueError, match="epoxide angle"):
        _verify_epoxide_angles(parm)
