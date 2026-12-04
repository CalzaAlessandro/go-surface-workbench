"""Decomposition views change residue boundaries only."""

import numpy as np
import pytest
from parmed.amber import AmberParm

from go_builder.build import build_sheet
from go_builder.decomposition import translate_mask, write_template, write_view
from go_builder.periodic_topology import build_v3_parmed_structure

openmm = pytest.importorskip("openmm")


@pytest.fixture(scope="module")
def sheet(tmp_path_factory):
    folder = tmp_path_factory.mktemp("decomp")
    model = build_sheet({"nx": 8, "ny": 8, "groups": {"OH": 4, "epoxide": 4, "COO": 2, "carbonyl": 2}, "seed": 3, "clar": False})
    parm, _, _ = build_v3_parmed_structure(model, preset="gaff2_v3", allow_finite=True)
    parm.save(str(folder / "sheet.prmtop"))
    return folder, parm.coordinates.copy()


def energy(path, xyz, **options):
    from openmm import app, unit

    system = AmberParm(str(path)).createSystem(nonbondedMethod=app.NoCutoff, **options)
    context = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(xyz * unit.angstrom)
    return context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)


def test_view_splits_epoxide_carbons_from_oxygen_without_changing_energy(sheet):
    from openmm import app

    folder, xyz = sheet
    result = write_view(folder / "sheet.prmtop", folder / "view.prmtop")
    old, new = AmberParm(str(folder / "sheet.prmtop")), AmberParm(str(folder / "view.prmtop"))
    assert result["residues"][1] > result["residues"][0] == len(old.residues)
    names = {r.name: [a.name for a in r.atoms] for r in new.residues}
    assert names["EPC"] == ["CY", "CZ"] and names["EPO"] == ["OE"]
    assert names["HYC"] == ["CL"] and names["HYO"] == ["OL", "HL"]
    assert names["COO"] == ["C4", "OJ", "OK"]
    for field in ("charge", "type", "solvent_radius", "screen", "name"):
        assert [getattr(a, field) for a in old.atoms] == [getattr(a, field) for a in new.atoms]
    assert energy(folder / "view.prmtop", xyz, implicitSolvent=app.OBC2) == pytest.approx(
        energy(folder / "sheet.prmtop", xyz, implicitSolvent=app.OBC2), abs=1e-8)
    ranges = result["ranges"]
    assert translate_mask(f":1-{len(old.residues)}", ranges) == f":1-{len(new.residues)}"


def test_template_overrides_the_built_in_groups(sheet):
    folder, _ = sheet
    text = write_template(folder / "sheet.prmtop", folder / "template.toml")
    assert "EPX" in (folder / "template.toml").read_text() and text
    (folder / "mine.toml").write_text('[[group]]\nlabel = "EPOX"\nresidue = "EPX"\n')
    result = write_view(folder / "sheet.prmtop", folder / "mine.prmtop", template=folder / "mine.toml")
    names = [r.name for r in AmberParm(str(folder / "mine.prmtop")).residues]
    assert "EPOX" in names and "EPC" not in names and not result["unused_rules"]


def test_bad_template_is_rejected(sheet):
    folder, _ = sheet
    (folder / "bad.toml").write_text('[[group]]\nlabel = "TOOLONG"\nresidue = "EPX"\n')
    with pytest.raises(ValueError, match="1-4 characters"):
        write_view(folder / "sheet.prmtop", folder / "bad.prmtop", template=folder / "bad.toml")
