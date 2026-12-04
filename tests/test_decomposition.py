"""Decomposition views change residue boundaries only."""

import json
import subprocess
import sys
from pathlib import Path

import pytest
from parmed.amber import AmberParm

from go_builder.build import build_sheet
from go_builder.decomposition import residue_offsets, translate_mask, write_template, write_view
from go_builder.periodic_topology import build_v3_parmed_structure

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def sheet(tmp_path_factory):
    folder = tmp_path_factory.mktemp("decomp")
    model = build_sheet({"nx": 8, "ny": 8, "groups": {"OH": 4, "epoxide": 4, "COO": 2, "carbonyl": 2}, "seed": 3, "clar": False})
    parm, _, _ = build_v3_parmed_structure(model, preset="gaff2_v3", allow_finite=True)
    parm.save(str(folder / "sheet.prmtop"))
    return folder, parm.coordinates.copy()


def energy(path, xyz, **options):
    import openmm
    from openmm import app, unit

    system = AmberParm(str(path)).createSystem(nonbondedMethod=app.NoCutoff, **options)
    context = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(xyz * unit.angstrom)
    return context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)


def test_view_changes_energy_by_nothing(sheet):
    pytest.importorskip("openmm")
    from openmm import app

    folder, xyz = sheet
    write_view(folder / "sheet.prmtop", folder / "energy.prmtop")
    assert energy(folder / "energy.prmtop", xyz, implicitSolvent=app.OBC2) == pytest.approx(
        energy(folder / "sheet.prmtop", xyz, implicitSolvent=app.OBC2), abs=1e-8)


def test_view_splits_epoxide_carbons_from_oxygen(sheet):
    folder, _ = sheet
    result = write_view(folder / "sheet.prmtop", folder / "view.prmtop")
    old, new = AmberParm(str(folder / "sheet.prmtop")), AmberParm(str(folder / "view.prmtop"))
    assert result["residues"][1] > result["residues"][0] == len(old.residues)
    names = {r.name: [a.name for a in r.atoms] for r in new.residues}
    assert names["EPC"] == ["CY", "CZ"] and names["EPO"] == ["OE"]
    assert names["HYC"] == ["CL"] and names["HYO"] == ["OL", "HL"]
    assert names["COO"] == ["C4", "OJ", "OK"]
    for field in ("charge", "type", "solvent_radius", "screen", "name"):
        assert [getattr(a, field) for a in old.atoms] == [getattr(a, field) for a in new.atoms]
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
    with pytest.raises(ValueError, match="1-4 letters"):
        write_view(folder / "sheet.prmtop", folder / "bad.prmtop", template=folder / "bad.toml")


def test_numbered_rules_follow_the_complex_into_its_parts(sheet):
    folder, _ = sheet
    whole = AmberParm(str(folder / "sheet.prmtop"))
    epoxide = next(i for i, r in enumerate(whole.residues, 1) if r.name == "EPX")
    part = whole[f":{epoxide}-{len(whole.residues)}"]
    part.save(str(folder / "part.prmtop"))
    (folder / "numbered.toml").write_text(f'[[group]]\nlabel = "PICK"\nresidues = [{epoxide}]\n')
    topologies = [folder / "sheet.prmtop", folder / "part.prmtop"]
    offsets = residue_offsets(topologies, folder / "numbered.toml")
    assert offsets == [0, epoxide - 1]
    write_view(topologies[1], folder / "part_view.prmtop", template=folder / "numbered.toml", offset=offsets[1])
    assert [r.name for r in AmberParm(str(folder / "part_view.prmtop")).residues][0] == "PICK"


def test_solvent_residues_cannot_be_renamed(sheet):
    folder, _ = sheet
    from parmed import load_file

    structure = load_file(str(folder / "sheet.prmtop"))
    for residue in list(structure.residues)[-1:]:
        residue.name = "WAT"
    structure.remake_parm()
    structure.save(str(folder / "wet.prmtop"))
    (folder / "water.toml").write_text('[[group]]\nlabel = "OWW"\nresidue = "WAT"\n')
    with pytest.raises(ValueError, match="solvent or ion"):
        write_view(folder / "wet.prmtop", folder / "wet_view.prmtop", template=folder / "water.toml")


@pytest.mark.parametrize("rule", ['label = "WAT"\nresidues = [2]', 'label = "SOL"\nresidue = "EPX"', 'label = "NA"\nresidue = "EPX"'])
def test_solvent_names_cannot_be_given_to_solute_groups(sheet, rule):
    folder, _ = sheet
    path = folder / "steal.toml"
    path.write_text(f"[[group]]\n{rule}\n")
    with pytest.raises(ValueError, match="solvent or ion name"):
        write_view(folder / "sheet.prmtop", folder / "steal.prmtop", template=path)


def test_water_is_recognised_whatever_it_is_called():
    import parmed as pmd

    from go_builder.decomposition import _protected_residues

    structure = pmd.Structure()
    for name, z in (("O", 8), ("H1", 1), ("H2", 1)):
        structure.add_atom(pmd.Atom(name=name, atomic_number=z), "XYZ", 1)
    structure.add_atom(pmd.Atom(name="Q", atomic_number=11), "ION", 2)
    structure.bonds.extend([pmd.Bond(structure.atoms[0], structure.atoms[1]), pmd.Bond(structure.atoms[0], structure.atoms[2])])
    assert _protected_residues(structure) == {0, 1}


def test_identical_components_are_placed_from_the_masks(sheet):
    folder, _ = sheet
    from parmed import load_file

    part = load_file(str(folder / "sheet.prmtop"))
    double = part + part
    double.save(str(folder / "compl.prmtop"))
    part.save(str(folder / "rec.prmtop"))
    part.save(str(folder / "lig.prmtop"))
    n = len(part.residues)
    (folder / "pick.toml").write_text('[[group]]\nlabel = "PICK"\nresidues = [1]\n')
    topologies = [folder / "compl.prmtop", folder / "rec.prmtop", folder / "lig.prmtop"]
    with pytest.raises(ValueError, match="2 matching"):
        residue_offsets(topologies, folder / "pick.toml")
    masks = {"receptor": f":1-{n}", "ligand": f":{n + 1}-{2 * n}", "complex": f":1-{2 * n}", "ligands": [f":{n + 1}-{2 * n}"]}
    assert residue_offsets(topologies, folder / "pick.toml", masks) == [0, 0, n]


def test_built_in_labels_cannot_collide_with_an_untouched_residue(sheet):
    from parmed import load_file

    folder, _ = sheet
    structure = load_file(str(folder / "sheet.prmtop"))
    next(r for r in structure.residues if r.name == "GRT").name = "COO"
    structure.remake_parm()
    structure.save(str(folder / "clash.prmtop"))
    with pytest.raises(ValueError, match="already residue names"):
        write_view(folder / "clash.prmtop", folder / "clash_view.prmtop")
    assert not (folder / "clash_view.prmtop").exists()


def test_cli_keeps_an_empty_strip_mask(sheet, tmp_path):
    folder, _ = sheet
    count = len(AmberParm(str(folder / "sheet.prmtop")).residues)
    (tmp_path / "masks.json").write_text(json.dumps({"receptor": f":1-{count}", "ligand": None, "strip": None}))
    run = subprocess.run([sys.executable, str(ROOT / "go.py"), "decompose", "--topology", str(folder / "sheet.prmtop"),
                          "--masks", str(tmp_path / "masks.json"), "--output-dir", str(tmp_path / "view")],
                         capture_output=True, text=True)  # fmt: skip
    assert run.returncode == 0, run.stderr[-800:]
    written = json.loads((tmp_path / "view" / "masks_decomp.json").read_text())
    assert written["strip"] is None and written["receptor"].startswith(":1-")


@pytest.mark.parametrize(("rule", "message"), [
    ('label = "01"\nresidue = "EPX"\natoms = ["OE"]', "starting with a letter"),
    ('label = "HYD"\nresidue = "EPX"\natoms = ["OE"]\n[[group]]\nlabel = "HYX"\nresidue = "HYD"\natoms = ["CL"]', "already residue names"),
])  # fmt: skip
def test_labels_that_would_mislead_masks_are_refused(sheet, rule, message):
    folder, _ = sheet
    (folder / "bad_label.toml").write_text(f"[[group]]\n{rule}\n")
    with pytest.raises(ValueError, match=message):
        write_view(folder / "sheet.prmtop", folder / "bad_label.prmtop", template=folder / "bad_label.toml")


def test_no_built_in_label_is_a_solvent_or_ion_name():
    from go_builder import decomposition

    labels = {label for table in decomposition.GO_GROUPS.values() for label in table} | {"OPNC", "OPNO", "BB", "SC"}
    assert not labels & decomposition._SOLVENT_AND_IONS


def test_hydroxyl_hydrogen_left_in_the_graft_residue_still_joins_the_junction():
    import parmed as pmd

    from go_builder.decomposition import atom_groups

    structure = pmd.Structure()  # layout written before 0.3.0: the H of the opened epoxide sits in the graft residue
    for name, z, residue, number in (("CY", 6, "OPN", 1), ("OE", 8, "OPN", 1), ("N1", 7, "NUC", 2), ("H1", 1, "NUC", 2)):
        structure.add_atom(pmd.Atom(name=name, atomic_number=z), residue, number)
    atoms = structure.atoms
    structure.bonds.extend([pmd.Bond(atoms[0], atoms[1]), pmd.Bond(atoms[0], atoms[2]), pmd.Bond(atoms[1], atoms[3])])
    labels, _ = atom_groups(structure)
    assert labels == ["OPNC", "OPNO", "NUC", "OPNO"]
