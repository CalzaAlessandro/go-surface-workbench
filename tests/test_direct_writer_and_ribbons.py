"""Finite sheets in a box, files of the direct writer, ribbon cells, and command-line faults found before 0.3.2."""

import numpy as np
import parmed as pmd
import pytest

from go_builder.build import build_sheet
from go_builder.cli import main
from go_builder.docking import _validate_pose_heavy_atom_count
from go_builder.model import check_geometry_integrity, save_model
from go_builder.periodic_topology import (
    build_v3_parmed_structure,
    export_periodic_openmm,
    validate_periodic_model,
)
from go_builder.topology import import_amber, prepare_amber

RECIPE = {"nx": 5, "ny": 5, "seed": 41, "groups": {"OH": 2, "epoxide": 1, "COOH": 1}}
RIBBON = {"nx": 8, "ny": 8, "seed": 0, "groups": {"epoxide": 10, "OH": 6}}


@pytest.fixture(scope="module")
def dry(tmp_path_factory):
    return prepare_amber(build_sheet(RECIPE), tmp_path_factory.mktemp("dry") / "a", run=True)


def test_direct_writer_also_gives_a_pdb(dry):
    parm = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    pdb = pmd.load_file(dry["topology"].replace(".prmtop", ".pdb"))
    assert [a.name for a in pdb.atoms] == [a.name for a in parm.atoms]
    np.testing.assert_allclose(pdb.coordinates, parm.coordinates, atol=6e-4)


def test_a_finite_sheet_imported_with_a_box_stays_finite(tmp_path, dry):
    parm = pmd.load_file(dry["topology"], xyz=dry["coordinates"])
    parm.box = [60.0, 60.0, 60.0, 90.0, 90.0, 90.0]
    for name in ("boxed.prmtop", "boxed.inpcrd"):
        parm.save(str(tmp_path / name))
    model = import_amber(tmp_path / "boxed.prmtop", tmp_path / "boxed.inpcrd")
    assert any(model["pbc"])
    done = prepare_amber(model, tmp_path / "out", run=True)
    assert done["ifbox"] == 0
    np.testing.assert_allclose(pmd.load_file(done["topology"], xyz=done["coordinates"]).coordinates, parm.coordinates, atol=1e-6)


def test_a_finite_model_needs_neither_pbc_nor_cell(tmp_path):
    model = build_sheet(RECIPE)
    del model["pbc"], model["cell"]
    assert prepare_amber(model, tmp_path / "out", run=True)["ifbox"] == 0


@pytest.mark.parametrize("preset,tier", [("gaff2_v3", "historical"), ("gaff2_v3.0.1", "recommended")])
def test_provenance_calls_the_default_preset_recommended(tmp_path, preset, tier):
    prepare_amber(build_sheet(RECIPE), tmp_path / "out", preset=preset)
    assert f'"tier": "{tier}"' in (tmp_path / "out" / "PROVENANCE.json").read_text()


@pytest.mark.parametrize("axis", [0, 1])
def test_a_ribbon_does_not_touch_its_image_across_the_free_side(axis):
    model = build_sheet({**RIBBON, "pbc": [axis == 0, axis == 1, False]})
    free = 1 - axis
    width = np.ptp([a["position"][free] for a in model["atoms"]])
    assert model["cell"][free][free] == pytest.approx(width + 40.0)
    assert check_geometry_integrity(model)["passed"]
    validate_periodic_model(model)
    model["cell"][free][free] = width + 1.0
    with pytest.raises(ValueError, match="between the ribbon and its image"):
        validate_periodic_model(model)
    model["cell"][free][free] = width - 2.0
    assert not check_geometry_integrity(model)["passed"]


def test_ribbon_energy_is_finite(tmp_path):
    mm = pytest.importorskip("openmm")
    model = build_sheet({**RIBBON, "pbc": [True, False, False]})
    export_periodic_openmm(model, tmp_path / "r.xml")
    system = mm.XmlSerializer.deserialize((tmp_path / "r.xml").read_text())
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    parm, _, _ = build_v3_parmed_structure(model)
    context.setPositions(parm.coordinates * 0.1)
    energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(mm.unit.kilocalorie_per_mole)
    assert abs(energy) < 1e4  # 3.7e24 when the edges overlapped


def test_vina_output_with_several_poses_is_accepted(tmp_path):
    line = "ATOM  {:5d}  C{:<2d} LIG A   1    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00     0.000 C \n"
    pose = "".join(line.format(i, i, float(i), 0.0, 0.0) for i in (1, 2, 3))
    path = tmp_path / "out.pdbqt"
    path.write_text("".join(f"MODEL {k}\n{pose}ENDMDL\n" for k in (1, 2)))
    _validate_pose_heavy_atom_count(path, "vina", 3)
    with pytest.raises(ValueError, match="heavy-atom count"):
        _validate_pose_heavy_atom_count(path, "vina", 6)


def test_qm_command_reports_success(tmp_path, capsys):
    model = build_sheet({"nx": 3, "ny": 3, "seed": 1, "clar": True, "groups": {"OH": 2}})
    save_model(model, tmp_path / "m.json")
    assert main("qm", ["--model", str(tmp_path / "m.json"), "--output-dir", str(tmp_path / "qm")]) == 0
    assert (tmp_path / "qm" / "reference.gjf").is_file()
