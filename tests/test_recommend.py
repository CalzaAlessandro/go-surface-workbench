"""Recommended settings and sp2-network descriptors."""

import json

import pytest

from go_builder.build import build_sheet
from go_builder.cli import main
from go_builder.ff_v3 import DEFAULT_AMBER_PRESET
from go_builder.model import _sp2_connectivity, adjacency, compute_chemistry_summary
from go_builder.recommend import force_field_advice, recommended_settings

FINITE = {"nx": 6, "ny": 6, "seed": 17}
PERIODIC = {"nx": 8, "ny": 8, "seed": 3, "pbc": [True, True, False], "vacuum": 30}


def _summary(recipe):
    model = build_sheet(recipe)
    return model, compute_chemistry_summary(model)


def test_pristine_sheets_percolate_both_axes_without_a_boundary():
    for recipe in (FINITE, PERIODIC):
        _, chemistry = _summary(recipe)
        assert chemistry["sp2_domains"]["percolates"] == {"x": True, "y": True}
        assert chemistry["sp2_domains"]["sp2_sp3_boundary_bonds"] == 0


def test_periodic_percolation_means_wrapping_not_touching_edges():
    model = build_sheet(PERIODIC)
    by_id = {a["id"]: a for a in model["atoms"]}
    carbons = [a["id"] for a in model["atoms"] if a["element"] == "C"]
    width = model["cell"][0][0]
    # Oxidize a stripe in the middle of x: the rest stays joined through the boundary but cannot close on itself.
    stripe = {i for i in carbons if abs(by_id[i]["position"][0] - width / 2.0) < 2.0}
    spans, boundary = _sp2_connectivity(model, by_id, adjacency(model), set(carbons) - stripe, stripe)
    assert spans == {"x": False, "y": True}
    assert boundary > 0


def test_boundary_bonds_count_sp2_neighbours_of_an_oxidized_pair():
    _, chemistry = _summary({**PERIODIC, "groups": {"epoxide": 1}})
    assert chemistry["sp2_domains"]["sp2_sp3_boundary_bonds"] == 4


@pytest.mark.parametrize("groups,preset,parent", [
    ({"OH": 2}, DEFAULT_AMBER_PRESET, "gaff2_v3"),
    ({"phenol": 1}, "gaff2_v3.1.1", "gaff2_v3.1"),
    ({"lactol": 1}, "gaff2_v3.2.1", "gaff2_v3.2"),
])
def test_advice_names_a_corrected_preset(groups, preset, parent):
    model = build_sheet({**FINITE, "groups": groups})
    line = force_field_advice(model, {})[0]
    assert line.startswith(f"Preset         : {preset} (")
    model["metadata"]["requires_parameterization"] = True
    assert force_field_advice(model, {})[0].startswith(f"Preset         : {parent} (grafted sheet: {preset} ")


def test_superseded_presets_say_so_on_the_command_line_and_in_the_metadata(tmp_path, capsys):
    source = tmp_path / "sheet.json"
    source.write_text(json.dumps(build_sheet({**PERIODIC, "groups": {"OH": 2}})))
    for preset, said in (("v3", True), ("gaff2_v3.0.1", False)):
        for stage, option in (("gromacs", "--output-prefix"), ("lammps", "--output-prefix"), ("openmm", "--output")):
            out = tmp_path / f"{preset}_{stage}" / "go.xml"
            assert main(stage, ["--model", str(source), "--preset", preset, option, str(out)]) == 0
            assert ("depends on atom order; use gaff2_v3.0.1" in capsys.readouterr().out) is said
            assert ("preset_notice" in (out.parent / "go.manifest.json").read_text()) is said


def test_advice_follows_periodicity_oxidation_and_edge_motifs():
    model, chemistry = _summary({**PERIODIC, "groups": {"OH": 4, "epoxide": 3}})
    text = "\n".join(recommended_settings(model, chemistry))
    assert "semiisotropic" in text and "covalently periodic sheet" in text and "--pmemd-periodic strip" in text and "30 A per side" in text
    assert "setExceptionsUsePeriodicBoundaryConditions" in text
    model, chemistry = _summary({"name": "ribbon", "nx": 6, "ny": 4, "pbc": [True, False, False], "groups": {"OH": 2}})
    text = "\n".join(recommended_settings(model, chemistry))
    assert "covalently periodic ribbon" in text and "--pmemd-periodic strip" in text and "0 4.5e-5 (only z responds)" in text
    assert "setExceptionsUsePeriodicBoundaryConditions" in text
    model, chemistry = _summary({**FINITE, "groups": {"OH": 28, "epoxide": 12}})
    assert chemistry["o_over_c"] >= 0.25
    text = "\n".join(recommended_settings(model, chemistry))
    assert "isotropic (Amber ntp=1" in text and "semiisotropic" not in text
    assert "charge errors against QM grow with oxidation" in text
