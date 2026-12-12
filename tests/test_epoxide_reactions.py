"""Hydrolysis to standard trans-diols, loading semantics and build-time reaction steps."""

import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from go_builder.build import build_sheet
from go_builder.cli import _parse_open_epoxides
from go_builder.errors import PlacementError
from go_builder.ff_v3 import assign_gaff2_v3
from go_builder.functionalize import open_epoxides
from go_builder.model import assert_export_ready, validate_model
from go_builder.topology import prepare_amber

ROOT = Path(__file__).resolve().parents[1]
SHEET = {"nx": 6, "ny": 6, "groups": {"epoxide": 4}, "seed": 1}


def water_free_fragment():
    return {
        "atoms": [
            {"id": 1, "element": "N", "position": [0, 0, 0], "formal_charge": 0},
            {"id": 2, "element": "H", "position": [0, 0, 1.01], "formal_charge": 0},
            {"id": 3, "element": "H", "position": [0.95, 0, -0.34], "formal_charge": 0},
            {"id": 4, "element": "H", "position": [-0.47, 0.82, -0.34], "formal_charge": 0},
        ],
        "bonds": [{"a": 1, "b": h, "order": 1, "image": [0, 0, 0]} for h in (2, 3, 4)],
        "attachment_atom": 1,
        "transfer_hydrogen": 2,
    }


def counts(model):
    return Counter(a["element"] for a in model["atoms"])


def test_hydrolysis_gives_trans_diols_and_conserves_water_atoms():
    sheet = build_sheet(SHEET)
    before = json.dumps(sheet, sort_keys=True)
    out = open_epoxides(sheet, {"reaction": "hydrolysis", "fraction": 0.5, "seed": 3})
    assert json.dumps(sheet, sort_keys=True) == before
    assert counts(out) == counts(sheet) + Counter(O=2, H=4)
    assert Counter(g["type"] for g in out["metadata"]["groups"]) == Counter(epoxide=2, OH=4)
    assert len({g["id"] for g in out["metadata"]["groups"]}) == 6
    atoms = {a["id"]: a for a in out["atoms"]}
    bonds = {frozenset((b["a"], b["b"])) for b in out["bonds"]}
    events = [e for e in out["metadata"]["events"] if e["operation"] == "hydrolyse_epoxide"]
    assert len(events) == 2
    for event in events:
        c1, c2 = event["retained_carbon_id"], event["attacked_carbon_id"]
        o1, o2 = event["oxygen_id"], event["water_oxygen_id"]
        assert frozenset((c1, o1)) in bonds and frozenset((c2, o2)) in bonds
        assert frozenset((c2, o1)) not in bonds
        up1 = atoms[o1]["position"][2] - atoms[c1]["position"][2]
        up2 = atoms[o2]["position"][2] - atoms[c2]["position"][2]
        assert up1 * up2 < 0
        assert np.isclose(abs(up1), 1.43) and np.isclose(abs(up2), 1.43)
    assert validate_model(out)["valid"]
    assert assert_export_ready(out)["clash_count"] == 0
    assert not out["metadata"].get("requires_parameterization")


def test_hydrolysis_groups_match_builder_hydroxyls_and_type_with_gaff2_v3():
    reference = build_sheet({"nx": 6, "ny": 6, "groups": {"OH": 1}, "seed": 1})
    native = {a["name"]: a for a in reference["atoms"] if a["resname"] == "HYD"}
    out = open_epoxides(build_sheet(SHEET), {"reaction": "hydrolysis", "count": 2})
    atoms = {a["id"]: a for a in out["atoms"]}
    for group in (g for g in out["metadata"]["groups"] if g["type"] == "OH"):
        assert set(group) == set(reference["metadata"]["groups"][0])
        members = [atoms[i] for i in group["atom_ids"]]
        assert [a["name"] for a in members] == ["CL", "OL", "HL"]
        assert len({(a["resid"], a["resname"]) for a in members}) == 1
        for atom in members:
            assert set(atom["metadata"]) == set(native[atom["name"]]["metadata"])
    assigned = assign_gaff2_v3(out)
    typed = {a["id"]: a for a in assigned["atoms"]}
    types = {(typed[i]["name"], typed[i]["atom_type"]) for g in assigned["metadata"]["groups"]
             if g["type"] == "OH" for i in g["atom_ids"]}
    assert types == {("CL", "g6"), ("OL", "gm"), ("HL", "gw")}
    assert sum(a["charge"] for a in assigned["atoms"]) == pytest.approx(0.0, abs=1e-6)


def test_hydrolysed_sheet_prepares_amber_inputs(tmp_path):
    out = open_epoxides(build_sheet(SHEET), {"reaction": "hydrolysis", "fraction": 1.0})
    result = prepare_amber(out, tmp_path / "amber", run=False)
    assert result["status"] == "inputs_prepared"


def test_periodic_hydrolysis_passes_the_export_gate():
    sheet = build_sheet(
        {"nx": 8, "ny": 8, "pbc": [True, True, False], "groups": {"epoxide": 10, "OH": 10}, "seed": 2}
    )
    out = open_epoxides(sheet, {"reaction": "hydrolysis", "fraction": 1.0, "seed": 7})
    assert Counter(g["type"] for g in out["metadata"]["groups"]) == Counter(OH=30)
    assert assert_export_ready(out)["clash_count"] == 0
    assert sum(a["charge"] for a in assign_gaff2_v3(out)["atoms"]) == pytest.approx(0.0, abs=1e-6)


def test_hydrolysis_selection_is_reproducible_and_validated():
    sheet = build_sheet(SHEET)
    recipe = {"reaction": "hydrolysis", "count": 2, "seed": 11}
    first = open_epoxides(sheet, recipe)
    assert first == open_epoxides(sheet, recipe)
    ids = first["metadata"]["functionalization_history"][-1]["selected_epoxide_ids"]
    explicit = open_epoxides(sheet, {"reaction": "hydrolysis", "id": ids})
    assert explicit["metadata"]["functionalization_history"][-1]["mode"] == "explicit_sites"
    for bad in (
        {"count": 1, "fraction": 0.5},
        {"id": ids, "fraction": 0.5},
        {"fraction": 0},
        {"fraction": 1.5},
        {"fraction": True},
        {"id": [99]},
        {"fragment": water_free_fragment()},
    ):
        with pytest.raises(ValueError):
            open_epoxides(sheet, {"reaction": "hydrolysis", **bad})
    with pytest.raises(ValueError, match="reaction"):
        open_epoxides(sheet, {"reaction": "water"})
    with pytest.raises(PlacementError, match="rounds to zero"):
        open_epoxides(sheet, {"reaction": "hydrolysis", "fraction": 0.1})
    with pytest.raises(PlacementError, match="exceeds"):
        open_epoxides(sheet, {"reaction": "hydrolysis", "count": 5})


def test_build_runs_steps_in_order_and_flags_only_grafted_junctions():
    recipe = {
        **SHEET,
        "functionalize": [
            {"reaction": "graft", "fragment": water_free_fragment(), "count": 1},
            {"reaction": "hydrolysis", "fraction": 1.0},
        ],
    }
    out = build_sheet(recipe)
    assert out == build_sheet(recipe)
    assert Counter(g["type"] for g in out["metadata"]["groups"]) == Counter(
        opened_epoxide=1, OH=6
    )
    assert out["metadata"]["requires_parameterization"] is True
    assert out["metadata"]["recipe"]["functionalize"] == recipe["functionalize"]
    event = next(e for e in out["metadata"]["events"] if e["operation"] == "open_epoxide")
    atoms = {a["id"]: a for a in out["atoms"]}
    donor = atoms[event["attachment_id"]]["position"][2]
    oxygen = atoms[event["oxygen_id"]]["position"][2]
    assert (donor - atoms[event["attacked_carbon_id"]]["position"][2]) * (
        oxygen - atoms[event["retained_carbon_id"]]["position"][2]
    ) < 0
    assert assert_export_ready(out)["clash_count"] == 0
    with pytest.raises(ValueError, match=rf"sheet C{event['attacked_carbon_id']}-N"):
        assign_gaff2_v3(out)
    with pytest.raises(ValueError, match="ordered list"):
        build_sheet({**SHEET, "functionalize": {"reaction": "hydrolysis"}})


def test_open_epoxides_flag_values():
    assert _parse_open_epoxides("3") == {"reaction": "hydrolysis", "count": 3}
    assert _parse_open_epoxides("0.25") == {"reaction": "hydrolysis", "fraction": 0.25}
    assert _parse_open_epoxides("20%") == {"reaction": "hydrolysis", "fraction": 0.2}
    assert _parse_open_epoxides("1.0") == {"reaction": "hydrolysis", "fraction": 1.0}
    for bad in ("abc", "-1", ""):
        with pytest.raises(ValueError):
            _parse_open_epoxides(bad)


def test_build_cli_flags_round_trip_through_a_saved_config(tmp_path):
    graft = tmp_path / "graft.json"
    graft.write_text(json.dumps({"count": 1, "seed": 99, "fragment": water_free_fragment()}))

    def build(*args):
        return subprocess.run(
            [sys.executable, str(ROOT / "01_build_GO.py"), *map(str, args)],
            capture_output=True,
            text=True,
        )

    config = tmp_path / "resolved.toml"
    first = build(
        "--size", 3, 3, "--oc", 0.25, "--seed", 4, "--graft", graft, "--open-epoxides", 2,
        "--out", tmp_path / "a.json", "--write-config", config, "--log", tmp_path / "a.log",
    )  # fmt: skip
    assert first.returncode == 0, first.stdout + first.stderr
    log = (tmp_path / "a.log").read_text()
    assert "Epoxide Reactions" in log and "need dedicated types/charges/frcmod" in log
    again = build("--config", config, "--out", tmp_path / "b.json")
    assert again.returncode == 0, again.stdout + again.stderr
    a, b = (json.loads((tmp_path / n).read_text()) for n in ("a.json", "b.json"))
    assert a["atoms"] == b["atoms"] and a["bonds"] == b["bonds"]
    clash = build("--config", config, "--open-epoxides", 1, "--out", tmp_path / "c.json")
    assert clash.returncode != 0 and "already sets functionalize" in clash.stdout + clash.stderr
    assert not (tmp_path / "c.json").exists()

    file_step = tmp_path / "steps.toml"
    file_step.write_text(
        'lx_nm = 3.0\nly_nm = 3.0\nseed = 4\n[composition]\no_over_c = 0.25\n'
        '[[functionalize]]\nrecipe = "graft.json"\n'
    )
    relative = build("--config", file_step, "--out", tmp_path / "d.json")
    assert relative.returncode == 0, relative.stdout + relative.stderr
    step = json.loads((tmp_path / "d.json").read_text())["metadata"]["recipe"]["functionalize"][0]
    assert "fragment" in step and "recipe" not in step and "seed" not in step


def test_joint_hydrolysis_checks_only_product_oxygens_and_unchanged_rings():
    sheet = build_sheet(
        {"nx": 8, "ny": 8, "pbc": [True, True, False], "groups": {"epoxide": 10, "OH": 10}, "seed": 2}
    )
    # The bridge at 7 obstructs one face of 9. On the other face an existing
    # hydroxyl blocks attack. Opening both together removes the obstruction.
    with pytest.raises(PlacementError, match="anti hydrolysis"):
        open_epoxides(sheet, {"reaction": "hydrolysis", "id": [9], "seed": 7})
    for sites in ([7, 9], [9, 7]):
        out = open_epoxides(sheet, {"reaction": "hydrolysis", "id": sites, "seed": 7})
        assert out["metadata"]["functionalization_history"][-1]["selected_epoxide_ids"] == sites
        assert Counter(g["type"] for g in out["metadata"]["groups"]) == Counter(OH=14, epoxide=8)
        assert assert_export_ready(out)["clash_count"] == 0


def test_periodic_hydrolysis_preserves_the_screened_pi_graph():
    """Opening an epoxide replaces two sp3 sites with two sp3 sites."""
    from go_builder.electronic import analyze_aromatic_electronic_structure

    sheet = build_sheet(
        {"nx": 8, "ny": 8, "pbc": [True, True, False], "groups": {"epoxide": 10, "OH": 10},
         "seed": 2, "clar": True}
    )
    out = open_epoxides(sheet, {"reaction": "hydrolysis", "fraction": 1.0, "seed": 7})

    def pi_graph(model):
        carbons = {a["id"] for a in model["atoms"] if a["element"] == "C"}
        degree = Counter(i for b in model["bonds"] for i in (b["a"], b["b"]))
        sites = {i for i in carbons if degree[i] == 3}
        edges = {frozenset((b["a"], b["b"])) for b in model["bonds"] if b["a"] in sites and b["b"] in sites}
        assert analyze_aromatic_electronic_structure(model, compute_huckel=False)["kekule_perfect"]
        return sites, edges

    assert pi_graph(out) == pi_graph(sheet)
    assert Counter(g["type"] for g in out["metadata"]["groups"]) == Counter(OH=30)
    assert assert_export_ready(out)["clash_count"] == 0
