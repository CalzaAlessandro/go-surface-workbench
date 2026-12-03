"""Resumable pipelines, grafting as its own stage, junction switch, polymer and sources."""

import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from go_builder.build import build_sheet
from go_builder.model import assert_export_ready
from go_builder.reagents import GRAFT_REFERENCES, reagent_fragment

ROOT = Path(__file__).resolve().parents[1]


def go(*args, ok=True):
    run = subprocess.run(
        [sys.executable, str(ROOT / "go.py"), *map(str, args)], capture_output=True, text=True
    )
    assert (run.returncode == 0) is ok, run.stdout + run.stderr
    return run.stdout + run.stderr


def charge(path):
    return sum(a.get("formal_charge", 0) for a in json.loads(path.read_text())["atoms"])


def test_functionalize_stage_grafts_an_existing_sheet_like_build_does(tmp_path):
    go("build", "--size", 3, 3, "--groups", "epoxide=10,OH=4", "--seed", 3, "--out", tmp_path / "s.json")
    go("functionalize", "--model", tmp_path / "s.json", "--graft", "aa:LYS:2", "--output", tmp_path / "a.json")
    go("build", "--size", 3, 3, "--groups", "epoxide=10,OH=4", "--seed", 3, "--graft", "aa:LYS:2",
       "--out", tmp_path / "b.json")  # fmt: skip
    a, b = (json.loads((tmp_path / n).read_text()) for n in ("a.json", "b.json"))
    assert a["atoms"] == b["atoms"] and a["bonds"] == b["bonds"]
    go("functionalize", "--model", tmp_path / "s.json", "--graft", "aa:LYS:2", "--junction", "protonated",
       "--output", tmp_path / "n.json")  # fmt: skip
    assert charge(tmp_path / "n.json") == charge(tmp_path / "a.json") + 2
    text = go("functionalize", "--model", tmp_path / "s.json", "--ph", 7, "--output", tmp_path / "x.json", ok=False)
    assert "needs --recipe" in text


def test_pipeline_runs_skips_resumes_and_never_overwrites(tmp_path):
    pipeline = tmp_path / "p.toml"
    template = '''
directory = "run"
[[stage]]
name = "sheet"
command = "build"
args = ["--size", "3", "3", "--groups", "epoxide=10,OH=4", "--seed", "3", "--out", "{{out}}/s.json"]
[[stage]]
name = "graft"
command = "functionalize"
args = ["--model", "{{sheet}}/s.json", "--graft", "{graft}", "--output", "{{out}}/g.json"]
'''
    pipeline.write_text(template.format(graft="aa:NOPE:1"))
    failed = json.loads(go("run", pipeline, "--json", ok=False))
    assert [s["status"] for s in failed["stages"]] == ["ran", "failed"]
    assert "--from graft" in failed["stages"][1]["resume"]
    pipeline.write_text(template.format(graft="aa:GLY:2"))
    fixed = json.loads(go("run", pipeline, "--json"))
    assert [s["status"] for s in fixed["stages"]] == ["up to date", "ran"]
    assert fixed["stages"][1]["directory"].endswith("attempt_002")
    again = json.loads(go("run", pipeline, "--json"))
    assert [s["status"] for s in again["stages"]] == ["up to date", "up to date"]
    forced = json.loads(go("run", pipeline, "--from", "graft", "--json"))
    assert forced["stages"][1]["directory"].endswith("attempt_003")
    # A hand-edited upstream result makes the dependent stage run again.
    sheet = Path(forced["stages"][0]["directory"]) / "s.json"
    sheet.write_text(sheet.read_text() + "\n")
    edited = json.loads(go("run", pipeline, "--json"))
    assert [s["status"] for s in edited["stages"]] == ["up to date", "ran"]


@pytest.mark.parametrize("bad", [
    'directory = "r"\n[[stage]]\nname = "a"\ncommand = "nope"\n',
    'directory = "r"\n[[stage]]\nname = "a"\ncommand = "check"\nargs = ["{later}/x"]\n',
])  # fmt: skip
def test_pipeline_rejects_unknown_commands_and_forward_references(tmp_path, bad):
    path = tmp_path / "bad.toml"
    path.write_text(bad)
    assert "ERROR" in go("run", path, ok=False)


def test_crosslinked_cyclodextrin_polymer_composition_graft_and_titration():
    fragment = reagent_fragment("POLY-BCD2")
    meta = fragment["metadata"]["polymer"]
    assert meta["units"] == 2 and 0.65 < meta["cyclodextrin_weight_fraction"] < 0.75
    assert Counter(a["element"] for a in fragment["atoms"])["N"] == 2
    recipe = {"lx_nm": 7.0, "ly_nm": 7.0, "pbc": [True, True, False], "vacuum": 100, "seed": 2,
              "groups": {"epoxide": 12}}  # fmt: skip
    sheet = build_sheet(recipe)
    charges = {}
    for ph in (7.0, 12.0):
        out = build_sheet({**recipe, "ph": ph, "functionalize": [{"fragment": fragment}]})
        assert assert_export_ready(out)["clash_count"] == 0
        charges[ph] = sum(a.get("formal_charge", 0) for a in out["atoms"]) - sum(
            a.get("formal_charge", 0) for a in sheet["atoms"]
        )
    # pH 7: pendant ammonium only (junction neutral); pH 12: neutral.
    assert charges == {7.0: 1, 12.0: 0}


def test_polymer_size_limits():
    with pytest.raises(ValueError, match="between 2 and 20"):
        reagent_fragment("POLY-BCD21")
    for name in ("PEI3", "PEI601"):
        with pytest.raises(ValueError, match="between 4 and 600"):
            reagent_fragment(name)


def test_branched_pei_composition_and_titration():
    fragment = reagent_fragment("PEI24")
    meta = fragment["metadata"]["polymer"]
    amines = meta["amines"]
    assert (amines["primary"], amines["secondary"], amines["tertiary"]) == (7, 12, 5)
    elements = Counter(a["element"] for a in fragment["atoms"])
    assert elements["N"] == 24 and elements["C"] == 46
    recipe = {"lx_nm": 6.0, "ly_nm": 6.0, "pbc": [True, True, False], "vacuum": 80, "seed": 2,
              "groups": {"epoxide": 12}}  # fmt: skip
    sheet = build_sheet(recipe)
    charges = {}
    for ph in (3.0, 7.0, 12.0):
        out = build_sheet({**recipe, "ph": ph, "functionalize": [{"fragment": fragment}]})
        assert assert_export_ready(out)["clash_count"] == 0
        valence = Counter(i for b in out["bonds"] for i in (b["a"], b["b"]))
        assert all(
            valence[a["id"]] == 3 + a.get("formal_charge", 0)
            for a in out["atoms"] if a["element"] == "N"
        )  # fmt: skip
        charges[ph] = sum(a.get("formal_charge", 0) for a in out["atoms"]) - sum(
            a.get("formal_charge", 0) for a in sheet["atoms"]
        )
    # 23 pendant amines on the experimental curve (0.71 at pH 3, 0.26 at pH 7, 0 at 12).
    assert charges == {3.0: 16, 7.0: 6, 12.0: 0}


def test_a_polymer_that_does_not_fit_is_refused_after_a_bounded_search(monkeypatch):
    from go_builder import functionalize
    from go_builder.functionalize import PlacementError

    monkeypatch.setattr(functionalize, "LARGE_FRAGMENT_ATOMS", 100)
    monkeypatch.setattr(functionalize, "LARGE_TRIALS_PER_SITE", 5)
    monkeypatch.setattr(functionalize, "LARGE_FAILED_TRIALS", 15)
    recipe = {"lx_nm": 1.5, "ly_nm": 1.5, "pbc": [True, True, False], "vacuum": 60, "seed": 2,
              "groups": {"epoxide": 6}}  # fmt: skip
    with pytest.raises(PlacementError) as failure:
        build_sheet({**recipe, "functionalize": [{"fragment": reagent_fragment("PEI60")}]})
    assert 0 < failure.value.attempts < 60
    assert any("Search budget exhausted" in text for text in failure.value.suggestions)


def test_polymers_stay_on_their_side_of_the_sheet():
    from go_builder import polymers

    for name in ("PEI120", "POLY-BCD4"):
        fragment = reagent_fragment(name)
        place = {a["id"]: np.array(a["position"]) for a in fragment["atoms"]}
        donor = place[fragment["attachment_atom"]]
        normal = place[fragment["transfer_hydrogen"]] - donor
        normal /= np.linalg.norm(normal)
        relative = np.array(list(place.values())) - donor
        height = relative @ normal
        lateral = np.linalg.norm(relative - np.outer(height, normal), axis=1)
        far = lateral > polymers._WALL_RAMP[1]
        # The sheet carbon sits 1.47 A above the donor; the rest stays well below it.
        assert far.any() and height[far].max() < -1.2


def test_pei_protons_go_to_primary_then_secondary_amines():
    fragment = reagent_fragment("PEI64")
    meta = fragment["metadata"]["polymer"]
    heavy = Counter()
    element = {a["id"]: a["element"] for a in fragment["atoms"]}
    for bond in fragment["bonds"]:
        for here, there in ((bond["a"], bond["b"]), (bond["b"], bond["a"])):
            heavy[here] += element[there] == "C"
    classes = [heavy[i] for i in meta["protonation_order"]]
    primaries = meta["amines"]["primary"] - 1  # one reacts with the sheet
    assert classes[:primaries] == [1] * primaries
    half = classes[primaries : primaries + meta["amines"]["secondary"] // 2]
    assert set(half) == {2}


def test_the_reagent_listing_gives_polymer_sizes():
    text = go("build", "--list-reagents")
    assert "Polymer sizes" in text and "580" in text and "18 nm" in " ".join(text.split())


def test_pei_titration_curve_matches_the_digitised_points():
    from go_builder.protonation import pei_protonated_fraction as alpha

    assert alpha(7.01) == pytest.approx(0.258) and alpha(4.83) == pytest.approx(0.513)
    assert alpha(0.0) == 0.93 and alpha(14.0) == 0.0
    values = [alpha(ph / 10) for ph in range(0, 141)]
    assert all(a >= b - 1e-12 for a, b in zip(values, values[1:]))


def test_literature_tags_name_existing_grafts():
    from go_builder.cli import _parse_graft_spec

    for name in GRAFT_REFERENCES:
        spec = name.replace("lib:POLY-BCD", "lib:POLY-BCD2").replace("lib:PEI", "lib:PEI8")
        assert _parse_graft_spec(spec)["reaction"] == "graft"
    assert "10.1039/D5NR00502G" in go("build", "--list-reagents")


def test_junction_switch_leaves_sulfur_donors_alone():
    recipe = {"lx_nm": 3.0, "ly_nm": 3.0, "pbc": [True, True, False], "groups": {"epoxide": 12}, "seed": 4}
    step = {"mix": [{"reagent": "CYSTEAMINE-S"}, {"reagent": "BA"}], "count": 2, "junction": "protonated"}
    out = build_sheet({**recipe, "functionalize": [step]})
    history = out["metadata"]["functionalization_history"][-1]
    assert [m["junction_protonated"] for m in history["mixture"]] == [0, 1]
