"""Construction and command-line regressions found by the 22 December review."""

import copy
import json
import os
import subprocess
import sys
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from go_builder.build import build_sheet
from go_builder.errors import BuildWarning, PlacementError
from go_builder.model import check_geometry_integrity
from go_builder.presets import TEMPLATE_PRESET_NAMES, load_preset

ROOT = Path(__file__).resolve().parents[1]
PERIODIC = [True, True, False]
WITH_ACIDS = ["OH", "epoxide", "carboxyl"]


def quiet(recipe):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BuildWarning)
        return build_sheet(recipe)


def notes(model):
    return " ".join(model["metadata"].get("warnings", []))


def go(*args, ok=True, cwd=None):
    run = subprocess.run(
        [sys.executable, str(ROOT / "go.py"), *map(str, args)], capture_output=True, text=True, cwd=cwd
    )
    assert (run.returncode == 0) is ok, run.stdout + run.stderr
    return run.stdout + run.stderr


# --- pH -------------------------------------------------------------------------------


def skeleton(model):
    """Groups, sites and coordinates, blind to which carboxyls are ionised."""
    groups = [
        ("carboxyl" if g["type"] in ("COOH", "COO") else g["type"], tuple(g["site_ids"]))
        for g in model["metadata"]["groups"]
    ]
    kept = {a["id"]: a["position"] for a in model["atoms"] if a["name"] not in ("OJ", "OK", "HK")}
    return groups, kept


@pytest.mark.parametrize("placement", ["random", "irregular_island"])
@pytest.mark.parametrize("holes", [None, {"distribution": "mixed", "percent_vacancies": 8.0}])
def test_ph_changes_protonation_and_nothing_else(placement, holes):
    recipe = {"lx_nm": 3.0, "ly_nm": 3.0, "seed": 2, "clar": holes is None, "placement": placement}
    if holes:
        recipe["holes"] = holes
    reference, ionised = None, []
    for ph in (0, 4, 4.5, 5, 7, 14):
        model = quiet({**recipe, "composition": {"o_over_c": 0.35, "priority": WITH_ACIDS, "ph": ph}})
        reference = reference or skeleton(model)
        assert skeleton(model) == reference
        counts = Counter(g["type"] for g in model["metadata"]["groups"])
        assert sum(a["formal_charge"] for a in model["atoms"]) == -counts["COO"]
        ionised.append({tuple(g["site_ids"]) for g in model["metadata"]["groups"] if g["type"] == "COO"})
    assert not ionised[0] and len(ionised[-1]) >= 4
    # A carboxyl ionised at one pH stays ionised at every higher pH.
    assert all(low <= high for low, high in zip(ionised, ionised[1:]))
    assert len(ionised[0]) < len(ionised[2]) < len(ionised[-1])


def test_ph_never_adds_groups_and_says_when_there_is_nothing_to_titrate():
    recipe = {"lx_nm": 3.0, "ly_nm": 3.0, "seed": 1, "clar": True}
    plain = quiet({**recipe, "composition": {"o_over_c": 0.3}})
    with pytest.warns(BuildWarning, match="pH 7 has nothing to titrate"):
        stated = build_sheet({**recipe, "composition": {"o_over_c": 0.3, "ph": 7}})
    assert stated["atoms"] == plain["atoms"] and stated["bonds"] == plain["bonds"]
    assert "nothing to titrate" in notes(stated)


@pytest.mark.parametrize("ph", [-0.1, 14.1, 400.0, float("nan"), "7"])
def test_ph_outside_its_scale_is_refused(ph):
    with pytest.raises(ValueError, match="(?i)ph"):
        build_sheet({"nx": 5, "ny": 6, "composition": {"o_over_c": 0.3, "priority": WITH_ACIDS, "ph": ph}})
    with pytest.raises(ValueError, match="(?i)ph"):
        build_sheet({"nx": 5, "ny": 6, "groups": {"epoxide": 2}, "ph": ph,
                     "functionalize": [{"amino_acid": "GLY", "conformers": 1}]})  # fmt: skip


def test_high_ph_warns_that_hydroxyls_stay_neutral():
    recipe = {"lx_nm": 3.0, "ly_nm": 3.0, "clar": True}
    comp = {"o_over_c": 0.3, "priority": WITH_ACIDS}
    assert "every OH neutral" in notes(quiet({**recipe, "composition": {**comp, "ph": 10}}))
    assert "neutral" not in notes(quiet({**recipe, "composition": {**comp, "ph": 7}}))


# --- Carboxylates and templates -------------------------------------------------------


def test_crowded_carboxylates_are_reported_with_numbers():
    crowded = quiet({"lx_nm": 3.0, "ly_nm": 3.0, "seed": 1, "groups": {"COO": 16}})
    text = notes(crowded)
    assert "16 COO-" in text and "% of all C" in text and "e/nm²" in text and "Å" in text
    assert "Crowded" not in notes(quiet({"lx_nm": 4.0, "ly_nm": 4.0, "seed": 1, "groups": {"COO": 4}}))


@pytest.mark.parametrize("name", TEMPLATE_PRESET_NAMES)
def test_templates_have_a_gox8_like_carboxyl_content(name):
    model = quiet({**load_preset(name), "clar": True})
    carbons = sum(a["element"] == "C" for a in model["atoms"])
    counts = model["metadata"]["composition"]["group_counts"]
    share = (counts["COOH"] + counts["COO"]) / carbons
    # GOX8 table: 19/595 carbons at O/C 0.43, 7/640 at 0.19, 5/663 at 0.07.
    assert 5 / 663 <= share <= 19 / 595


# --- Requested against built ----------------------------------------------------------


def test_the_original_request_is_kept_and_a_shortfall_is_reported():
    recipe = {
        "lx_nm": 4.0, "ly_nm": 4.0, "seed": 1, "pbc": PERIODIC, "clar": True,
        "holes": {"distribution": "medium", "count": 2},
        "composition": {"o_over_c": 0.35, "preferences": {"OH": 8, "epoxide": 4, "carboxyl": 3}},
    }  # fmt: skip
    with pytest.warns(BuildWarning, match="did not all fit"):
        model = build_sheet(copy.deepcopy(recipe))
    report = model["metadata"]["composition"]
    assert recipe["composition"].items() <= report["request"].items()
    wanted, built = report["requested_group_counts"], report["group_counts"]
    assert wanted["COOH"] + wanted["COO"] > built["COOH"] + built["COO"] > 0


def test_a_requested_group_that_is_entirely_missing_is_an_error():
    preferences = {"OH": 1, "epoxide": 1, "carbonyl": 2, "COOH": 2}
    with pytest.raises(PlacementError, match="COOH"):
        build_sheet({"lx_nm": 3.0, "ly_nm": 3.0, "composition": {"o_over_c": 0.42, "preferences": preferences}})
    # No edge, so no place at all for a carboxyl.
    with pytest.raises(PlacementError, match="(?i)carboxyl|COOH"):
        build_sheet({"lx_nm": 3.0, "ly_nm": 3.0, "pbc": PERIODIC, "clar": True,
                     "composition": {"o_over_c": 0.3, "priority": WITH_ACIDS}})  # fmt: skip


# --- Placement ------------------------------------------------------------------------


@pytest.mark.parametrize("placement", ["irregular_island", "dispersed"])
def test_clustered_and_dispersed_placement_close_the_pi_system_at_first_attempt(placement):
    model = build_sheet({
        "nx": 12, "ny": 21, "pbc": PERIODIC, "seed": 101, "placement": placement,
        "groups": {"OH": 126, "epoxide": 126}, "clar": {"enabled": True, "max_attempts": 1},
    })  # fmt: skip
    assert Counter(g["type"] for g in model["metadata"]["groups"]) == {"OH": 126, "epoxide": 126}
    assert "warnings" not in model["metadata"]


def test_command_line_defaults_to_irregular_islands_and_respects_a_stated_placement(tmp_path):
    def mode(name, *args):
        go("build", *args, "--out", tmp_path / name)
        placement = json.loads((tmp_path / name).read_text())["metadata"]["recipe"].get("placement")
        return placement.get("mode") if isinstance(placement, dict) else placement

    flags = ["--size", 2.5, 2.5, "--oc", 0.2]
    assert mode("a.json", *flags) == "irregular_island"
    assert mode("b.json", *flags, "--place", "random") == "random"
    # One recipe file gives one sheet, from the command line and from Python.
    recipe = {"lx_nm": 2.5, "ly_nm": 2.5, "seed": 4, "groups": {"OH": 6}, "clar": True}
    (tmp_path / "r.json").write_text(json.dumps(recipe))
    assert mode("c.json", "--recipe", tmp_path / "r.json") is None
    assert json.loads((tmp_path / "c.json").read_text())["atoms"] == quiet(recipe)["atoms"]


def test_build_report_shows_request_isolated_hydroxyls_and_clean_area(tmp_path):
    text = go("build", "--size", 3, 3, "--groups", "OH=8,epoxide=4", "--out", tmp_path / "a.json")
    assert "Requested      : OH=8, epoxide=4   |   Built: OH=8, epoxide=4" in text
    assert "Isolated OH" in text and "Clean area (intact sp2 rings)" in text
    surface = json.loads((tmp_path / "a.json").read_text())["metadata"]["surface"]
    assert surface["hydroxyls"] == 8 and 0 < surface["clean_area_fraction"] < 1


def test_isolated_hydroxyls_are_counted_from_the_neighbouring_carbons():
    ids = {"nx": 6, "ny": 6, "pbc": PERIODIC}
    sheet = build_sheet(ids)
    bond = sheet["bonds"][0]
    far = max(
        (a["id"] for a in sheet["atoms"]),
        key=lambda i: np.linalg.norm(
            np.subtract(sheet["atoms"][i - 1]["position"], sheet["atoms"][bond["a"] - 1]["position"])
            - np.round(np.subtract(sheet["atoms"][i - 1]["position"],
                                   sheet["atoms"][bond["a"] - 1]["position"])
                       @ np.linalg.inv(sheet["cell"])) @ np.asarray(sheet["cell"])),
    )  # fmt: skip
    model = quiet({**ids, "groups": {"OH": {"id": [bond["a"], bond["b"], far]}}})
    surface = model["metadata"]["surface"]
    assert (surface["hydroxyls"], surface["isolated_hydroxyls"]) == (3, 1)


# --- Ribbons --------------------------------------------------------------------------


@pytest.mark.parametrize("free", [0, 1])
def test_ribbons_have_vacuum_along_their_free_axis(free):
    pbc = [free != 0, free != 1, False]
    model = quiet({"nx": 5, "ny": 8, "seed": 3, "pbc": pbc, "groups": {"OH": 8, "COOH": 2}})
    along = [a["position"][free] for a in model["atoms"]]
    assert model["cell"][free][free] - (max(along) - min(along)) == pytest.approx(40.0, abs=0.01)
    assert check_geometry_integrity(model)["passed"]


def test_integrity_check_sees_contacts_across_the_free_axis_of_a_ribbon():
    model = quiet({"nx": 5, "ny": 8, "seed": 3, "pbc": [True, False, False], "groups": {"OH": 8}})
    along = [a["position"][1] for a in model["atoms"]]
    model["cell"][1][1] = max(along) - min(along) + 0.3
    report = check_geometry_integrity(model)
    assert not report["passed"] and report["clash_count"] > 0


# --- Unpaired carbons and Clar options ------------------------------------------------


def test_unpaired_carbons_warn_from_python():
    recipe = {"nx": 6, "ny": 6, "pbc": PERIODIC, "groups": {"OH": 3}}
    with pytest.warns(BuildWarning, match="cannot be paired"):
        model = build_sheet(recipe)
    assert "cannot be paired" in notes(model)


def test_clar_max_attempts_is_respected_with_a_composition(monkeypatch):
    import go_builder.build as build

    seen = []

    def never(*args, max_attempts, **kwargs):
        seen.append(max_attempts)
        raise PlacementError("no", requested={})

    monkeypatch.setattr(build, "_decorate", never)
    with pytest.raises(PlacementError):
        build_sheet({"nx": 5, "ny": 6, "clar": {"enabled": True, "max_attempts": 3},
                     "composition": {"o_over_c": 0.2}})  # fmt: skip
    assert seen and max(seen) <= 3


# --- Holes, files and the installed command -------------------------------------------


@pytest.mark.parametrize(
    ("hole", "message"),
    [
        ({"center": [500, 500], "radius": 5}, "removes no carbon"),
        ({"center": [12, 12], "radius": 4, "radios": 3}, "radios"),
        ({"distribution": "mixed", "percent_vacancy": 5}, "percent_vacancy"),
    ],
)
def test_holes_that_do_nothing_or_are_misspelt_are_refused(hole, message):
    with pytest.raises(ValueError, match=message):
        build_sheet({"nx": 10, "ny": 6, "holes": [hole]})


def test_a_failed_export_leaves_no_model_behind(tmp_path, monkeypatch, capsys):
    from go_builder import cli
    from go_builder import model as model_module

    def broken(model, path, **kwargs):
        Path(path).write_text("half a file")
        raise ValueError("PDB cannot hold this")

    command = ["build", "--size", "2", "2", "--out", str(tmp_path / "a.json"), "--pdb", str(tmp_path / "a.pdb")]
    with monkeypatch.context() as patch:
        patch.setattr(model_module, "write_pdb", broken)
        assert cli.main(argv=command) != 0
    assert not list(tmp_path.iterdir())
    assert cli.main(argv=command) == 0


def test_run_works_from_an_installation_without_go_py(tmp_path):
    import shutil

    site = tmp_path / "site"
    shutil.copytree(ROOT / "src" / "go_builder", site / "go_builder", ignore=shutil.ignore_patterns("__pycache__"))
    (tmp_path / "p.toml").write_text(
        'directory = "run"\n[[stage]]\nname = "sheet"\ncommand = "build"\n'
        'args = ["--size", "2", "2", "--groups", "epoxide=2", "--out", "{out}/s.json"]\n'
    )
    run = subprocess.run(
        [sys.executable, "-m", "go_builder", "run", "p.toml"],
        capture_output=True, text=True, cwd=tmp_path, env={**os.environ, "PYTHONPATH": str(site)},
    )  # fmt: skip
    assert run.returncode == 0, run.stdout + run.stderr
    assert list((tmp_path / "run").rglob("s.json"))
