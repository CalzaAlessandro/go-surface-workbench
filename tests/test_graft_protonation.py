"""Graft protonation follows the build pH; the grafted nitrogen is neutral unless asked."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from go_builder.aminoacids import amino_acid_fragment, peptide_fragment
from go_builder.build import build_sheet
from go_builder.protonation import protonated_fraction, titratable_sites
from go_builder.reagents import reagent_fragment

ROOT = Path(__file__).resolve().parents[1]
SHEET = {
    "lx_nm": 3.0,
    "ly_nm": 3.0,
    "pbc": [True, True, False],
    "groups": {"epoxide": 12, "OH": 6},
    "seed": 4,
}


def charge(model):
    return sum(a.get("formal_charge", 0) for a in model["atoms"])


def graft(step, ph=None):
    recipe = {**SHEET, "functionalize": [step]}
    if ph is not None:
        recipe["ph"] = ph
    return build_sheet(recipe)


def added_charge(step, ph=None):
    return charge(graft(step, ph)) - charge(build_sheet(SHEET))


def history(model):
    return model["metadata"]["functionalization_history"][-1]


def test_henderson_hasselbalch_midpoint():
    assert protonated_fraction(6.02, 6.02) == pytest.approx(0.5)
    assert protonated_fraction(9.0, 7.0) > 0.99 > protonated_fraction(9.0, 7.5)


def test_the_default_ph_is_seven():
    step = {"mix": [{"amino_acid": "GLY"}, {"reagent": "DIAMINE4"}], "count": 4}
    plain, neutral = graft(step), graft(step, 7.0)
    assert (plain["atoms"], plain["bonds"]) == (neutral["atoms"], neutral["bonds"])
    assert history(plain) == history(neutral)
    assert history(plain)["protonation"][0]["ph"] == 7.0
    # Gly keeps its carboxylate (-1), the pendant ammonium of the diamine adds +1.
    assert added_charge(step) == 0
    assert added_charge(step, 12.0) == -2


def test_the_grafted_nitrogen_is_neutral_unless_asked():
    step = {"reagent": "BA", "count": 2}
    model = graft(step, 2.0)
    assert charge(model) == charge(build_sheet(SHEET))
    assert "no measured pKa" in history(model)["protonation"][0]["junction"]["basis"]
    assert added_charge({**step, "junction": "protonated"}, 12.0) == 2
    assert added_charge({**step, "protonate_junction": True}, 12.0) == 2
    assert added_charge({**step, "junction": "neutral"}, 2.0) == 0
    own = {**step, "junction_pka": 9.0}
    assert (added_charge(own, 7.0), added_charge(own, 12.0)) == (2, 0)
    with pytest.raises(ValueError, match="neutral or protonated"):
        graft({**step, "junction": "ph"})


@pytest.mark.parametrize(
    ("step", "expected"),
    [
        # ph: charge added by two grafts
        ({"amino_acid": "GLY", "count": 2}, {1.0: 0, 7.0: -2, 12.0: -2}),
        ({"amino_acid": "LYS", "count": 2}, {1.0: 2, 7.0: 0, 12.0: -2}),
        # EDA: only the pendant amine titrates (junction neutral).
        ({"reagent": "EDA", "count": 2}, {6.0: 2, 7.0: 2, 12.0: 0}),
        # DETA: terminal ammonium; the central amine is weakened by it (6.83).
        ({"reagent": "DETA", "count": 2}, {2.0: 4, 12.0: 0}),
        # A protonated junction lowers the pKa of the amine two carbons away.
        ({"reagent": "EDA", "count": 2, "junction": "protonated"}, {7.0: 3, 12.0: 2}),
        ({"reagent": "BA", "count": 2}, {7.0: 0, 12.0: 0}),
    ],
)
def test_graft_charge_follows_ph(step, expected):
    assert {ph: added_charge(step, ph) for ph in expected} == expected


def test_partly_protonated_sites_are_counted_out_over_the_grafts():
    model = graft({"amino_acid": "HIS", "count": 4}, 6.02)
    placed = {m["label"]: m["placed"] for m in history(model)["mixture"]}
    assert placed == {"L-HIS (alpha) [imidazole protonated]": 2, "L-HIS (alpha)": 2}
    # Four carboxylates and two imidazolium rings.
    assert charge(model) - charge(build_sheet(SHEET)) == -2


def test_protonation_variants_do_not_distort_a_mixture():
    step = {"mix": [{"amino_acid": "HIS"}, {"amino_acid": "ALA"}], "count": 6}
    mixture = history(graft(step, 6.0))["mixture"]
    histidine = sum(m["placed"] for m in mixture if "HIS" in m["label"])
    assert (histidine, sum(m["placed"] for m in mixture)) == (3, 6)


def test_explicit_junction_settings_win_over_the_ph():
    forced = {"reagent": "BA", "count": 2, "protonate_junction": False, "junction_pka": 12.0}
    assert added_charge(forced, 7.0) == 0
    assert added_charge({"reagent": "BA", "count": 2, "junction_pka": 12.0}) == 2


def test_supplied_molecule_only_follows_the_ph_at_the_junction(tmp_path):
    path = tmp_path / "beta_alanine.smi"
    path.write_text("NCCC(=O)O\n")  # supplied neutral acid: kept neutral
    step = {"structure": str(path), "count": 2}
    assert added_charge(step, 12.0) == 0
    model = graft(step)
    assert charge(model) == charge(build_sheet(SHEET))
    assert "keep their charges" in history(model)["protonation"][0]["note"]


def test_peptide_sites_survive_retitration():
    base = peptide_fragment("Asp-Lys-His", conformers=1)
    assert {s["group"] for s in titratable_sites(base)} == {
        "side-chain carboxyl", "Lys epsilon-ammonium", "imidazole", "C-terminus",
    }  # fmt: skip
    # Lys neutralised, both carboxylates kept.
    assert added_charge({"peptide": "Asp-Lys-His", "count": 1}, 12.0) == -2
    # At low pH Lys and His are protonated, the carboxyls neutral, the junction still neutral.
    assert added_charge({"peptide": "Asp-Lys-His", "count": 1}, 1.0) == 2


@pytest.mark.parametrize("fragment", [
    amino_acid_fragment("ASN", conformers=1), reagent_fragment("QDMEN", conformers=1),
])  # fmt: skip
def test_amides_and_quaternary_nitrogen_are_not_titrated(fragment):
    assert all(s["group"] in ("alpha-carboxyl",) for s in titratable_sites(fragment))


def test_ph_conflicts_are_refused():
    with pytest.raises(ValueError, match="differ"):
        build_sheet({"lx_nm": 3.0, "ly_nm": 3.0, "ph": 3.0, "composition": {"o_over_c": 0.2, "ph": 7.0}})
    with pytest.raises(ValueError, match="graft protonation"):
        build_sheet({**SHEET, "ph": 7.0})


def test_cli_ph_with_explicit_groups_round_trips_and_can_be_changed(tmp_path):
    def build(*args):
        run = subprocess.run(
            [sys.executable, str(ROOT / "01_build_GO.py"), *map(str, args)],
            capture_output=True,
            text=True,
        )
        assert run.returncode == 0, run.stdout + run.stderr
        return run.stdout + run.stderr

    build(
        "--size", 3, 3, "--groups", "epoxide=12,OH=6", "--seed", 4, "--graft", "lib:EDA:2",
        "--ph", 6, "--out", tmp_path / "a.json", "--write-config", tmp_path / "a.toml",
    )  # fmt: skip
    build("--config", tmp_path / "a.toml", "--out", tmp_path / "b.json")
    text = build("--config", tmp_path / "a.toml", "--ph", 12, "--out", tmp_path / "c.json")
    a, b, c = (json.loads((tmp_path / f"{n}.json").read_text()) for n in "abc")
    assert a["atoms"] == b["atoms"]
    assert (charge(a), charge(c)) == (2, 0) and "pH 12" in text


def test_default_ph_titrates_generic_carboxyls_but_keeps_named_species():
    sheet = {"lx_nm": 4.0, "ly_nm": 4.0, "seed": 1}
    generic = build_sheet(
        {**sheet, "composition": {"o_over_c": 0.25, "priority": ["OH", "epoxide", "carboxyl"]}}
    )
    report = generic["metadata"]["composition"]["protonation"]
    assert report["ph"] == 7.0 and generic["metadata"]["composition"]["group_counts"]["COO"] > 0
    named = build_sheet(
        {**sheet, "composition": {"o_over_c": 0.25, "priority": ["OH", "epoxide", "COOH"]}}
    )
    counts = named["metadata"]["composition"]["group_counts"]
    assert counts["COOH"] > 0 and counts["COO"] == 0
    plain = build_sheet({**sheet, "composition": {"o_over_c": 0.25}})
    counts = plain["metadata"]["composition"]["group_counts"]
    assert counts["COOH"] == counts["COO"] == 0


def test_cli_inlining_of_a_supplied_structure_keeps_junction_pka(tmp_path):
    (tmp_path / "butylamine.smi").write_text("NCCCC\n")
    (tmp_path / "config.toml").write_text(
        "lx_nm = 3.0\nly_nm = 3.0\nseed = 4\npbc = [true, true, false]\n"
        "[groups]\nepoxide = 12\nOH = 6\n"
        "[[functionalize]]\nstructure = \"butylamine.smi\"\ncount = 2\njunction_pka = 12.0\n"
        "[[functionalize]]\nmix = [{ structure = \"butylamine.smi\", junction_pka = 12.0 }, "
        "{ reagent = \"BA\" }]\ncount = 2\n"
    )
    run = subprocess.run(
        [sys.executable, str(ROOT / "go.py"), "build", "--config", str(tmp_path / "config.toml"),
         "--out", str(tmp_path / "m.json")],
        capture_output=True,
        text=True,
    )  # fmt: skip
    assert run.returncode == 0, run.stdout + run.stderr
    entries = json.loads((tmp_path / "m.json").read_text())["metadata"]["functionalization_history"]
    assert [e["junction_protonated"] for e in entries] == [2, 1]
