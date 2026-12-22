"""Regressions found by the 3 December code review."""

import pytest

from go_builder.build import build_sheet
from go_builder.errors import BuildWarning
from go_builder.fragments import prepare_fragment
from go_builder.solvate import engine_limits

SHEET = {"nx": 8, "ny": 8, "seed": 1}


def charge(model):
    return sum(a.get("formal_charge", 0) for a in model["atoms"])


@pytest.mark.parametrize("step", [{"amino_acid": "CYS"}, {"peptide": "AC"}, {"reagent": "CYSTEAMINE"}])
@pytest.mark.parametrize("ph", [7.0, 11.0])
def test_thiol_bearing_grafts_build_at_any_ph(step, ph):
    out = build_sheet({**SHEET, "groups": {"epoxide": 2}, "ph": ph, "functionalize": [{**step, "conformers": 1}]})
    assert out["metadata"]["functionalization_history"][-1]["placed_count"] == 1


def test_junction_protons_are_rounded_once_per_nucleophile():
    step = {"amino_acid": "LYS", "attach": "side_chain", "count": 2, "conformers": 1, "junction_pka": 9.0}
    out = build_sheet({**SHEET, "groups": {"epoxide": 4}, "ph": 9.0, "functionalize": [step]})
    history = out["metadata"]["functionalization_history"][-1]
    # Stated junction pKa 9 at pH 9: one of the two copies, not one per protonation variant.
    assert history["junction_protonated"] == 1


def test_ph_with_a_composition_without_carboxyls_only_titrates_grafts():
    recipe = {
        **SHEET,
        "composition": {"o_over_c": 0.15, "enabled_groups": ["OH", "epoxide"], "ph": 7.0},
        "functionalize": [{"amino_acid": "GLY", "conformers": 1}],
    }
    out = build_sheet(recipe)
    counts = out["metadata"]["composition"]["group_counts"]
    assert counts["COOH"] == counts["COO"] == 0
    assert out["metadata"]["functionalization_history"][-1]["protonation"][0]["ph"] == 7.0
    assert "nothing to titrate" not in " ".join(out["metadata"].get("warnings", []))
    with pytest.warns(BuildWarning, match="nothing to titrate"):
        build_sheet({**SHEET, "composition": {**recipe["composition"]}})


@pytest.mark.parametrize(("smiles", "atom"), [("O=C(O)CC", 3), ("NC(=[NH2+])N", 1)])
def test_explicit_donor_uses_the_same_chemical_screen(smiles, atom):
    with pytest.raises(ValueError, match="not nucleophiles|Amide"):
        prepare_fragment(smiles=smiles, attachment_atom=atom)


def test_cif_loop_survives_blank_lines_and_comments(tmp_path):
    path = tmp_path / "a.cif"
    path.write_text(
        "data_x\nloop_\n_atom_site.type_symbol\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\nN 0 0 0\n\n# comment\nH 1.0 0 0\nH -0.33 0.94 0\nH -0.33 -0.47 0.82\n"
    )
    assert len(prepare_fragment(path, attachment_atom=1, optimize=False)["fragment"]["atoms"]) == 4


def test_cutoff_limits_are_never_rounded_up():
    assert engine_limits([29.6, 40, 40], [0, 0, 4], True)["max_cut_pmemd_cuda_A"] == 8.9
