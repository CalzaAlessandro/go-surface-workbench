"""The fill-in template covers every atom, pre-fills only what a preset covers and round-trips."""

import json
import os

import pytest

from go_builder.build import build_sheet
from go_builder.ff_v3 import assign_gaff2_v3
from go_builder.graft_template import write_graft_template
from go_builder.topology import prepare_amber


@pytest.fixture(scope="module")
def grafted():
    return build_sheet({"nx": 12, "ny": 12, "groups": {"epoxide": 5, "OH": 4, "COO": 2}, "seed": 3, "clar": False,
                        "functionalize": [{"amino_acid": "LYS", "count": 1}]})


def test_template_leaves_junction_and_graft_blank(grafted, tmp_path):
    result = write_graft_template(grafted, tmp_path / "t")
    data = json.loads((tmp_path / "t" / "template.json").read_text())
    assert len(data["atoms"]) == len(grafted["atoms"])
    blank = [a for a in data["atoms"] if a["atom_type"] is None]
    assert len(blank) == result["blank_atoms"]
    assert {a["resname"] for a in blank} == {"LYS", "OPN"}
    assert all(a["charge"] is None for a in blank)
    budget = data["charge_budget"]
    assert budget["prefilled_sum"] + budget["left_for_blank_atoms"] == pytest.approx(budget["model_formal_charge"], abs=1e-5)
    assert "CROSS" in (tmp_path / "t" / "terms_to_cover.txt").read_text()


def test_template_is_refused_until_filled_then_accepted(grafted, tmp_path):
    write_graft_template(grafted, tmp_path / "t")
    data = json.loads((tmp_path / "t" / "template.json").read_text())
    with pytest.raises(ValueError):
        assign_gaff2_v3(grafted, parameter_templates=data)
    blank = [a for a in data["atoms"] if a["atom_type"] is None]
    share = data["charge_budget"]["left_for_blank_atoms"] / len(blank)
    for atom in blank:  # placeholder values: only the round trip is tested
        atom.update(atom_type="c3", charge=share)
    data["provenance"] = "test placeholder"
    assigned = assign_gaff2_v3(grafted, parameter_templates=data)
    assert assigned["metadata"]["requires_parameterization"] is False


def test_models_without_grafts_are_refused(tmp_path):
    with pytest.raises(ValueError, match="no grafted molecule"):
        write_graft_template(build_sheet({"nx": 6, "ny": 6, "groups": {"OH": 2}, "seed": 1, "clar": False}), tmp_path / "x")


@pytest.mark.skipif(not os.environ.get("AMBERHOME"), reason="AmberTools protein libraries not available")
@pytest.mark.parametrize(
    "step",
    [
        {"peptide": "Met-Lys-Ala", "attach": 2, "protonate_junction": True},
        {"amino_acid": "LYS", "attach": "side_chain"},
        {"amino_acid": "PRO", "protonate_junction": True},
        {"peptide": "Pro-Ala"},
        {"peptide": "Met-Lys-Ala"},
    ],
)
def test_protein_charges_never_cover_the_grafted_atom(step, tmp_path):
    model = build_sheet({"nx": 12, "ny": 12, "groups": {"epoxide": 4, "OH": 4}, "seed": 3, "clar": False,
                         "functionalize": [{"count": 1, **step}]})
    write_graft_template(model, tmp_path / "t", amber_home=os.environ["AMBERHOME"])
    data = json.loads((tmp_path / "t" / "template.json").read_text())
    entries = {a["id"]: a for a in data["atoms"]}
    event = next(e for e in model["metadata"]["events"] if e.get("operation") == "open_epoxide")
    donor = event["attachment_id"]
    near = {donor} | {b["a"] if b["b"] == donor else b["b"] for b in model["bonds"] if donor in (b["a"], b["b"])}
    assert all(entries[i]["charge"] is None for i in near)
    anchor = entries[donor]["resid"]
    filled = {a["name"] for a in data["atoms"] if a["resid"] == anchor and a["charge"] is not None}
    if step.get("attach") in (2, "side_chain"):
        assert not filled
    else:
        assert filled and not filled & {"N", "H", "CA", "HA"}


@pytest.mark.parametrize("preset", ["gaff2_v3.0.1", "gaff2_v3.1.1", "gaff2_v3.2.1"])
def test_corrected_presets_prefill_what_the_superseded_ones_did(grafted, preset, tmp_path):
    new = write_graft_template(grafted, tmp_path / "new", preset=preset)
    old = write_graft_template(grafted, tmp_path / "old", preset=preset.removesuffix(".1") if preset != "gaff2_v3.0.1" else "gaff2_v3")
    assert "preset_notice" not in new and "depends on atom order" in old["preset_notice"]
    atoms = [json.loads((tmp_path / name / "template.json").read_text())["atoms"] for name in ("new", "old")]
    for a, b in zip(*atoms, strict=True):
        assert (a["id"], a["atom_type"], a["charge"]) == (b["id"], b["atom_type"], b["charge"])


def test_candidate_with_bond_rules_is_refused(grafted, tmp_path):
    with pytest.raises(ValueError, match="sets C-C and C-O bonds one by one"):
        write_graft_template(grafted, tmp_path / "t", preset="gaff2_v4-candidate")
    with pytest.raises(ValueError, match="sets C-C and C-O bonds one by one"):
        prepare_amber(grafted, tmp_path / "a", preset="gaff2_v4-candidate", parameter_templates={})


def test_unknown_formal_charges_are_refused(grafted, tmp_path):
    unknown = {**grafted, "metadata": {**grafted["metadata"], "formal_charges_unknown": True}}
    with pytest.raises(ValueError, match="formal charges of this model are unknown"):
        write_graft_template(unknown, tmp_path / "u")
    assert not (tmp_path / "u").exists()


def test_checklist_names_improper_centres(grafted, tmp_path):
    write_graft_template(grafted, tmp_path / "t")
    assert "IMPROPER CENTRES" in (tmp_path / "t" / "terms_to_cover.txt").read_text()


def test_periodic_sheets_are_refused(grafted, tmp_path):
    bonds = [dict(b) for b in grafted["bonds"]]
    bonds[0]["image"] = [1, 0, 0]
    with pytest.raises(ValueError, match="covalently periodic"):
        write_graft_template({**grafted, "bonds": bonds}, tmp_path / "p")
