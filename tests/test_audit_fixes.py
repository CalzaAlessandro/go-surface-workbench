"""Regressions for the pre-merge audit of the grafting branch."""

import json
import math
import random
import subprocess
import sys
from collections import Counter
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

from go_builder.aminoacids import amino_acid_fragment
from go_builder.build import build_sheet
from go_builder.polymers import _protonation_order, _random_tree, _threaded
from go_builder.protonation import apply_ph
from go_builder.reagents import reagent_fragment
from go_builder.solvate import (
    CUTOFF_FACTOR_GROMACS_OPENMM,
    CUTOFF_FACTOR_PMEMD_CUDA,
    engine_limits,
)

ROOT = Path(__file__).resolve().parents[1]
SHEET = {"lx_nm": 3.0, "ly_nm": 3.0, "pbc": [True, True, False], "groups": {"epoxide": 12, "OH": 6},
         "seed": 4}  # fmt: skip
CONFIG = 'lx_nm=3.0\nly_nm=3.0\nseed=4\npbc=[true,true,false]\n[groups]\nepoxide=12\nOH=6\n'


def go(*args, ok=True):
    run = subprocess.run(
        [sys.executable, str(ROOT / "go.py"), *map(str, args)], capture_output=True, text=True
    )
    assert (run.returncode == 0) is ok, run.stdout + run.stderr
    return run.stdout + run.stderr


def history(path):
    return json.loads(path.read_text())["metadata"]["functionalization_history"][-1]


def charge(atoms):
    return sum(a.get("formal_charge", 0) for a in atoms)


def test_junction_switch_reaches_every_mix_component(tmp_path):
    config = tmp_path / "mix.toml"
    config.write_text(
        CONFIG + '[[functionalize]]\nmix=[{reagent="BA"},{reagent="EDA", junction="protonated"}]\ncount=4\n'
    )
    go("build", "--config", config, "--junction", "neutral", "--ph", 12, "--out", tmp_path / "m.json",
       "--write-config", tmp_path / "w.toml")  # fmt: skip
    assert history(tmp_path / "m.json")["junction_protonated"] == 0
    go("build", "--config", tmp_path / "w.toml", "--out", tmp_path / "n.json")
    assert history(tmp_path / "n.json")["junction_protonated"] == 0


def test_pei_orders_primary_then_secondary_then_tertiary_for_any_tree():
    for units in range(4, 90):
        for seed in range(3):
            rng = random.Random(seed)
            neighbors = _random_tree(units, rng)
            donor = rng.choice([n for n, found in enumerate(neighbors) if len(found) == 1])
            classes = [len(neighbors[n]) for n in _protonation_order(neighbors, donor, rng)]
            assert classes == sorted(classes)


@pytest.mark.parametrize("ph", [12.0, 14.0])
def test_arginine_builds_with_a_neutral_guanidine_and_keeps_its_alpha_centre(ph):
    from test_grafting_sources import stereo_from_coordinates

    step = apply_ph({"fragment": amino_acid_fragment("ARG", conformers=1), "reaction": "graft"}, ph)
    variants = step.get("mix") or [step]
    for variant in variants:
        assert "S" == stereo_from_coordinates(variant["fragment"])
    out = build_sheet({**SHEET, "ph": ph, "functionalize": [{"amino_acid": "ARG", "conformers": 1}]})
    assert out["metadata"]["functionalization_history"][-1]["placed_count"] == 1


@pytest.mark.parametrize("argument", ["--graft={mol}", "--config={config}"])
def test_pipeline_notices_inputs_given_with_equals_or_named_by_a_config(tmp_path, argument):
    molecule = tmp_path / "mol.smi"
    molecule.write_text("NCC\n")
    config = tmp_path / "c.toml"
    config.write_text(CONFIG + '[[functionalize]]\nstructure="mol.smi"\ncount=1\n')
    value = argument.format(mol=molecule, config=config)
    args = ["--out", "{out}/s.json", value]
    if argument.startswith("--graft"):
        args += ["--size", "3", "3", "--groups", "epoxide=8", "--seed", "3"]
    pipeline = tmp_path / "p.toml"
    pipeline.write_text(f'directory="run"\n[[stage]]\nname="s"\ncommand="build"\nargs={json.dumps(args)}\n')
    go("run", pipeline)
    assert "up to date" in go("run", pipeline)
    molecule.write_text("NCCCC\n")
    assert "up to date" not in go("run", pipeline)


def test_a_protonated_junction_weakens_the_amine_next_to_it():
    sheet = build_sheet(SHEET)
    step = {"reagent": "EDA", "count": 2, "junction": "protonated"}
    out = build_sheet({**SHEET, "ph": 7.0, "functionalize": [step]})
    record = out["metadata"]["functionalization_history"][-1]["protonation"][0]
    assert [site["pka"] for site in record["sites"]] == [6.83]
    assert charge(out["atoms"]) - charge(sheet["atoms"]) == 3


def test_a_later_graft_stage_inherits_the_build_ph_and_rejects_nan(tmp_path):
    go("build", "--size", 4, 4, "--groups", "epoxide=12", "--seed", 4, "--graft", "lib:BA", "--ph", 2,
       "--out", tmp_path / "a.json")  # fmt: skip
    go("functionalize", "--model", tmp_path / "a.json", "--graft", "aa:GLY", "--output", tmp_path / "b.json")
    assert history(tmp_path / "b.json")["protonation"][0]["ph"] == 2.0
    text = go("functionalize", "--model", tmp_path / "a.json", "--graft", "aa:GLY", "--ph", "nan",
              "--output", tmp_path / "c.json", ok=False)  # fmt: skip
    assert "finite" in text and not (tmp_path / "c.json").exists()


def test_junction_keys_in_a_recipe_file_work_through_build_sheet(tmp_path):
    recipe = json.loads((ROOT / "examples/open_epoxide_PEG2_amine.json").read_text())
    recipe["junction_pka"] = 12.0
    path = tmp_path / "recipe.json"
    path.write_text(json.dumps(recipe))
    out = build_sheet({**SHEET, "functionalize": [{"recipe": str(path), "count": 1}]})
    assert out["metadata"]["functionalization_history"][-1]["junction_protonated"] == 1


@pytest.mark.parametrize("name", ["POLY-BCD2", "PEI22"])
def test_polymers_can_be_titrated_repeatedly_with_consistent_provenance(name):
    original = reagent_fragment(name)
    state = original
    seen = {}
    for ph in (7.0, 12.0, 2.0, 3.8, 7.0):
        state = apply_ph({"fragment": state, "reaction": "graft"}, ph)["fragment"]
        assert seen.setdefault(ph, charge(state["atoms"])) == charge(state["atoms"])
        ids = {a["id"] for a in state["atoms"]}
        assert {entry["id"] for entry in state["metadata"]["atom_mapping"]} == ids
        charges = {a["id"]: a.get("formal_charge", 0) for a in state["atoms"]}
        assert all(entry["formal_charge"] == charges[entry["id"]] for entry in state["metadata"]["atom_mapping"])
        valence = Counter(i for b in state["bonds"] for i in (b["a"], b["b"]))
        assert all(valence[a["id"]] <= 4 for a in state["atoms"])
    assert seen[2.0] > seen[7.0] > seen[12.0] == 0 or seen[2.0] >= seen[7.0] > seen[12.0] == 0
    assert seen[7.0] == charge(original["atoms"])


def test_a_bond_through_a_ring_is_detected():
    mol = Chem.RWMol(Chem.MolFromSmiles("C1CCCCC1.CC"))
    conformer = Chem.Conformer(mol.GetNumAtoms())
    for k in range(6):
        angle = math.pi * k / 3
        conformer.SetAtomPosition(k, [1.45 * math.cos(angle), 1.45 * math.sin(angle), 0.0])
    conformer.SetAtomPosition(6, [0.0, 0.0, -0.76])
    conformer.SetAtomPosition(7, [0.0, 0.0, 0.76])
    mol.AddConformer(conformer)
    Chem.FastFindRings(mol)
    assert _threaded(mol) == 1
    for index in (6, 7):  # near a corner, still inside the hexagon
        position = np.array(mol.GetConformer().GetAtomPosition(index))
        mol.GetConformer().SetAtomPosition(index, (position + [1.16, 0.0, 0.0]).tolist())
    assert _threaded(mol) == 1
    for index in (6, 7):
        position = np.array(mol.GetConformer().GetAtomPosition(index))
        mol.GetConformer().SetAtomPosition(index, (position + [4.0, 0.0, 0.0]).tolist())
    assert _threaded(mol) == 0


def test_cutoff_limits_are_never_rounded_up():
    for edge in (21.79999999999, 21.799999999999997, 29.6999999999999, 12.8, 21.8):
        limits = engine_limits([edge, 40.0, 40.0], [2.0, 2.0, 2.0], periodic=True)
        smallest = min(edge, 40.0)
        assert limits["max_cutoff_gromacs_openmm_A"] * CUTOFF_FACTOR_GROMACS_OPENMM <= smallest
        assert limits["max_cut_pmemd_cuda_A"] * CUTOFF_FACTOR_PMEMD_CUDA <= smallest


def test_junction_selectors_act_as_one_group(tmp_path):
    config = tmp_path / "mix.toml"
    config.write_text(
        CONFIG + '[[functionalize]]\nmix=[{reagent="BA", junction_fraction=1.0},{reagent="EDA"}]\ncount=4\n'
    )
    go("build", "--config", config, "--junction", "neutral", "--ph", 12, "--out", tmp_path / "m.json")
    assert history(tmp_path / "m.json")["junction_protonated"] == 0
    recipe = json.loads((ROOT / "examples/open_epoxide_PEG2_amine.json").read_text())
    path = tmp_path / "recipe.json"
    path.write_text(json.dumps({**recipe, "junction": "protonated"}))
    step = {"recipe": str(path), "count": 1, "junction_pka": 2.0}
    out = build_sheet({**SHEET, "functionalize": [step]})
    assert out["metadata"]["functionalization_history"][-1]["junction_protonated"] == 0
    path.write_text(json.dumps({**recipe, "junction_pka": True}))
    with pytest.raises(ValueError, match="junction_pka must be a number"):
        build_sheet({**SHEET, "functionalize": [{"recipe": str(path), "count": 1}]})


def test_pipeline_signature_keeps_each_file_with_its_content(tmp_path):
    from go_builder.pipeline import _signature

    stage = lambda *args: {"command": "build", "args": list(args)}
    a, b = tmp_path / "a.smi", tmp_path / "b.smi"
    odd = tmp_path / "amine=x+y.smi"
    for path, text in ((a, "NCC"), (b, "NCCCC"), (odd, "NCCC")):
        path.write_text(text)
    mix = tmp_path / "mix.json"
    mix.write_text(json.dumps({"mix": ["a.smi=1", "b.smi=2"]}))
    places = {"here": str(tmp_path)}
    sign = lambda *args: _signature(stage(*args), places, tmp_path)
    arguments = [("--config", "mix.json"), ("--graft", "a.smi=1+b.smi=2")]
    before = [sign(*args) for args in arguments]
    a.write_text("NCCCC")
    b.write_text("NCC")
    assert all(old != sign(*args) for old, args in zip(before, arguments))
    literal = sign(f"--graft={odd.name}")
    odd.write_text("NCCCCCC")
    assert literal != sign(f"--graft={odd.name}")
    # A long chain of references, and a cycle, are walked without recursion.
    for number in range(1500):
        (tmp_path / f"c{number}.json").write_text(json.dumps({"next": f"c{number + 1}.json"}))
    (tmp_path / "c1500.json").write_text(json.dumps({"next": "c0.json", "leaf": "a.smi"}))
    chain = sign("c0.json")
    a.write_text("NC")
    assert chain != sign("c0.json")


@pytest.mark.parametrize("name", ["PEI40", "POLY-BCD2"])
def test_polymer_donor_keeps_a_normal_amine_geometry(name):
    fragment = reagent_fragment(name)
    place = {a["id"]: np.array(a["position"]) for a in fragment["atoms"]}
    donor = fragment["attachment_atom"]
    around = [b["a"] + b["b"] - donor for b in fragment["bonds"] if donor in (b["a"], b["b"])]
    assert len(around) == 3
    for i in range(3):
        for j in range(i + 1, 3):
            u, v = place[around[i]] - place[donor], place[around[j]] - place[donor]
            angle = math.degrees(math.acos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
            assert 100.0 < angle < 118.0


def test_protons_added_on_retitration_carry_their_own_provenance():
    state = apply_ph({"fragment": reagent_fragment("PEI22"), "reaction": "graft"}, 3.0)["fragment"]
    added = {e["id"] for e in state["metadata"]["atom_mapping"] if e["added_hydrogen"]}
    for atom in state["atoms"]:
        if atom["id"] in added:
            assert atom["metadata"]["added_hydrogen"] is True
            assert atom["metadata"]["original_atom_id"] is None


def test_the_bounded_search_takes_the_shapes_in_turn():
    from go_builder.functionalize import _spread_over_shapes

    shapes = [object() for _ in range(4)]
    trials = [(0, 0.0, shapes[0], 0.0, 1)] * 10 + [(0, 0.0, s, 0.0, 1) for s in shapes[1:]]
    first = _spread_over_shapes(trials)[:4]
    assert len({id(t[2]) for t in first}) == 4 and len(_spread_over_shapes(trials)) == len(trials)


@pytest.mark.parametrize(
    "value", ["peg+amine.json:1", "peg+amine.json", "peg+amine.json@2:0.5", "a.smi=1+peg+amine.json=2:3"]
)
def test_pipeline_sees_a_file_whose_name_holds_a_separator(tmp_path, value):
    from go_builder.pipeline import _signature

    (tmp_path / "a.smi").write_text("NCC")
    target = tmp_path / "peg+amine.json"
    target.write_text("{}")
    stage = {"command": "build", "args": ["--graft", value]}
    before = _signature(stage, {"here": str(tmp_path)}, tmp_path)
    target.write_text('{"protonate_junction": true}')
    assert _signature(stage, {"here": str(tmp_path)}, tmp_path) != before


@pytest.mark.parametrize("fraction", [0.0, 0.5, 1.0])
def test_a_stated_junction_fraction_stands_at_any_ph(fraction):
    step = {"reagent": "BA", "count": 2, "junction_fraction": fraction}
    for ph in (2.0, 7.0, 12.0):
        out = build_sheet({**SHEET, "ph": ph, "functionalize": [step]})
        history = out["metadata"]["functionalization_history"][-1]
        assert history["junction_protonated"] == round(2 * fraction)
    mixed = {"mix": [{"reagent": "BA", "junction_fraction": fraction}, {"reagent": "ALKYL6"}], "count": 4}
    out = build_sheet({**SHEET, "ph": 7.0, "functionalize": [mixed]})
    assert out["metadata"]["functionalization_history"][-1]["junction_protonated"] == round(2 * fraction)
    with pytest.raises(ValueError, match="not both"):
        build_sheet({**SHEET, "functionalize": [{**step, "junction_pka": 9.0}]})


def test_cutoff_limits_use_the_whole_allowed_edge():
    from go_builder.solvate import _cutoff_limit

    for factor in (CUTOFF_FACTOR_GROMACS_OPENMM, CUTOFF_FACTOR_PMEMD_CUDA):
        for tenth in range(40, 200):
            edge = tenth / 10 * factor
            assert _cutoff_limit(edge, factor) == tenth / 10
            assert _cutoff_limit(edge * (1 - 1e-12), factor) == (tenth - 1) / 10
