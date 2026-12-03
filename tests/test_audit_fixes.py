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
from go_builder.solvate import engine_limits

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
    for index in (6, 7):
        position = np.array(mol.GetConformer().GetAtomPosition(index))
        mol.GetConformer().SetAtomPosition(index, (position + [4.0, 0.0, 0.0]).tolist())
    assert _threaded(mol) == 0


def test_cutoff_limits_are_never_rounded_up():
    limits = engine_limits([21.79999999999, 30.0, 30.0], [2.0, 2.0, 2.0], periodic=True)
    assert limits["max_cutoff_gromacs_openmm_A"] == 10.8
