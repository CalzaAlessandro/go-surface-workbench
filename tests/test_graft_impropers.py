"""Grafted sheets go through LEaP; the corrected presets then average the impropers of the sheet."""

import json
import random
import shutil
from copy import deepcopy

import numpy as np
import parmed as pmd
import pytest

from go_builder.build import build_sheet
from go_builder.graft_template import write_graft_template
from go_builder.model import adjacency
from go_builder.periodic_topology import (
    _improper_centre,
    _improper_rules,
    _junction_impropers,
    average_sheet_impropers,
    build_v3_parmed_structure,
)
from go_builder.topology import prepare_amber

needs_leap = pytest.mark.skipif(shutil.which("tleap") is None, reason="AmberTools unavailable")
EMPTY = "no terms\nMASS\n\nBOND\n\nANGLE\n\nDIHE\n\nIMPROPER\n\nNONBON\n\n"
GRAFT_TYPES = {"C": "c3", "O": "oh", "N": "n3"}


def _distorted(recipe, seed=5):
    model = build_sheet(recipe)
    rng = random.Random(seed)
    for atom in model["atoms"]:
        atom["position"] = [x + rng.gauss(0.0, 0.03) for x in atom["position"]]
    return model


def _terms(parm, ids):
    """Bonded terms keyed by model atom id. Quartets of impropers keep their order."""
    out = {"bond": {}, "angle": {}, "proper": {}, "improper": {}}
    for b in parm.bonds:
        out["bond"][frozenset((ids[b.atom1.idx], ids[b.atom2.idx]))] = (b.type.k, b.type.req)
    for a in parm.angles:
        i, j, k = (ids[x.idx] for x in (a.atom1, a.atom2, a.atom3))
        out["angle"][min(i, k), j, max(i, k)] = (a.type.k, a.type.theteq)
    for d in parm.dihedrals:
        path = tuple(ids[x.idx] for x in (d.atom1, d.atom2, d.atom3, d.atom4))
        if path[::-1] < path if not d.improper else _improper_centre(d) is d.atom2:
            path = path[::-1]
        if d.type.phi_k:
            kind = "improper" if d.improper else "proper"
            out[kind].setdefault((path, d.type.per, round(d.type.phase, 3)), []).append(d.type.phi_k)
    return {k: {key: np.sort(np.atleast_1d(v)) for key, v in terms.items()} for k, terms in out.items()}


def _assert_same_terms(first, second):
    for kind, terms in first.items():
        assert terms.keys() == second[kind].keys(), kind
        for key, value in terms.items():
            np.testing.assert_allclose(second[kind][key], value, atol=2e-6, rtol=2e-6, err_msg=f"{kind} {key}")


@needs_leap
@pytest.mark.parametrize("preset,groups", [
    ("gaff2_v3.0.1", {"epoxide": 8, "OH": 5, "COO": 1, "COOH": 1}),
    ("gaff2_v3.1.1", {"epoxide": 4, "OH": 3, "phenol": 1, "ether": 1}),
    ("gaff2_v3.2.1", {"epoxide": 4, "OH": 3, "lactol": 1}),
])
def test_leap_then_averaging_gives_the_terms_of_the_direct_writer(tmp_path, preset, groups):
    model = _distorted({"nx": 7, "ny": 7, "seed": 3, "groups": groups})
    direct, assigned, _ = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    (tmp_path / "junction.frcmod").write_text(EMPTY)
    templates = {
        "provenance": "test: the assignment of the preset itself", "frcmod": str(tmp_path / "junction.frcmod"),
        "bonds": model["bonds"],
        "atoms": [{k: a[k] for k in ("id", "element", "name", "resname", "resid", "atom_type", "charge")}
                  for a in assigned["atoms"]],
    }
    source = {a["id"]: a for a in assigned["atoms"]}
    for atom in model["atoms"]:
        atom.update({k: source[atom["id"]][k] for k in ("name", "resname", "resid")})
    done = prepare_amber(model, tmp_path / "leap", preset=preset, parameter_templates=templates, run=True)
    assert done["sheet_impropers"]["averaged_centres"] > 10
    assert "improper_limitation" not in done
    assert "improper_limitation" not in json.loads((tmp_path / "leap" / "manifest.json").read_text())
    assert done["sheet_impropers"]["centres_set_by_junction_frcmod"] == 0
    leap = pmd.load_file(done["topology"], xyz=done["coordinates"])
    _assert_same_terms(_terms(direct, [a["id"] for a in assigned["atoms"]]),
                       _terms(leap, list(done["atom_mapping"].values())))


def _filled(model, folder, preset, junction_improper=""):
    """Template with GAFF2 types and one placeholder value for every term LEaP does not know."""
    write_graft_template(model, folder, preset=preset)
    data = json.loads((folder / "template.json").read_text())
    blank = [a for a in data["atoms"] if a["atom_type"] is None]
    near = {i: [j for j, _, _ in found] for i, found in adjacency(model).items()}
    element = {a["id"]: a["element"] for a in model["atoms"]}
    for atom in blank:
        host = element[near[atom["id"]][0]]
        atom["atom_type"] = GRAFT_TYPES.get(atom["element"]) or {"O": "ho", "N": "hn"}.get(host, "h1")
        atom["charge"] = data["charge_budget"]["left_for_blank_atoms"] / len(blank)
    data["provenance"] = "test placeholder"
    kind = {a["id"]: a["atom_type"] for a in data["atoms"]}
    sheet = {a["atom_type"] for a in data["atoms"] if a not in blank}
    rows = {"BOND": set(), "ANGLE": set(), "DIHE": set()}
    for j, found in near.items():
        for i in found:
            rows["BOND"].add(tuple(sorted((kind[i], kind[j]))))
            for k in found:
                if i != k:
                    rows["ANGLE"].add(min((kind[i], kind[j], kind[k]), (kind[k], kind[j], kind[i])))
            for h in near[i]:
                for k in found:
                    if len({h, i, j, k}) == 4:
                        path = (kind[h], kind[i], kind[j], kind[k])
                        rows["DIHE"].add(min(path, path[::-1]))
    text = ["test placeholders", "MASS", ""]
    for name, values in (("BOND", "300.0 1.50"), ("ANGLE", "60.0 112.0"), ("DIHE", "1 0.1 0.0 3.0")):
        mixed = sorted(r for r in rows[name] if set(r) & sheet and set(r) - sheet)
        text += [name, *("-".join(f"{t:<2s}" for t in r) + "  " + values for r in mixed), ""]
    text += ["IMPROPER", *([junction_improper] if junction_improper else []), "", "NONBON", "", ""]
    (folder / "junction.frcmod").write_text("\n".join(text))
    return data


@pytest.fixture(scope="module")
def grafted():
    return _distorted({"nx": 8, "ny": 8, "groups": {"epoxide": 6, "OH": 3, "COO": 1}, "seed": 3, "clar": False,
                       "functionalize": [{"amino_acid": "GLY", "count": 1, "protonate_junction": False}]})


def _shuffled(model, seed):
    changed = deepcopy(model)
    random.Random(seed).shuffle(changed["atoms"])
    return changed


def _improper_energy(files, centres=None):
    parm = pmd.load_file(files["topology"], xyz=files["coordinates"])
    return sum(d.energy() for d in parm.dihedrals if d.improper and (centres is None or _improper_centre(d).type in centres))


@needs_leap
def test_sheet_impropers_of_a_grafted_sheet_do_not_depend_on_atom_order(tmp_path, grafted):
    energies = {"gaff2_v3": [], "gaff2_v3.0.1": []}
    for preset, found in energies.items():
        for seed in range(4):
            model = _shuffled(grafted, seed) if seed else grafted
            data = _filled(model, tmp_path / f"{preset}_{seed}_t", preset)
            files = prepare_amber(model, tmp_path / f"{preset}_{seed}", preset=preset, parameter_templates=data, run=True)
            found.append(_improper_energy(files, {"ga", "gb", "gc", "gd"}))
    assert np.ptp(energies["gaff2_v3.0.1"]) < 1e-4
    assert np.ptp(energies["gaff2_v3"]) > 1e-2  # LEaP alone
    assert energies["gaff2_v3.0.1"][0] == pytest.approx(np.mean(energies["gaff2_v3"]), rel=0.2)


@needs_leap
@pytest.mark.parametrize("row,shares", [
    ("X -X -ga-c3  7.0 180.0 2.0", 2),
    ("ga-c3-ga-ga  7.0 180.0 2.0", 2),
    ("X -X -ga-X   7.0 180.0 2.0", 6),
])
def test_a_junction_rule_comes_first_and_is_averaged_too(tmp_path, grafted, row, shares):
    energies = []
    for seed in range(3):
        model = _shuffled(grafted, seed) if seed else grafted
        data = _filled(model, tmp_path / f"t{seed}", "gaff2_v3.0.1", row)
        result = prepare_amber(model, tmp_path / f"a{seed}", parameter_templates=data, run=True)
        assert result["preset"] == "gaff2_v3.0.1" and "preset_notice" not in result
        parm = pmd.load_file(result["topology"], xyz=result["coordinates"])
        own = [a for a in parm.atoms if a.type == "ga" and "c3" in [b.type for b in a.bond_partners]]
        assert own and result["sheet_impropers"]["centres_set_by_junction_frcmod"] >= len(own)
        for atom in own:
            found = [d.type.phi_k for d in parm.dihedrals if d.improper and _improper_centre(d) is atom]
            np.testing.assert_allclose(found, [7.0 / shares] * shares, rtol=1e-6)
        energies.append(_improper_energy(result))
    assert np.ptp(energies) < 1e-4


def test_improper_rows_of_a_frcmod_file():
    text = ("title\nDIHE\nX -c3-c3-X   1 0.1 0.0 3.0\n\nIMPROPER\nX -X -ga-c3  1.1 180.0 2.0\n"
            "c -o -n -hn  1.0 180. 2. note\n\nNONBON\n  c3 1.9 0.1\n")
    assert _improper_rules(text) == [("X", "X", "ga", "c3", 1.1, 180.0, 2), ("c", "o", "n", "hn", 1.0, 180.0, 2)]
    for bad in ("X -X -ga  1.1 180.0 2.0", "X -X -ga-c3  1.1 180.0"):
        with pytest.raises(ValueError, match="Malformed IMPROPER"):
            _improper_rules(f"title\nIMPROPER\n{bad}\n")


def test_comments_and_foreign_bytes_in_a_junction_file_are_skipped():
    text = b"title\nIMPROPER\n# caf\xe9\n; note\n! note\nX -X -ga-c3  1.1 180.0 2.0\n".decode("utf-8", errors="replace")
    assert _improper_rules(text) == [("X", "X", "ga", "c3", 1.1, 180.0, 2)]


def test_the_most_specific_junction_rule_wins_with_all_its_periodicities():
    rules = _improper_rules("title\nIMPROPER\nX -X -ga-c3  1.0 180.0 2.0\nga-ga-ga-c3  6.0 180.0 -2.0\n"
                            "ga-ga-ga-c3  4.0 0.0 3.0\n")
    found = _junction_impropers(0, [1, 2, 3], ["ga", "ga", "c3", "ga"], rules)
    assert sorted(found) == sorted((a, b, 0, 2, *term) for a, b in ((1, 3), (3, 1))
                                   for term in ((3.0, 180.0, 2), (2.0, 0.0, 3)))
    assert _junction_impropers(0, [1, 2, 3], ["gb", "ga", "c3", "ga"], rules) is None


@needs_leap
def test_a_malformed_junction_row_leaves_no_topology_behind(tmp_path, grafted):
    data = _filled(grafted, tmp_path / "t", "gaff2_v3.0.1", "X -X -ga-c3  1.1 180.0")
    with pytest.raises(ValueError, match="Malformed IMPROPER"):
        prepare_amber(grafted, tmp_path / "a", parameter_templates=data, run=True)
    assert not (tmp_path / "a" / "go.prmtop").exists()


def test_averaging_twice_changes_nothing():
    from go_builder.periodic_topology import load_v3_frcmod_parameters

    model = _distorted({"nx": 5, "ny": 5, "seed": 1, "groups": {"epoxide": 3, "OH": 2}})
    parm, assigned, _ = build_v3_parmed_structure(model, allow_finite=True)
    ids = [a["id"] for a in assigned["atoms"]]
    before = _terms(parm, ids)
    average_sheet_impropers(parm, load_v3_frcmod_parameters()["impropers"])
    _assert_same_terms(before, _terms(parm, ids))
