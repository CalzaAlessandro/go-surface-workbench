"""Bond terms from the bond graph (``gaff2_v4-candidate``)."""

import json
import math
from copy import deepcopy

import numpy as np
import pytest

from go_builder import bond_rules
from go_builder.bond_rules import huckel_bond_orders, parse_bond_rule
from go_builder.build import build_sheet
from go_builder.ff_v3 import DEFAULT_AMBER_PRESET, _resolve_reference_dir, assign_gaff2_v32
from go_builder.periodic_topology import build_v3_parmed_structure, export_periodic_amber
from go_builder.topology import prepare_amber

PRESET = "gaff2_v4-candidate"
RULE = (_resolve_reference_dir(PRESET) / "BOND_RULE.json").read_bytes()


def _sheet(nx, ny, periodic=True, seed=3, **groups):
    return build_sheet({"nx": nx, "ny": ny, "pbc": [periodic, periodic, False], "seed": seed, "groups": groups,
                        "clar": bool(groups)})  # fmt: skip


RELEASED = "gaff2_v3.2.1"  # source of the terms of phenol, ether, lactone and lactol
GROUPS = {"phenol": 1, "ether": 1, "lactone": 1, "lactol": 1}


def _mixed(periodic):
    """All four groups with epoxides, hydroxyls and carboxyls; on the rim of a pore when periodic."""
    recipe = {"nx": 7, "ny": 8, "holes": [{"size": 48}], "vacuum": 30, "seed": 1} if periodic else {"nx": 8, "ny": 8, "seed": 6}
    core = {"COOH": 1, "OH": 3, "epoxide": 4} if periodic else {"COOH": 1, "COO": 1, "OH": 4, "epoxide": 4}
    return build_sheet({**recipe, "pbc": [periodic, periodic, False], "groups": {**GROUPS, **core}, "clar": False})


def _relabelled(model):
    """Atoms in another order with new ids, bonds reversed, and the map from old to new ids."""
    order = np.random.default_rng(4).permutation(len(model["atoms"]))
    new_id = {model["atoms"][old]["id"]: i for i, old in enumerate(order, 1)}
    moved = deepcopy(model)
    moved["atoms"] = [{**moved["atoms"][old], "id": i} for i, old in enumerate(order, 1)]
    moved["bonds"] = [{**b, "a": new_id[b["b"]], "b": new_id[b["a"]], "image": [-v for v in b.get("image") or (0, 0, 0)]}
                      for b in reversed(moved["bonds"])]  # fmt: skip
    moved["metadata"] = {}
    return moved, new_id


def _bonds(model, preset=PRESET):
    """(r0, K) of each bond, keyed by the model's atom ids."""
    parm, _, meta = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    ids = meta["topology_index_to_model_id"]
    return {frozenset((ids[b.atom1.idx], ids[b.atom2.idx])): (b.type.req, b.type.k) for b in parm.bonds}, meta


def _close(a, b, tolerance=2e-6):
    assert a.keys() == b.keys()
    assert max(abs(a[k][0] - b[k][0]) for k in a) < tolerance
    assert max(abs(a[k][1] - b[k][1]) for k in a) < 1e-3


def test_huckel_textbook_values():
    ring = [(i, (i + 1) % 6) for i in range(6)]
    assert huckel_bond_orders(6, ring, kT=1e-3) == pytest.approx([2 / 3] * 6, abs=1e-9)
    butadiene = huckel_bond_orders(4, [(0, 1), (1, 2), (2, 3)], kT=1e-3)
    assert butadiene == pytest.approx([0.894427, 0.447214, 0.894427], abs=1e-6)


def test_graphene_bond_order_and_length():
    bonds, meta = _bonds(_sheet(6, 6))
    r0 = np.array([v[0] for v in bonds.values()])
    assert np.ptp(r0) < 2e-6
    # infinite graphene: P = 0.5249
    assert r0[0] == pytest.approx(1.39014 + 0.004557 - 0.2194266 * (0.52487 - 0.6), abs=2e-5)
    assert not meta["periodic_lattice_correction"]["applied"]


@pytest.mark.parametrize("groups", [False, True])
def test_mesh_equals_an_explicit_supercell(monkeypatch, groups):
    model = _relabelled(_mixed(True))[0] if groups else _sheet(4, 4, OH=2, epoxide=1)  # ids 1 to n
    one, meta = _bonds(model)
    nx, ny = (math.ceil(bond_rules.K_MESH_LENGTH_A / s) for s in meta["box_lengths_A"][:2])
    n, cell = len(model["atoms"]), np.array(model["cell"])
    big = deepcopy(model)
    big["cell"] = (cell * [[nx], [ny], [1]]).tolist()
    big["atoms"], big["bonds"] = [], []
    for p in range(nx):
        for q in range(ny):
            base = (p * ny + q) * n
            for a in model["atoms"]:
                big["atoms"].append({**deepcopy(a), "id": a["id"] + base, "resid": a["resid"] + p * ny * 999 + q * 999,
                                     "position": (np.array(a["position"]) + p * cell[0] + q * cell[1]).tolist()})  # fmt: skip
            for b in model["bonds"]:
                u, v, _ = b.get("image") or (0, 0, 0)
                other = ((p + u) % nx * ny + (q + v) % ny) * n
                big["bonds"].append({**b, "a": b["a"] + base, "b": b["b"] + other,
                                     "image": [(p + u) // nx, (q + v) // ny, 0]})  # fmt: skip
    big["metadata"] = {}
    monkeypatch.setattr(bond_rules, "K_MESH_LENGTH_A", 1.0)
    monkeypatch.setitem(huckel_bond_orders.__kwdefaults__, "mesh_length", 1.0)  # one k-point
    many, _ = _bonds(big)
    for pair, value in many.items():
        a, b = (1 + (i - 1) % n for i in pair)
        assert value[0] == pytest.approx(one[frozenset((a, b))][0], abs=2e-6)


@pytest.mark.parametrize("periodic", [True, False])
def test_atom_order_does_not_matter(periodic):
    model = _sheet(6, 6, periodic, OH=4, epoxide=3)
    reference, _ = _bonds(model)
    moved, new_id = _relabelled(model)
    found, _ = _bonds(moved)
    _close({frozenset(new_id[i] for i in k): v for k, v in reference.items()}, found)


@pytest.mark.parametrize("periodic", [True, False])
def test_atom_order_does_not_matter_with_edge_groups(periodic):
    """Bond terms, and every energy term on a distorted sheet."""
    from test_preset_numbers import _energies

    model = _mixed(periodic)
    rng = np.random.default_rng(2)
    for atom in model["atoms"]:
        atom["position"] = (np.array(atom["position"]) + rng.normal(0, 0.03, 3)).tolist()
    moved, new_id = _relabelled(model)
    reference, meta = _bonds(model)
    found, moved_meta = _bonds(moved)
    _close({frozenset(new_id[i] for i in k): v for k, v in reference.items()}, found)
    assert {k: v["n_bonds"] for k, v in meta["bond_rule"]["classes"].items()} == {
        k: v["n_bonds"] for k, v in moved_meta["bond_rule"]["classes"].items()}
    one, two = (_energies(build_v3_parmed_structure(m, preset=PRESET, allow_finite=True)[0]) for m in (model, moved))
    assert two == pytest.approx(one, abs=2e-3)


@pytest.mark.parametrize("periodic", [True, False])
def test_bonds_on_edge_groups_keep_the_released_terms(periodic):
    model = _mixed(periodic)
    new, assigned, meta = build_v3_parmed_structure(model, preset=PRESET, allow_finite=True)
    old, _, _ = build_v3_parmed_structure(model, preset=RELEASED, allow_finite=True)
    assert [(a.type, a.charge, a.name, a.residue.name) for a in new.atoms] == [
        (a.type, a.charge, a.name, a.residue.name) for a in old.atoms]
    group_types = {t for types in bond_rules.GROUP_TYPES.values() for t in types}
    shift = json.loads(RULE)["sp3_CC_shift_A"]["sp3-sp2"]
    seen = {"kept": 0, "ring-CH2": 0}
    for a, b in zip(new.bonds, old.bonds, strict=True):
        types = {a.atom1.type, a.atom2.type}
        assert types == {b.atom1.type, b.atom2.type}
        if types & group_types:
            lactone_ch2 = types in ({"g8", "ga"}, {"g8", "gb"})
            seen["ring-CH2" if lactone_ch2 else "kept"] += 1
            assert a.type.k == b.type.k
            assert a.type.req == pytest.approx(b.type.req + shift * lactone_ch2, abs=1e-6), types
    assert seen["kept"] > 20 and seen["ring-CH2"] == 1
    rule, elements = meta["bond_rule"], {a["id"]: a["element"] for a in assigned["atoms"]}
    counts = {k: v["n_bonds"] for k, v in rule["classes"].items() if k.startswith("group:")}
    assert counts.pop(bond_rules.LACTONE_CH2) == 1
    kinds = {a["id"]: a["atom_type"] for a in assigned["atoms"]}
    heavy = [b for b in assigned["bonds"] if "H" not in (elements[b["a"]], elements[b["b"]])]
    touching = sum(bool({kinds[b["a"]], kinds[b["b"]]} & group_types) for b in heavy)
    assert set(counts) == {f"group:{g}" for g in GROUPS} and sum(counts.values()) == touching - 1
    assert counts["group:phenol"] == 3  # C-O and two ring bonds
    notice = rule["bond_rule_notice"]
    assert f"{counts['group:ether']} bond(s) belong to ether groups" in notice and "CH2 of a lactone" in notice
    assert "The charges of phenol, ether, lactone bind water too weakly" in notice and "The lactol terms are provisional" in notice
    assert not meta["periodic_lattice_correction"]["applied"]


def test_a_group_carbon_belongs_to_the_pi_network():
    """Phenol: the four ring bonds away from C-OH have the bond order of benzene, 2/3."""
    rule = parse_bond_rule(RULE)
    elements, types = ["C"] * 6 + ["O", "H"], ["g2"] + ["gb"] * 5 + ["g3", "g4"]
    bonds = [(i, (i + 1) % 6, (0, 0, 0)) for i in range(6)] + [(0, 6, (0, 0, 0)), (6, 7, (0, 0, 0))]
    terms = bond_rules.bond_adjustments(elements, types, bonds, rule)
    kept = ("group:phenol", 0.0, 1.0)
    assert (terms[0], terms[5], terms[6], terms[7]) == (kept, kept, kept, ("type", 0.0, 1.0))
    arom = rule["aromatic_CC"]
    wanted = arom["offset_A"] + arom["slope_A"] * (2 / 3 - arom["reference_order"])
    assert [t[1] for t in terms[1:5]] == pytest.approx([wanted] * 4, abs=1e-6)


def test_a_bond_between_two_groups_is_counted_once():
    terms = bond_rules.bond_adjustments(["C", "C"], ["g5", "g2"], [(0, 1, (0, 0, 0))], parse_bond_rule(RULE))
    assert terms == [("group:phenol", 0.0, 1.0)]


def test_sheets_without_edge_groups_keep_unrounded_charges():
    """gaff2_v3.2 rounds the charges around COO- to six decimals; the candidate does so only with those groups."""
    model = _sheet(6, 6, False, OH=2, epoxide=1, COO=1)
    new, old = (build_v3_parmed_structure(model, preset=p, allow_finite=True)[0] for p in (PRESET, DEFAULT_AMBER_PRESET))
    assert [(a.type, a.charge, a.residue.name) for a in new.atoms] == [(a.type, a.charge, a.residue.name) for a in old.atoms]
    rounded = [a["charge"] for a in assign_gaff2_v32(model)["atoms"]]
    assert sorted(rounded) != sorted(a.charge for a in new.atoms)


def test_grafted_sheets_stay_refused(tmp_path):
    model = _sheet(5, 5, False, OH=2, phenol=1)
    model["metadata"]["requires_parameterization"] = True
    with pytest.raises(ValueError, match="[Jj]unction|graft"):
        build_v3_parmed_structure(model, preset=PRESET, allow_finite=True)
    with pytest.raises(ValueError, match="cannot be used for grafted sheets"):
        prepare_amber(model, tmp_path / "x", preset=PRESET, parameter_templates={"provenance": "none"})


def test_finite_and_periodic_share_the_values():
    """A cell face crossed by a finite molecule changes nothing; the middle of a flake tends to graphene."""
    flake = _sheet(10, 10, False)
    finite, _ = _bonds(flake)
    adjacency = {}
    for b in flake["bonds"]:
        adjacency.setdefault(b["a"], set()).add(b["b"])
        adjacency.setdefault(b["b"], set()).add(b["a"])
    centre = np.mean([a["position"] for a in flake["atoms"]], axis=0)
    middle = min(flake["atoms"], key=lambda a: math.dist(a["position"], centre))["id"]
    mean = np.mean([finite[frozenset((middle, k))][0] for k in adjacency[middle]])
    graphene = next(iter(_bonds(_sheet(6, 6))[0].values()))[0]
    assert mean == pytest.approx(graphene, abs=2e-3)


def test_winding_ignores_faces_crossed_by_finite_networks():
    ring = [(i, (i + 1) % 6) for i in range(6)]
    images = np.zeros((6, 2), int)
    images[1], images[4] = (1, 0), (-1, 0)  # out through one face and back
    assert huckel_bond_orders(6, ring, images, (9.0, 9.0)) == pytest.approx(huckel_bond_orders(6, ring), abs=1e-12)


def test_no_aromatic_bond_left():
    elements, types = ["C", "C", "O", "H"], ["g6", "g6", "gm", "gw"]
    terms = bond_rules.bond_adjustments(elements, types, [(0, 1, (0, 0, 0)), (1, 2, (0, 0, 0)), (2, 3, (0, 0, 0))],
                                        parse_bond_rule(RULE))  # fmt: skip
    assert [t[0] for t in terms] == ["type"] * 3
    assert huckel_bond_orders(3, []).size == 0


def test_epoxide_classes_and_colours():
    def classes(model):
        return _bonds(model)[1]["bond_rule"]["classes"]

    alone = classes(_sheet(10, 8, epoxide=1))
    assert {k for k in alone if k.startswith("epoxide_CC")} == {"epoxide_CC:isolated"}
    crowded = classes(_sheet(6, 4, epoxide=6, OH=4))
    assert sum(v["n_bonds"] for k, v in crowded.items() if k.startswith("epoxide_CC")) == 6
    assert "epoxide_CC:isolated" not in crowded


def test_hydroxyl_classes_follow_the_oxygenated_neighbours():
    """Carbon 0 carries OH and touches 0, 1, 2 or 3 carbons with OH."""
    rule = parse_bond_rule(RULE)
    for n, key in enumerate(("no_neighbour", "one_neighbour", "crowded", "crowded")):
        elements, bonds = ["C", "O", "H", "C", "C", "C"], [(0, 1), (1, 2), (0, 3), (0, 4), (0, 5)]
        for k in range(3, 3 + n):  # OH and two hydrogens make the neighbour sp3
            m = len(elements)
            elements += ["O", "H", "H", "H"]
            bonds += [(k, m), (m, m + 1), (k, m + 2), (k, m + 3)]
        terms = bond_rules.bond_adjustments(elements, ["x"] * len(elements), [(*b, (0, 0, 0)) for b in bonds], rule)
        assert terms[0] == (f"hydroxyl_CO:{key}", rule["hydroxyl_CO_shift_A"][key], 1.0)


def test_carbonyl_beside_sp3_is_left_alone_and_reported():
    """C(=O) bonded to an epoxide carbon: base length, not a neighbour, and a notice."""
    elements, bonds = ["C", "C", "O", "C", "O", "C", "C", "C"], [(0, 1), (0, 2), (1, 2), (0, 3), (3, 4), (0, 5), (1, 6), (1, 7)]
    terms = bond_rules.bond_adjustments(elements, ["x"] * 8, [(*b, (0, 0, 0)) for b in bonds], parse_bond_rule(RULE))
    assert terms[0][0] == "epoxide_CC:isolated"
    assert terms[3] == (bond_rules.CARBONYL, 0.0, 1.0)
    recipe = {"nx": 4, "ny": 12, "pbc": [False] * 3, "seed": 219247, "clar": False,
              "holes": [{"size": 24, "seed_atom": 38}], "groups": {"OH": 13, "carbonyl": 1}}  # fmt: skip
    rule = _bonds(build_sheet(recipe))[1]["bond_rule"]
    assert rule["classes"][bond_rules.CARBONYL]["n_bonds"] >= 1 and "C=O" in rule["bond_rule_notice"]
    assert "bond_rule_notice" not in _bonds(_sheet(6, 6, OH=2))[1]["bond_rule"]


@pytest.mark.parametrize("kind,hydrogens", [("epoxide_eph", 1), ("epoxide_ept", 2)])
def test_edge_epoxides_keep_the_default_values(kind, hydrogens):
    """Three bonds of the ring as in the default preset; the class is reported."""
    model = _sheet(6, 6, False, **{kind: 1})
    new, meta = _bonds(model)
    old, _ = _bonds(model, DEFAULT_AMBER_PRESET)
    element = {a["id"]: a["element"] for a in model["atoms"]}
    near = {}
    for pair in new:
        for i in pair:
            near.setdefault(i, set()).update(pair - {i})
    (oxygen,) = [i for i, e in element.items() if e == "O"]
    a, b = near[oxygen]
    assert sum(element[k] == "H" for c in (a, b) for k in near[c]) == hydrogens
    for pair in ((a, b), (a, oxygen), (b, oxygen)):
        assert new[frozenset(pair)] == old[frozenset(pair)]
    assert meta["bond_rule"]["classes"][bond_rules.EDGE_EPOXIDE]["n_bonds"] == 3
    assert "edge epoxides" in meta["bond_rule"]["bond_rule_notice"]


@pytest.mark.parametrize("damage,message", [
    (lambda r: r.pop("sp3_CC_shift_A"), "sp3_CC_shift_A"),
    (lambda r: r["epoxide_CC"].pop("crowded"), "epoxide_CC"),
    (lambda r: r["aromatic_CC"].update(slope_A=float("nan")), "finite"),
    (lambda r: r["aromatic_CC"].update(slope_A="0.1"), "finite"),
    (lambda r: r["epoxide_CC"]["crowded"].update(k_factor=0), "positive"),
    (lambda r: r.update(extra=1), "unknown"),
    (lambda r: r.update(rule="other"), "Unknown"),
])  # fmt: skip
def test_a_damaged_rule_is_refused(damage, message):
    rule = json.loads(RULE)
    damage(rule)
    with pytest.raises(ValueError, match=message):
        parse_bond_rule(rule)


def test_candidate_differs_from_the_default_only_where_declared():
    """Against gaff2_v3.2.1: title and one angle class in the frcmod, same charges and libraries.
    Against the default preset: all its rows, and the same types and charges on a sheet."""
    ours, released, default = (_resolve_reference_dir(p) for p in (PRESET, RELEASED, DEFAULT_AMBER_PRESET))
    pairs = zip((ours / f"GO_{PRESET}.frcmod").read_text().splitlines()[1:],
                (released / f"GO_{RELEASED}.frcmod").read_text().splitlines()[1:], strict=True)  # fmt: skip
    changed = [new.split()[:3] for new, old in pairs if new != old]
    assert len(changed) == 24
    for types, k, theta in changed:
        first, centre, last = types.split("-")
        assert {first, centre, last} <= {"gx", "gy", "gz", "ge"} and centre not in (first, last)
        assert (float(k), float(theta)) == (31.13, 115.013)
    rows = iter((released / f"GO_{RELEASED}.frcmod").read_text().splitlines()[1:])
    assert all(r in rows for r in (default / f"GO_{DEFAULT_AMBER_PRESET}.frcmod").read_text().splitlines()[1:])
    for source in (released / "L0_v2_v32_charges.json", *released.glob("*.lib")):
        assert (ours / source.name.replace(RELEASED, PRESET)).read_bytes() == source.read_bytes()
    sheet = _sheet(6, 6, OH=4, epoxide=3)
    new, old = (build_v3_parmed_structure(sheet, preset=p)[0] for p in (PRESET, DEFAULT_AMBER_PRESET))
    assert [(a.type, a.charge) for a in new.atoms] == [(a.type, a.charge) for a in old.atoms]


def test_candidate_is_announced_and_never_the_default(tmp_path):
    assert PRESET != DEFAULT_AMBER_PRESET
    result = export_periodic_amber(_sheet(6, 6, OH=2, epoxide=2), tmp_path / "p", preset=PRESET)
    assert "candidate" in result["preset_notice"] and result["bond_rule"]["applied"]
    finite = _sheet(5, 5, False, OH=2)
    done = prepare_amber(finite, tmp_path / "f", run=True, preset=PRESET)
    assert done["writer"] == "direct" and done["bond_rule"]["applied"]
    inputs = prepare_amber(finite, tmp_path / "leap", preset=PRESET)
    assert not inputs["parameterized"] and "bond by bond" in inputs["bond_rule_limitation"]
    assert "saveAmberParm" not in (tmp_path / "leap" / "tleap.in").read_text()
    mixed = prepare_amber(_mixed(False), tmp_path / "groups", run=True, preset=PRESET)
    assert "The lactol terms are provisional" in mixed["bond_rule"]["bond_rule_notice"]
    assert not prepare_amber(_mixed(False), tmp_path / "groups_leap", preset=PRESET)["parameterized"]
