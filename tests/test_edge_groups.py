"""Lactol edge groups and hole rims as edges."""

from collections import Counter

import numpy as np
import pytest

from go_builder.build import build_sheet
from go_builder.ff_v3 import assign_gaff2_v3, assign_gaff2_v31
from go_builder.model import adjacency, assert_export_ready

PORE = {
    "lx_nm": 7.0,
    "ly_nm": 7.0,
    "pbc": [True, True, False],
    "seed": 5,
    "holes": [{"center": [34.0, 34.0], "radius": 12.0}],
}


def test_lactol_is_a_five_ring_hemiacetal_and_cannot_be_exported():
    out = build_sheet({"nx": 6, "ny": 6, "groups": {"lactol": 3}, "seed": 2})
    assert assert_export_ready(out)["clash_count"] == 0
    atoms = {a["id"]: a for a in out["atoms"]}
    ns = adjacency(out)
    for group in out["metadata"]["groups"]:
        members = [atoms[i] for i in group["atom_ids"] if i not in group["site_ids"]]
        assert Counter(a["element"] for a in members) == Counter(C=2, O=2, H=4)
        anomeric = [
            a for a in members
            if a["element"] == "C" and sum(atoms[j]["element"] == "O" for j, _, _ in ns[a["id"]]) == 2
        ]  # fmt: skip
        assert len(anomeric) == 1 and len(ns[anomeric[0]["id"]]) == 4
    for assign in (assign_gaff2_v3, assign_gaff2_v31):
        with pytest.raises(ValueError, match="Lactol"):
            assign(out)


def test_lactol_hydroxyl_uses_the_requested_face():
    for faces, sign in (("up", 1), ("down", -1)):
        out = build_sheet({"nx": 6, "ny": 6, "groups": {"lactol": 2}, "faces": faces, "seed": 3})
        atoms = {a["id"]: a for a in out["atoms"]}
        for group in out["metadata"]["groups"]:
            hydroxyl = next(atoms[i] for i in group["atom_ids"] if atoms[i]["name"] == "OL")
            sheet = np.mean([atoms[i]["position"][2] for i in group["site_ids"]])
            assert sign * (hydroxyl["position"][2] - sheet) > 0.8


def test_edge_groups_go_on_hole_rims_and_point_into_the_pore():
    groups = {"COOH": 1, "carbonyl": 2, "phenol": 2, "ether": 1, "lactone": 1, "lactol": 2, "epoxide_ept": 1}
    out = build_sheet({**PORE, "groups": groups})
    assert Counter(g["type"] for g in out["metadata"]["groups"]) == Counter(groups)
    assert assert_export_ready(out)["clash_count"] == 0
    bare = build_sheet(PORE)
    ns = adjacency(bare)
    element = {a["id"]: a["element"] for a in bare["atoms"]}
    rim = {i for i, n in ns.items() if element[i] == "C" and sum(element[j] == "C" for j, _, _ in n) == 2}
    atoms = {a["id"]: a for a in out["atoms"]}
    distance = lambda i: np.linalg.norm(np.array(atoms[i]["position"][:2]) - 34.0)
    for group in out["metadata"]["groups"]:
        assert set(group["site_ids"]) <= rim
        added = [i for i in group["atom_ids"] if i not in group["site_ids"] and atoms[i]["element"] != "H"]
        assert np.mean([distance(i) for i in added]) < np.mean([distance(i) for i in group["site_ids"]])
