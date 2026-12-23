"""Costs that only show on sheets of thousands of atoms."""

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from go_builder import electronic
from go_builder.build import build_sheet
from go_builder.electronic import analyze_aromatic_electronic_structure


@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("recipe", [
    {"nx": 8, "ny": 8, "pbc": [False] * 3, "groups": {"OH": 21, "epoxide": 8}},
    {"nx": 8, "ny": 8, "pbc": [True, True, False], "groups": {"OH": 30}},
    {"nx": 9, "ny": 9, "pbc": [False] * 3, "vacancies": [100, 160, 161], "groups": {"OH": 5}},
])  # fmt: skip
def test_kekule_count_equals_scipy(recipe, seed):
    model = build_sheet({**recipe, "seed": seed, "clar": False})
    found = analyze_aromatic_electronic_structure(model, compute_huckel=False)
    element = {a["id"]: a["element"] for a in model["atoms"]}
    side = {a["id"]: a["metadata"].get("sublattice") for a in model["atoms"]}
    oxidised = {i for b in model["bonds"] for i in (b["a"], b["b"])
                if "O" in (element[b["a"]], element[b["b"]])}  # fmt: skip
    pairs = [(b["a"], b["b"]) for b in model["bonds"]
             if side[b["a"]] is not None and side[b["b"]] is not None and not {b["a"], b["b"]} & oxidised]  # fmt: skip
    rows, cols = zip(*(p if side[p[0]] == 0 else p[::-1] for p in pairs), strict=True)
    n = max(a["id"] for a in model["atoms"]) + 1
    matched = maximum_bipartite_matching(csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)))
    assert found["bipartite"] and found["kekule_matched_bonds"] == (matched >= 0).sum()
    assert found["kekule_perfect"] == (2 * found["kekule_matched_bonds"] == found["n_aromatic_sp2_carbons"])


def test_kekule_count_does_not_use_the_scipy_matching(monkeypatch):
    """It was still running after eight minutes on a finite sheet of 15,000 atoms with O/C 0.05."""
    monkeypatch.setattr(electronic, "maximum_bipartite_matching", None)
    model = build_sheet({"nx": 8, "ny": 8, "pbc": [False] * 3, "seed": 0, "clar": False, "groups": {"OH": 9}})
    assert analyze_aromatic_electronic_structure(model, compute_huckel=False)["kekule_matched_bonds"]
