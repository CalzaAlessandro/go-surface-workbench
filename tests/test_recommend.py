"""Recommended settings and sp2-network descriptors."""

from go_builder.build import build_sheet
from go_builder.model import _sp2_connectivity, adjacency, compute_chemistry_summary
from go_builder.recommend import recommended_settings

FINITE = {"nx": 6, "ny": 6, "seed": 17}
PERIODIC = {"nx": 8, "ny": 8, "seed": 3, "pbc": [True, True, False], "vacuum": 30}


def _summary(recipe):
    model = build_sheet(recipe)
    return model, compute_chemistry_summary(model)


def test_pristine_sheets_percolate_both_axes_without_a_boundary():
    for recipe in (FINITE, PERIODIC):
        _, chemistry = _summary(recipe)
        assert chemistry["sp2_domains"]["percolates"] == {"x": True, "y": True}
        assert chemistry["sp2_domains"]["sp2_sp3_boundary_bonds"] == 0


def test_periodic_percolation_means_wrapping_not_touching_edges():
    model = build_sheet(PERIODIC)
    by_id = {a["id"]: a for a in model["atoms"]}
    carbons = [a["id"] for a in model["atoms"] if a["element"] == "C"]
    width = model["cell"][0][0]
    # Oxidize a stripe in the middle of x: the rest stays joined through the boundary but cannot close on itself.
    stripe = {i for i in carbons if abs(by_id[i]["position"][0] - width / 2.0) < 2.0}
    spans, boundary = _sp2_connectivity(model, by_id, adjacency(model), set(carbons) - stripe, stripe)
    assert spans == {"x": False, "y": True}
    assert boundary > 0


def test_boundary_bonds_count_sp2_neighbours_of_an_oxidized_pair():
    _, chemistry = _summary({**PERIODIC, "groups": {"epoxide": 1}})
    assert chemistry["sp2_domains"]["sp2_sp3_boundary_bonds"] == 4


def test_advice_follows_periodicity_oxidation_and_edge_motifs():
    model, chemistry = _summary({**PERIODIC, "groups": {"OH": 4, "epoxide": 3}})
    text = "\n".join(recommended_settings(model, chemistry))
    assert "semiisotropic" in text and "covalently periodic sheet" in text and "--pmemd-periodic strip" in text and "30 A per side" in text
    model, chemistry = _summary({**FINITE, "groups": {"OH": 28, "epoxide": 12}})
    assert chemistry["o_over_c"] >= 0.25
    text = "\n".join(recommended_settings(model, chemistry))
    assert "isotropic (Amber ntp=1" in text and "semiisotropic" not in text
    assert "charge errors against QM grow with oxidation" in text
