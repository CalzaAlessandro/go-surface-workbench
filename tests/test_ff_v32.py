"""gaff2_v3.2: the frozen v3.1 preset plus the provisional edge lactol."""

import shutil

import pytest

from go_builder.build import build_sheet
from go_builder.ff_v3 import (
    DEFAULT_V31_REFERENCE,
    DEFAULT_V32_REFERENCE,
    assign_gaff2_v3,
    assign_gaff2_v31,
    assign_gaff2_v32,
    resolve_force_field_preset,
    verify_v32_bundle,
)
from go_builder.periodic_topology import build_v3_parmed_structure
from go_builder.recommend import force_field_advice
from go_builder.topology import prepare_amber

LACTOL_SHEET = {"nx": 9, "ny": 9, "groups": {"lactol": 3, "OH": 6, "epoxide": 6, "COO": 2, "carbonyl": 2}, "seed": 2, "clar": False}
EDGE_SHEET = {"nx": 9, "ny": 9, "groups": {"phenol": 3, "ether": 1, "lactone": 1, "OH": 6, "epoxide": 6, "COO": 2}, "seed": 4, "clar": False}


def test_v32_bundle_keeps_v31_verbatim():
    bundle = verify_v32_bundle()
    assert bundle["provenance"]["preset_id"] == "gaff2_v3.2"
    assert bundle["provenance"]["status"] == "provisional_edge_lactol"
    assert resolve_force_field_preset("v3.2") == "gaff2_v3.2"
    for old in DEFAULT_V31_REFERENCE.glob("*.lib"):
        new = DEFAULT_V32_REFERENCE / old.name.replace("v3.1", "v3.2")
        assert new.read_bytes() == old.read_bytes()
    parent = (DEFAULT_V31_REFERENCE / "GO_gaff2_v3.1.frcmod").read_text().splitlines()[1:]
    child = set((DEFAULT_V32_REFERENCE / "GO_gaff2_v3.2.frcmod").read_text().splitlines())
    assert not [line for line in parent if line not in child]


def test_lactol_sheet_is_assigned_with_neutral_residues():
    model = build_sheet(LACTOL_SHEET)
    assigned = assign_gaff2_v32(model)
    total = sum(a["charge"] for a in assigned["atoms"])
    assert total == pytest.approx(sum(a.get("formal_charge", 0) for a in model["atoms"]), abs=1e-5)
    residues = {}
    for atom in assigned["atoms"]:
        if atom["resname"] == "LL5":
            residues.setdefault(atom["resid"], []).append(atom)
    assert len(residues) == 3
    for atoms in residues.values():
        assert sorted(a["name"] for a in atoms) == sorted(["CI", "CJ", "CL", "OS", "C8", "H9", "HA", "OL", "HO", "HL"])
        assert {a["atom_type"] for a in atoms} == {"gb", "k1", "k2", "k3", "k4", "k5", "k6", "k7"}
    assert assigned["metadata"]["force_field"]["preset"] == "gaff2_v3.2"


def test_older_presets_still_reject_the_lactol():
    model = build_sheet(LACTOL_SHEET)
    for assign in (assign_gaff2_v3, assign_gaff2_v31):
        with pytest.raises(ValueError, match="gaff2_v3.2"):
            assign(model)


@pytest.mark.parametrize("spec", [EDGE_SHEET, {"nx": 8, "ny": 8, "groups": {"OH": 6, "epoxide": 6, "COOH": 2}, "seed": 7, "clar": False}])
def test_lactol_free_sheets_are_unchanged_from_v31(spec):
    model = build_sheet(spec)
    old, new = assign_gaff2_v31(model), assign_gaff2_v32(model)
    for a, b in zip(old["atoms"], new["atoms"], strict=True):
        assert (a["atom_type"], a["charge"], a["name"], a["resname"]) == (b["atom_type"], b["charge"], b["name"], b["resname"])


def test_direct_topology_covers_lactol_next_to_other_groups():
    for seed in range(1, 6):
        model = build_sheet({**LACTOL_SHEET, "seed": seed})
        parm, _, _ = build_v3_parmed_structure(model, preset="gaff2_v3.2", allow_finite=True)
        assert len(parm.atoms) == len(model["atoms"])


@pytest.mark.skipif(shutil.which("tleap") is None, reason="AmberTools tleap not installed")
def test_leap_builds_lactol_sheets(tmp_path):
    for seed in (1, 2):
        result = prepare_amber(build_sheet({**LACTOL_SHEET, "seed": seed}), tmp_path / str(seed), preset="gaff2_v3.2", run=True)
        assert result["preset"] == "gaff2_v3.2"


def test_every_carbon_type_can_neighbour_a_lactol_ipso_carbon():
    lines = (DEFAULT_V32_REFERENCE / "GO_gaff2_v3.2.frcmod").read_text().split("\nANGLE\n")[1].split("\n\n")[0]
    angles = {tuple(part.strip() for part in line[:8].split("-")) for line in lines.splitlines()}
    for x in ("ga", "gb", "gc", "gd", "gk", "gl", "g2", "g5", "gv", "g6", "gx", "gy", "gz", "ge", "g8", "k1", "k6"):
        for k in ("k1", "k6"):
            assert (x, "gb", k) in angles or (k, "gb", x) in angles, (x, k)


def _embedded(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    xyz = mol.GetConformer().GetPositions()
    atoms = [{"id": a.GetIdx() + 1, "element": a.GetSymbol(), "formal_charge": 0, "metadata": {},
              "name": f"{a.GetSymbol()}{a.GetIdx() + 1}", "resname": "MOD", "resid": 1,
              "position": xyz[a.GetIdx()].tolist()} for a in mol.GetAtoms()]
    bonds = [{"a": b.GetBeginAtomIdx() + 1, "b": b.GetEndAtomIdx() + 1, "order": b.GetBondTypeAsDouble()}
             for b in mol.GetBonds()]
    return {"schema_version": 1, "name": "fused", "pbc": [False] * 3, "cell": None, "atoms": atoms, "bonds": bonds, "metadata": {}}


def test_lactol_fused_next_to_a_lactone_is_parameterized():
    parm, assigned, _ = build_v3_parmed_structure(
        _embedded("OC1OCC2=C1COC(=O)C2=C3C=CC=C3"), preset="gaff2_v3.2", allow_finite=True
    )
    assert {"LL5", "LA5"} <= {a["resname"] for a in assigned["atoms"]}


def test_a_lactol_does_not_change_how_a_carboxylate_is_charged():
    spec = {"nx": 9, "ny": 9, "groups": {"COO": 2, "OH": 4}, "seed": 6, "clar": False}
    plain = build_sheet(spec)
    old = assign_gaff2_v3(plain)
    new = assign_gaff2_v32(plain)
    assert [a["charge"] for a in new["atoms"]] == pytest.approx([a["charge"] for a in old["atoms"]], abs=2e-6)
    mixed = assign_gaff2_v32(build_sheet({**spec, "groups": {**spec["groups"], "lactol": 1}}))
    anchors = [a["charge"] for a in mixed["atoms"] if a["metadata"].get("v3_role") == "COO_anchor"]
    reference = [a["charge"] for a in old["atoms"] if a["metadata"].get("v3_role") == "COO_anchor"]
    assert anchors == pytest.approx(reference, abs=0.02)


def test_advice_points_to_the_provisional_preset():
    model = build_sheet(LACTOL_SHEET)
    lines = "\n".join(force_field_advice(model, {}))
    assert "gaff2_v3.2" in lines and "provisional" in lines


@pytest.mark.parametrize("preset", ["gaff2_v3", "gaff2_v3.1", "gaff2_v3.2"])
def test_any_two_lattice_carbons_can_be_neighbours(preset):
    """Bonds, angles and torsion centres for every combination of lattice carbon types."""
    from go_builder.periodic_topology import load_v3_frcmod_parameters

    parameters = load_v3_frcmod_parameters(preset=preset)
    lattice = ["ga", "gb", "gk", "g6", "gx", "gy", "gz", "ge"] + ([] if preset == "gaff2_v3" else ["g2", "g5", "gv"])
    pairs = {tuple(sorted((a, b))) for a in lattice for b in lattice}
    assert not pairs - set(parameters["bonds"])
    assert not pairs - set(parameters["dihe_wildcard"])
    angles = {(min(a, c), b, max(a, c)) for a in lattice for b in lattice for c in lattice}
    assert not angles - set(parameters["angles"])


@pytest.mark.parametrize("seed", [41, 700])
def test_pore_rims_with_mixed_groups_have_every_term(seed):
    spec = {"nx": 12, "ny": 12, "vacancies": 8, "seed": seed, "clar": False,
            "groups": {"carbonyl": 6, "COO": 4, "phenol": 4, "COOH": 2, "OH": 8, "epoxide": 8, "lactol": 1}}
    parm, assigned, _ = build_v3_parmed_structure(build_sheet(spec), preset="gaff2_v3.2", allow_finite=True)
    assert len(parm.atoms) == len(assigned["atoms"])
