"""Residue and atom names of grafted molecules, and where the epoxide hydrogen ends up."""

from collections import OrderedDict

import pytest

from go_builder.build import build_sheet


def graft(spec, ph=7.0, **extra):
    recipe = {"nx": 12, "ny": 12, "groups": {"epoxide": 4, "OH": 4}, "seed": 3, "clar": False, "ph": ph,
              "functionalize": [{"count": 1, **spec, **extra}]}
    model = build_sheet(recipe)
    event = next(e for e in model["metadata"]["events"] if e.get("operation") == "open_epoxide")
    members = set(event["fragment_atom_mapping"].values()) - {event["transferred_hydrogen_id"]}
    residues = OrderedDict()
    for atom in model["atoms"]:
        if atom["id"] in members:
            residues.setdefault((atom["resid"], atom["resname"]), []).append(atom["name"])
    keys = [(a["resid"], a["name"]) for a in model["atoms"]]
    assert len(keys) == len(set(keys))
    return model, event, [(name, atoms) for (_, name), atoms in residues.items()]


def test_epoxide_hydrogen_belongs_to_the_junction_residue():
    model, event, _ = graft({"amino_acid": "LYS"})
    atoms = {a["id"]: a for a in model["atoms"]}
    hydrogen, oxygen = atoms[event["transferred_hydrogen_id"]], atoms[event["oxygen_id"]]
    assert (hydrogen["resid"], hydrogen["resname"]) == (oxygen["resid"], oxygen["resname"]) == (oxygen["resid"], "OPN")
    assert hydrogen["name"] == "HO"


def test_amino_acid_residue_uses_pdb_names_with_oxt_after_o():
    _, _, residues = graft({"amino_acid": "ARG"})
    (name, atoms), = residues
    assert name == "ARG"
    assert {"N", "CA", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2", "C", "O", "OXT", "HE", "HH11", "HH22"} <= set(atoms)
    assert atoms.index("OXT") == atoms.index("O") + 1


def test_peptide_is_one_residue_per_amino_acid():
    _, _, residues = graft({"peptide": "Met-Lys-Ala"})
    assert [name for name, _ in residues] == ["MET", "LYS", "ALA"]
    assert "OXT" in residues[-1][1] and "OXT" not in residues[0][1]


@pytest.mark.parametrize(("ph", "expected"), [(5.0, "HIP"), (9.0, "HIE")])
def test_histidine_name_follows_the_built_protonation(ph, expected):
    _, _, residues = graft({"amino_acid": "HIS"}, ph=ph)
    assert residues[0][0] == expected


def test_reagents_get_their_own_code():
    _, _, residues = graft({"reagent": "PEG4-NH2"})
    assert [name for name, _ in residues] == ["PEG"]


def test_serine_grafted_through_its_oxygen_keeps_backbone_names():
    _, _, residues = graft({"peptide": "Met-Ser-Ala", "attach": 2})
    serine = next(atoms for name, atoms in residues if name == "SER")
    assert {"N", "CA", "CB", "OG", "C", "O"} <= set(serine)


@pytest.mark.parametrize("last", ["Asn", "Gln"])
def test_amide_cap_is_taken_from_the_backbone_not_the_side_chain(last):
    _, _, residues = graft({"peptide": f"Met-{last}", "c_term": "amide"})
    assert [name for name, _ in residues] == ["MET", last.upper(), "NHE"]
    side = {"Asn": "ND2", "Gln": "NE2"}[last]
    assert {"N", "CA", "C", "O", side} <= set(residues[1][1])


def test_reserved_residue_names_are_refused_for_supplied_molecules():
    from go_builder.graft_residues import _fallback_code

    with pytest.raises(ValueError, match="reserved"):
        _fallback_code({"metadata": {"residue_name": "HYD"}})
    assert _fallback_code({"metadata": {"residue_name": "dye"}}) == "DYE"
