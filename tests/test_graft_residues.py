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


def test_pdb_of_a_grafted_sheet_keeps_every_residue_contiguous(tmp_path):
    from parmed import load_file

    from go_builder.model import write_pdb

    model, _, _ = graft({"peptide": "Met-Lys-Ala"})
    write_pdb(model, tmp_path / "g.pdb", allow_undercoordinated=True)
    residues = load_file(str(tmp_path / "g.pdb")).residues
    assert len(residues) == len({(a["resid"], a["resname"]) for a in model["atoms"]})
    assert [r.name for r in residues if r.name in ("MET", "LYS", "ALA")] == ["MET", "LYS", "ALA"]
    assert sum(r.name == "OPN" for r in residues) == 1
    lines = (tmp_path / "g.pdb").read_text().splitlines()
    serials = [int(line[6:11]) for line in lines if line.startswith("HETATM")]
    assert serials == list(range(1, len(model["atoms"]) + 1))
    pairs = {(int(line[6:11]), int(line[k : k + 5])) for line in lines if line.startswith("CONECT")
             for k in range(11, len(line), 5)}  # fmt: skip
    assert len(pairs) == 2 * len(model["bonds"])
    position = {int(line[6:11]): tuple(float(line[k : k + 8]) for k in (30, 38, 46)) for line in lines if line.startswith("HETATM")}
    by_xyz = {tuple(round(v, 3) for v in a["position"]): a["id"] for a in model["atoms"]}
    bonded = {frozenset((b["a"], b["b"])) for b in model["bonds"]}
    assert all(frozenset((by_xyz[position[i]], by_xyz[position[j]])) in bonded for i, j in pairs)


def test_terminal_hydrogen_names_follow_the_protein_library():
    _, _, residues = graft({"peptide": "Met-Ala", "c_term": "amide"})
    cap = next(atoms for name, atoms in residues if name == "NHE")
    assert sorted(cap) == ["HN1", "HN2", "N"]
    _, _, residues = graft({"peptide": "Pro-Lys-Ala", "attach": 2})
    proline = next(atoms for name, atoms in residues if name == "PRO")
    assert {"H2", "H3"} <= set(proline) and "H1" not in proline


@pytest.mark.parametrize("step", [{"amino_acid": "GLY"}, {"peptide": "Gly-Ala"}])
def test_pdb_readers_do_not_join_neighbouring_grafts(tmp_path, step):
    from parmed import load_file

    from go_builder.model import write_pdb

    model = build_sheet({"nx": 12, "ny": 12, "groups": {"epoxide": 6, "OH": 4}, "seed": 3, "clar": False,
                         "functionalize": [{"count": 2, **step}]})  # fmt: skip
    write_pdb(model, tmp_path / "two.pdb", allow_undercoordinated=True)
    structure = load_file(str(tmp_path / "two.pdb"))
    assert len(structure.bonds) == len(model["bonds"])
    assert len(structure.residues) == len({(a["resid"], a["resname"]) for a in model["atoms"]})


@pytest.mark.parametrize("move_hydrogen_back", [False, True])
def test_pdb_never_cuts_a_hydrogen_off_its_residue(tmp_path, move_hydrogen_back):
    from parmed import load_file

    from go_builder.model import write_pdb

    model = build_sheet({"nx": 12, "ny": 12, "groups": {"epoxide": 6, "OH": 4}, "seed": 3, "clar": False,
                         "functionalize": [{"count": 2, "peptide": "Gly-Ala", "protonate_junction": True}]})  # fmt: skip
    if move_hydrogen_back:  # as in files written before 0.3.0: the epoxide hydrogen still sits in the graft residue
        atoms = {a["id"]: a for a in model["atoms"]}
        for event in (e for e in model["metadata"]["events"] if "fragment_atom_mapping" in e):
            donor = atoms[event["attachment_id"]]
            atoms[event["transferred_hydrogen_id"]].update(resid=donor["resid"], resname=donor["resname"], name="HZZ")
    write_pdb(model, tmp_path / "p.pdb", allow_undercoordinated=True)
    structure = load_file(str(tmp_path / "p.pdb"))
    assert len(structure.residues) == len({(a["resid"], a["resname"]) for a in model["atoms"]})
    assert len(structure.bonds) == len(model["bonds"])


def test_side_chain_grafted_peptide_is_listed_in_sequence_order(tmp_path):
    from go_builder.model import write_pdb

    model, _, residues = graft({"peptide": "Met-Ser-Ala", "attach": 2})
    assert [name for name, _ in residues] == ["MET", "SER", "ALA"]
    write_pdb(model, tmp_path / "s.pdb", allow_undercoordinated=True)
    names = [line[17:20] for line in (tmp_path / "s.pdb").read_text().splitlines() if line.startswith("HETATM")]
    order = [name for k, name in enumerate(names) if k == 0 or name != names[k - 1]]
    assert order[-3:] == ["MET", "SER", "ALA"]
    openmm = pytest.importorskip("openmm.app")
    assert openmm.PDBFile(str(tmp_path / "s.pdb")).topology.getNumBonds() == len(model["bonds"])
