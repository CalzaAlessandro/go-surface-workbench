"""Amino acids, peptides, reagents, user structures, mixtures and site-choice options."""

import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from go_builder.aminoacids import amino_acid_fragment, amino_acid_names, peptide_fragment
from go_builder.build import build_sheet
from go_builder.cli import _parse_graft_spec
from go_builder.errors import PlacementError
from go_builder.ff_v3 import assign_gaff2_v3, assign_gaff2_v31
from go_builder.fragments import automatic_attachment, prepare_fragment
from go_builder.functionalize import open_epoxides
from go_builder.model import adjacency, assert_export_ready
from go_builder.reagents import reagent_fragment

ROOT = Path(__file__).resolve().parents[1]
SHEET = {"lx_nm": 4.0, "ly_nm": 4.0, "composition": {"o_over_c": 0.15}, "seed": 2}


def charge(model):
    return sum(a.get("formal_charge", 0) for a in model["atoms"])


def stereo(smiles):
    centers = Chem.FindMolChiralCenters(
        Chem.MolFromSmiles(smiles), useLegacyImplementation=False, includeUnassigned=True
    )
    return "".join(label for _, label in centers)


@pytest.mark.parametrize("code", amino_acid_names())
def test_every_amino_acid_is_the_l_isomer_with_a_neutral_amine_donor(code):
    fragment = amino_acid_fragment(code, conformers=1)
    donor = next(a for a in fragment["atoms"] if a["id"] == fragment["attachment_atom"])
    assert donor["element"] == "N" and donor["formal_charge"] == 0
    expected = {"GLY": "", "CYS": "R", "ILE": "SS", "THR": "SR"}.get(code, "S")
    assert stereo(fragment["metadata"]["amino_acid"]["reacting_form_smiles"]) == expected


def test_amino_acid_graft_keeps_a_neutral_junction_unless_protonated():
    step = {"amino_acid": "GLY", "count": 2}
    sheet = build_sheet(SHEET)
    neutral = build_sheet({**SHEET, "functionalize": [step]})
    zwitterion = build_sheet({**SHEET, "functionalize": [{**step, "protonate_junction": True}]})
    assert charge(zwitterion) == charge(sheet)
    assert charge(neutral) == charge(sheet) - 2
    assert len(zwitterion["atoms"]) == len(neutral["atoms"]) + 2
    ns = adjacency(zwitterion)
    atoms = {a["id"]: a for a in zwitterion["atoms"]}
    events = [e for e in zwitterion["metadata"]["events"] if e["operation"] == "open_epoxide"]
    for event in events:
        nitrogen = event["attachment_id"]
        assert atoms[nitrogen]["formal_charge"] == 1 and len(ns[nitrogen]) == 4
    assert assert_export_ready(zwitterion)["clash_count"] == 0
    with pytest.raises(ValueError, match="junction"):
        assign_gaff2_v3(zwitterion)


def stereo_from_coordinates(fragment):
    mol = Chem.RWMol()
    conformer = Chem.Conformer(len(fragment["atoms"]))
    for index, atom in enumerate(fragment["atoms"]):
        mol.AddAtom(Chem.Atom(atom["element"]))
        mol.GetAtomWithIdx(index).SetFormalCharge(atom["formal_charge"])
        conformer.SetAtomPosition(index, [float(v) for v in atom["position"]])
    kinds = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE}
    for bond in fragment["bonds"]:
        mol.AddBond(bond["a"] - 1, bond["b"] - 1, kinds[float(bond["order"])])
    mol.AddConformer(conformer)
    molecule = mol.GetMol()
    Chem.SanitizeMol(molecule)
    Chem.AssignStereochemistryFrom3D(molecule)
    centers = Chem.FindMolChiralCenters(molecule, useLegacyImplementation=False)
    return "".join(label for _, label in centers)


def test_d_form_and_side_chain_attachment():
    for name, label in (("ALA", "S"), ("D-ALA", "R"), ("D-ILE", "RR")):
        fragment = amino_acid_fragment(name, conformers=1)
        metadata = fragment["metadata"]
        assert stereo_from_coordinates(fragment) == label
        assert stereo(metadata["amino_acid"]["reacting_form_smiles"]) == label
        assert stereo(metadata["original_isomeric_smiles"]) == label
        tagged = [a["metadata"]["cip_code"] for a in fragment["atoms"] if a["metadata"].get("cip_code")]
        assert "".join(tagged) == label
    side = amino_acid_fragment("CYS", attach="side_chain", conformers=1)
    assert next(a for a in side["atoms"] if a["id"] == 1)["element"] == "S"
    with pytest.raises(ValueError, match="side-chain"):
        amino_acid_fragment("ALA", attach="side_chain")


def test_peptide_sequence_maps_residues_and_donor():
    fragment = peptide_fragment("MkA", conformers=1)
    record = fragment["metadata"]["peptide"]
    assert [r["code"] for r in record["residues"]] == ["MET", "LYS", "ALA"]
    assert [r["chirality"] for r in record["residues"]] == ["L", "D", "L"]
    assert stereo(record["reacting_form_smiles"]) == "SRS"
    elements = {a["id"]: a["element"] for a in fragment["atoms"]}
    per_residue = [Counter(elements[i] for i in r["heavy_atom_ids"]) for r in record["residues"]]
    assert per_residue == [
        Counter(C=5, N=1, O=1, S=1), Counter(C=6, N=2, O=1), Counter(C=3, N=1, O=2),
    ]  # fmt: skip
    side = peptide_fragment("Met-Cys-Ala", attach="C2", conformers=1)
    assert elements and next(a for a in side["atoms"] if a["id"] == 1)["element"] == "S"
    for bad in ({"attach": 1}, {"attach": "K2"}, {"c_term": "acid"}):
        with pytest.raises(ValueError):
            peptide_fragment("MCA", **bad)
    with pytest.raises(ValueError, match="Unknown residue"):
        peptide_fragment("MXA")


def test_three_letter_strings_are_not_silently_read_as_one_residue():
    for text in ("SER", "ALA", "GLY"):
        with pytest.raises(ValueError, match="ambiguous"):
            peptide_fragment(text, conformers=1)
    assert len(peptide_fragment("Ser-Glu-Arg", conformers=1)["metadata"]["peptide"]["residues"]) == 3
    assert len(peptide_fragment("S-E-R", conformers=1)["metadata"]["peptide"]["residues"]) == 3


@pytest.mark.parametrize("types", ["element", "gaff"])
def test_mol2_with_foreign_atom_types_falls_back_to_bond_perception(tmp_path, types):
    mol = Chem.AddHs(Chem.MolFromSmiles("NCCO"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    positions = mol.GetConformer().GetPositions()
    rows = [(a.GetSymbol(), positions[i]) for i, a in enumerate(mol.GetAtoms())]
    # Bare element symbols without bonds, or lower-case GAFF types as antechamber writes.
    gaff = {"N": "n3", "C": "c3", "O": "oh", "H": "ho"}
    (tmp_path / "m.mol2").write_text(
        f"@<TRIPOS>MOLECULE\nm\n{len(rows)} 0\nSMALL\nNO_CHARGES\n@<TRIPOS>ATOM\n"
        + "".join(
            f"{i + 1} {e}{i + 1} {p[0]:.4f} {p[1]:.4f} {p[2]:.4f} "
            f"{gaff[e] if types == 'gaff' else e} 1 LIG 0.0\n"
            for i, (e, p) in enumerate(rows)
        )
    )
    fragment = prepare_fragment(tmp_path / "m.mol2", attachment_atom=1, optimize=False)["fragment"]
    read = Chem.MolFromSmiles(fragment["metadata"]["explicit_h_isomeric_smiles"])
    assert Chem.MolToSmiles(Chem.RemoveHs(read)) == "NCCO"


def test_unreachable_composition_says_whether_a_larger_sheet_helps():
    small = {"lx_nm": 1.0, "ly_nm": 1.0, "composition": {"o_over_c": 0.9}}
    with pytest.raises(ValueError, match="TOO SMALL|out of reach"):
        build_sheet(small)


def test_mixture_keeps_the_requested_product_ratio_and_charge():
    step = {"mix": [{"amino_acid": "ALA", "ratio": 2}, {"reagent": "DMEN"}], "count": 6}
    recipe = {**SHEET, "functionalize": [step]}
    out = build_sheet(recipe)
    assert out == build_sheet(recipe)
    history = out["metadata"]["functionalization_history"][-1]
    assert [m["placed"] for m in history["mixture"]] == [4, 2]
    # Junctions are neutral: four ALA carboxylates and two pendant DMEN ammoniums.
    assert charge(out) == charge(build_sheet(SHEET)) - 2
    assert assert_export_ready(out)["clash_count"] == 0


@pytest.mark.parametrize(
    ("name", "carbons", "nitrogens"),
    [("PEG4-NH2", 10, 2), ("PEG3-OME", 7, 1), ("ALKYL12", 12, 1), ("DIAMINE6", 6, 2)],
)
def test_linker_length_is_part_of_the_name(name, carbons, nitrogens):
    elements = Counter(a["element"] for a in reagent_fragment(name, conformers=1)["atoms"])
    assert (elements["C"], elements["N"]) == (carbons, nitrogens)


def test_cyclodextrin_arm_and_unknown_names():
    elements = Counter(a["element"] for a in reagent_fragment("BCD-C2", conformers=1)["atoms"])
    assert (elements["C"], elements["N"], elements["O"]) == (44, 2, 34)
    for bad in ("PEG61-NH2", "ALKYL0", "nothing"):
        with pytest.raises(ValueError):
            reagent_fragment(bad)


def write_structures(folder, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    positions = mol.GetConformer().GetPositions()
    rows = [(a.GetSymbol(), positions[i]) for i, a in enumerate(mol.GetAtoms())]
    (folder / "m.xyz").write_text(
        f"{len(rows)}\nx\n" + "".join(f"{e} {p[0]:.4f} {p[1]:.4f} {p[2]:.4f}\n" for e, p in rows)
    )
    (folder / "m.pdb").write_text(
        "".join(
            f"HETATM{i + 1:5d} {e:<4s} LIG A   1    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}"
            f"  1.00  0.00          {e:>2s}\n"
            for i, (e, p) in enumerate(rows)
        )
    )
    (folder / "m.gro").write_text(
        f"t\n{len(rows)}\n"
        + "".join(
            f"{1:5d}{'LIG':<5s}{e:>5s}{i + 1:5d}{p[0] / 10:8.3f}{p[1] / 10:8.3f}{p[2] / 10:8.3f}\n"
            for i, (e, p) in enumerate(rows)
        )
        + "5 5 5\n"
    )
    (folder / "m.cif").write_text(
        "data_x\nloop_\n_atom_site.type_symbol\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n" + "".join(f"{e} {p[0]:.4f} {p[1]:.4f} {p[2]:.4f}\n" for e, p in rows)
    )
    writer = Chem.SDWriter(str(folder / "m.sdf"))
    writer.write(mol)
    writer.close()
    (folder / "m.smi").write_text(smiles + "\n")


@pytest.mark.parametrize("extension", ["xyz", "pdb", "gro", "cif", "sdf", "smi"])
def test_user_structures_are_read_with_the_same_connectivity(tmp_path, extension):
    smiles = "NCCS(=O)(=O)[O-]"
    write_structures(tmp_path, smiles)
    path = tmp_path / f"m.{extension}"
    total = -1 if extension in ("xyz", "pdb", "gro", "cif") else 0
    atom = automatic_attachment(path, charge=total)
    fragment = prepare_fragment(path, attachment_atom=atom, charge=total, optimize=False)
    read = Chem.MolFromSmiles(fragment["fragment"]["metadata"]["explicit_h_isomeric_smiles"])
    assert Chem.MolToSmiles(Chem.RemoveHs(read)) == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    step = {"structure": str(path), "charge": total, "protonate_junction": False}
    out = build_sheet({**SHEET, "functionalize": [step]})
    assert charge(out) == charge(build_sheet(SHEET)) - 1


def test_structure_errors_are_explicit(tmp_path):
    (tmp_path / "bare.xyz").write_text("2\nx\nN 0 0 0\nC 1.47 0 0\n")
    with pytest.raises(ValueError, match="hydrogens"):
        prepare_fragment(tmp_path / "bare.xyz", attachment_atom=1)
    with pytest.raises(ValueError, match="Several possible donor atoms"):
        automatic_attachment(smiles="NCCC(CC)N")


def test_cooperativity_zero_is_the_default_and_sign_controls_spacing():
    recipe = {"lx_nm": 5, "ly_nm": 5, "pbc": [True, True, False],
              "composition": {"o_over_c": 0.2}, "seed": 1}  # fmt: skip
    sheet = build_sheet(recipe)
    base = {"reaction": "hydrolysis", "fraction": 0.2, "seed": 1}
    assert open_epoxides(sheet, base) == open_epoxides(sheet, {**base, "cooperativity": 0.0})

    def spacing(value):
        out = open_epoxides(sheet, {**base, "cooperativity": value})
        atoms = {a["id"]: a for a in out["atoms"]}
        points = np.array(
            [atoms[e["attacked_carbon_id"]]["position"][:2] for e in out["metadata"]["events"]
             if e["operation"] == "hydrolyse_epoxide"]  # fmt: skip
        )
        box = np.diag(np.array(out["cell"]))[:2]
        delta = points[:, None] - points[None]
        delta -= np.round(delta / box) * box
        distance = np.linalg.norm(delta, axis=2) + np.eye(len(points)) * 1e9
        return distance.min(axis=1).mean()

    assert spacing(3.0) < spacing(0.0) < spacing(-3.0)
    with pytest.raises(ValueError, match="cooperativity"):
        open_epoxides(sheet, {"reaction": "hydrolysis", "id": [1], "cooperativity": 1.0})


def test_too_small_sheets_say_so_with_a_larger_size():
    for recipe in (
        {"lx_nm": 1.0, "ly_nm": 1.0, "groups": {"epoxide": 30}},
        {**SHEET, "lx_nm": 1.5, "ly_nm": 1.5, "functionalize": [{"amino_acid": "TRP", "count": 40}]},
    ):
        with pytest.raises(PlacementError) as caught:
            build_sheet(recipe)
        assert caught.value.suggestions[0].startswith("SHEET TOO SMALL")
        assert "--size" in caught.value.suggestions[0]


def test_graft_specs():
    assert _parse_graft_spec("aa:LYS@side:3") == {
        "reaction": "graft", "count": 3, "amino_acid": "LYS", "attach": "side_chain",
    }  # fmt: skip
    assert _parse_graft_spec("aa:MET=2+LYS:30%") == {
        "reaction": "graft", "fraction": 0.3,
        "mix": [{"amino_acid": "MET", "ratio": 2.0}, {"amino_acid": "LYS"}],
    }  # fmt: skip
    assert _parse_graft_spec("pep:Met-Lys-Ala@K2")["attach"] == "K2"
    assert _parse_graft_spec("aa:ALA+lib:PEG4-NH2:2")["mix"][1] == {"reagent": "PEG4-NH2"}
    assert _parse_graft_spec("ligand.pdb@7:0.1") == {
        "reaction": "graft", "fraction": 0.1, "structure": "ligand.pdb", "attachment_atom": 7,
    }  # fmt: skip
    for bad in ("aa:LYS=2", "aa:LYS:x", "lib:DMEN@3", "ligand.pdb@x"):
        with pytest.raises(ValueError):
            _parse_graft_spec(bad)


def test_cli_mixture_and_peptide_round_trip(tmp_path):
    def build(*args):
        return subprocess.run(
            [sys.executable, str(ROOT / "01_build_GO.py"), *map(str, args)],
            capture_output=True,
            text=True,
        )

    first = build(
        "--size", 4, 4, "--oc", 0.15, "--seed", 3, "--graft", "aa:MET+LYS:4",
        "--graft", "pep:GA", "--cooperativity", 1, "--out", tmp_path / "a.json",
        "--write-config", tmp_path / "a.toml",
    )  # fmt: skip
    assert first.returncode == 0, first.stdout + first.stderr
    again = build("--config", tmp_path / "a.toml", "--out", tmp_path / "b.json")
    assert again.returncode == 0, again.stdout + again.stderr
    a, b = (json.loads((tmp_path / n).read_text()) for n in ("a.json", "b.json"))
    assert a["atoms"] == b["atoms"] and a["bonds"] == b["bonds"]
    listing = build("--list-reagents")
    assert listing.returncode == 0 and "PEG{n}-NH2" in listing.stdout + listing.stderr
