"""Opt-in GAFF2-GO 1.1 placement, assignment and topology regression tests."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from decimal import Decimal
from pathlib import Path

import numpy as np
import parmed as pmd
import pytest
from rdkit import Chem

from go_builder.build import build_sheet
from go_builder.ff_v3 import (
    V3_RESIDUE_NAMES,
    assign_gaff2_v3,
    assign_gaff2_v31,
    classify_go_v31_roles,
    verify_v3_bundle,
    verify_v31_bundle,
)
from go_builder.model import check_geometry_integrity
from go_builder.periodic_topology import build_v3_parmed_structure
from go_builder.topology import prepare_amber

ROOT = Path(__file__).resolve().parents[1]
P3_GROUPS = {"phenol": 1, "ether": 1, "lactone": 1}
P3_RESIDUES = {"PHN", "ETH", "EF1", "EF2", "LA5", "LC5", "LA6", "LC6"}


def _smiles_graph(smiles, *, permuted=False):
    """Provide only topology and formal charges, without builder residue or atom labels."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if permuted:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    atoms = [
        {
            "id": atom.GetIdx() * 17 + 3,
            "element": atom.GetSymbol(),
            "formal_charge": atom.GetFormalCharge(),
        }
        for atom in mol.GetAtoms()
    ]
    bonds = [
        {
            "a": atoms[b.GetBeginAtomIdx()]["id"],
            "b": atoms[b.GetEndAtomIdx()]["id"],
            "order": b.GetBondTypeAsDouble(),
        }
        for b in mol.GetBonds()
    ]
    if permuted:
        atoms.reverse()
        bonds = [{**b, "a": b["b"], "b": b["a"]} for b in reversed(bonds)]
    return {"atoms": atoms, "bonds": bonds, "metadata": {}}


def _cli(*args, expect_success=True):
    command = [sys.executable, str(ROOT / "go.py"), *map(str, args), "--json"]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if expect_success:
        assert result.returncode == 0, result.stdout + result.stderr
        return json.loads(result.stdout)
    assert result.returncode != 0, result.stdout
    return result.stdout + result.stderr


def _charge(atoms):
    return sum(Decimal(f"{atom['charge']:.6f}") for atom in atoms)


def test_v31_bundle_frozen_parent_and_resource_integrity(tmp_path):
    parent = verify_v3_bundle()
    assert (
        parent["provenance_sha256"]
        == "b97585dde9e9e0485b5e547739d564d4e106fbb26e19acba6f249ef9c85a9880"
    )
    extension = verify_v31_bundle()
    assert extension["provenance"]["preset_id"] == "gaff2_v3.1"
    expected = set(V3_RESIDUE_NAMES) | P3_RESIDUES
    assert set(extension["lib_bytes"]) == {f"{name}_gaff2_v3.1.lib" for name in expected}
    assert extension["frcmod_sha256"] != parent["frcmod_sha256"]
    copied = tmp_path / "extension"
    shutil.copytree(extension["reference_dir"], copied)
    with (copied / "PHN_gaff2_v3.1.lib").open("ab") as handle:
        handle.write(b"\n")
    with pytest.raises(ValueError, match="SHA-256 mismatch.*PHN"):
        verify_v31_bundle(copied)


# Reference doubles from the released continuous implementation at commit 27a192e.
# Symmetry makes all atoms with a given role equivalent in these two molecules.
@pytest.mark.parametrize(
    ("smiles", "expected_charge", "frozen"),
    [
        (
            "O=C(O)c1ccccc1",
            0,
            {
                "COOH_O": "-0x1.30622c4502689p-1",
                "COOH_C": "0x1.b1843c3a42f1fp-1",
                "COOH_OH": "-0x1.46c4c5974e65cp-1",
                "COOH_anchor": "-0x1.2355043e5321ep-4",
                "COOH_H": "0x1.d41aac53b0814p-2",
                "edge_C": "-0x1.d8a65492ff4bap-4",
                "edge_H": "0x1.d8a65492ff4bap-4",
            },
        ),
        (
            "O=C([O-])c1ccc(C(=O)[O-])cc1",
            -2,
            {
                "COO_O": "-0x1.997d2849cb253p-1",
                "COO_C": "0x1.abef284167a96p-1",
                "COO_anchor": "0x1.fe290acea467bp-5",
                "edge_C": "-0x1.0f00fd7f7b786p-2",
                "edge_H": "0x1.d8a65492ff4bap-4",
            },
        ),
    ],
)
def test_original_preset_is_bitwise_frozen_and_extension_only_rounds(
    smiles, expected_charge, frozen
):
    model = _smiles_graph(smiles)
    parent, extension = assign_gaff2_v3(model), assign_gaff2_v31(model)
    shifts = []
    for old, new in zip(parent["atoms"], extension["atoms"], strict=True):
        assert old["charge"].hex() == frozen[old["metadata"]["v3_role"]]
        for key in ("id", "resname", "name", "atom_type"):
            assert new[key] == old[key]
        shifts.append(abs(old["charge"] - new["charge"]))
    assert max(shifts) <= 0.5e-6
    assert extension["metadata"]["force_field"]["charge_info"]["max_quantization_shift_e"] == max(
        shifts
    )
    assert _charge(extension["atoms"]) == expected_charge


@pytest.mark.parametrize(
    ("smiles", "residue"),
    [
        ("Oc1ccccc1", "PHN"),
        ("c1ccc2c(c1)oc1ccccc12", "ETH"),  # dibenzofuran
        ("c1ccc2occc2c1", "EF1"),  # benzofuran
        ("c1ccoc1", "EF2"),  # furan
        ("O=C1OCc2ccccc21", "LA5"),  # phthalide
        ("O=C1OCC=C1", "LC5"),  # 2(5H)-furanone
        ("O=c1oc2ccccc2c2ccccc12", "LA6"),  # dibenzopyranone
        ("O=c1ccc2ccccc2o1", "LC6"),  # coumarin
    ],
)
def test_perception_and_charges_survive_permutation_and_kekulization(smiles, residue):
    model = _smiles_graph(smiles)
    assigned = assign_gaff2_v31(model)
    assert residue in {atom["resname"] for atom in assigned["atoms"]}
    assert _charge(assigned["atoms"]) == 0
    relabeled = assign_gaff2_v31(_smiles_graph(smiles, permuted=True))

    def assignments(result):
        return {
            a["id"]: (a["metadata"]["v3_role"], a["atom_type"], a["charge"], a["resname"])
            for a in result["atoms"]
        }

    assert assignments(relabeled) == assignments(assigned)
    with pytest.raises(ValueError, match="Priority-3|Carboxyl anchor"):
        assign_gaff2_v3(model)


@pytest.mark.parametrize(
    ("smiles", "why"),
    [
        ("COC(=O)c1ccccc1", "acyclic ester"),
        ("O=Cc1ccccc1", "aldehyde"),
        ("OOC1=CC=CC=C1", "O-O|oxygen"),
        ("OC1OCCCC1", "lactol|sp3 ether"),
        ("COc1ccccc1", "sp3 ether"),
        ("O=C1OCC2=C1C(=O)OC2", "Overlapping"),  # two lactones share an ipso carbon
    ],
)
def test_out_of_domain_graphs_are_rejected(smiles, why):
    with pytest.raises(ValueError, match=why):
        classify_go_v31_roles(_smiles_graph(smiles))


@pytest.mark.parametrize("n_coo", [0, 1, 2, 3])
def test_priority3_sheets_close_at_amber_precision(n_coo):
    groups = {**P3_GROUPS, "COO": n_coo}
    model = build_sheet({"nx": 6, "ny": 6, "seed": 19, "groups": groups})
    report = check_geometry_integrity(model)
    assert report["passed"], report
    assert report["formal_charge"] == -n_coo
    assigned = assign_gaff2_v31(model)
    atoms = assigned["atoms"]
    roles = [a["metadata"]["v3_role"] for a in atoms]
    for role in ("phenol_O", "ether_O", "lactone_O_ring"):
        assert roles.count(role) == 1
    assert roles.count("COO_C") == n_coo
    assert _charge(atoms) == -n_coo
    assert sum(Decimal(str(a["charge"])) for a in atoms) == -n_coo
    assert assigned["metadata"]["force_field"]["charge_info"]["n_coo"] == n_coo
    # Change both array order and identifiers. Input graph annotations are unnecessary.
    ids = {a["id"]: 100_000 - 17 * a["id"] for a in atoms}
    renumbered = {
        "atoms": [{**a, "id": ids[a["id"]]} for a in reversed(model["atoms"])],
        "bonds": [{**b, "a": ids[b["b"]], "b": ids[b["a"]]} for b in reversed(model["bonds"])],
        "metadata": {"formal_charge": -n_coo},
    }
    by_id = {a["id"]: a for a in assign_gaff2_v31(renumbered)["atoms"]}
    for a in atoms:
        other = by_id[ids[a["id"]]]
        assert (other["atom_type"], other["charge"]) == (a["atom_type"], a["charge"])


@pytest.mark.parametrize("preset", ["gaff2_v3.1", "gaff2_v3.1.1", "gaff2_v3.2", "gaff2_v3.2.1"])
def test_edge_motifs_leave_the_carboxylate_rule_alone(preset):
    """A phenol, ether or lactone anywhere on the sheet used to add part of delta_sheet to the COO- anchor."""
    model = build_sheet({"nx": 8, "ny": 8, "seed": 5, "clar": False, "groups": {**P3_GROUPS, "COO": 1}})
    parm, assigned, _ = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    fixed = {"COO_anchor": 0.109331, "COO_C": 0.835809, "COO_O": -0.799783}
    found = [(a["metadata"]["v3_role"], a["charge"]) for a in assigned["atoms"] if a["metadata"]["v3_role"] in fixed]
    assert len(found) == 4
    for role, charge in found:
        assert charge == pytest.approx(fixed[role], abs=2e-6), role
    assert assigned["metadata"]["force_field"]["charge_info"]["min_acceptor_distance_bonds"] == 1


@pytest.fixture(scope="module")
def cli_sheet(tmp_path_factory):
    folder = tmp_path_factory.mktemp("v31")
    source = folder / "sheet.json"
    groups = {**P3_GROUPS, "COO": 1}
    spec = ",".join(f"{name}={count}" for name, count in groups.items())
    result = _cli("build", "--nx", 6, "--ny", 6, "--seed", 19, "--groups", spec, "--out", source)
    assert all(result["group_counts"].get(k) == count for k, count in groups.items())
    return source


def test_cli_amber_preparation_requires_explicit_extension(cli_sheet, tmp_path):
    rejected = tmp_path / "default"
    error = _cli("amber", "--model", cli_sheet, "--output-dir", rejected, expect_success=False)
    assert "Priority-3" in error
    assert not rejected.exists()
    out = tmp_path / "amber"
    args = ("--model", cli_sheet, "--output-dir", out, "--preset", "gaff2-go-1.1")
    result = _cli("amber", *args)
    assert result["status"] == "inputs_prepared"
    assert result["preset"] == "gaff2_v3.1"
    provenance = json.loads(Path(result["provenance"]).read_text())
    assert provenance["preset"] == "gaff2_v3.1"
    assert _charge(json.loads(Path(result["assigned_model"]).read_text())["atoms"]) == -1
    assert "loadAmberParams GO_gaff2_v3.1.frcmod" in Path(result["leap_input"]).read_text()


@pytest.mark.skipif(shutil.which("tleap") is None, reason="AmberTools tleap unavailable")
def test_real_tleap_preserves_extension_charges_and_graph(cli_sheet, tmp_path):
    model = json.loads(cli_sheet.read_text())
    result = prepare_amber(model, tmp_path / "leap", preset="gaff2_v3.1", run=True)
    parm = pmd.load_file(result["topology"], xyz=result["coordinates"])
    assert len(parm.atoms) == len(model["atoms"])
    assert len(parm.bonds) == len(model["bonds"])
    assert sum(a.charge for a in parm.atoms) == pytest.approx(-1, abs=1e-6)


def test_finite_topology_engine_exports(cli_sheet, tmp_path):
    model = json.loads(cli_sheet.read_text())
    parm, assigned, meta = build_v3_parmed_structure(model, preset="gaff2_v3.1", allow_finite=True)
    assert meta["bond_count"] == len(model["bonds"])
    assert meta["angle_count"] > 0 and meta["proper_dihedral_count"] > 0
    assert _charge(assigned["atoms"]) == -1
    prm, crd = tmp_path / "go.parm7", tmp_path / "go.rst7"
    parm.save(str(prm))
    parm.save(str(crd))
    inputs = ("--topology", prm, "--coordinates", crd)
    gmx = _cli("gromacs", *inputs, "--output-prefix", tmp_path / "gmx/go")
    gmx_top = pmd.load_file(gmx["top"], xyz=gmx["gro"])
    assert [a.type for a in gmx_top.atoms] == [a.type for a in parm.atoms]
    np.testing.assert_allclose(
        [a.charge for a in gmx_top.atoms], [a.charge for a in parm.atoms], rtol=0, atol=1e-6
    )
    xml = tmp_path / "openmm.xml"
    _cli("openmm", *inputs, "--output", xml)
    system = ET.parse(xml)
    particles = system.findall("./Forces/Force[@type='NonbondedForce']/Particles/Particle")
    assert len(particles) == len(parm.atoms)
    np.testing.assert_allclose(
        [float(a.attrib["q"]) for a in particles], [a.charge for a in parm.atoms], rtol=0, atol=1e-6
    )
    lmp = _cli(
        "lammps",
        "--model",
        cli_sheet,
        "--preset",
        "v3.1",
        "--output-prefix",
        tmp_path / "lammps/go",
    )
    assert json.loads(Path(lmp["provenance"]).read_text())["preset"] == "gaff2_v3.1"
    assert f"{len(parm.atoms)} atoms" in Path(lmp["data"]).read_text()
