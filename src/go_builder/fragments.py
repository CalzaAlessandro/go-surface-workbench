"""Explicit molecular inputs for the existing neutral-donor epoxide reaction.

RDKit supplies file parsing, valence completion and optional initial geometry.
SDF/MOL/MOL2 and SMILES carry bonds and charges. XYZ, PDB, GRO and CIF carry
only coordinates: bonds are perceived from explicit hydrogens and the stated
total charge. No protonation, partial-charge or junction parameters are inferred.
"""

from __future__ import annotations

import json
import math
import shlex
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds
from rdkit.Geometry import Point3D

from .build import _integer
from .functionalize import _validated_fragment
from .model import canonical_bond

BOND_FORMATS = (".sdf", ".mol", ".mol2")
COORDINATE_FORMATS = (".xyz", ".pdb", ".gro", ".cif", ".mmcif")
SMILES_FORMATS = (".smi", ".smiles")
STRUCTURE_FORMATS = BOND_FORMATS + COORDINATE_FORMATS + SMILES_FORMATS


def _element_symbol(text):
    letters = "".join(c for c in text if c.isalpha())
    symbol = letters.capitalize()
    table = Chem.GetPeriodicTable()
    try:
        table.GetAtomicNumber(symbol)
    except RuntimeError as exc:
        raise ValueError(f"Unknown element symbol {text!r} in structure file") from exc
    return symbol


def _parse_xyz(lines):
    count = int(lines[0].split()[0])
    rows = [line.split() for line in lines[2 : 2 + count]]
    if len(rows) != count or any(len(r) < 4 for r in rows):
        raise ValueError("XYZ atom count does not match its coordinate lines")
    if any(line.strip() for line in lines[2 + count :]):
        raise ValueError("XYZ must contain exactly one frame")
    table = Chem.GetPeriodicTable()
    return [
        (table.GetElementSymbol(int(r[0])) if r[0].isdigit() else _element_symbol(r[0]),
         [float(v) for v in r[1:4]])
        for r in rows
    ]


def _parse_pdb(lines):
    atoms = []
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")) or line[16:17] not in (" ", "A"):
            continue
        element = line[76:78].strip()
        if not element:
            raise ValueError("PDB atoms need the element column (77-78); add it or convert to XYZ")
        atoms.append(
            (_element_symbol(element), [float(line[30:38]), float(line[38:46]), float(line[46:54])])
        )
    return atoms


def _gro_element(name):
    stripped = name.lstrip("0123456789")
    if stripped.startswith(("Cl", "Br", "Na", "Si")):
        return stripped[:2]
    if stripped[:2] in ("CL", "BR"):
        raise ValueError(
            f"GRO atom name {name!r} is ambiguous (carbon or halogen); use PDB with an element column"
        )
    if stripped[:1].upper() in "CHNOSPFI" and stripped:
        return stripped[0].upper()
    raise ValueError(f"Cannot tell the element of GRO atom name {name!r}; use PDB or XYZ")


def _parse_gro(lines):
    count = int(lines[1])
    rows = lines[2 : 2 + count]
    if len(rows) != count:
        raise ValueError("GRO atom count does not match its coordinate lines")
    return [
        (_gro_element(r[10:15].strip()), [10.0 * float(r[20 + 8 * k : 28 + 8 * k]) for k in range(3)])
        for r in rows
    ]


def _mol2_element(kind):
    """Element of a SYBYL type ("C.3", "N.pl3", "Cl") or a GAFF type ("c3", "oh", "cl")."""
    if kind.islower():
        # GAFF: the first letter is the element, except for the two halogens.
        if kind in ("cl", "br"):
            return kind.capitalize()
        if kind[0] in "chnospfi":
            return kind[0].upper()
        raise ValueError(f"Unknown MOL2 atom type {kind!r}; convert the file to SDF or PDB")
    return _element_symbol(kind.split(".")[0])


def _needs_perception(path):
    """MOL2 files that RDKit cannot be trusted with: GAFF atom types or no bonds."""
    section, types, bonds = None, [], 0
    for line in path.read_text().splitlines():
        if line.startswith("@<TRIPOS>"):
            section = line.strip()
        elif line.split():
            if section == "@<TRIPOS>ATOM" and len(line.split()) > 5:
                types.append(line.split()[5])
            elif section == "@<TRIPOS>BOND":
                bonds += 1
    return bool(types) and (any(t.islower() for t in types) or (not bonds and len(types) > 1))


def _parse_mol2(lines):
    start = next(i for i, line in enumerate(lines) if line.startswith("@<TRIPOS>ATOM")) + 1
    atoms = []
    for line in lines[start:]:
        if line.startswith("@<TRIPOS>"):
            break
        parts = line.split()
        if not parts:
            continue
        atoms.append((_mol2_element(parts[5]), [float(v) for v in parts[2:5]]))
    return atoms


def _parse_cif(lines):
    """First atom_site loop of a core CIF or mmCIF; no symmetry operations are applied."""
    cell = {}
    for line in lines:
        parts = line.split()
        if len(parts) >= 2 and parts[0].startswith("_cell"):
            cell[parts[0].replace(".", "_").lower()] = float(parts[1].split("(")[0])
    index = 0
    while index < len(lines):
        if lines[index].strip() != "loop_":
            index += 1
            continue
        index += 1
        tags = []
        while index < len(lines) and lines[index].strip().startswith("_"):
            tags.append(lines[index].strip().replace(".", "_").lower())
            index += 1
        if not any(t.startswith("_atom_site_") for t in tags):
            continue
        rows = []
        while index < len(lines):
            text = lines[index].strip()
            if text.startswith(("_", "loop_", "data_")):
                break
            if text and not text.startswith("#"):
                rows.append(shlex.split(text))
            index += 1
        if any(len(r) != len(tags) for r in rows):
            raise ValueError("CIF atom_site rows must be one line per atom")
        column = {t: k for k, t in enumerate(tags)}
        symbol = column.get("_atom_site_type_symbol", column.get("_atom_site_label"))
        if symbol is None:
            raise ValueError("CIF atom_site loop has no element column")
        cartesian = [column.get(f"_atom_site_cartn_{k}") for k in "xyz"]
        fractional = [column.get(f"_atom_site_fract_{k}") for k in "xyz"]
        if all(v is not None for v in cartesian):
            matrix, columns = np.eye(3), cartesian
        elif all(v is not None for v in fractional):
            try:
                a, b, c = (cell[f"_cell_length_{k}"] for k in "abc")
                alpha, beta, gamma = (
                    math.radians(cell[f"_cell_angle_{k}"]) for k in ("alpha", "beta", "gamma")
                )
            except KeyError as exc:
                raise ValueError("Fractional CIF coordinates need all six cell parameters") from exc
            cx = c * math.cos(beta)
            cy = c * (math.cos(alpha) - math.cos(beta) * math.cos(gamma)) / math.sin(gamma)
            matrix = np.array(
                [
                    [a, 0, 0],
                    [b * math.cos(gamma), b * math.sin(gamma), 0],
                    [cx, cy, math.sqrt(c * c - cx * cx - cy * cy)],
                ]
            )
            columns = fractional
        else:
            raise ValueError("CIF atom_site loop has neither Cartesian nor fractional coordinates")
        return [
            (
                _element_symbol(r[symbol].rstrip("0123456789+-")),
                (np.array([float(r[k].split("(")[0]) for k in columns]) @ matrix).tolist(),
            )
            for r in rows
        ]
    raise ValueError("CIF file has no atom_site loop")


def _from_coordinates(path, suffix, charge):
    parser = {
        ".xyz": _parse_xyz, ".pdb": _parse_pdb, ".gro": _parse_gro, ".mol2": _parse_mol2
    }.get(suffix, _parse_cif)
    try:
        atoms = parser(path.read_text().splitlines())
    except (IndexError, KeyError) as exc:
        raise ValueError(f"Malformed {suffix[1:].upper()} structure file: {path}") from exc
    if not atoms:
        raise ValueError(f"No atoms found in {path}")
    if not any(element == "H" for element, _ in atoms):
        raise ValueError(
            f"{path.name} has no explicit hydrogens; bonds cannot be perceived reliably. "
            "Add hydrogens (or provide SDF/MOL2/SMILES)"
        )
    editable = Chem.RWMol()
    conformer = Chem.Conformer(len(atoms))
    for index, (element, position) in enumerate(atoms):
        editable.AddAtom(Chem.Atom(element))
        conformer.SetAtomPosition(index, Point3D(*position))
    conformer.Set3D(True)
    editable.AddConformer(conformer)
    mol = editable.GetMol()
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=charge)
        Chem.SanitizeMol(mol)
    except Exception as exc:  # RDKit raises several unrelated exception types here
        raise ValueError(
            f"Could not perceive bonds in {path.name} for total charge {charge:+d}: {exc}. "
            "Check the hydrogens and give the total charge, or provide SDF/MOL2"
        ) from exc
    Chem.AssignStereochemistryFrom3D(mol)
    return mol


def find_donor_atoms(mol) -> list[list[int]]:
    """Symmetry-unique 1-based donor atoms in preference tiers.

    Tiers: primary amine, secondary amine, thiol, alcohol or phenol. Amides,
    sulfonamides, amidines/guanidines, aromatic N-H and carboxylic acids are not
    nucleophiles for this reaction and are skipped.
    """
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    tiers = [[], [], [], []]
    seen = set()
    for atom in mol.GetAtoms():
        hydrogens = atom.GetTotalNumHs(includeNeighbors=True)
        if atom.GetFormalCharge() or not hydrogens or atom.GetIsAromatic():
            continue
        conjugated = any(
            bond.GetBondTypeAsDouble() == 2 and bond.GetOtherAtom(neighbor).GetAtomicNum() in (7, 8, 16)
            for neighbor in atom.GetNeighbors()
            for bond in neighbor.GetBonds()
        )
        number = atom.GetAtomicNum()
        if number == 7 and not conjugated:
            tier = 0 if hydrogens >= 2 else 1
        elif number == 16:
            tier = 2
        elif number == 8 and not conjugated and hydrogens == 1:
            tier = 3
        else:
            continue
        if ranks[atom.GetIdx()] not in seen:
            seen.add(ranks[atom.GetIdx()])
            tiers[tier].append(atom.GetIdx() + 1)
    return tiers


def automatic_attachment(source=None, *, smiles=None, charge=0) -> int:
    """The single obvious donor atom, or an error listing the candidates."""
    mol, _, _ = _read(source, smiles, True, charge)
    mol = Chem.AddHs(mol, addCoords=False)
    for tier in find_donor_atoms(mol):
        if len(tier) == 1:
            return tier[0]
        if tier:
            listed = ", ".join(f"{i} ({mol.GetAtomWithIdx(i - 1).GetSymbol()})" for i in tier)
            raise ValueError(
                f"Several possible donor atoms: {listed}. Choose one with file@ATOM "
                "(attachment_atom)"
            )
    raise ValueError("No neutral amine, thiol or alcohol donor with a transferable H was found")


def _relax(mol, conformer, dielectric):
    properties = AllChem.MMFFGetMoleculeProperties(mol)
    if dielectric is not None:
        properties.SetMMFFDielectricConstant(float(dielectric))
    force_field = AllChem.MMFFGetMoleculeForceField(mol, properties, confId=int(conformer))
    return force_field.Minimize(maxIts=2000)


def _read(source, smiles, allow_undefined_stereo, charge=0):
    if (source is None) == (smiles is None):
        raise ValueError("Provide exactly one source file or smiles string")
    if type(allow_undefined_stereo) is not bool:
        raise ValueError("allow_undefined_stereo must be boolean")
    if type(charge) is not int:
        raise ValueError("charge must be an integer total charge")
    if source is not None and Path(source).suffix.lower() in SMILES_FORMATS:
        text = Path(source).read_text().split()
        if not text:
            raise ValueError(f"Empty SMILES file: {source}")
        source, smiles = None, text[0]
    if smiles is not None:
        if not isinstance(smiles, str) or not smiles.strip():
            raise ValueError("SMILES must be a nonempty string")
        parameters = Chem.SmilesParserParams()
        parameters.removeHs = False
        mol = Chem.MolFromSmiles(smiles, parameters)
        provenance = {"kind": "smiles", "value": smiles}
    else:
        path = Path(source)
        suffix = path.suffix.lower()
        if suffix not in BOND_FORMATS + COORDINATE_FORMATS:
            raise ValueError(f"Supported structure formats are {', '.join(STRUCTURE_FORMATS)}")
        if not path.is_file():
            raise ValueError(f"Fragment source does not exist: {path}")
        perceived = suffix in COORDINATE_FORMATS
        if perceived:
            mol = _from_coordinates(path, suffix, charge)
        elif suffix == ".sdf":
            records = list(Chem.SDMolSupplier(str(path), removeHs=False, strictParsing=True))
            if len(records) != 1:
                raise ValueError(
                    "SDF must contain exactly one molecule; split multiple records first"
                )
            mol = records[0]
        elif suffix == ".mol2":
            if path.read_text().count("@<TRIPOS>MOLECULE") != 1:
                raise ValueError("MOL2 must contain exactly one molecule")
            mol = None if _needs_perception(path) else Chem.MolFromMol2File(str(path), removeHs=False)
            if mol is None:
                # RDKit only reads Corina-style files; otherwise use the
                # coordinates and perceive bonds for the stated total charge.
                mol = _from_coordinates(path, suffix, charge)
                perceived = True
        else:
            mol = Chem.MolFromMolFile(str(path), removeHs=False, strictParsing=True)
        provenance = {"kind": suffix[1:], "path": str(path.resolve())}
        if perceived:
            provenance.update(bonds="perceived_from_coordinates", total_charge=charge)
        elif charge and mol is not None and Chem.GetFormalCharge(mol) != charge:
            raise ValueError("charge disagrees with the formal charges stored in the file")
    if mol is None or not mol.GetNumAtoms():
        raise ValueError("Could not parse a nonempty chemically valid fragment")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Fragment must be one connected molecule; salts need explicit selection")
    if any(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()):
        raise ValueError("Radical fragments are unsupported")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    undefined = [
        {
            "type": str(item.type),
            "centered_on": int(item.centeredOn) + 1,
            "index_kind": "bond" if "Bond" in str(item.type) else "atom",
        }
        for item in Chem.FindPotentialStereo(mol)
        if str(item.specified) == "Unspecified"
    ]
    if undefined and not allow_undefined_stereo:
        raise ValueError(
            "Undefined stereochemistry: provide explicit stereoisomers or set "
            "allow_undefined_stereo=True to accept an arbitrary initial stereoisomer"
        )
    provenance["rdkit_version"] = Chem.rdBase.rdkitVersion
    return mol, provenance, undefined


def _base36(value):
    text = ""
    while value:
        value, digit = divmod(value, 36)
        text = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"[digit] + text
    return text or "0"


def _mapping(mol, original_count):
    names = set()
    mapping = []
    for atom in mol.GetAtoms():
        identifier = atom.GetIdx() + 1
        element = atom.GetSymbol()
        name = f"{element}{identifier}"
        if len(name) > 4:
            serial = identifier
            name = element + _base36(serial)
            while name in names:
                serial += 1
                name = element + _base36(serial)
        names.add(name)
        mapping.append(
            {
                "id": identifier,
                "original_atom_id": identifier if identifier <= original_count else None,
                "added_hydrogen": identifier > original_count,
                "element": element,
                "name": name,
                "formal_charge": atom.GetFormalCharge(),
                "isotope": atom.GetIsotope(),
                "chiral_tag": str(atom.GetChiralTag()),
                "cip_code": atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None,
                "neighbor_ids": sorted(other.GetIdx() + 1 for other in atom.GetNeighbors()),
                "hydrogen_ids": sorted(
                    other.GetIdx() + 1 for other in atom.GetNeighbors() if other.GetAtomicNum() == 1
                ),
            }
        )
    return mapping


def inspect_fragment(source=None, *, smiles=None, allow_undefined_stereo=False, charge=0):
    """Return stable one-based atom/site mapping without requiring or generating 3D.

    Original atoms retain input order, including any explicit H. Missing H atoms
    are appended from encoded valence; formal charges and protonation stay fixed.
    """
    mol, provenance, undefined = _read(source, smiles, allow_undefined_stereo, charge)
    original_count = mol.GetNumAtoms()
    mol = Chem.AddHs(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return {
        "source": provenance,
        "atom_mapping": _mapping(mol, original_count),
        "original_atom_count": original_count,
        "atom_count": mol.GetNumAtoms(),
        "formal_charge": Chem.GetFormalCharge(mol),
        "isomeric_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
        "undefined_stereochemistry": undefined,
        "units": "angstrom",
    }


def prepare_fragment(
    source=None,
    *,
    smiles=None,
    attachment_atom: int,
    transfer_hydrogen: int | None = None,
    count=1,
    seed=0,
    generate_3d=False,
    allow_undefined_stereo=False,
    optimize=True,
    charge=0,
    conformers=1,
    dielectric=None,
):
    """Return an opening recipe with explicit coordinates, bonds and selected site.

    `charge` is the total charge of a coordinate-only file. `conformers` > 1
    stores extra seeded ETKDG shapes that build-time placement may use.
    `dielectric` screens electrostatics in the MMFF relaxation of generated
    shapes, so that charged groups do not collapse onto each other.

    SMILES always require initial 3D generation. For files, existing 3D original
    coordinates remain exact unless generate_3d=True. Optional MMFF optimization
    concerns the isolated generated fragment only, never a GO reaction product.
    """
    _integer(attachment_atom, "attachment_atom", minimum=1)
    _integer(count, "count")
    _integer(seed, "seed")
    if transfer_hydrogen is not None:
        _integer(transfer_hydrogen, "transfer_hydrogen", minimum=1)
    if type(generate_3d) is not bool or type(optimize) is not bool:
        raise ValueError("generate_3d and optimize must be boolean")
    _integer(conformers, "conformers", minimum=1)
    mol, provenance, undefined = _read(source, smiles, allow_undefined_stereo, charge)
    if smiles is None and Path(source).suffix.lower() in SMILES_FORMATS:
        smiles = provenance["value"]
    original_count = mol.GetNumAtoms()
    original_smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    generated = smiles is not None or generate_3d
    if not generated and (not mol.GetNumConformers() or not mol.GetConformer().Is3D()):
        raise ValueError("Input has no declared 3D geometry; set generate_3d=True explicitly")
    mol = Chem.AddHs(mol, addCoords=not generated)
    optimization = "not_requested" if not optimize else "not_applied_to_preserved_coordinates"
    if generated:
        mol.RemoveAllConformers()
        parameters = AllChem.ETKDGv3()
        parameters.randomSeed = seed % 2147483647
        if AllChem.EmbedMolecule(mol, parameters) != 0:
            # Long flexible molecules often need random starting coordinates.
            parameters.useRandomCoords = True
            if AllChem.EmbedMolecule(mol, parameters) != 0:
                raise ValueError("RDKit ETKDG failed to generate fragment 3D geometry")
        if optimize:
            if AllChem.MMFFHasAllMoleculeParams(mol):
                status = _relax(mol, 0, dielectric)
                optimization = "converged" if status == 0 else "iteration_limit"
            else:
                optimization = "unavailable_parameters_etkdg_only"
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    mapping = _mapping(mol, original_count)
    if attachment_atom > mol.GetNumAtoms():
        raise ValueError("attachment_atom ID does not exist; inspect the atom mapping")
    donor = mol.GetAtomWithIdx(attachment_atom - 1)
    hydrogen_ids = mapping[attachment_atom - 1]["hydrogen_ids"]
    if not hydrogen_ids:
        raise ValueError(
            "Selected donor has no explicit attached hydrogen after valence completion"
        )
    selected_automatically = transfer_hydrogen is None
    if selected_automatically:
        transfer_hydrogen = hydrogen_ids[0]
    if transfer_hydrogen not in hydrogen_ids:
        raise ValueError("transfer_hydrogen must identify H directly bonded to attachment_atom")
    # A peptide amide nitrogen is not a neutral amine reaction site.
    if donor.GetAtomicNum() == 7 and any(
        neighbor.GetAtomicNum() == 6
        and any(
            bond.GetBondTypeAsDouble() == 2
            and bond.GetOtherAtom(neighbor).GetAtomicNum() in (8, 16)
            for bond in neighbor.GetBonds()
        )
        for neighbor in donor.GetNeighbors()
    ):
        raise ValueError("Amide nitrogen is unsupported; select a neutral amine donor")
    if donor.GetAtomicNum() in (7, 8) and any(
        bond.GetBondTypeAsDouble() == 2 and bond.GetOtherAtom(neighbor).GetAtomicNum() in (7, 8, 16)
        for neighbor in donor.GetNeighbors()
        if neighbor.GetAtomicNum() == 6
        for bond in neighbor.GetBonds()
    ):
        raise ValueError(
            "Carboxylic acid, amidine and guanidine atoms are not nucleophiles for this reaction; "
            "select an amine, thiol, alcohol or phenol donor"
        )
    aromatic_bonds = {bond.GetIdx(): bond.GetIsAromatic() for bond in mol.GetBonds()}
    # Integral Kekule orders allow chemically valid heteroaromatic remote groups
    # through the reaction validator while retaining aromatic provenance.
    export = Chem.Mol(mol)
    Chem.Kekulize(export, clearAromaticFlags=True)
    positions = mol.GetConformer().GetPositions()
    atoms = [
        {
            "id": row["id"],
            "element": row["element"],
            "name": row["name"],
            "resname": "NUC",
            "resid": 1,
            "position": positions[row["id"] - 1].tolist(),
            "formal_charge": row["formal_charge"],
            "charge": None,
            "atom_type": None,
            "metadata": {
                key: row[key]
                for key in (
                    "original_atom_id",
                    "added_hydrogen",
                    "isotope",
                    "chiral_tag",
                    "cip_code",
                )
            },
        }
        for row in mapping
    ]
    bonds = []
    for bond in export.GetBonds():
        entry = canonical_bond(
            bond.GetBeginAtomIdx() + 1, bond.GetEndAtomIdx() + 1, bond.GetBondTypeAsDouble()
        )
        entry["metadata"] = {
            "aromatic_in_source": aromatic_bonds[bond.GetIdx()],
            "stereo": str(bond.GetStereo()),
            "stereo_atom_ids": [identifier + 1 for identifier in bond.GetStereoAtoms()],
        }
        bonds.append(entry)
    fragment = {
        "atoms": atoms,
        "bonds": bonds,
        "attachment_atom": attachment_atom,
        "transfer_hydrogen": transfer_hydrogen,
        "metadata": {
            "source": provenance,
            "atom_mapping": mapping,
            "original_atom_count": original_count,
            "original_isomeric_smiles": original_smiles,
            "explicit_h_isomeric_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
            "undefined_stereochemistry": undefined,
            "transfer_hydrogen_selection": (
                "lowest_id_attached_hydrogen" if selected_automatically else "explicit_id"
            ),
            "units": "angstrom",
            "geometry": {
                "method": "ETKDGv3" if generated else "input_3d_with_missing_h_added",
                "original_coordinates_preserved": not generated,
                "mmff_optimization": optimization,
                "seed": seed,
                "status": "initial_fragment_geometry",
            },
            "parameterization_status": "unparameterized_junction",
        },
    }
    if conformers > 1:
        extra = Chem.Mol(mol)
        parameters = AllChem.ETKDGv3()
        parameters.randomSeed = (seed + 1) % 2147483647
        identifiers = AllChem.EmbedMultipleConfs(extra, conformers - 1, parameters)
        if not len(identifiers):
            parameters.useRandomCoords = True
            identifiers = AllChem.EmbedMultipleConfs(extra, conformers - 1, parameters)
        if AllChem.MMFFHasAllMoleculeParams(extra):
            for identifier in identifiers:
                _relax(extra, identifier, dielectric)
        fragment["conformers"] = [
            extra.GetConformer(i).GetPositions().tolist() for i in identifiers
        ]
    _validated_fragment(fragment)
    return {"count": count, "seed": seed, "fragment": fragment}


JUNCTION_KEYS = ("protonate_junction", "junction_fraction", "junction_pka", "junction")
SOURCE_KEYS = ("fragment", "amino_acid", "peptide", "reagent", "structure", "recipe")
_SOURCE_OPTIONS = {
    "amino_acid": ("attach", "conformers", "fragment_seed"),
    "reagent": ("conformers", "fragment_seed"),
    "peptide": ("attach", "c_term", "conformers", "fragment_seed"),
    "structure": ("attachment_atom", "charge", "conformers", "fragment_seed"),
    "recipe": (),
    "fragment": (),
}


def _without_none(value):
    """Drop null entries, which TOML cannot store, so saved recipes round-trip exactly."""
    if isinstance(value, dict):
        return {k: _without_none(v) for k, v in value.items() if v is not None}
    if isinstance(value, list):
        return [_without_none(v) for v in value]
    return value


def resolve_graft_step(step: dict, base_dir=".", ph=None) -> dict:
    """Replace a graft step's amino_acid / reagent / structure / recipe source by a fragment.

    With a pH, protonation follows it (see protonation.apply_ph), which may turn
    a single source into a mix of protonation variants; build_sheet always gives
    one. Without a pH nothing is titrated. The grafted nitrogen is neutral unless
    protonate_junction, junction or junction_pka say otherwise.
    """
    if "mix" in step:
        return _resolve_mix(step, base_dir, ph)
    resolved = _resolve_source(
        {k: v for k, v in step.items() if k not in ("junction_pka", "junction")}, base_dir, ph
    )
    # A recipe file may select the junction state too. The selectors act as one group:
    # if the step states any of them, those in the file are dropped.
    written = {k: resolved.pop(k) for k in ("junction_pka", "junction") if k in resolved}
    if any(k in step for k in JUNCTION_KEYS):
        for key in ("protonate_junction", "junction_fraction"):
            if key not in step:
                resolved.pop(key, None)
    else:
        step = {**step, **written}
    if "junction_pka" in step:
        value = step["junction_pka"]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError("junction_pka must be a number")
    junction = step.get("junction")
    if junction not in (None, "neutral", "protonated"):
        raise ValueError("junction must be neutral or protonated")
    if junction:
        # Applies to grafted nitrogen only; S and O donors in the same step are left alone.
        fragment = resolved["fragment"]
        donor = next(a for a in fragment["atoms"] if a["id"] == fragment["attachment_atom"])
        resolved.pop("protonate_junction", None)
        if donor["element"] == "N":
            resolved["protonate_junction"] = junction == "protonated"
    if ph is None:  # inlining only: keep the override for the build
        if "junction_pka" in step:
            resolved["junction_pka"] = step["junction_pka"]
        return resolved
    from .protonation import apply_ph

    return apply_ph(resolved, ph, step.get("junction_pka"))


def _resolve_source(step: dict, base_dir, ph) -> dict:
    sources = [key for key in SOURCE_KEYS if key in step]
    if len(sources) != 1:
        raise ValueError(f"A graft step needs exactly one of {', '.join(SOURCE_KEYS)}")
    source = sources[0]
    foreign = {k for options in _SOURCE_OPTIONS.values() for k in options} - set(_SOURCE_OPTIONS[source])
    wrong = sorted(foreign & set(step))
    if wrong:
        raise ValueError(f"Keys {wrong} do not apply to a graft step with {source}")
    if source == "fragment":
        return {**step, "fragment": _without_none(step["fragment"])}
    resolved = {k: v for k, v in step.items() if k not in (source, *_SOURCE_OPTIONS[source])}
    resolved["reaction"] = "graft"
    if source == "amino_acid":
        from .aminoacids import DEFAULT_CONFORMERS, amino_acid_fragment

        fragment = amino_acid_fragment(
            step["amino_acid"],
            attach=step.get("attach", "alpha"),
            seed=step.get("fragment_seed", 0),
            conformers=step.get("conformers", DEFAULT_CONFORMERS),
        )
        resolved["fragment"] = _without_none(fragment)
        return resolved
    if source == "peptide":
        from .aminoacids import peptide_fragment

        fragment = peptide_fragment(
            step["peptide"],
            attach=step.get("attach", "n_term"),
            c_term=step.get("c_term", "carboxylate"),
            seed=step.get("fragment_seed", 0),
            conformers=step.get("conformers"),
        )
        resolved["fragment"] = _without_none(fragment)
        return resolved
    if source == "reagent":
        from .reagents import reagent_fragment

        resolved["fragment"] = _without_none(
            reagent_fragment(
                step["reagent"], seed=step.get("fragment_seed", 0), conformers=step.get("conformers")
            )
        )
        return resolved
    path = Path(step[source])
    if not path.is_absolute():
        path = Path(base_dir) / path
    if source == "recipe":
        data = json.loads(path.read_text())
        if not isinstance(data, dict) or "fragment" not in data:
            raise ValueError(f"{path} is not a graft recipe; create one with prepare_fragment.py")
        if any(key in step for key in ("count", "fraction", "id")):
            for key in ("count", "fraction", "id"):
                data.pop(key, None)
        # Inside a build, site choice follows the build seed unless the step sets one.
        data.pop("seed", None)
        data["fragment"].setdefault("metadata", {}).setdefault("label", path.name)
        return {**_without_none(data), **resolved}
    charge = step.get("charge", 0)
    atom = step.get("attachment_atom")
    if atom is None:
        atom = automatic_attachment(path, charge=charge)
    fragment = prepare_fragment(
        path,
        attachment_atom=atom,
        charge=charge,
        seed=step.get("fragment_seed", 0),
        conformers=step.get("conformers", 1),
        optimize=False,
    )["fragment"]
    fragment["metadata"]["label"] = f"{path.name} (atom {atom})"
    # The saved recipe must not depend on the machine-specific source path.
    fragment["metadata"]["source"]["path"] = path.name
    resolved["fragment"] = _without_none(fragment)
    return resolved


def _resolve_mix(step, base_dir, ph=None):
    """Resolve every component of a mixed graft step; count/fraction apply to the total."""
    components = step["mix"]
    clash = sorted(set(step) & set(SOURCE_KEYS))
    if clash or not isinstance(components, list) or len(components) < 2:
        raise ValueError("mix must list at least two components and replace any single source")
    resolved = []
    split = False
    for number, component in enumerate(components):
        if not isinstance(component, dict) or "recipe" in component:
            raise ValueError("Each mix component names an amino_acid, peptide, reagent, structure or fragment")
        extra = sorted(set(component) & {"reaction", "count", "fraction", "id", "seed", "mix"})
        if extra:
            raise ValueError(f"Keys {extra} belong to the step, not to a mix component")
        body = {k: v for k, v in component.items() if k != "ratio"}
        # A component that selects its own junction state ignores that of the step.
        if not any(key in body for key in JUNCTION_KEYS):
            body.update({key: step[key] for key in JUNCTION_KEYS if key in step})
        entry = resolve_graft_step(body, base_dir, ph)
        entry.pop("reaction", None)
        ratio = component.get("ratio", 1)
        if "mix" in entry:  # protonation variants share this component's ratio
            split = True
            resolved += [{**v, "ratio": ratio * v["ratio"], "group": number} for v in entry["mix"]]
        else:
            resolved.append({**entry, "ratio": ratio, "group": number})
    if not split:
        resolved = [{k: v for k, v in entry.items() if k != "group"} for entry in resolved]
    shared = ("mix", *JUNCTION_KEYS)
    outer = {k: v for k, v in step.items() if k not in shared}
    outer["reaction"] = "graft"
    return {**outer, "mix": resolved}
