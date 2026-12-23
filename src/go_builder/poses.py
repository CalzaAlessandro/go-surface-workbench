"""A pose from any docking program, as complete Amber coordinates in the frame of the receptor.

Programs differ in three ways: they drop hydrogens, they reorder atoms, and some move the receptor. Here the
ligand is matched to its Amber template, missing hydrogens are placed from a reference geometry, and a moved
receptor is brought back by superposition. Nothing is guessed silently: each step is in the report.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import parmed as pmd

from .complexes import StereoInversion, _check_pose_bonds, _ff_equivalent, _plain_graph, _verify_tetrahedral_stereo

# A receptor written by a docking program carries PDB rounding only.
_RECEPTOR_FIT = 0.05  # A
_RIGID_FIT = 0.01  # A; below it the program moved the ligand as a rigid body
_INTERACTION_RANGE = 8.0  # A
_MAX_MATCHES = 4096
_PDBQT_ELEMENTS = {"A": "C", "NA": "N", "NS": "N", "OA": "O", "OS": "O", "SA": "S", "HD": "H", "HS": "H",
                   "G": None, "CG0": "C", "G0": None, "W": None}
_COVALENT = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05, "Cl": 1.02, "Br": 1.20,
             "I": 1.39, "Si": 1.11, "B": 0.84}
_SYMBOLS = set(pmd.periodic_table.Element) - {"EP"}


def _symbol(text):
    text = re.sub(r"[^A-Za-z]", "", text).capitalize()
    for candidate in (text[:2], text[:1]):
        if candidate in _COVALENT:
            return candidate
    raise ValueError(f"Cannot read an element from {text!r}")


def _pdb_atom(line, pdbqt, elements):
    name = line[12:16].strip()
    if pdbqt:
        kind = line.split()[-1]
        symbol = _PDBQT_ELEMENTS[kind.upper()] if kind.upper() in _PDBQT_ELEMENTS else _symbol(kind)
        if symbol is None:
            return None
    else:
        field = line[76:78].strip().capitalize()
        # Some programs leave the element out, or write other data in its columns.
        symbol = field if field in _SYMBOLS else elements.get(name) or _symbol(name)
    try:
        xyz = [float(line[k:k + 8]) for k in (30, 38, 46)]
    except ValueError as exc:
        raise ValueError(f"Invalid coordinates in the pose: {line.rstrip()}") from exc
    return name, symbol, xyz


def _read_pdb(path, elements):
    pdbqt = path.suffix.lower() in (".pdbqt", ".dlg")
    lines = path.read_text().splitlines()
    if path.suffix.lower() == ".dlg":  # AutoDock 4 and AutoDock-GPU: the poses are PDBQT behind a tag
        lines = [line[len("DOCKED: "):] for line in lines if line.startswith("DOCKED: ")]
    poses, current = [], []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            atom = _pdb_atom(line, pdbqt, elements)
            if atom is not None:
                current.append(atom)
        elif line.split()[:1] in (["MODEL"], ["ENDMDL"], ["END"]) and current:
            poses.append((current, None))
            current = []
    return poses + ([(current, None)] if current else [])


def _read_mol2(path):
    poses = []
    for block in path.read_text().split("@<TRIPOS>MOLECULE")[1:]:
        sections = {part.split("\n", 1)[0].strip(): part.split("\n", 1)[1] if "\n" in part else ""
                    for part in ("MOLECULE" + block).split("@<TRIPOS>")}
        atoms, serial, bonds = [], {}, set()
        for line in sections.get("ATOM", "").splitlines():
            fields = line.split()
            if len(fields) < 6 or line.lstrip().startswith("#"):
                continue
            kind = fields[5].split(".")[0]
            if kind in ("LP", "Du"):
                continue
            serial[fields[0]] = len(atoms)
            atoms.append((fields[1], _symbol(kind), [float(v) for v in fields[2:5]]))
        for line in sections.get("BOND", "").splitlines():
            fields = line.split()
            if len(fields) >= 4 and fields[1] in serial and fields[2] in serial:
                bonds.add(tuple(sorted((serial[fields[1]], serial[fields[2]]))))
        if atoms:
            poses.append((atoms, bonds or None))
    return poses


def _read_sdf_all(path):
    from rdkit import Chem

    poses = []
    for mol in Chem.SDMolSupplier(str(path), removeHs=False, sanitize=False):
        if mol is None or not mol.GetNumConformers():
            raise ValueError(f"Unreadable molecule in {path}")
        xyz = mol.GetConformer().GetPositions()
        names = [f"#{i}" for i in range(mol.GetNumAtoms())]
        if mol.HasProp("GO_BUILDER_ATOM_NAMES"):
            names = json.loads(mol.GetProp("GO_BUILDER_ATOM_NAMES"))
        atoms = [(name, a.GetSymbol(), list(p)) for name, a, p in zip(names, mol.GetAtoms(), xyz, strict=True)]
        poses.append((atoms, {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}))
    return poses


def read_poses(path, elements=None):
    """All poses of a file: a list of (atoms, bonds); atoms are (name, element, xyz), bonds may be ``None``."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in (".sdf", ".sd", ".mol"):
        poses = _read_sdf_all(path)
    elif suffix == ".mol2":
        poses = _read_mol2(path)
    else:
        poses = _read_pdb(path, elements or {})
    if not poses:
        raise ValueError(f"No pose found in {path}")
    return poses


def fit(moving, target):
    """Rotation, translation and RMSD of the best superposition of ``moving`` on ``target`` (no reflection)."""
    a, b = moving.mean(axis=0), target.mean(axis=0)
    u, _, vt = np.linalg.svd((moving - a).T @ (target - b))
    flip = np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt)) or 1.0])
    rotation = u @ flip @ vt
    rmsd = float(np.sqrt(((((moving - a) @ rotation + b) - target) ** 2).sum(axis=1).mean()))
    return rotation, b - a @ rotation, rmsd


def _join_halves(poses, n_receptor, n_ligand):
    """Join receptor and ligand when an END record stands between them, as PatchDock can write."""
    sizes = [sum(atom[1] != "H" for atom in atoms) for atoms, _ in poses]
    if len(poses) % 2 or n_receptor == n_ligand or any(
        sorted(sizes[k:k + 2]) != sorted((n_receptor, n_ligand)) for k in range(0, len(poses), 2)
    ):
        return poses
    return [(poses[k][0] + poses[k + 1][0], None) for k in range(0, len(poses), 2)]


def _split_receptor(atoms, receptor, n_ligand):
    """Ligand atoms of a pose that also holds the receptor, moved back to the frame of the receptor."""
    if receptor is None:
        raise ValueError("The pose has more atoms than the ligand; give --boxes, so the receptor can be recognized")
    heavy = [i for i, atom in enumerate(atoms) if atom[1] != "H"]
    elements = [symbol for _, symbol, _ in receptor]
    target = np.array([xyz for _, _, xyz in receptor])
    if len(heavy) != len(receptor) + n_ligand:
        raise ValueError(
            f"The pose has {len(heavy)} heavy atoms; the ligand has {n_ligand} and the receptor {len(receptor)}"
        )
    best = None
    for block, first, last in (
        (heavy[:len(receptor)], heavy[len(receptor)], len(atoms)), (heavy[n_ligand:], 0, heavy[n_ligand])
    ):
        if [atoms[i][1] for i in block] != elements:
            continue
        rotation, shift, rmsd = fit(np.array([atoms[i][2] for i in block]), target)
        if best is None or rmsd < best[2]:
            best = rotation, shift, rmsd, first, last
    if best is None or best[2] > _RECEPTOR_FIT:
        raise ValueError(
            "The receptor inside the pose is not the one of --boxes"
            + (f" (RMSD {best[2]:.2f} A)" if best else " (different elements)")
        )
    rotation, shift, rmsd, first, last = best
    # Hydrogens between the two molecules belong to the ligand only if they are bonded to it.
    chosen = atoms[first:last]
    points = np.array([atom[2] for atom in chosen])
    solid = np.array([atom[1] != "H" for atom in chosen])
    near = np.linalg.norm(points[:, None] - points[solid][None], axis=2).min(axis=1) < 1.35
    moved = points @ rotation + shift
    travelled = float(np.linalg.norm(np.eye(3) - rotation) + np.linalg.norm(shift)) > 1e-2
    return [
        (name, symbol, xyz.tolist()) for (name, symbol, _), xyz, keep in zip(chosen, moved, near, strict=True) if keep
    ], {"receptor_in_pose": True, "receptor_moved_back": travelled, "receptor_rmsd_angstrom": round(rmsd, 4)}


def _match_heavy(structure, atoms, bonds):
    """Maps from template heavy atoms to pose atoms, and how they were found."""
    heavy = [a.idx for a in structure.atoms if a.atomic_number > 1]
    found = [i for i, atom in enumerate(atoms) if atom[1] != "H"]
    if len(heavy) != len(found):
        raise ValueError(f"The pose has {len(found)} heavy atoms, the ligand topology {len(heavy)}")
    points = np.array([atom[2] for atom in atoms])
    by_name = {atoms[i][0]: i for i in found}
    names = [structure.atoms[i].name for i in heavy]
    if len(set(names)) == len(names) and set(names) == set(by_name):
        # Some programs renumber the atoms with the same names: the bonds must hold too.
        chosen = {i: by_name[n] for i, n in zip(heavy, names, strict=True)}
        radius = {i: _COVALENT.get(atoms[j][1], 1.2) for i, j in chosen.items()}
        if all(structure.atoms[i].element_name == atoms[j][1] for i, j in chosen.items()) and all(
            np.linalg.norm(points[chosen[a]] - points[chosen[b]]) < 1.25 * (radius[a] + radius[b])
            for a, b in ((x.atom1.idx, x.atom2.idx) for x in structure.bonds) if a in chosen and b in chosen
        ):
            return heavy, [list(chosen.values())], "names"
    how = "bonds"
    if bonds is None:
        how = "distances"
        radii = np.array([_COVALENT.get(atom[1], 1.2) for atom in atoms])
        gaps = np.linalg.norm(points[:, None] - points[None], axis=2)
        bonds = {(i, j) for i in found for j in found if i < j and gaps[i, j] < 1.25 * (radii[i] + radii[j])}
    edges = {tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in structure.bonds}
    numbers = [a.atomic_number for a in structure.atoms]
    pose_numbers = [pmd.periodic_table.AtomicNum[atom[1]] for atom in atoms]
    template, pose = _plain_graph(numbers, edges, heavy), _plain_graph(pose_numbers, bonds, found)
    if template.GetNumBonds() != pose.GetNumBonds():
        raise ValueError("The bonds between heavy atoms differ between the pose and the ligand topology")
    matches = pose.GetSubstructMatches(template, uniquify=False, maxMatches=_MAX_MATCHES + 1)
    if not matches:
        raise ValueError("The pose is not the molecule of the ligand topology")
    if len(matches) > _MAX_MATCHES:
        raise ValueError("Too many equivalent atom matches; keep the atom names of the topology in the pose file")
    return heavy, [[found[k] for k in match] for match in matches], how


def _place_hydrogens(structure, reference, coords, atoms, heavy):
    """Hydrogens of the pose where complete around an atom; otherwise from the reference, by local superposition."""
    neighbours = [[p.idx for p in a.bond_partners] for a in structure.atoms]
    hydrogens = [i for i, atom in enumerate(atoms) if atom[1] == "H"]
    positions = np.array([atom[2] for atom in atoms])
    owned: dict[int, list[int]] = {i: [] for i in heavy}
    for h in hydrogens:
        gaps = np.linalg.norm(coords[heavy] - positions[h], axis=1)
        nearest = int(np.argmin(gaps))
        if gaps[nearest] > 1.6:
            raise ValueError("A hydrogen of the pose is not bonded to the ligand")
        owned[heavy[nearest]].append(h)
    kept, rebuilt, free = 0, 0, 0
    for parent in heavy:
        wanted = [i for i in neighbours[parent] if structure.atoms[i].atomic_number == 1]
        if not wanted:
            if owned[parent]:
                raise ValueError(f"The pose has a hydrogen on {structure.atoms[parent].name}, the topology has none")
            continue
        around = [i for i in neighbours[parent] if structure.atoms[i].atomic_number > 1]
        if len(owned[parent]) > len(wanted):
            raise ValueError(f"The pose has more hydrogens on {structure.atoms[parent].name} than the topology")
        fragment = [parent, *around]
        if len(around) == 1:  # the hydrogens turn about this bond; take the reference torsion
            fragment += [i for i in neighbours[around[0]] if structure.atoms[i].atomic_number > 1 and i != parent]
        if len(fragment) < 2:
            rotation, shift = np.eye(3), coords[parent] - reference[parent]
        else:
            rotation, shift, _ = fit(reference[fragment], coords[fragment])
            shift = coords[parent] - reference[parent] @ rotation
        guess = reference[wanted] @ rotation + shift
        if len(owned[parent]) == len(wanted):
            if not all(_ff_equivalent(structure.atoms[wanted[0]], structure.atoms[i]) for i in wanted[1:]):
                raise ValueError(f"Unequal hydrogens on {structure.atoms[parent].name}: remove them from the pose file")
            # Nearest pairing keeps pro-R and pro-S hydrogens on their sides.
            from scipy.optimize import linear_sum_assignment

            points = positions[owned[parent]]
            rows, columns = linear_sum_assignment(np.linalg.norm(guess[:, None] - points[None], axis=2))
            for row, column in zip(rows, columns, strict=True):
                coords[wanted[row]] = points[column]
            kept += len(wanted)
        else:
            coords[wanted] = guess
            rebuilt += len(wanted)
            free += len(wanted) if len(around) <= 1 else 0
    return {"hydrogens_from_pose": kept, "hydrogens_placed": rebuilt, "hydrogens_placed_with_free_torsion": free}


def _check_rim(boxes_file, document, coords):
    """Refuse a pose whose surroundings include the outer edge of the copied sheet."""
    periodic = document.get("periodic")
    if not periodic:
        return
    margin = periodic["copies_reach_beyond_boxes_angstrom"] - _INTERACTION_RANGE
    for axis in ("xyz".index(name) for name in periodic["axes"]):
        low = min(b["center"][axis] - b["size"][axis] / 2 for b in document["boxes"])
        high = max(b["center"][axis] + b["size"][axis] / 2 for b in document["boxes"])
        if coords[:, axis].min() < low - margin or coords[:, axis].max() > high + margin:
            raise ValueError(
                "The pose is at the outer edge of the copied sheet, which does not exist in the periodic sheet; "
                "use a pose inside the boxes"
            )


def import_pose(pose, ligand_topology, output, *, reference_coordinates=None, boxes=None, model=1) -> dict:
    """Write the ligand of a docking pose as an Amber restart, ready for ``assemble_complex``."""
    pose, output = Path(pose), Path(output)
    if output.suffix.lower() not in (".rst7", ".inpcrd"):
        raise ValueError("The output must be a .rst7 file")
    if output.exists():
        raise FileExistsError(f"Choose a fresh output file: {output}")
    structure = pmd.load_file(str(ligand_topology))
    if not isinstance(structure, pmd.amber.AmberParm):
        raise ValueError("The ligand needs a complete Amber topology")
    if reference_coordinates is not None:
        restart = pmd.load_file(str(ligand_topology), xyz=str(reference_coordinates))
        structure.coordinates = restart.coordinates
    reference = None if structure.coordinates is None else np.array(structure.coordinates)
    n_heavy = sum(a.atomic_number > 1 for a in structure.atoms)
    if not n_heavy:
        raise ValueError("The ligand has no heavy atom")
    poses = read_poses(pose, {a.name: a.element_name for a in structure.atoms})
    document = receptor = None
    if boxes is not None:
        document = json.loads(Path(boxes).read_text())
        [(records, _)] = _read_pdb(Path(boxes).parent / document["receptor_pdb"], {})
        receptor = [atom for atom in records if atom[1] != "H"]
        poses = _join_halves(poses, len(receptor), n_heavy)
    if type(model) is not int or not 1 <= model <= len(poses):
        raise ValueError(f"The file has {len(poses)} poses; --model must be between 1 and that")
    atoms, bonds = poses[model - 1]

    report: dict = {"receptor_in_pose": False}
    if sum(atom[1] != "H" for atom in atoms) > n_heavy:
        atoms, report = _split_receptor(atoms, receptor, n_heavy)
        bonds = None

    heavy, matches, how = _match_heavy(structure, atoms, bonds)
    for match in matches[1:]:
        # A symmetry that exchanges atoms with different charges or types has no safe choice.
        place = {pose_atom: template for template, pose_atom in zip(heavy, matches[0], strict=True)}
        if not all(
            _ff_equivalent(structure.atoms[i], structure.atoms[place[j]]) for i, j in zip(heavy, match, strict=True)
        ):
            raise ValueError(
                "Equivalent positions of the ligand have different charges or types; keep the atom names of the "
                "topology in the pose file"
            )
    points = np.array([atom[2] for atom in atoms], dtype=float)
    n_hydrogens = sum(atom[1] == "H" for atom in atoms)
    complete = n_hydrogens == len(structure.atoms) - n_heavy
    if not complete and reference is None:
        raise ValueError("The pose lacks hydrogens: give --ligand-reference-coordinates, the ligand before docking")
    if reference is not None:
        matches = sorted(matches, key=lambda match: fit(reference[heavy], points[match])[2])
    edges = {tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in structure.bonds}
    graph = _plain_graph([a.atomic_number for a in structure.atoms], edges)
    refusal = None
    for match in matches:
        coords = np.full((len(structure.atoms), 3), np.nan)
        coords[heavy] = points[match]
        rigid = None
        if reference is not None and n_heavy >= 3:
            rigid = fit(reference[heavy], points[match])[2]
        base = reference if reference is not None else np.where(np.isnan(coords), 0.0, coords)
        placed = _place_hydrogens(structure, base, coords, atoms, heavy)
        if rigid is not None and rigid < _RIGID_FIT:
            placed["hydrogens_placed_with_free_torsion"] = 0  # the torsions are those of the reference
        try:
            _verify_tetrahedral_stereo(structure, coords, graph)
        except StereoInversion as error:
            refusal = refusal or error
            continue
        break
    else:
        raise refusal
    _check_pose_bonds(structure, coords)
    if document is not None:
        _check_rim(boxes, document, coords)
    restart = pmd.amber.Rst7(natom=len(structure.atoms))
    restart.coordinates = coords
    output.parent.mkdir(parents=True, exist_ok=True)
    restart.write(str(output))
    return {
        "coordinates": str(output),
        "poses_in_file": len(poses),
        "model": model,
        "atoms_matched_by": how,
        "rigid_ligand": bool(rigid is not None and rigid < _RIGID_FIT),
        **report,
        **placed,
    }
