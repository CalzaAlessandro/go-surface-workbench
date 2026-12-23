"""A pose from any docking program, as complete Amber coordinates in the frame of the receptor.

Programs differ in three ways: they drop hydrogens, they reorder atoms, and some move the receptor. Here the
ligand is matched to its Amber template, missing hydrogens are placed from a reference geometry, and a moved
receptor is brought back by superposition. Nothing is guessed silently: each step is in the report.
"""

from __future__ import annotations

import itertools
import json
import re
from pathlib import Path

import numpy as np
import parmed as pmd
from scipy.spatial import cKDTree

from .complexes import StereoInversion, _check_pose_bonds, _ff_equivalent, _plain_graph, _verify_tetrahedral_stereo

# A receptor written by a docking program carries PDB rounding only.
_RECEPTOR_FIT = 0.05  # A
_SAME_SHAPE = 0.03  # A; matches this close to the reference shape cannot be told apart
_RIGID_FIT = 0.01  # A; below it the program moved the ligand as a rigid body
_INTERACTION_RANGE = 8.0  # A
_MAX_MATCHES = 4096
# NA is an acceptor nitrogen, Na sodium.
_PDBQT_ELEMENTS = {"A": "C", "NA": "N", "NS": "N", "OA": "O", "OS": "O", "SA": "S", "HD": "H", "HS": "H", "W": None}
_COVALENT = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "S": 1.05, "Cl": 1.02, "Br": 1.20,
             "I": 1.39, "Si": 1.11, "B": 0.84}
_SYMBOLS = set(pmd.periodic_table.Element) - {"EP"}


class _Name(str):
    """Atom name that remembers its residue in the pose file."""

    residue: tuple | None = None


def _named(name, *residue):
    name = _Name(name)
    name.residue = residue
    return name


def _typed_symbol(kind):
    """Element of an atom type: Zn or ZN is zinc, but the GAFF type ca is a carbon."""
    if not kind.islower() and kind.capitalize() in _SYMBOLS:
        return kind.capitalize()
    return _symbol(kind)


def _symbol(text):
    text = re.sub(r"[^A-Za-z]", "", text).capitalize()
    for candidate in (text[:2], text[:1]):
        if candidate in _COVALENT:
            return candidate
    raise ValueError(f"Cannot read an element from {text!r}")


def _pdb_atom(line, pdbqt, elements):
    name = line[12:16].strip()
    if pdbqt:
        kind = re.sub(r"^CG\d*$", "C", line.split()[-1])
        if re.fullmatch(r"G\d*", kind):  # closure of a macrocycle that Meeko opened, not an atom
            return None
        symbol = _PDBQT_ELEMENTS[kind] if kind in _PDBQT_ELEMENTS else _typed_symbol(kind)
        if symbol is None:
            return None
    else:
        field = line[76:78].strip().capitalize()
        # Some programs leave the element out, or write other data in its columns. The name CL can be a carbon.
        symbol = field if field in _SYMBOLS else (
            elements.get((line[17:20].strip(), name)) or elements.get(name) or _symbol(name)
        )
    try:
        xyz = [float(line[k:k + 8]) for k in (30, 38, 46)]
    except ValueError as exc:
        raise ValueError(f"Invalid coordinates in the pose: {line.rstrip()}") from exc
    return _named(name, line[21], line[22:27], line[17:20].strip()), symbol, xyz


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
            atoms.append((_named(fields[1], *fields[6:8]), _typed_symbol(kind), [float(v) for v in fields[2:5]]))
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
    framework = [atom for atom in receptor if atom[1] != "H"]
    elements = [symbol for _, symbol, _ in framework]
    target = np.array([xyz for _, _, xyz in framework])
    n_receptor = len(framework)
    if len(heavy) != n_receptor + n_ligand:
        raise ValueError(
            f"The pose has {len(heavy)} heavy atoms; the ligand has {n_ligand} and the receptor {n_receptor}"
        )
    best = None
    for block, first, last in (
        (heavy[:n_receptor], heavy[n_receptor], len(atoms)), (heavy[n_ligand:], 0, heavy[n_ligand])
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
    # The file can list the hydrogens anywhere. In a tight pose a hydrogen of the ligand can be nearer to the sheet
    # than to its own atom, so those of the receptor are recognized by their known positions first.
    everything = np.array([atom[2] for atom in atoms]) @ rotation + shift
    ours = [index for index in heavy if first <= index < last]
    to_ligand = cKDTree(everything[ours]).query(everything)[0]
    to_receptor = cKDTree(target).query(everything)[0]
    hydrogens = [xyz for _, symbol, xyz in receptor if symbol == "H"]
    to_known = cKDTree(np.array(hydrogens)).query(everything)[0] if hydrogens else to_receptor - to_ligand

    def in_ligand(k):
        if atoms[k][1] != "H":
            return first <= k < last
        if to_receptor[k] < 1.25 < to_ligand[k]:  # a hydrogen of the receptor that the program turned
            return False
        return to_ligand[k] < 1.6 and to_known[k] > (_RECEPTOR_FIT if hydrogens else 0.0)

    members = [k for k in range(len(atoms)) if in_ligand(k)]
    chosen = [atoms[k] for k in members]
    moved = everything[members]
    travelled = float(np.linalg.norm(np.eye(3) - rotation) + np.linalg.norm(shift)) > 1e-2
    return [
        (name, symbol, xyz.tolist()) for (name, symbol, _), xyz in zip(chosen, moved, strict=True)
    ], {"receptor_in_pose": True, "receptor_moved_back": travelled, "receptor_rmsd_angstrom": round(rmsd, 4)}


def _owners(atoms, points, heavy):
    """Pose hydrogens of each heavy atom of the pose."""
    owned: dict[int, list[int]] = {i: [] for i in heavy}
    for h, atom in enumerate(atoms):
        if atom[1] == "H":
            gaps = np.linalg.norm(points[heavy] - points[h], axis=1)
            nearest = int(np.argmin(gaps))
            if gaps[nearest] > 1.6:
                raise ValueError("A hydrogen of the pose is not bonded to the ligand")
            owned[heavy[nearest]].append(h)
    return owned


def _match_heavy(structure, atoms, bonds, reference):
    """Template heavy atoms, the pose atom of each, and how they were found.

    A docking program can exchange equivalent atoms. The match is the one with the bond lengths, angles and
    handedness of the reference around every atom, and with each polar hydrogen on the atom that has it.
    """
    heavy = [a.idx for a in structure.atoms if a.atomic_number > 1]
    found = [i for i, atom in enumerate(atoms) if atom[1] != "H"]
    if len(heavy) != len(found):
        raise ValueError(f"The pose has {len(found)} heavy atoms, the ligand topology {len(heavy)}")
    points = np.array([atom[2] for atom in atoms], dtype=float)
    neighbours = {i: [p.idx for p in structure.atoms[i].bond_partners if p.atomic_number > 1] for i in heavy}
    wanted = {i: len(structure.atoms[i].bond_partners) - len(neighbours[i]) for i in heavy}
    given = {j: len(hydrogens) for j, hydrogens in _owners(atoms, points, found).items()}
    complete = sum(given.values()) == sum(wanted.values())
    polar = any(given[j] and atoms[j][1] != "C" for j in found)

    def hydrogens_fit(i, j):
        if complete or (polar and structure.atoms[i].atomic_number != 6):
            return given[j] == wanted[i]
        return given[j] <= wanted[i]

    stars: dict[tuple, float] = {}

    def distortion(i, match):
        """Misfit of an atom and its neighbours to the reference; mirrored neighbours do not fit."""
        if reference is None:
            return 0.0
        star = [i, *neighbours[i]]
        key = (i, *(match[k] for k in star))
        if key not in stars:
            stars[key] = fit(reference[star], points[list(key[1:])])[2] if len(star) > 1 else 0.0
        return stars[key]

    def worst(match):
        return max(distortion(i, match) for i in heavy)

    def equivalent(first, second):
        place = {j: i for i, j in first.items()}
        return all(_ff_equivalent(structure.atoms[i], structure.atoms[place[j]]) for i, j in second.items())

    by_name = {str(atoms[j][0]): j for j in found}
    names = {i: structure.atoms[i].name for i in heavy}
    if len(structure.residues) > 1:  # atom names repeat: use the position of the residue too
        places = {tag: n for n, tag in enumerate(dict.fromkeys(getattr(atoms[j][0], "residue", None) for j in found))}
        by_name = {(places[getattr(atoms[j][0], "residue", None)], str(atoms[j][0])): j for j in found}
        with_heavy = dict.fromkeys(structure.atoms[i].residue.idx for i in heavy)
        order = {residue: n for n, residue in enumerate(with_heavy)}
        names = {i: (order[structure.atoms[i].residue.idx], name) for i, name in names.items()}
    if len(by_name) == len(set(names.values())) == len(names) and set(names.values()) == set(by_name):
        # Some programs renumber the atoms with the same names: bonds, hydrogens and shape must hold too.
        match = {i: by_name[name] for i, name in names.items()}
        radius = {i: _COVALENT.get(atoms[j][1], 1.2) for i, j in match.items()}
        drawn = None if bonds is None else {frozenset(b) for b in bonds if set(b) <= set(found)}
        if (
            (drawn is None or drawn == {frozenset((match[a], match[b])) for a in heavy for b in neighbours[a]})
            and all(structure.atoms[i].element_name == atoms[j][1] and hydrogens_fit(i, j) for i, j in match.items())
            and all(np.linalg.norm(points[match[a]] - points[match[b]]) < 1.25 * (radius[a] + radius[b])
                    for a in heavy for b in neighbours[a])
            and worst(match) < 0.15
        ):
            return heavy, match, "names"

    how = "bonds"
    if bonds is None:
        how = "distances"
        radii = np.array([_COVALENT.get(atom[1], 1.2) for atom in atoms])
        gaps = np.linalg.norm(points[:, None] - points[None], axis=2)
        bonds = {(i, j) for i in found for j in found if i < j and gaps[i, j] < 1.25 * (radii[i] + radii[j])}
    linked: dict[int, list[int]] = {j: [] for j in found}
    for a, b in bonds:
        if a in linked and b in linked:
            linked[a].append(b)
            linked[b].append(a)
    if sum(map(len, linked.values())) != sum(map(len, neighbours.values())):
        raise ValueError("The bonds between heavy atoms differ between the pose and the ligand topology")

    # Like terminal atoms on one atom (CF3, isopropyl, COO) are placed after the rest: their permutations multiply.
    numbers = {i: structure.atoms[i].atomic_number for i in heavy}
    pose_numbers = {j: pmd.periodic_table.AtomicNum[atoms[j][1]] for j in found}
    codes: dict[tuple, int] = {}

    def split(links, elements):
        leaves = {}
        for parent, partners in links.items():
            groups: dict[int, list[int]] = {}
            for k in partners:
                if len(links[k]) == 1 and len(partners) > 1:
                    groups.setdefault(elements[k], []).append(k)
            groups = {element: members for element, members in groups.items() if len(members) > 1}
            if groups:
                leaves[parent] = groups
        removed = {k for groups in leaves.values() for members in groups.values() for k in members}
        core = [k for k in links if k not in removed]
        graph = _plain_graph(elements, {(a, b) for a in links for b in links[a] if a < b}, core)
        for local, k in enumerate(core):
            if k in leaves:
                signature = tuple(sorted((element, len(members)) for element, members in leaves[k].items()))
                graph.GetAtomWithIdx(local).SetIsotope(codes.setdefault(signature, len(codes) + 1))
        return core, leaves, graph

    core, leaves, template = split(neighbours, numbers)
    pose_core, pose_leaves, pose = split(linked, pose_numbers)
    raw = () if len(core) != len(pose_core) else pose.GetSubstructMatches(
        template, uniquify=False, maxMatches=_MAX_MATCHES + 1)
    if not raw:
        raise ValueError("The pose is not the molecule of the ligand topology")
    if len(raw) > _MAX_MATCHES:
        raise ValueError("Too many equivalent atom matches; keep the atom names of the topology in the pose file")
    unclear = ("Equivalent positions of the ligand have different charges or types; keep the atom names of the "
               "topology in the pose file")
    candidates = []
    for found_match in raw:
        match = {i: pose_core[k] for i, k in zip(core, found_match, strict=True)}
        ambiguous = False
        if not all(hydrogens_fit(i, j) for i, j in match.items()):
            continue
        for parent, groups in leaves.items():
            for element, members in groups.items():
                options = []
                for order in itertools.permutations(pose_leaves[match[parent]][element]):
                    part = dict(zip(members, order, strict=True))
                    if all(hydrogens_fit(i, j) for i, j in part.items()):
                        options.append(part)
                if not options:
                    break
                # Other groups on the same atom may not be placed yet: compare what is there.
                star = [parent, *(k for k in neighbours[parent] if k in match or k in members)]

                def misfit(part, star=star, match=match):
                    if reference is None:
                        return 0.0
                    trial = {**match, **part}
                    return fit(reference[star], points[[trial[k] for k in star]])[2]

                scored = sorted(((misfit(part), number, part) for number, part in enumerate(options)))
                ambiguous |= any(
                    value < scored[0][0] + _SAME_SHAPE and not equivalent(scored[0][2], part)
                    for value, _, part in scored[1:]
                )
                match.update(scored[0][2])
            else:
                continue
            break
        else:
            candidates.append((worst(match), ambiguous, match))
    if not candidates:
        raise ValueError("The hydrogens of the pose are not those of the topology: check the protonation state")
    least = min(value for value, _, _ in candidates)
    close = [(ambiguous, match) for value, ambiguous, match in candidates if value < least + _SAME_SHAPE]
    if close[0][0] or not all(equivalent(close[0][1], match) for _, match in close[1:]):
        raise ValueError(unclear)
    if reference is not None:
        close.sort(key=lambda item: fit(reference[heavy], points[[item[1][i] for i in heavy]])[2])
    return heavy, close[0][1], how


def _check_hands(structure, reference, coords, heavy):
    """Refuse a pose whose heavy atoms are the mirror image of the reference around a tetrahedral atom."""
    for i in heavy:
        atom = structure.atoms[i]
        around = [p.idx for p in atom.bond_partners if p.atomic_number > 1][:3]
        pyramid = len(atom.bond_partners) == 4 or (len(atom.bond_partners) == 3 and atom.atomic_number in (15, 16))
        if len(around) < 3 or not pyramid:
            continue
        volumes = []
        for xyz in (reference, coords):
            arms = xyz[around] - xyz[i]
            volumes.append(np.linalg.det(arms / np.linalg.norm(arms, axis=1)[:, None]))
        if volumes[0] * volumes[1] < 0:
            raise StereoInversion(f"The pose is inverted at atom {atom.name}")


def _place_hydrogens(structure, reference, coords, positions, heavy, owned):
    """Hydrogens of the pose; the missing ones from the reference, by local superposition on what the pose has."""
    neighbours = [[p.idx for p in a.bond_partners] for a in structure.atoms]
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
        if owned[parent] and not all(
            _ff_equivalent(structure.atoms[wanted[0]], structure.atoms[i]) for i in wanted[1:]
        ):
            raise ValueError(f"Unequal hydrogens on {structure.atoms[parent].name}: remove them from the pose file")
        if 0 < len(owned[parent]) < len(wanted):
            # The hydrogens of the pose fix the torsion; the best placement of the reference around them gives the rest.
            given = positions[owned[parent]]
            best = None
            for choice in itertools.permutations(wanted, len(given)):
                rotation, _, misfit = fit(
                    reference[[parent, *around, *choice]], np.vstack([coords[[parent, *around]], given])
                )
                if best is None or misfit < best[0]:
                    best = misfit, choice, rotation
            _, choice, rotation = best
            coords[wanted] = (reference[wanted] - reference[parent]) @ rotation + coords[parent]
            coords[list(choice)] = given
            kept += len(given)
            rebuilt += len(wanted) - len(given)
            free += len(wanted) - len(given) if len(around) + len(given) < 2 else 0
        elif len(owned[parent]) == len(wanted):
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
    elements = {a.name: a.element_name for a in structure.atoms}
    document = receptor = None
    if boxes is not None:
        document = json.loads(Path(boxes).read_text())
        receptor_pdb = Path(boxes).parent / document["receptor_pdb"]
        [(receptor, _)] = _read_pdb(receptor_pdb, {})
        lines = [line for line in receptor_pdb.read_text().splitlines() if line.startswith(("ATOM", "HETATM"))]
        elements |= {(line[17:20].strip(), atom[0]): atom[1] for line, atom in zip(lines, receptor, strict=True)}
    poses = read_poses(pose, elements)
    if receptor is not None:
        poses = _join_halves(poses, sum(atom[1] != "H" for atom in receptor), n_heavy)
    if type(model) is not int or not 1 <= model <= len(poses):
        raise ValueError(f"The file has {len(poses)} poses; --model must be between 1 and that")
    atoms, bonds = poses[model - 1]

    report: dict = {"receptor_in_pose": False}
    if sum(atom[1] != "H" for atom in atoms) > n_heavy:
        atoms, report = _split_receptor(atoms, receptor, n_heavy)
        bonds = None

    points = np.array([atom[2] for atom in atoms], dtype=float)
    n_hydrogens = sum(atom[1] == "H" for atom in atoms)
    if n_hydrogens < len(structure.atoms) - n_heavy and reference is None:
        raise ValueError("The pose lacks hydrogens: give --ligand-reference-coordinates, the ligand before docking")
    heavy, match, how = _match_heavy(structure, atoms, bonds, reference)
    coords = np.full((len(structure.atoms), 3), np.nan)
    coords[heavy] = points[[match[i] for i in heavy]]
    rigid = None
    if reference is not None:
        _check_hands(structure, reference, coords, heavy)
        if n_heavy >= 3:
            rigid = fit(reference[heavy], coords[heavy])[2]
    base = reference if reference is not None else np.where(np.isnan(coords), 0.0, coords)
    owned = _owners(atoms, points, list(match.values()))
    placed = _place_hydrogens(structure, base, coords, points, heavy, {i: owned[match[i]] for i in heavy})
    if rigid is not None and rigid < _RIGID_FIT:
        placed["hydrogens_placed_with_free_torsion"] = 0  # the torsions are those of the reference
    edges = {tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in structure.bonds}
    _verify_tetrahedral_stereo(structure, coords, _plain_graph([a.atomic_number for a in structure.atoms], edges))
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
