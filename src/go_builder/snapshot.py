"""Prepare a complete docking receptor from an actual Amber conformation.

Periodic solvent wrapping is removed through existing covalent bonds. Atoms
are never projected onto a plane, rotated, retyped or connected by proximity.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import shutil
from collections import deque
from pathlib import Path

import numpy as np
import parmed as pmd

from .complexes import _check_pose_bonds, _read_pose, _write_component, require_standard_exclusions
from .model import load_model, save_model, write_pdb
from .topology import _check_parameterized, import_amber


def _hash(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _cell(box):
    if box is None:
        return None
    box = np.asarray(box, dtype=float)
    if box.shape != (6,) or not np.isfinite(box).all() or np.any(box[:3] <= 0):
        raise ValueError(
            "Snapshot cell must contain three positive lengths and three finite angles"
        )
    if np.any(box[3:] <= 0) or np.any(box[3:] >= 180):
        raise ValueError("Invalid snapshot cell angles")
    vectors = pmd.geometry.box_lengths_and_angles_to_vectors(*box)
    if hasattr(vectors, "value_in_unit"):
        vectors = vectors.value_in_unit(pmd.unit.angstroms)
    cell = np.asarray(vectors, dtype=float)
    if cell.shape != (3, 3) or abs(np.linalg.det(cell)) < 1e-8:
        raise ValueError("Singular snapshot cell")
    return cell


def make_whole(coordinates, bonds, cell):
    """Unwrap finite components by their explicit zero-based covalent edges.

    Conflicting cycle translations indicate a covalently winding graph or
    inconsistent input. Such a graph cannot be exported as a finite receptor.
    """
    xyz = np.asarray(coordinates, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz) or not np.isfinite(xyz).all():
        raise ValueError("Finite N×3 coordinates required")
    if cell is None:
        return xyz.copy()
    cell = np.asarray(cell, dtype=float)
    if cell.shape != (3, 3) or not np.isfinite(cell).all() or abs(np.linalg.det(cell)) < 1e-8:
        raise ValueError("A finite nonsingular cell is required for periodic unwrapping")
    inverse = np.linalg.inv(cell)
    offsets = np.asarray(list(itertools.product((-1, 0, 1), repeat=3)))
    neighbors = [[] for _ in xyz]
    for a, b in bonds:
        if a == b or not 0 <= a < len(xyz) or not 0 <= b < len(xyz):
            raise ValueError("Invalid explicit bond endpoint")
        neighbors[a].append(b)
        neighbors[b].append(a)
    result = np.empty_like(xyz)
    visited = np.zeros(len(xyz), dtype=bool)
    for root in range(len(xyz)):
        if visited[root]:
            continue
        visited[root] = True
        result[root] = xyz[root]
        queue = deque([root])
        while queue:
            a = queue.popleft()
            for b in neighbors[a]:
                delta = xyz[b] - xyz[a]
                translations = np.rint(delta @ inverse) + offsets
                candidates = delta - translations @ cell
                vector = candidates[np.argmin(np.sum(candidates * candidates, axis=1))]
                target = result[a] + vector
                if visited[b]:
                    if np.linalg.norm(target - result[b]) > 1e-3:
                        raise ValueError(
                            "Covalently winding/infinite periodic graph or inconsistent cell: cannot make a finite docking receptor"
                        )
                else:
                    visited[b] = True
                    result[b] = target
                    queue.append(b)
    return result


def gather_molecules(coordinates, bonds, cell, *, periodic_axes=()):
    """Move whole molecules by cell vectors so that each one lies next to the largest, or next to one already placed.

    A frame wrapped molecule by molecule can store an adsorbed molecule on the far side of the cell. Nothing
    moves along ``periodic_axes``. Returns the coordinates and the first atom of every molecule that moved.
    """
    from scipy.spatial import cKDTree

    xyz = np.array(coordinates, dtype=float)
    neighbors = [[] for _ in xyz]
    for a, b in bonds:
        neighbors[a].append(b)
        neighbors[b].append(a)
    molecules, seen = [], np.zeros(len(xyz), dtype=bool)
    for root in range(len(xyz)):
        if seen[root]:
            continue
        seen[root] = True
        members = [root]
        for atom in members:
            for other in neighbors[atom]:
                if not seen[other]:
                    seen[other] = True
                    members.append(other)
        molecules.append(np.array(sorted(members)))
    if cell is None or len(molecules) == 1:
        return xyz, []
    cell = np.asarray(cell, dtype=float)
    inverse = np.linalg.inv(cell)
    free = np.array([axis not in periodic_axes for axis in range(3)])
    steps = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)
    repeats = steps[~np.any(steps[:, free], axis=1)] @ cell
    steps = steps[~np.any(steps[:, ~free], axis=1)]

    placed = max(range(len(molecules)), key=lambda n: len(molecules[n]))
    waiting = {n: (np.inf, np.zeros(3)) for n in range(len(molecules)) if n != placed}
    moved = []
    while waiting:
        points = xyz[molecules[placed]]
        tree = cKDTree((points[None] + repeats[:, None]).reshape(-1, 3))
        for n, best in waiting.items():
            own = xyz[molecules[n]]
            base = np.rint((points.mean(axis=0) - own.mean(axis=0)) @ inverse) * free
            # The stored image first: it is kept unless another one is clearly nearer.
            for step in (np.zeros(3), *(base + steps)):
                distance = tree.query(own + step @ cell)[0].min()
                if distance < best[0] - 1e-3:
                    best = (distance, step)
            waiting[n] = best
        placed = min(waiting, key=lambda n: waiting[n][0])
        _, step = waiting.pop(placed)
        if np.any(step):
            xyz[molecules[placed]] += step @ cell
            moved.append(int(molecules[placed][0]))
    return xyz, sorted(moved)


# Copies of the sheet around the cell reach this far beyond the search boxes; Vina scores pairs up to 8 A.
COPY_MARGIN = 12.0  # A


def periodic_sheet(coordinates, bonds, box):
    """In-plane axes along which the solute repeats, and its coordinates whole along the others.

    No axis for a finite molecule, a missing cell or an oblique one; ``make_whole`` then decides.
    """
    from .solvate import covalent_repeats

    xyz = np.asarray(coordinates, dtype=float)
    if box is None or not np.allclose(np.asarray(box)[3:], 90.0, atol=1e-5, rtol=0):
        return [], xyz
    lengths = np.asarray(box[:3], dtype=float)
    axes, _, images = covalent_repeats(xyz, bonds, lengths)
    if not axes:
        return [], xyz
    if 2 in axes:
        raise ValueError("The solute repeats along z; only sheets and ribbons lying in xy are supported")
    whole, _ = gather_molecules(xyz + images * lengths, bonds, np.diag(lengths), periodic_axes=axes)
    return axes, whole


def sheet_with_copies(structure, coordinates, lengths, axes, margin):
    """Graph of the cell [0, L) of a periodic sheet and of the whole residues within ``margin`` around it.

    ``margin`` is one distance, or one for each axis.

    Docking programs use atoms and positions, not covalent periodicity: with its copies the sheet has no edge
    where a ligand can go. Bonds to residues beyond the margin are missing. Every copy is a lattice translation,
    so a pose fits the periodic sheet as it is.
    """
    xyz = np.asarray(coordinates, dtype=float)
    lengths = np.asarray(lengths, dtype=float)
    repeats = np.isin(np.arange(3), axes)
    margin = np.broadcast_to(np.asarray(margin, dtype=float), 3)

    def nearest(vector):
        return vector - np.rint(vector / lengths) * lengths * repeats

    base = np.array(xyz)
    for residue in structure.residues:
        # Walk along the bonds of the residue; atoms without one follow the first atom.
        members = [atom.idx for atom in residue.atoms]
        inside, done = set(members), {members[0]}
        base[members[0]] -= np.floor(xyz[members[0]] / lengths) * lengths * repeats
        queue = [members[0]]
        for atom in queue:
            for partner in structure.atoms[atom].bond_partners:
                if partner.idx in inside and partner.idx not in done:
                    done.add(partner.idx)
                    base[partner.idx] = base[atom] + nearest(xyz[partner.idx] - xyz[atom])
                    queue.append(partner.idx)
        for atom in inside - done:
            base[atom] = base[members[0]] + nearest(xyz[atom] - xyz[members[0]])

    # PDB files have five digits for atoms and four for residues: residue numbers start again after 9999.
    counts = [range(-int(np.ceil(margin[k] / lengths[k])) - 1, int(np.ceil(margin[k] / lengths[k])) + 2) if repeats[k]
              else range(1) for k in range(3)]
    copies = sorted(itertools.product(*counts), key=lambda n: (any(n), n))  # the cell itself first
    atoms, index = [], {}
    resid = 0
    for copy in copies:
        placed = base + np.array(copy) * lengths
        near = np.all(((placed >= -margin) & (placed <= lengths + margin)) | ~repeats, axis=1)
        for residue in structure.residues:
            members = [atom.idx for atom in residue.atoms]
            if any(copy) and not near[members].any():
                continue
            resid += 1
            for atom in residue.atoms:
                index[atom.idx, copy] = len(atoms) + 1
                atoms.append({
                    "id": len(atoms) + 1, "name": atom.name,
                    "element": pmd.periodic_table.Element[atom.atomic_number],
                    "resid": (resid - 1) % 9999 + 1, "resname": residue.name, "position": placed[atom.idx].tolist(),
                    "charge": float(atom.charge), "atom_type": atom.type, "formal_charge": 0,
                    "metadata": {"source": atom.idx, "residue": resid},
                })
    if len(atoms) > 99999:
        raise ValueError(
            f"The sheet with its copies has {len(atoms)} atoms and a PDB file holds 99999: use a smaller cell or boxes"
        )
    bonds = []
    for bond in structure.bonds:
        a, b = bond.atom1.idx, bond.atom2.idx
        step = np.rint((base[a] + nearest(xyz[b] - xyz[a]) - base[b]) / lengths * repeats).astype(int)
        for copy in copies:
            first, second = index.get((a, copy)), index.get((b, tuple((np.array(copy) + step).tolist())))
            if first and second:
                bonds.append({"a": min(first, second), "b": max(first, second), "order": 1.0, "image": [0, 0, 0]})
    return {
        "schema_version": 1, "name": "periodic_sheet_with_copies", "atoms": atoms, "bonds": bonds,
        "cell": None, "pbc": [False] * 3,
        "metadata": {"representation": "amber_import", "bond_orders_unknown": True, "formal_charges_unknown": True,
                     "parameterized": True},
    }


_CATIONIC_N = {"n4", "nx", "ny", "nz", "n+"}


def autodock_types(structure):
    """AutoDock type and united-atom charge of each atom; ``None`` for hydrogens merged into their carbon.

    Types follow the covalent graph of the topology, not the distances. Vina and its relatives use the types
    only; the charges are those of the force field, while AutoDock 4 was calibrated with Gasteiger charges.
    """
    kinds, charges = [], [float(a.charge) for a in structure.atoms]
    flat = {a.idx for a in structure.atoms if a.atomic_number == 6 and len(a.bond_partners) == 3}
    for atom in structure.atoms:
        partners = atom.bond_partners
        symbol = pmd.periodic_table.Element[atom.atomic_number]
        if symbol == "H":
            if len(partners) == 1 and partners[0].atomic_number == 6:
                charges[partners[0].idx] += charges[atom.idx]
                charges[atom.idx] = 0.0
                kinds.append(None)
            else:
                kinds.append("HD")
        elif symbol == "C":
            # Vina treats A and C alike; AutoDock 4 does not.
            planar = sum(p.idx in flat for p in partners)
            carbonyl = any(p.atomic_number == 8 and len(p.bond_partners) == 1 for p in partners)
            aromatic = atom.idx in flat and planar and not carbonyl and planar + sum(
                p.atomic_number == 7 for p in partners) >= 2
            kinds.append("A" if aromatic else "C")
        elif symbol == "O":
            kinds.append("OA")
        elif symbol == "N":
            # A free lone pair: up to two neighbours, or an amine nitrogen (not an amide, aniline, ammonium or nitro).
            planar = any(p.idx in flat for p in partners) or sum(
                p.atomic_number == 8 and len(p.bond_partners) == 1 for p in partners) > 1
            lone = len(partners) <= 2 or (len(partners) == 3 and not planar and atom.type.lower() not in _CATIONIC_N)
            kinds.append("NA" if lone else "N")
        elif symbol == "S":
            kinds.append("SA" if len(partners) <= 2 else "S")
        else:
            kinds.append(symbol)
    return kinds, charges


def write_receptor_pdbqt(structure, placed, path):
    """Rigid receptor for Vina, smina, GNINA and QuickVina; ``placed`` lists (atom index, residue number, xyz)."""
    kinds, charges = autodock_types(structure)
    lines = ["REMARK Rigid receptor; types from the Amber graph, charges from the Amber topology.\n"]
    for index, resid, (x, y, z) in placed:
        if kinds[index] is None:
            continue
        atom, serial = structure.atoms[index], len(lines)
        name = atom.name[:4] if len(atom.name) >= 4 else f" {atom.name}"
        lines.append(
            f"ATOM  {serial % 100000:5d} {name:<4s} {atom.residue.name[:3]:>3s} A{resid % 10000:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}    {charges[index]:+6.3f} {kinds[index]:<2s}\n"
        )
    Path(path).write_text("".join(lines))


def write_receptor_mol2(structure, placed, bonds, path):
    """All-atom receptor for rDock and DOCK 6: Tripos types from the graph, charges from the Amber topology."""
    kinds, _ = autodock_types(structure)
    carboxylate = {p.idx for a in structure.atoms if a.atomic_number == 6 for p in a.bond_partners
                   if p.atomic_number == 8 and len(p.bond_partners) == 1
                   and sum(q.atomic_number == 8 and len(q.bond_partners) == 1 for q in a.bond_partners) == 2}
    flat = {a.idx for a in structure.atoms if a.atomic_number == 6 and len(a.bond_partners) == 3}

    def tripos(atom):
        degree, symbol = len(atom.bond_partners), pmd.periodic_table.Element[atom.atomic_number]
        if symbol == "C":
            return "C.ar" if kinds[atom.idx] == "A" else {4: "C.3", 3: "C.2"}.get(degree, "C.1")
        if symbol == "O":
            return "O.co2" if atom.idx in carboxylate else "O.2" if degree == 1 else "O.3"
        if symbol == "N":
            if degree == 4:
                return "N.4"
            carbonyl = any(p.atomic_number == 6 and any(q.atomic_number == 8 and len(q.bond_partners) == 1
                                                        for q in p.bond_partners) for p in atom.bond_partners)
            if degree == 3:
                return "N.am" if carbonyl else "N.pl3" if any(p.idx in flat for p in atom.bond_partners) else "N.3"
            return "N.ar" if degree == 2 else "N.1"
        return {"S": "S.3" if degree <= 2 else "S.o2", "P": "P.3"}.get(symbol, symbol)

    types = [tripos(atom) for atom in structure.atoms]
    # A carbonyl carbon has its double bond already: its bonds to other sp2 carbons are single.
    carbonyl = {a.idx for a in structure.atoms if a.atomic_number == 6
                and any(types[p.idx] == "O.2" for p in a.bond_partners)}
    atoms, links, residues = [], [], {}
    for serial, (index, resid, (x, y, z)) in enumerate(placed, 1):
        atom = structure.atoms[index]
        residues.setdefault(resid, f"{atom.residue.name[:3]}{resid}")
        atoms.append(f"{serial:7d} {atom.name:<6s} {x:10.4f} {y:10.4f} {z:10.4f} {types[index]:<6s} "
                     f"{resid:5d} {residues[resid]:<9s} {atom.charge:9.5f}\n")
    for number, (first, second) in enumerate(bonds, 1):
        ends = [placed[first - 1][0], placed[second - 1][0]]
        pair = {types[end] for end in ends}
        kind = ("ar" if pair in ({"C.ar"}, {"C.ar", "N.ar"}) or "O.co2" in pair else "am" if pair == {"C.2", "N.am"}
                else "2" if pair == {"C.2", "O.2"} or (pair == {"C.2"} and not carbonyl.intersection(ends)) else "1")
        links.append(f"{number:6d} {first:6d} {second:6d} {kind}\n")
    Path(path).write_text(
        f"@<TRIPOS>MOLECULE\nreceptor\n{len(atoms)} {len(links)} {len(residues)} 0 0\nSMALL\nUSER_CHARGES\n\n"
        "@<TRIPOS>ATOM\n" + "".join(atoms) + "@<TRIPOS>BOND\n" + "".join(links)
    )


def cover_boxes(coordinates, *, box_size=(20, 20, 20), overlap=5.0, padding=5.0, max_boxes=4096):
    """Axis-aligned overlapping 3D boxes cover the whole actual receptor extent.

    The grid is geometric coverage, not a solvent-accessibility calculation.
    Fold interiors and pockets are retained as possible search regions.
    """
    xyz = np.asarray(coordinates, dtype=float)
    size = np.asarray(box_size, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz) or not np.isfinite(xyz).all():
        raise ValueError("Finite nonempty N×3 receptor coordinates required")
    if size.shape != (3,) or not np.isfinite(size).all() or np.any(size <= 0):
        raise ValueError("box_size requires three finite positive lengths")
    if not math.isfinite(overlap) or overlap < 0 or overlap >= min(size):
        raise ValueError("overlap must be nonnegative and smaller than every box dimension")
    if not math.isfinite(padding) or padding < 0:
        raise ValueError("padding must be finite and nonnegative")
    if type(max_boxes) is not int or max_boxes < 1:
        raise ValueError("max_boxes must be a positive integer")
    lower, upper = xyz.min(axis=0) - padding, xyz.max(axis=0) + padding
    counts = [
        max(1, math.ceil(max(0.0, float(width - length)) / (length - overlap)) + 1)
        for width, length in zip(upper - lower, size, strict=True)
    ]
    if math.prod(counts) > max_boxes:
        raise ValueError(
            f"Requested 3D coverage requires {math.prod(counts)} boxes; increase box size or max_boxes explicitly"
        )
    axes = [
        np.asarray([(lo + hi) / 2]) if n == 1 else np.linspace(lo + length / 2, hi - length / 2, n)
        for lo, hi, length, n in zip(lower, upper, size, counts, strict=True)
    ]
    return [
        {
            "id": f"box_{i:03d}",
            "center": list(map(float, center)),
            "size": size.tolist(),
            "config": f"boxes/box_{i:03d}.txt",
        }
        for i, center in enumerate(itertools.product(*axes), 1)
    ]


def _frame(topology, coordinate_path, frame, selection):
    if type(frame) is not int or frame < 1:
        raise ValueError("frame is a one-based positive integer")
    path = Path(coordinate_path)
    if path.suffix.lower() in (".nc", ".netcdf"):
        from netCDF4 import Dataset

        with Dataset(path, "r") as nc:
            if "coordinates" not in nc.variables:
                raise ValueError("Amber NetCDF trajectory lacks coordinates")
            data = nc.variables["coordinates"]
            if len(data.shape) != 3 or tuple(data.shape[1:]) != (len(topology.atoms), 3):
                raise ValueError("NetCDF atom count differs from topology")
            if frame > data.shape[0]:
                raise ValueError("Requested frame exceeds trajectory length")

            def read_field(name, units, shape):
                var = nc.variables[name]
                # Older Amber trajectories may omit unit attributes.
                unit = str(getattr(var, "units", units[0])).strip().lower()
                if unit not in units:
                    raise ValueError(f"Unsupported NetCDF {name} units: {unit}")
                if var.shape != (data.shape[0], *shape) or var.dimensions[0] != data.dimensions[0]:
                    raise ValueError(f"Inconsistent NetCDF {name} dimensions")
                value = var[frame - 1]
                if np.ma.is_masked(value) or not np.isfinite(value).all():
                    raise ValueError(f"Missing or nonfinite NetCDF {name} in frame {frame}")
                return np.asarray(value, dtype=float)

            lengths = ("angstrom", "angstroms", "a", "å")
            xyz = read_field("coordinates", lengths, (len(topology.atoms), 3))
            if ("cell_lengths" in nc.variables) != ("cell_angles" in nc.variables):
                raise ValueError("NetCDF cell requires lengths and angles together")
            box = None
            if "cell_lengths" in nc.variables:
                box = np.r_[
                    read_field("cell_lengths", lengths, (3,)),
                    read_field("cell_angles", ("degree", "degrees", "deg"), (3,)),
                ]
            time = None
            if "time" in nc.variables:
                time = float(read_field("time", ("picosecond", "picoseconds", "ps"), ()))
        return xyz, box, time, "amber_netcdf"
    if frame != 1:
        raise ValueError("A restart/PDB contains one frame; use frame=1")
    if path.suffix.lower() == ".gro":
        # Parse coordinates in nm with ParmEd's explicit no-bond mode.
        # GRO has no element column. Never use elements guessed from atom names.
        lines = path.read_text().splitlines()
        n = len(topology.atoms)
        if len(lines) != n + 3 or int(lines[1]) != n:
            raise ValueError("Expected one complete GRO frame in topology order")
        for i, (line, atom) in enumerate(zip(lines[2:-1], topology.atoms, strict=True), 1):
            if (
                int(line[:5]) != (atom.residue.idx + 1) % 100000
                or (selection[i - 1] and line[5:10].strip() != atom.residue.name)
                or (selection[i - 1] and line[10:15].strip() != atom.name)
                or int(line[15:20]) != i % 100000
            ):
                raise ValueError(f"GRO atom/residue identity or order mismatch at atom {i}")
        cell = [float(v) for v in lines[-1].split()]
        if len(cell) not in (3, 9) or not np.isfinite(cell).all():
            raise ValueError("Invalid GRO cell")
        # GROMACS stores ax by cz ay az bx bz cx cy; ay, az and bz are zero.
        if len(cell) == 9 and (cell[3] or cell[4] or cell[6]):
            raise ValueError("GRO cell must use the standard GROMACS vector orientation")
        gro = pmd.gromacs.GromacsGroFile.parse(str(path), skip_bonds=True)
        return gro.coordinates, gro.box if any(cell) else None, None, "gro_checked"
    if path.suffix.lower() not in (".pdb", ".ent", ".rst7", ".rst", ".restrt", ".inpcrd", ".ncrst", ".crd"):
        raise ValueError("Expected Amber restart, NetCDF, PDB or GRO coordinates")
    xyz, kind = _read_pose(path, topology, snapshot_selection=selection)
    if kind == "pdb_checked":
        cells = [line for line in path.read_text().splitlines() if line.startswith("CRYST1")]
        if len(cells) > 1:
            raise ValueError("Ambiguous PDB cell for snapshot")
        box = (
            None
            if not cells
            else [
                float(cells[0][a:b])
                for a, b in [(6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54)]
            ]
        )
        return xyz, box, None, kind
    restart = pmd.amber.Rst7.open(str(path))
    time = float(restart.time) if restart.time is not None else None
    return xyz, restart.box, time, kind


def _checked_chemistry(path, receptor):
    """Match the assigned dry solute in topology order, independent of model IDs."""
    model = load_model(path)
    meta = model.get("metadata", {})
    atoms = model["atoms"]
    if (
        len(atoms) != len(receptor.atoms)
        or any(model.get("pbc", ()))
        or any(any(b.get("image", ())) for b in model["bonds"])
        or meta.get("bond_orders_unknown") or meta.get("formal_charges_unknown")
    ):
        raise ValueError("Expected the complete finite assigned model with known chemistry")
    indices = {}
    for i, (a, atom) in enumerate(zip(atoms, receptor.atoms, strict=True), 1):
        if (
            a["name"] != atom.name or a["element"] != atom.element_name
            or a["resname"] != atom.residue.name or a.get("atom_type") != atom.type
            or type(a.get("formal_charge")) is not int
            or not math.isclose(a.get("charge", math.nan), atom.charge, abs_tol=1e-6)
        ):
            raise ValueError(f"Assigned model identity, order or charge mismatch at atom {i}")
        indices[a["id"]] = i
    orders = {
        tuple(sorted((indices[b["a"]], indices[b["b"]]))): b["order"]
        for b in model["bonds"]
    }
    edges = {tuple(sorted((b.atom1.idx + 1, b.atom2.idx + 1))) for b in receptor.bonds}
    if orders.keys() != edges or len(orders) != len(model["bonds"]):
        raise ValueError("Assigned model connectivity differs from the receptor topology")
    if not math.isclose(
        sum(a["formal_charge"] for a in atoms), sum(a.charge for a in receptor.atoms), abs_tol=1e-4
    ):
        raise ValueError("Assigned formal charge differs from the receptor net charge")
    return atoms, orders, _hash(path)


def prepare_docking_receptor(topology, coordinates, output_dir, **options):
    """Extract, make whole and export the chosen native or equilibrated frame; see ``_prepare`` for the options."""
    output_dir = Path(output_dir).resolve()
    if output_dir.exists():
        raise FileExistsError(f"Choose a fresh docking receptor directory: {output_dir}")
    try:
        return _prepare(topology, coordinates, output_dir, **options)
    except BaseException:
        shutil.rmtree(output_dir, ignore_errors=True)
        raise


def _prepare(
    topology,
    coordinates,
    output_dir,
    *,
    receptor_mask=":*",
    assigned_model=None,
    frame=1,
    box_size=(20, 20, 20),
    overlap=5.0,
    padding=5.0,
    max_boxes=4096,
):
    source = pmd.load_file(str(topology))
    if type(source) is not pmd.amber.AmberParm:
        raise ValueError("A complete standard Amber topology is required")
    def receptor_selection():
        try:
            return np.asarray(pmd.amber.AmberMask(source, receptor_mask).Selection(), dtype=bool)
        except (ValueError, TypeError, pmd.exceptions.MaskError) as exc:
            raise ValueError(f"Invalid receptor mask: {receptor_mask}") from exc

    # Solvent or ligand can have other names outside the receptor, so only the names of the receptor are checked.
    # A distance mask needs the coordinates to select it.
    dynamic = any(c in receptor_mask for c in "<>")
    selection = np.zeros(len(source.atoms), dtype=bool) if dynamic else receptor_selection()
    xyz, box, time, kind = _frame(source, coordinates, frame, selection)
    if xyz.shape != (len(source.atoms), 3) or not np.isfinite(xyz).all():
        raise ValueError("Snapshot must contain finite coordinates for every topology atom")
    source.coordinates = xyz
    _check_parameterized(source, extra_points=True)
    if dynamic:
        if box is not None:
            raise ValueError(
                "A distance mask depends on the periodic image each molecule is stored in; "
                "select the receptor by residue, for example ':1-494'"
            )
        selection = receptor_selection()
        _frame(source, coordinates, frame, selection)  # now with the names of the receptor
    if not selection.any():
        raise ValueError("Receptor mask selects no atoms")
    if any(selection[b.atom1.idx] != selection[b.atom2.idx] for b in source.bonds):
        raise ValueError(
            "Receptor mask cuts a covalent bond; include the complete GO and its grafts"
        )
    require_standard_exclusions(source, np.flatnonzero(selection))
    selected = source[selection.tolist()]
    if any(
        res.name.upper() in ("WAT", "HOH", "SOL", "TIP3", "TIP4", "TIP5")
        for res in selected.residues
    ) or any(a.atomic_number == 0 for a in selected.atoms):
        raise ValueError("Select a dry receptor mask; solvent is not a docking surface")
    raw = np.asarray(selected.coordinates).copy()
    bonds = [(b.atom1.idx, b.atom2.idx) for b in selected.bonds]
    axes, whole = periodic_sheet(raw, bonds, box)
    if axes:
        moved = []
        selected.coordinates = whole
        selected.box = np.asarray(box, dtype=float)
        _check_pose_bonds(selected, whole, periodic_axes=axes)
        chemistry = None  # an assigned model describes a finite molecule
    else:
        selected.coordinates, moved = gather_molecules(make_whole(raw, bonds, _cell(box)), bonds, _cell(box))
        _check_pose_bonds(selected, selected.coordinates)
        chemistry = _checked_chemistry(assigned_model, selected) if assigned_model is not None else None
        selected.box = None
    heavy = np.asarray([a.atomic_number > 1 for a in selected.atoms])
    if not heavy.any():
        raise ValueError("Receptor has no heavy atoms")
    surface = selected.coordinates[heavy]
    if axes:
        # One cell, whichever images the frame holds.
        surface = np.vstack([surface.min(axis=0), surface.max(axis=0)])
        surface[0, axes], surface[1, axes] = 0.0, np.asarray(box[:3], dtype=float)[axes]
    boxes = cover_boxes(
        surface,
        box_size=box_size,
        overlap=overlap,
        padding=padding,
        max_boxes=max_boxes,
    )
    radius_label = " ".join(source.parm_data.get("RADIUS_SET", []))
    output_dir.mkdir(parents=True)
    files, verification = _write_component(selected, output_dir / "receptor", radius_label, pdb=not axes)
    copies = None
    if axes:
        low, high = (np.array([np.add(b["center"], np.multiply(side / 2, b["size"])) for b in boxes]) for side in (-1, 1))
        beyond = np.maximum(-low.min(axis=0), high.max(axis=0) - np.asarray(box[:3], dtype=float))
        copies = sheet_with_copies(selected, whole, box[:3], axes, np.maximum(beyond, 0.0) + COPY_MARGIN)
        files["pdb"] = str(output_dir / "receptor.pdb")
        write_pdb(copies, files["pdb"], allow_undercoordinated=True)
        placed = [(a["metadata"]["source"], a["metadata"]["residue"], a["position"]) for a in copies["atoms"]]
        links = [(b["a"], b["b"]) for b in copies["bonds"]]
    else:
        placed = [(a.idx, a.residue.idx + 1, xyz) for a, xyz in zip(selected.atoms, selected.coordinates, strict=True)]
        links = [(a + 1, b + 1) for a, b in bonds]
    write_receptor_pdbqt(selected, placed, output_dir / "receptor.pdbqt")
    write_receptor_mol2(selected, placed, links, output_dir / "receptor.mol2")
    imported = import_amber(files["topology"], files["coordinates"])
    if chemistry is not None:
        atoms, orders, digest = chemistry
        for atom, original in zip(imported["atoms"], atoms, strict=True):
            atom["formal_charge"] = original["formal_charge"]
            atom["metadata"]["assigned_model_id"] = original["id"]
        for bond in imported["bonds"]:
            bond["order"] = orders[(bond["a"], bond["b"])]
        imported["metadata"].update(
            bond_orders_unknown=False, formal_charges_unknown=False, assigned_model_sha256=digest
        )
    imported["metadata"]["snapshot"] = {
        "source_frame": frame,
        "source_time_ps": time,
        "flattened": False,
    }
    save_model(imported, output_dir / "receptor.json")
    (output_dir / "boxes").mkdir()
    for entry in boxes:
        values = [
            *(f"center_{axis} = {v:.10f}" for axis, v in zip("xyz", entry["center"], strict=True)),
            *(f"size_{axis} = {v:.10f}" for axis, v in zip("xyz", entry["size"], strict=True)),
        ]
        (output_dir / entry["config"]).write_text("\n".join(values) + "\n")
    result = {
        "schema_version": 1,
        "status": "receptor_prepared",
        "topology": files["topology"],
        "coordinates": files["coordinates"],
        "receptor_pdb": "receptor.pdb",
        "receptor_pdb_sha256": _hash(files["pdb"]),
        "receptor_pdbqt": "receptor.pdbqt",
        "receptor_mol2": "receptor.mol2",
        "model": str(output_dir / "receptor.json"),
        "boxes": boxes,
        "boxes_file": str(output_dir / "boxes.json"),
        "source_topology": str(Path(topology).resolve()),
        "source_coordinates": str(Path(coordinates).resolve()),
        "source_topology_sha256": _hash(topology),
        "source_coordinates_sha256": _hash(coordinates),
        "source_frame": frame,
        "source_time_ps": time,
        "source_coordinate_format": kind,
        "assigned_model_sha256": imported["metadata"].get("assigned_model_sha256"),
        "receptor_mask": receptor_mask,
        "source_atom_ids": (np.flatnonzero(selection) + 1).tolist(),
        "source_cell": None if box is None else np.asarray(box).tolist(),
        "atom_count": len(selected.atoms),
        "heavy_atom_count": int(heavy.sum()),
        "net_charge": float(sum(a.charge for a in selected.atoms)),
        "flattened": False,
        "coordinate_policy": "make whole through explicit bonds; other molecules in the image next to the largest; "
        "no alignment/projection",
        "molecules_moved_first_atom": [index + 1 for index in moved],
        "max_unwrapping_displacement_angstrom": float(
            np.linalg.norm(selected.coordinates - raw, axis=1).max()
        ),
        "heavy_atom_extent_angstrom": np.ptp(selected.coordinates[heavy], axis=0).tolist(),
        "roundtrip_verified": verification,
        "coverage": "full 3D padded bounding volume; not a solvent-accessibility or reaction model",
        "docking_executed": False,
    }
    if axes:
        result["periodic"] = {
            "axes": ["xyz"[axis] for axis in axes],
            "cell_angstrom": [float(v) for v in box[:3]],
            "copies_reach_beyond_boxes_angstrom": COPY_MARGIN,
            "docking_atom_count": len(copies["atoms"]),
            "note": "receptor.pdb is the cell with its copies around it, for docking only. receptor.parm7 and "
            "receptor.rst7 are the periodic sheet: give them to `complex` with the pose."
            + (" The assigned model was not used: it applies to finite molecules." if assigned_model else ""),
        }
    (output_dir / "boxes.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result
