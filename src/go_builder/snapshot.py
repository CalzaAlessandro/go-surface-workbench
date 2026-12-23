"""Prepare a complete docking receptor from an actual Amber conformation.

Periodic solvent wrapping is removed through existing covalent bonds. Atoms
are never projected onto a plane, rotated, retyped or connected by proximity.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import deque
from pathlib import Path

import numpy as np
import parmed as pmd

from .complexes import _check_pose_bonds, _read_pose, _write_component
from .model import load_model, save_model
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
        if len(cell) == 9 and any(cell[3:6]):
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


def prepare_docking_receptor(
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
    """Extract, make whole and export the chosen native or equilibrated frame."""
    output_dir = Path(output_dir).resolve()
    if output_dir.exists():
        raise FileExistsError(f"Choose a fresh docking receptor directory: {output_dir}")
    source = pmd.load_file(str(topology))
    if type(source) is not pmd.amber.AmberParm:
        raise ValueError("A complete standard Amber topology is required")
    def receptor_selection():
        try:
            return np.asarray(pmd.amber.AmberMask(source, receptor_mask).Selection(), dtype=bool)
        except (ValueError, TypeError, pmd.exceptions.MaskError) as exc:
            raise ValueError(f"Invalid receptor mask: {receptor_mask}") from exc

    # Static masks allow solvent or ligand aliases outside the receptor.
    # A distance mask needs coordinates, so check the entire input first.
    dynamic = any(c in receptor_mask for c in "<>")
    selection = np.ones(len(source.atoms), dtype=bool) if dynamic else receptor_selection()
    xyz, box, time, kind = _frame(source, coordinates, frame, selection)
    if xyz.shape != (len(source.atoms), 3) or not np.isfinite(xyz).all():
        raise ValueError("Snapshot must contain finite coordinates for every topology atom")
    source.coordinates = xyz
    _check_parameterized(source, extra_points=True)
    if dynamic:
        selection = receptor_selection()
    if not selection.any():
        raise ValueError("Receptor mask selects no atoms")
    if any(selection[b.atom1.idx] != selection[b.atom2.idx] for b in source.bonds):
        raise ValueError(
            "Receptor mask cuts a covalent bond; include the complete GO and its grafts"
        )
    selected = source[selection.tolist()]
    if any(
        res.name.upper() in ("WAT", "HOH", "SOL", "TIP3", "TIP4", "TIP5")
        for res in selected.residues
    ) or any(a.atomic_number == 0 for a in selected.atoms):
        raise ValueError("Select a dry receptor mask; solvent is not a docking surface")
    raw = np.asarray(selected.coordinates).copy()
    bonds = [(b.atom1.idx, b.atom2.idx) for b in selected.bonds]
    selected.coordinates, moved = gather_molecules(make_whole(raw, bonds, _cell(box)), bonds, _cell(box))
    _check_pose_bonds(selected, selected.coordinates)
    chemistry = _checked_chemistry(assigned_model, selected) if assigned_model is not None else None
    selected.box = None
    heavy = np.asarray([a.atomic_number > 1 for a in selected.atoms])
    if not heavy.any():
        raise ValueError("Receptor has no heavy atoms")
    boxes = cover_boxes(
        selected.coordinates[heavy],
        box_size=box_size,
        overlap=overlap,
        padding=padding,
        max_boxes=max_boxes,
    )
    radius_label = " ".join(source.parm_data.get("RADIUS_SET", []))
    output_dir.mkdir(parents=True)
    files, verification = _write_component(selected, output_dir / "receptor", radius_label)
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
    (output_dir / "boxes.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result
