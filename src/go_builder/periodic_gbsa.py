"""MM/GBSA of a molecule adsorbed on a covalently periodic sheet.

GB has no periodic form. Each frame becomes a finite system: the molecule at the centre and the sheet with
copies of its cell around it, cut between residues. The generalized Born energy converges slowly with the size
of the sheet. For bisphenol A on one 3.4 nm cell it was 2 (igb 2) to 7 kcal/mol (igb 5) lower than with 3 x 3
cells, and 5 x 5 cells changed it by 0.1. So the sheet reaches at least 40 A beyond the molecule.

The bonded terms of the sheet are set to zero in the topologies: bonds cross the cut, and they are identical in
complex and receptor, so they cancel in a single-trajectory difference. Do not read internal energies here.
"""

from __future__ import annotations

import itertools
import json
import shutil
from pathlib import Path

import numpy as np
import parmed as pmd
from scipy.spatial import cKDTree

from .advisory import validate_template_request, write_implicit_solvent_templates
from .complexes import _exclusions, _mask, _write_component, checked_radii, require_standard_exclusions

DEFAULT_REACH = 40.0  # A, from the molecule to the nearest edge of the sheet
_EDGE_SLACK = 2.5  # A; the sheet is cut between residues, not on a line
_CONTACT = 5.0  # A; farther than this from the sheet in every atom, a molecule is not adsorbed
_WATER = ("WAT", "HOH", "SOL", "TIP3", "TIP4", "TIP5")


class _Walk:
    """Rebuild whole groups of atoms from wrapped coordinates, along their bonds."""

    def __init__(self, structure, groups):
        # The first atom of a group is its root; atoms with no bond inside the group follow the root.
        self.roots = np.array([group[0] for group in groups])
        self.root_of = np.empty(len(structure.atoms), dtype=int)
        levels: list[list[tuple[int, int]]] = []
        for group in groups:
            inside, depth = set(group), {group[0]: 0}
            queue = [group[0]]
            links = []
            for atom in queue:
                for partner in structure.atoms[atom].bond_partners:
                    if partner.idx in inside and partner.idx not in depth:
                        depth[partner.idx] = depth[atom] + 1
                        links.append((depth[atom], atom, partner.idx))
                        queue.append(partner.idx)
            links += [(0, group[0], atom) for atom in group if atom not in depth]
            for level, parent, child in links:
                while len(levels) <= level:
                    levels.append([])
                levels[level].append((parent, child))
            self.root_of[group] = group[0]
        self.levels = [np.array(level).T for level in levels]

    def whole(self, xyz, lengths):
        out = np.array(xyz)
        for parents, children in self.levels:
            step = xyz[children] - xyz[parents]
            out[children] = out[parents] + step - np.rint(step / lengths) * lengths
        return out


def _components(structure, atoms):
    """Atoms of each molecule among ``atoms``."""
    molecules, seen = [], set()
    for atom in atoms:
        if atom in seen:
            continue
        members = [atom]
        seen.add(atom)
        for member in members:
            for partner in structure.atoms[member].bond_partners:
                if partner.idx not in seen:
                    seen.add(partner.idx)
                    members.append(partner.idx)
        molecules.append(members)
    return molecules


def _exclude_across_cells(path, sheet, side):
    """Exclude in the topology ``path`` the pairs that are excluded in the sheet, also between adjacent copies.

    Atoms bonded across the edge of a cell are 1.4 A apart in two copies. Their repulsion cancels between complex
    and receptor, but it is so large that the output of sander can overflow. Which copies hold a bonded pair
    changes with the frame, so all neighbouring ones are excluded.
    """
    pairs = np.array([pair for pair in sorted(_exclusions(sheet))
                      if sheet.atoms[pair[0]].residue is not sheet.atoms[pair[1]].residue], dtype=np.int64).reshape(-1, 2)
    grid = np.arange(side[0] * side[1]).reshape(side)
    found = []
    for i, j in itertools.product((-1, 0, 1), repeat=2):
        here = grid[max(0, -i):side[0] - max(0, i), max(0, -j):side[1] - max(0, j)]
        there = grid[max(0, i):side[0] + min(0, i), max(0, j):side[1] + min(0, j)]
        for a, b in zip(here.ravel(), there.ravel(), strict=True):
            found.append(np.sort(pairs + np.array([a, b]) * len(sheet.atoms), axis=1))
    parm = pmd.amber.AmberFormat(str(path))
    counts, listed = (np.array(parm.parm_data[key], dtype=np.int64)
                      for key in ("NUMBER_EXCLUDED_ATOMS", "EXCLUDED_ATOMS_LIST"))
    own = np.column_stack([np.repeat(np.arange(len(counts)), counts), listed - 1])
    every = np.unique(np.vstack([own[own[:, 1] >= 0], *found]), axis=0)
    counts = np.bincount(every[:, 0], minlength=len(counts))
    empty = np.flatnonzero(counts == 0)  # Amber writes one 0 for an atom that excludes nothing
    every = np.vstack([every, np.column_stack([empty, np.full(len(empty), -1)])])
    every = every[np.lexsort((every[:, 1], every[:, 0]))]
    parm.parm_data["NUMBER_EXCLUDED_ATOMS"] = np.maximum(counts, 1).tolist()
    parm.parm_data["EXCLUDED_ATOMS_LIST"] = (every[:, 1] + 1).tolist()
    parm.parm_data["POINTERS"][10] = len(every)
    parm.write_parm(str(path))


def _zero_bonded_terms(structure):
    for kind, constant in (("bonds", "k"), ("angles", "k"), ("dihedrals", "phi_k")):
        for term in getattr(structure, kind):
            for value in term.type if isinstance(term.type, list) else [term.type]:
                setattr(value, constant, 0.0)


def _frame_numbers(path, start, stop, stride):
    total = 1
    if path.suffix.lower() in (".nc", ".netcdf"):
        from netCDF4 import Dataset

        with Dataset(path, "r") as nc:
            total = len(nc.dimensions["frame"]) if "frame" in nc.dimensions else 0
    for value, name in ((start, "start"), (stride, "stride")):
        if type(value) is not int or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    if stop is not None and (type(stop) is not int or stop < 1):
        raise ValueError("stop must be a positive integer")
    numbers = list(range(start, min(stop or total, total) + 1, stride))
    if not numbers:
        raise ValueError(f"No frame selected: the trajectory has {total}")
    return numbers


def prepare_periodic_gbsa(topology, coordinates, output_dir, *, ligand_mask, reach=DEFAULT_REACH, start=1, stop=None,
                          stride=1, include_decomp=False, salt_molar=0.0) -> dict:
    """Write complex, receptor and ligand topologies, a dry trajectory and inputs for ``MMPBSA.py``."""
    from .snapshot import _cell, _frame, periodic_sheet

    output_dir, coordinates = Path(output_dir).resolve(), Path(coordinates)
    if output_dir.exists():
        raise FileExistsError(f"Choose a fresh output directory: {output_dir}")
    if not np.isfinite(reach) or reach <= 0:
        raise ValueError("reach must be positive")
    source = pmd.load_file(str(topology))
    if type(source) is not pmd.amber.AmberParm:
        raise ValueError("A complete standard Amber topology is required")
    try:
        ligand = np.asarray(pmd.amber.AmberMask(source, ligand_mask).Selection(), dtype=bool)
    except (ValueError, TypeError, pmd.exceptions.MaskError) as exc:
        raise ValueError(f"Invalid ligand mask: {ligand_mask}") from exc
    if not ligand.any() or any(ligand[b.atom1.idx] != ligand[b.atom2.idx] for b in source.bonds):
        raise ValueError("The ligand mask must select whole molecules")
    if any(source.atoms[i].residue.name.upper() in _WATER for i in np.flatnonzero(ligand)):
        raise ValueError("The ligand mask selects water")
    numbers = _frame_numbers(coordinates, start, stop, stride)
    # The sheet is the molecule that repeats; water, ions and other molecules are dropped.
    dry = ligand | np.array([
        a.residue.name.upper() not in _WATER and a.atomic_number > 0 and bool(a.bond_partners) for a in source.atoms
    ])
    # Programs rename water and ions, so only the names of the rest are checked.
    first, box, _, _ = _frame(source, coordinates, numbers[0], dry)
    if box is None:
        raise ValueError("The coordinates have no cell")
    if not np.allclose(np.asarray(box)[3:], 90.0, atol=1e-5, rtol=0):
        raise ValueError("Only orthogonal cells are supported; build the sheet with a rectangular cell")

    kept = np.flatnonzero(dry)
    local = {atom: number for number, atom in enumerate(kept.tolist())}
    bonds = [(local[b.atom1.idx], local[b.atom2.idx]) for b in source.bonds
             if b.atom1.idx in local and b.atom2.idx in local]
    axes, _ = periodic_sheet(first[kept], bonds, box)
    if axes != [0, 1]:
        raise ValueError("This command needs a sheet that repeats along x and y; MM/GBSA of ribbons is not supported")
    from .solvate import covalent_repeats

    sheet = np.zeros(len(source.atoms), dtype=bool)
    sheet[kept[covalent_repeats(first[kept], bonds, np.asarray(box[:3]))[1]]] = True
    if np.any(sheet & ligand):
        raise ValueError("The ligand mask selects atoms of the sheet")

    label = " ".join(source.parm_data.get("RADIUS_SET", [])).strip()
    if not label:
        raise ValueError("The topology does not name its GB radii (RADIUS_SET); make it with `complex` and `solvate`")
    for part in (sheet, ligand):
        require_standard_exclusions(source, np.flatnonzero(part))
    sheet_part, ligand_part = (source[mask.tolist()].copy(pmd.Structure) for mask in (sheet, ligand))
    for part in (sheet_part, ligand_part):
        part.box = None
        radii = checked_radii(part, label)
    validate_template_request(radii, salt_molar)
    n_sheet, n_ligand = len(sheet_part.atoms), len(ligand_part.atoms)
    sheet_walk = _Walk(sheet_part, [[a.idx for a in residue.atoms] for residue in sheet_part.residues])
    # Along z the sheet does not repeat: its bonds give the height of every atom, also of long grafts.
    layers = _components(sheet_part, range(n_sheet))
    height_walk = _Walk(sheet_part, layers)
    molecules = _components(ligand_part, range(n_ligand))
    ligand_walk = _Walk(ligand_part, molecules)

    def centred_guest(xyz, lengths):
        guest = ligand_walk.whole(xyz[ligand], lengths)
        centre = guest[molecules[0]].mean(axis=0)
        guest -= np.rint((guest[ligand_walk.root_of] - centre) / lengths) * lengths
        return guest, guest.mean(axis=0)

    # Largest molecule and smallest cell over the frames decide how many cells are needed.
    room = np.full((len(numbers), 2, 2), np.nan)
    times: list[float | None] = []
    for k, number in enumerate(numbers):
        xyz, cell, time, _ = _frame(source, coordinates, number, dry)
        if cell is None or not np.allclose(np.asarray(cell)[3:], 90.0, atol=1e-5, rtol=0):
            raise ValueError(f"Frame {number} has no orthogonal cell; the copies of the sheet need one in every frame")
        times.append(time)
        lengths = np.diag(_cell(cell))
        guest, centre = centred_guest(xyz, lengths)
        room[k] = lengths[:2], np.abs(guest - centre).max(axis=0)[:2] + _EDGE_SLACK
    side = [1, 1]
    for axis in axes:
        while (side[axis] * room[:, 0, axis] / 2 - room[:, 1, axis]).min() < reach:
            side[axis] += 2
    reached = [float((side[axis] * room[:, 0, axis] / 2 - room[:, 1, axis]).min()) for axis in axes]
    copies = np.array([[i, j, 0] for i, j in itertools.product(*(range(-(n // 2), n // 2 + 1) for n in side))])
    n_receptor_residues = len(sheet_part.residues) * len(copies)
    if n_receptor_residues + len(ligand_part.residues) > 99999:
        raise ValueError("Too many residues; lower --reach")
    _zero_bonded_terms(sheet_part)
    sheet_part.coordinates, ligand_part.coordinates = first[sheet], first[ligand]
    receptor = sheet_part * len(copies)
    if len(molecules) > 1:
        spread_note = ["Several ligands: the sheet is centred on their mean position; all must lie close to it."]
    else:
        spread_note = []

    def finite(xyz, cell):
        lengths = np.asarray(cell[:3], dtype=float)
        guest, centre = centred_guest(xyz, lengths)
        host = sheet_walk.whole(xyz[sheet], lengths)
        host[:, :2] -= (np.rint((host[sheet_walk.root_of] - centre) / lengths) * lengths)[:, :2]
        host[:, 2] = height_walk.whole(xyz[sheet], lengths)[:, 2]
        middle = host[layers[0], 2].mean()
        for layer in layers[1:]:
            host[layer, 2] -= np.rint((host[layer, 2].mean() - middle) / lengths[2]) * lengths[2]
        # Of the images of the sheet above and below, keep the one with the atom nearest to the molecule.
        flat = [lengths[0], lengths[1], 0.0]
        tree = cKDTree(np.column_stack([host[:, :2] % lengths[:2] % lengths[:2], host[:, 2]]), boxsize=flat)
        near = np.rint((centre[2] - host[:, 2].mean()) / lengths[2])
        guest_xy = guest[:, :2] % lengths[:2] % lengths[:2]
        shifts = (near + np.arange(-2, 3)) * lengths[2]
        gaps = [tree.query(np.column_stack([guest_xy, guest[:, 2] - shift]))[0].min() for shift in shifts]
        host[:, 2] += shifts[int(np.argmin(gaps))]
        host = (host[None] + (copies * lengths)[:, None]).reshape(-1, 3)
        return np.vstack([host, guest]) - centre

    warnings = [*spread_note]
    charge = float(sum(a.charge for a in ligand_part.atoms))
    sheet_charge = float(sum(a.charge for a in sheet_part.atoms))
    if abs(charge) > 0.5 or abs(sheet_charge) > 0.5:
        warnings.append(
            f"Net charges (ligand {charge:+.1f} e, sheet {sheet_charge:+.1f} e per cell): long-range terms depend on "
            "the size of the sheet more than for the neutral case tested. Compare two values of --reach."
        )
    output_dir.mkdir(parents=True)
    try:
        positions = finite(first, box)
        receptor.coordinates, ligand_part.coordinates = positions[:-n_ligand], positions[-n_ligand:]
        files = {}
        for name, part in (("compl", receptor + ligand_part), ("rec", receptor), ("lig", ligand_part)):
            part.box = None
            files[name] = _write_component(part, output_dir / name, label, pdb=False)[0]["topology"]
            if name != "lig" and len(copies) > 1:
                _exclude_across_cells(files[name], sheet_part, side)
        trajectory = output_dir / "dry.nc"
        away = 0
        writer = pmd.amber.NetCDFTraj.open_new(str(trajectory), natom=len(positions), box=False)
        try:
            for number, time in zip(numbers, times, strict=True):
                xyz, cell, _, _ = _frame(source, coordinates, number, dry)
                positions = finite(xyz, cell)
                away += cKDTree(positions[:-n_ligand]).query(positions[-n_ligand:])[0].min() > _CONTACT
                writer.add_coordinates(positions)
                if time is not None:
                    writer.add_time(time)
        finally:
            writer.close()
        if away:
            warnings.append(f"The molecule is more than {_CONTACT:g} A from the sheet in {away} of {len(numbers)} frames")
        templates = write_implicit_solvent_templates(
            output_dir, radii=radii, include_decomp=include_decomp, salt_molar=salt_molar
        )
        for name in list(templates["templates"]):
            if name.endswith(".mdin"):  # single points: internal energies are not meaningful here
                Path(templates["templates"].pop(name)).unlink()
        gb = next(name for name in templates["templates"] if name.startswith("mmpbsa_gb") and "decomp" not in name)
        result = {
            "schema_version": 1,
            "frames": numbers,
            "times_ps": times,
            "cells": side,
            "sheet_atoms": n_sheet * len(copies),
            "ligand_atoms": n_ligand,
            "reach_angstrom": [round(value, 1) for value in reached],
            "masks": {
                "receptor": _mask(1, n_receptor_residues),
                "ligand": _mask(n_receptor_residues + 1, n_receptor_residues + len(ligand_part.residues)),
            },
            "files": {**files, "trajectory": str(trajectory), **templates["templates"]},
            "command": f"MMPBSA.py -O -i solvent_templates/{gb} -o gb.dat -cp compl.parm7 -rp rec.parm7 "
            "-lp lig.parm7 -y dry.nc",
            "warnings": warnings,
            "limits": "Single-trajectory differences only; internal energies are not meaningful. The sheet is cut "
            "between residues at the distance above.",
        }
        (output_dir / "periodic_gbsa.json").write_text(json.dumps(result, indent=2) + "\n")
    except Exception:
        shutil.rmtree(output_dir, ignore_errors=True)
        raise
    return result
