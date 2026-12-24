"""AMBER ``pmemd`` inputs for a covalently periodic sheet: frozen seam strip (or rigid sheet).

``sander``, ``pmemd`` and ``pmemd.cuda`` compute bonds, angles, torsions and 1-4 pairs from the
stored coordinates, without the minimum image, so every term spanning the cell boundary is wrong.
These terms are removed and their atoms held fixed.

* ``strip``: atoms near the cell boundary are fixed and the interior can move.
* ``rigid``: the whole sheet is fixed (fallback).

Atoms are held by a mass of 1e20 (``pmemd.cuda`` has no frozen-atom option)
and renamed ``ZC``/``ZH`` so that one short mask selects them. The in-plane cell must stay fixed, so pressure is
coupled along z only.

Excluded pairs that span the cell are stored about one cell edge apart, beyond the erfc table of the CPU codes:
``pmemd`` returned a NaN energy and ``sander`` could crash. Both atoms of every such pair are fixed, so the pair is
taken off the exclusion list and its Lennard-Jones term is set to zero. What is left is a constant energy between
fixed atoms; the forces on the mobile atoms do not change. The bonds, angles and torsions must be removed and not only
switched off: with a water model that has extra points (OPC, TIP4P-Ew) Amber ignores the exclusion list of the file
and builds its own from the connectivity. The sheet stays one connected molecule. The files run in ``pmemd``, ``pmemd.cuda`` and ``sander``.
"""

from __future__ import annotations

import json
import shutil
from collections import deque
from pathlib import Path

import numpy as np

FROZEN_MASS = 1.0e20
FROZEN_HEAVY_NAME = "ZC"
FROZEN_HYDROGEN_NAME = "ZH"
FROZEN_MASK = f"@{FROZEN_HEAVY_NAME},{FROZEN_HYDROGEN_NAME}"
# Graph distance from a boundary-crossing bond that covers every angle, torsion and 1-4 pair containing it.
STRIP_BOND_DEPTH = 2
MODES = ("strip", "rigid")


def crosses_boundary(coordinates, box, atoms) -> bool:
    """True if any pair of the atoms is closer through a periodic image than as stored."""
    points = coordinates[list(atoms)]
    delta = points[:, None, :] - points[None, :, :]
    return bool(np.any(np.round(delta / box) != 0))


def _records(data, flags, width):
    for flag in flags:
        values = data[flag]
        for start in range(0, len(values), width):
            yield flag, start, values[start : start + width]


def frozen_atoms(bonds, atomic_numbers, n_solute, crossing, mode="strip") -> set[int]:
    """Atoms to hold fixed. ``bonds`` are (i, j) pairs; ``crossing`` the subset spanning the boundary."""
    if mode == "rigid":
        return set(range(n_solute))
    neighbours: list[list[int]] = [[] for _ in range(n_solute)]
    for i, j in bonds:
        if i < n_solute and j < n_solute:
            neighbours[i].append(j)
            neighbours[j].append(i)
    depth = {atom: 0 for bond in crossing for atom in bond}
    queue = deque(depth)
    while queue:
        atom = queue.popleft()
        if depth[atom] < STRIP_BOND_DEPTH:
            for other in neighbours[atom]:
                if other not in depth:
                    depth[other] = depth[atom] + 1
                    queue.append(other)
    frozen = set(depth)
    # Keep every X-H bond entirely inside or outside the strip, so SHAKE can be switched off by mask.
    for atom in list(frozen):
        frozen.update(other for other in neighbours[atom] if atomic_numbers[other] == 1)
    for atom in list(frozen):
        if atomic_numbers[atom] == 1:
            frozen.update(neighbours[atom])
    return frozen


def _release_crossing_exclusions(data, xyz, box, n_solute, frozen) -> tuple[int, int]:
    """Take the excluded pairs that span the cell off the list and give them no Lennard-Jones term.

    Returns the number of pairs and how many of them have two charges. All their atoms must be fixed.
    """
    counts, listed = data["NUMBER_EXCLUDED_ATOMS"], data["EXCLUDED_ATOMS_LIST"]
    new_counts, new_list, pairs, start = [], [], [], 0
    for i, count in enumerate(counts):
        kept = []
        for other in listed[start:start + count]:
            j = other - 1
            if i < n_solute and j >= 0 and np.any(np.round((xyz[j] - xyz[i]) / box) != 0):
                if i not in frozen or j not in frozen:
                    raise ValueError(f"An excluded pair across the cell reaches a mobile atom: {(i, j)}")
                pairs.append((i, j))
            else:
                kept.append(other)
        kept = kept or [0]  # Amber keeps one zero for an atom without exclusions
        new_counts.append(len(kept))
        new_list += kept
        start += count
    if not pairs:
        return 0, 0
    data["NUMBER_EXCLUDED_ATOMS"][:] = new_counts
    data["EXCLUDED_ATOMS_LIST"][:] = new_list
    data["POINTERS"][10] = len(new_list)  # NNB

    # The atoms get copies of their Lennard-Jones types, one per quarter of the cell. Copies of different quarters
    # do not interact; everything else keeps the original coefficients. Only fixed atoms carry copies.
    atoms = sorted({atom for pair in pairs for atom in pair})
    middle = (xyz[atoms].min(axis=0) + xyz[atoms].max(axis=0)) / 2
    quarter = {atom: tuple(bool(v) for v in xyz[atom][:2] > middle[:2]) for atom in atoms}
    for i, j in pairs:
        if quarter[i] == quarter[j]:
            raise ValueError(f"Excluded pair {(i, j)} spans the cell but lies in one quarter of it")
    n_old = data["POINTERS"][1]
    index = np.array(data["NONBONDED_PARM_INDEX"]).reshape(n_old, n_old)
    if index.min() < 1:
        raise ValueError("10-12 hydrogen-bond types are not supported here")
    types = [(k, None) for k in range(n_old)]
    position = {}
    for atom in atoms:
        key = (data["ATOM_TYPE_INDEX"][atom] - 1, quarter[atom])
        if key not in position:
            position[key] = len(types)
            types.append(key)
        data["ATOM_TYPE_INDEX"][atom] = position[key] + 1
    n_new = len(types)
    new_index = np.zeros((n_new, n_new), dtype=int)
    source = []
    for a, (old_a, side_a) in enumerate(types):
        for b, (old_b, side_b) in enumerate(types[:a + 1]):
            source.append(None if side_a and side_b and side_a != side_b else index[old_a, old_b] - 1)
            new_index[a, b] = new_index[b, a] = len(source)
    for flag in [f for f in data if f.startswith("LENNARD_JONES_") and f.endswith("COEF")]:
        old = list(data[flag])
        data[flag][:] = [0.0 if k is None else old[k] for k in source]
    data["NONBONDED_PARM_INDEX"][:] = [int(v) for v in new_index.ravel()]
    data["POINTERS"][1] = n_new  # NTYPES
    charge = data["CHARGE"]
    return len(pairs), sum(1 for i, j in pairs if charge[i] and charge[j])


def _pieces(data, bond_flags, n_solute) -> int:
    parent = list(range(n_solute))

    def root(atom):
        while parent[atom] != atom:
            parent[atom] = parent[parent[atom]]
            atom = parent[atom]
        return atom

    for _, _, record in _records(data, bond_flags, 3):
        i, j = record[0] // 3, record[1] // 3
        if max(i, j) < n_solute:
            parent[root(i)] = root(j)
    return len({root(atom) for atom in range(n_solute)})


def _mdin(cut, temperature):
    held = f"ntr=1, restraint_wt=500.0, restraintmask='{FROZEN_MASK}',"
    common = (
        f"dt=0.002, cut={cut:.1f}, ntc=2, ntf=2, noshakemask='{FROZEN_MASK}', ntt=3, gamma_ln=2.0,\n"
        f"  temp0={temperature:.1f}, ig=-1, ntpr=1000, ntwx=5000, ntwr=5000, ioutfm=1, ntxo=2, iwrap=0, nscm=0,"
    )
    return {
        "min.in": (
            "Minimization, frozen atoms restrained (mass does not act in minimization)\n&cntrl\n"
            f"  imin=1, maxcyc=600, ncyc=600, ntb=1, cut={cut:.1f}, ntpr=100, ntxo=2, iwrap=0,\n  {held}\n/\n"
        ),
        "nvt.in": (
            f"Heating at constant volume\n&cntrl\n  imin=0, irest=0, ntx=1, nstlim=25000, ntb=1, tempi=10.0,\n"
            f"  {common}\n/\n"
        ),
        "npt.in": (
            "Pressure along z only (the in-plane cell must stay fixed); one 20 ps block\n&cntrl\n"
            "  imin=0, irest=1, ntx=5, nstlim=10000, ntb=2, ntp=2, barostat=2, baroscalingdir=3, mcbarint=50,\n"
            f"  {common}\n/\n"
        ),
    }


def _run_script():
    return """#!/bin/bash
# Usage: ./run_pmemd.sh [number of 20 ps NPT blocks, default 5]
# Engine: PMEMD=pmemd.cuda (default), PMEMD=pmemd, PMEMD="mpirun -np 16 pmemd.MPI" or PMEMD=sander.
# NPT runs in blocks because pmemd.cuda needs a restart when the box has changed appreciably.
set -euo pipefail
cd "$(dirname "$0")"
read -ra EXE <<< "${PMEMD:-pmemd.cuda}"
REF=go_solv_pmemd.inpcrd
step() { "${EXE[@]}" -O -i "$1" -p go_solv_pmemd.prmtop -c "$2" -ref "$REF" -o "$3.out" -r "$3.rst" -x "$3.nc"; }
step min.in "$REF" min
step nvt.in min.rst nvt
previous=nvt.rst
for block in $(seq 1 "${1:-5}"); do
  step npt.in "$previous" "npt$block"
  previous="npt$block.rst"
done
"""


def write_pmemd_periodic_inputs(
    topology, coordinates, n_solute, output_dir, *, mode="strip", cut=9.0, temperature=300.0
) -> dict:
    """Write a ``pmemd``-compatible copy of a solvated periodic system with a fixed strip or sheet."""
    import parmed as pmd

    if mode not in MODES:
        raise ValueError(f"Unsupported pmemd periodic mode {mode!r}; expected one of {MODES}")
    output_dir = Path(output_dir).resolve()
    if output_dir.exists():
        raise FileExistsError(f"Choose a fresh output directory: {output_dir}")

    from .solvate import CUTOFF_FACTOR_PMEMD_CUDA, _load_amber_pair

    system, xyz = _load_amber_pair(topology, coordinates)
    if system.box is None or not np.allclose(system.box[3:], 90.0, atol=1e-5, rtol=0):
        raise ValueError("pmemd periodic inputs need an orthorhombic box")
    box = np.array(system.box[:3], dtype=float)
    molecules = system.parm_data.get("ATOMS_PER_MOLECULE")
    if n_solute == 0:
        raise ValueError("No solute atoms: this sheet is not covalently periodic")
    if not molecules or n_solute != molecules[0]:
        raise ValueError("The sheet must be the first molecule and match n_solute")

    smallest_cell = float(np.min(box[:2]))
    if smallest_cell < CUTOFF_FACTOR_PMEMD_CUDA * cut:
        raise ValueError(
            f"pmemd.cuda refuses this cell: in-plane edges {np.round(box[:2], 1).tolist()} A, it needs at least "
            f"{CUTOFF_FACTOR_PMEMD_CUDA * cut:.1f} A with cut = {cut:g} A"
        )
    atomic_numbers = [a.atomic_number for a in system.atoms]

    raw = pmd.amber.AmberFormat(str(topology))
    data = raw.parm_data
    bond_flags = ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN")
    angle_flags = ("ANGLES_INC_HYDROGEN", "ANGLES_WITHOUT_HYDROGEN")
    dihedral_flags = ("DIHEDRALS_INC_HYDROGEN", "DIHEDRALS_WITHOUT_HYDROGEN")
    bonds = [(r[0] // 3, r[1] // 3) for _, _, r in _records(data, bond_flags, 3)]
    crossing = [b for b in bonds if max(b) < n_solute and crosses_boundary(xyz, box, b)]
    if not crossing:
        raise ValueError("No solute bond crosses the cell boundary: this sheet is not covalently periodic")
    frozen = frozen_atoms(bonds, atomic_numbers, n_solute, crossing, mode)
    free = n_solute - len(frozen)
    if mode == "strip" and free == 0:
        raise ValueError("The boundary strip covers the whole sheet; use a larger cell or the rigid mode")

    released, charged_crossings = _release_crossing_exclusions(data, xyz, box, n_solute, frozen)

    removed = {}
    # positions in POINTERS of the number of terms with and without hydrogen (the second is stored twice)
    for kind, flags, size, places in (
        ("bond", bond_flags, 2, ((2,), (3, 12))),
        ("angle", angle_flags, 3, ((4,), (5, 13))),
        ("dihedral", dihedral_flags, 4, ((6,), (7, 14))),
    ):
        removed[kind] = 0
        for flag, slots in zip(flags, places, strict=True):
            kept = []
            for _, _, record in _records(data, (flag,), size + 1):
                atoms = [abs(value) // 3 for value in record[:size]]
                if max(atoms) >= n_solute or not crosses_boundary(xyz, box, atoms):
                    kept += record
                    continue
                if not frozen.issuperset(atoms):
                    raise ValueError(f"A boundary-crossing {kind} reaches a mobile atom: {atoms}")
                removed[kind] += 1
            data[flag][:] = kept
            for slot in slots:
                data["POINTERS"][slot] = len(kept) // (size + 1)
    if _pieces(data, bond_flags, n_solute) != 1:
        raise ValueError("Without the bonds across the cell the sheet falls into pieces; use a larger cell")

    for atom in frozen:
        data["MASS"][atom] = FROZEN_MASS
        data["ATOM_NAME"][atom] = FROZEN_HYDROGEN_NAME if atomic_numbers[atom] == 1 else FROZEN_HEAVY_NAME

    output_dir.mkdir(parents=True)
    try:
        top = output_dir / "go_solv_pmemd.prmtop"
        raw.write_parm(str(top))
        shutil.copyfile(coordinates, output_dir / "go_solv_pmemd.inpcrd")
        check = pmd.amber.AmberFormat(str(top)).parm_data
        original = pmd.amber.AmberFormat(str(topology)).parm_data
        if not np.array_equal(check["CHARGE"], original["CHARGE"]):
            raise ValueError("Writing the pmemd topology changed the charges")
        for flag in ("EXCLUDED_ATOMS_LIST", "NUMBER_EXCLUDED_ATOMS", "ATOM_TYPE_INDEX", "NONBONDED_PARM_INDEX"):
            if not np.array_equal(check[flag], data[flag]):
                raise ValueError(f"{flag} was not written as intended")
        mobile = [i for i in range(len(original["CHARGE"])) if i not in frozen]
        if any(check["ATOM_TYPE_INDEX"][i] != original["ATOM_TYPE_INDEX"][i] for i in mobile):
            raise ValueError("A mobile atom changed Lennard-Jones type")
        for name, text in _mdin(cut, temperature).items():
            (output_dir / name).write_text(text)
        script = output_dir / "run_pmemd.sh"
        script.write_text(_run_script())
        script.chmod(0o755)
    except Exception:
        shutil.rmtree(output_dir, ignore_errors=True)
        raise

    oxygens = [i for i in range(n_solute) if atomic_numbers[i] == 8]
    warnings = []
    if mode == "strip" and len(frozen) / n_solute > 0.25:
        warnings.append(
            f"{100 * len(frozen) / n_solute:.0f}% of the sheet atoms are held fixed; the strip has a fixed width, "
            "so a cell of about 10 nm per side brings this to about 13% (20 nm: about 7%)"
        )
    if box[2] < CUTOFF_FACTOR_PMEMD_CUDA * cut / (1.0 - 0.13):
        warnings.append(
            f"z edge {box[2]:.1f} A may shrink below the pmemd.cuda limit ({CUTOFF_FACTOR_PMEMD_CUDA * cut:.1f} A) "
            "during equilibration"
        )
    result = {
        "mode": mode,
        "n_solute_atoms": n_solute,
        "n_frozen_atoms": len(frozen),
        "frozen_fraction": round(len(frozen) / n_solute, 4),
        "n_solute_oxygen": len(oxygens),
        "n_frozen_oxygen": sum(1 for i in oxygens if i in frozen),
        "boundary_bonds": len(crossing),
        "exclusions_across_cell_released": released,
        "charged_exclusions_across_cell": charged_crossings,
        "removed_terms": removed,
        "frozen_mask": FROZEN_MASK,
        "frozen_atom_indices_1based": sorted(i + 1 for i in frozen),
        "pressure_coupling": "z only (ntp=2, barostat=2, baroscalingdir=3); in-plane cell fixed",
        "energy_note": "the energy holds a constant between fixed atoms; do not use absolute energies of the sheet",
        "analysis_topology": "use the unmodified go_solv.prmtop for analysis (same atom order)",
        "limitation": (
            "the whole sheet is held rigid: no flexibility, no -OH rotation"
            if mode == "rigid"
            else "atoms near the cell boundary are held fixed; the interior is flexible"
        ),
        "geometry_note": "frozen atoms keep the coordinates given here; the builder geometry is unrelaxed",
        "cut_A": cut,
        "pmemd_cuda_size_rule": f"every box edge above about {CUTOFF_FACTOR_PMEMD_CUDA} x cut during the run",
        "warnings": warnings,
        "directory": str(output_dir),
    }
    (output_dir / "pmemd_periodic.json").write_text(json.dumps(result, indent=2) + "\n")
    return result
