"""Explicit-solvent boxes with neutralizing and added NaCl for finite and periodic sheets.

Water and ion parameters come from the installed AmberTools (``leaprc.water.*``).
The pre-equilibrated water box is tiled to the requested orthorhombic cell, waters
overlapping the solute or each other across the cell seams are removed, and random
waters away from the solute are replaced by ions. The result is unequilibrated.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

# leaprc, solvent box unit, ion parameter set loaded by that leaprc
WATER_MODELS = {
    "opc": ("leaprc.water.opc", "OPCBOX", "Li/Merz 12-6 monovalent ions for OPC"),
    "tip3p": ("leaprc.water.tip3p", "TIP3PBOX", "Joung-Cheatham monovalent ions for TIP3P"),
    "tip4pew": ("leaprc.water.tip4pew", "TIP4PEWBOX", "Joung-Cheatham monovalent ions for TIP4P-Ew"),
}
WATER_MOLARITY = 55.4  # mol/L, pure water near 298 K
DEFAULT_BUFFER_ANGSTROM = 10.0
DEFAULT_ION_MOLAR = 0.15
# Engine limits, as rules on the smallest box edge during the run (GPU tests, 2 December 2026):
#   GROMACS and OpenMM need every edge above 2 x cutoff;
#   pmemd.cuda refuses boxes with too few neighbour-list cells: every edge had to stay above about
#   3.3 x cut (cut 8 -> 26.5 A, cut 9 -> 30 A, cut 10 -> 33 A), whatever built the box (tleap included).
CUTOFF_FACTOR_GROMACS_OPENMM = 2.0
CUTOFF_FACTOR_PMEMD_CUDA = 3.3
RECOMMENDED_CUTOFF_ANGSTROM = 12.0  # GROMACS/OpenMM rvdw = rcoulomb = 1.2 nm, as in the validation runs
PMEMD_CUT_ANGSTROM = 9.0  # cut written in the --pmemd-periodic inputs
# Starting boxes are below liquid density (template boxes and tiling seams), so NPT shrinks them:
# measured about 3% per edge for finite sheets and about 13% of the water thickness along z for periodic ones.
SHRINK_FINITE_EDGE = 0.03
SHRINK_PERIODIC_WATER_Z = 0.13

_MIN_O_HEAVY = 2.6  # water O to solute heavy atom, A
_MIN_O_HYDROGEN = 2.0  # water O to solute H, A
_MIN_O_O = 2.4  # below the closest contact of the pre-equilibrated boxes (about 2.57 A)
_MIN_ION_SOLUTE = 4.0
_MIN_ION_ION = 5.0
# sander (AmberTools 26) drops Lennard-Jones pairs of atoms lying exactly at half a box edge, where a centred
# flat sheet puts all its carbons: 1756 instead of 1360 kcal/mol on a small sheet in water, exact when shifted by 1e-5 A.
_OFF_CENTRE = 0.01  # A, along every axis on which the solute is centred
_MIN_PADDING = 4.0  # smallest total free space accepted along a non-periodic axis, A


def validate_solvation_request(water="opc", buffer=None, box=None, ion_molar=DEFAULT_ION_MOLAR):
    """Check the request before any output is written."""
    if water not in WATER_MODELS:
        raise ValueError(f"Unsupported water model {water!r}; expected one of {tuple(WATER_MODELS)}")
    if buffer is not None and box is not None:
        raise ValueError("Give either a solvent buffer or an explicit box, not both")
    if buffer is not None and not (np.isfinite(buffer) and buffer >= _MIN_PADDING / 2):
        raise ValueError(f"Solvent buffer must be at least {_MIN_PADDING / 2:g} A")
    if box is not None:
        values = np.asarray(box, dtype=float)
        if values.shape != (3,) or not np.all(np.isfinite(values)) or np.any(values <= 0):
            raise ValueError("Box must be three positive edge lengths in A")
    if not (np.isfinite(ion_molar) and 0.0 <= ion_molar <= 5.0):
        raise ValueError("Ion concentration must be between 0 and 5 mol/L")


def flake_diameter(coordinates) -> float:
    """Largest interatomic distance of a solute (A)."""
    xyz = np.asarray(coordinates, dtype=float)
    if len(xyz) > 50:
        from scipy.spatial import ConvexHull

        try:
            xyz = xyz[ConvexHull(xyz).vertices]
        except Exception:  # noqa: BLE001  (flat or degenerate solute: keep all points)
            pass
    diffs = xyz[:, None, :] - xyz[None, :, :]
    return float(np.sqrt((diffs**2).sum(-1)).max()) if len(xyz) > 1 else 0.0


def plan_box(coordinates, *, periodic_cell=None, buffer=None, box=None, pmemd_cut=None):
    """Return the orthorhombic cell edges (A), the rigid shift applied to the solute, and notes.

    Finite solute: a cube whose edge is the solute diameter plus twice the buffer, so the buffer holds in
    any orientation of a freely rotating flake. Periodic sheet: the in-plane edges are the cell, the sheet is
    not moved in-plane and the buffer acts along z only. Ribbon: ``periodic_cell`` has NaN for its free in-plane
    axis; both free edges are the diameter of the cross-section plus twice the buffer, because a ribbon can roll
    about its long axis. An explicit ``box`` is used as given.
    ``pmemd_cut`` (periodic only) raises z to what pmemd.cuda needs with that cut after NPT shrinkage.
    """
    xyz = np.asarray(coordinates, dtype=float)
    low, high = xyz.min(axis=0), xyz.max(axis=0)
    extent, middle = high - low, (high + low) / 2.0
    padding = DEFAULT_BUFFER_ANGSTROM if buffer is None else float(buffer)
    notes = []
    if periodic_cell is None:
        if box is not None:
            dims = np.asarray(box, dtype=float)
        else:
            dims = np.full(3, flake_diameter(xyz) + 2.0 * padding)
        if np.any(dims < extent + _MIN_PADDING):
            raise ValueError(
                f"Box {np.round(dims, 2).tolist()} A is too small for a solute spanning "
                f"{np.round(extent, 2).tolist()} A"
            )
        return dims, dims / 2.0 - middle + _OFF_CENTRE, notes
    cell_xy = np.asarray(periodic_cell, dtype=float)
    if np.isnan(cell_xy).any():
        return _plan_ribbon_box(xyz, cell_xy, padding, box, pmemd_cut)
    if box is not None:
        dims = np.asarray(box, dtype=float)
        if not np.allclose(dims[:2], cell_xy, atol=0.01, rtol=0):
            raise ValueError(
                f"A periodic sheet fixes the in-plane box to {np.round(cell_xy, 4).tolist()} A; "
                "only the z edge can be chosen"
            )
        dims = np.array([cell_xy[0], cell_xy[1], dims[2]])
    else:
        dims = np.array([cell_xy[0], cell_xy[1], extent[2] + 2.0 * padding])
    if dims[2] < extent[2] + _MIN_PADDING:
        raise ValueError(f"Box z edge {dims[2]:.2f} A is too small for a sheet {extent[2]:.2f} A thick")
    if pmemd_cut is not None:
        need = CUTOFF_FACTOR_PMEMD_CUDA * pmemd_cut + 0.5
        if np.min(cell_xy) < need:
            raise ValueError(
                f"pmemd.cuda refuses this cell: in-plane edges {np.round(cell_xy, 1).tolist()} A, it needs at least "
                f"{need:.1f} A with cut = {pmemd_cut:g} A. Build a larger periodic sheet, or use GROMACS/OpenMM"
            )
        z_needed = extent[2] + (need - extent[2]) / (1.0 - SHRINK_PERIODIC_WATER_Z)
        if dims[2] < z_needed:
            notes.append(
                f"z edge raised from {dims[2]:.1f} to {z_needed:.1f} A: pmemd.cuda needs every edge above "
                f"{need:.1f} A with cut = {pmemd_cut:g} A, and the water layer shrinks by about "
                f"{100 * SHRINK_PERIODIC_WATER_Z:.0f}% during equilibration"
            )
            dims[2] = z_needed
    return dims, np.array([0.0, 0.0, dims[2] / 2.0 - middle[2] + _OFF_CENTRE]), notes


def _plan_ribbon_box(xyz, cell_xy, padding, box, pmemd_cut):
    """Cell of a ribbon: the repeat is fixed, the two free axes hold the ribbon in any roll angle."""
    along = int(np.flatnonzero(~np.isnan(cell_xy))[0])
    notes = []
    free = [axis for axis in range(3) if axis != along]
    low, high = xyz.min(axis=0), xyz.max(axis=0)
    if box is None:
        dims = np.full(3, flake_diameter(xyz[:, free]) + 2.0 * padding)
        dims[along] = cell_xy[along]
    else:
        dims = np.array(box, dtype=float)
        if abs(dims[along] - cell_xy[along]) > 0.01:
            raise ValueError(
                f"A ribbon fixes the {'xy'[along]} edge of the box to {cell_xy[along]:.4f} A; "
                "only the two other edges can be chosen"
            )
        dims[along] = cell_xy[along]
        if np.any(dims[free] < (high - low)[free] + _MIN_PADDING):
            raise ValueError(
                f"Box {np.round(dims, 2).tolist()} A is too small for a ribbon spanning "
                f"{np.round((high - low)[free], 2).tolist()} A across its free axes"
            )
    if pmemd_cut is not None:
        need = CUTOFF_FACTOR_PMEMD_CUDA * pmemd_cut + 0.5
        if cell_xy[along] < need:
            raise ValueError(
                f"pmemd.cuda refuses this cell: the ribbon repeats every {cell_xy[along]:.1f} A, it needs at least "
                f"{need:.1f} A with cut = {pmemd_cut:g} A. Build a longer ribbon, or use GROMACS/OpenMM"
            )
        # Only z shrinks, because the pressure acts on z alone.
        across = 1 - along
        needed = {across: need, 2: high[2] - low[2] + (need - high[2] + low[2]) / (1.0 - SHRINK_PERIODIC_WATER_Z)}
        for axis, edge in needed.items():
            if dims[axis] < edge:
                notes.append(f"{'xyz'[axis]} edge raised from {dims[axis]:.1f} to {edge:.1f} A for pmemd.cuda")
                dims[axis] = edge
    shift = dims / 2.0 - (high + low) / 2.0 + _OFF_CENTRE
    shift[along] = 0.0
    return dims, shift, notes


def _cutoff_limit(edge: float, factor: float) -> float:
    """Largest cutoff with one decimal such that factor x cutoff does not exceed the edge."""
    tenths = math.floor(10 * edge / factor) + 1
    while tenths / 10 * factor > edge:
        tenths -= 1
    return tenths / 10


def engine_limits(dims, extent, periodic) -> dict:
    """Expected smallest edge after equilibration and the largest cutoff each engine accepts with it.

    Only z is assumed to shrink for a periodic system, as with the pressure coupling the builder recommends.
    """
    dims, extent = np.asarray(dims, float), np.asarray(extent, float)
    if periodic:
        after = dims.copy()
        after[2] = extent[2] + (dims[2] - extent[2]) * (1.0 - SHRINK_PERIODIC_WATER_Z)
    else:
        after = dims * (1.0 - SHRINK_FINITE_EDGE)
    smallest = float(np.min(after))
    return {
        "smallest_edge_after_equilibration_A": round(smallest, 1),
        # Rounded down: a cutoff limit must never be reported higher than it is.
        "max_cutoff_gromacs_openmm_A": _cutoff_limit(smallest, CUTOFF_FACTOR_GROMACS_OPENMM),
        "max_cut_pmemd_cuda_A": _cutoff_limit(smallest, CUTOFF_FACTOR_PMEMD_CUDA),
    }


def periodic_cell_xy(model):
    """In-plane edges (A) of a periodic model, NaN along the free axis of a ribbon; orthogonal cells only."""
    cell = np.asarray(model.get("cell"), dtype=float)
    pbc = list(model.get("pbc", [False, False, False]))
    if cell.shape != (3, 3) or not (pbc[0] or pbc[1]):
        raise ValueError("Periodic solvation needs a model periodic in x, y or both, with a 3 x 3 cell")
    if np.max(np.abs(cell - np.diag(np.diag(cell)))) > 1e-6:
        raise ValueError("Periodic solvation needs an orthogonal cell")
    return np.where(pbc[:2], np.diag(cell)[:2], np.nan)


def tile_water(molecules, template_dims, dims):
    """Replicate whole water molecules (n, sites, 3; oxygen first) over an orthorhombic cell."""
    template_dims = np.asarray(template_dims, dtype=float)
    molecules = np.array(molecules, dtype=float)
    molecules -= (np.floor(molecules[:, 0, :] / template_dims) * template_dims)[:, None, :]
    counts = np.ceil(np.asarray(dims, dtype=float) / template_dims).astype(int)
    tiles = []
    for index in np.ndindex(*counts):
        shifted = molecules + np.asarray(index) * template_dims
        inside = np.all(shifted[:, 0, :] < dims, axis=1)
        tiles.append(shifted[inside])
    return np.concatenate(tiles)


def _wrapped(points, dims):
    wrapped = np.mod(points, dims)
    return np.where(wrapped >= dims, 0.0, wrapped)


def remove_overlaps(molecules, solute_xyz, solute_is_hydrogen, dims):
    """Drop waters overlapping the solute or another water under the minimum-image convention."""
    dims = np.asarray(dims, dtype=float)
    oxygens = _wrapped(molecules[:, 0, :], dims)
    tree = cKDTree(oxygens, boxsize=dims)
    removed = np.zeros(len(molecules), dtype=bool)
    solute = _wrapped(np.asarray(solute_xyz, dtype=float), dims)
    is_h = np.asarray(solute_is_hydrogen, dtype=bool)
    for mask, cutoff in ((~is_h, _MIN_O_HEAVY), (is_h, _MIN_O_HYDROGEN)):
        if mask.any():
            for hits in tree.query_ball_point(solute[mask], cutoff):
                removed[hits] = True
    for first, second in sorted(tree.query_pairs(_MIN_O_O)):
        if not removed[first] and not removed[second]:
            removed[second] = True
    return molecules[~removed]


def ion_counts(n_water, net_charge, ion_molar):
    """Neutralizing counter-ions plus salt pairs scaled by the number of waters."""
    charge = int(round(float(net_charge)))
    if abs(float(net_charge) - charge) > 0.01:
        raise ValueError(f"Solute net charge {net_charge:.4f} e is not an integer")
    pairs = int(round(ion_molar * n_water / WATER_MOLARITY))
    return pairs + max(-charge, 0), pairs + max(charge, 0)


def choose_ion_sites(oxygens, solute_xyz, dims, n_ions, seed=0):
    """Pick water positions away from the solute and from each other."""
    dims = np.asarray(dims, dtype=float)
    if n_ions == 0:
        return []
    oxygens = _wrapped(np.asarray(oxygens, dtype=float), dims)
    solute = cKDTree(_wrapped(np.asarray(solute_xyz, dtype=float), dims), boxsize=dims)
    distance, _ = solute.query(oxygens, k=1)
    candidates = np.flatnonzero(distance >= _MIN_ION_SOLUTE)
    np.random.default_rng(seed).shuffle(candidates)
    chosen: list[int] = []
    for index in candidates:
        if chosen:
            delta = oxygens[chosen] - oxygens[index]
            delta -= dims * np.round(delta / dims)
            if np.min(np.linalg.norm(delta, axis=1)) < _MIN_ION_ION:
                continue
        chosen.append(int(index))
        if len(chosen) == n_ions:
            return chosen
    raise ValueError(f"Could only place {len(chosen)} of {n_ions} ions; enlarge the box or lower the salt")


def make_water_templates(directory, water, tleap="tleap"):
    """Write the AmberTools water box and a Na+/Cl- pair as prmtop/inpcrd files."""
    executable = shutil.which(str(tleap))
    if executable is None:
        raise ValueError(f"tleap executable unavailable: {tleap} (solvation needs AmberTools)")
    leaprc, unit, _ = WATER_MODELS[water]
    directory = Path(directory)
    (directory / "tleap.in").write_text(
        f"source {leaprc}\nsaveAmberParm {unit} box.prmtop box.inpcrd\n"
        "ions = combine { Na+ Cl- }\nsaveAmberParm ions ions.prmtop ions.inpcrd\nquit\n"
    )
    done = subprocess.run(
        [executable, "-f", "tleap.in"], cwd=directory, capture_output=True, text=True, check=False
    )
    log = done.stdout + "\n" + done.stderr
    produced = all((directory / n).is_file() for n in ("box.prmtop", "box.inpcrd", "ions.prmtop", "ions.inpcrd"))
    if done.returncode or re.search(r"FATAL|Errors\s*=\s*[1-9]", log) or not produced:
        raise ValueError(f"LEaP could not provide the {water} templates:\n{log[-2000:]}")


def _detach_extra_point_children(structure):
    """Work around ParmEd 4.3.1: copying an extra-point water leaves orphan ``children`` atoms.

    Bonds already record each virtual site, and ParmEd rebuilds the lists from them.
    """
    for atom in structure.atoms:
        atom.children = []
    return structure


def _template_molecule(residue):
    """Plain description of one template residue: atoms and bonds with their parameters."""
    atoms = list(residue.atoms)
    local = {atom: i for i, atom in enumerate(atoms)}
    bonds = sorted(
        {
            (*sorted((local[b.atom1], local[b.atom2])), float(b.type.k), float(b.type.req))
            for atom in atoms
            for b in atom.bonds
            if b.atom1 in local and b.atom2 in local
        }
    )
    return residue.name, atoms, bonds


def _append_molecules(structure, template, count, bond_types):
    """Append ``count`` copies of a template molecule atom by atom (no ParmEd copying)."""
    import parmed as pmd

    name, atoms, bonds = template
    for _ in range(count):
        number = len(structure.residues) + 1
        new = []
        for atom in atoms:
            clone = type(atom)(
                name=atom.name, type=atom.type, charge=atom.charge, mass=atom.mass,
                atomic_number=atom.atomic_number,
            )
            clone.atom_type = atom.atom_type
            structure.add_atom(clone, name, number)
            new.append(clone)
        for first, second, k, req in bonds:
            if (k, req) not in bond_types:
                bond_types[k, req] = pmd.BondType(k, req)
                structure.bond_types.append(bond_types[k, req])
                structure.bond_types.claim()
            structure.bonds.append(pmd.Bond(new[first], new[second], type=bond_types[k, req]))


def _lj_gromacs(atom):
    return float(atom.rmin) * 2.0 ** (5.0 / 6.0) * 0.1, float(atom.epsilon) * 4.184


def _site_weight(water_template) -> float:
    """Weight w of a four-site water: site = O + w (H1 - O) + w (H2 - O), from the bond lengths."""
    _, atoms, bonds = water_template
    d_oh = next(req for i, j, _, req in bonds if i == 0 and atoms[j].atomic_number == 1)
    d_hh = next(req for i, j, _, req in bonds if atoms[i].atomic_number == 1 and atoms[j].atomic_number == 1)
    d_oe = next(req for i, j, _, req in bonds if i == 0 and atoms[j].atomic_number == 0)
    return d_oe / (2.0 * np.sqrt(d_oh**2 - (d_hh / 2.0) ** 2))


def _place_virtual_sites(molecules, water_template):
    """Put the fourth site where the parameters want it.

    The TIP4PEWBOX of AmberTools stores it 0.150 A from the oxygen, the TIP4P value; frcmod.tip4pew
    has 0.125 A. Some engines keep the site as read for the first energy. Boxes that already agree
    (OPC) are returned untouched.
    """
    if molecules.shape[1] != 4:
        return molecules
    oxygen = molecules[:, 0]
    sites = oxygen + _site_weight(water_template) * (molecules[:, 1] + molecules[:, 2] - 2.0 * oxygen)
    if np.linalg.norm(sites - molecules[:, 3], axis=1).max() < 0.005:
        return molecules
    return np.concatenate([molecules[:, :3], sites[:, None]], axis=1)


def _water_itp(water, water_template, sodium_template, chloride_template):
    """GROMACS atom types and molecule types built from the AmberTools template parameters."""
    _, atoms, bonds = water_template
    o_h = [req for i, j, _, req in bonds if i == 0 and atoms[j].atomic_number == 1]
    h_h = [req for i, j, _, req in bonds if atoms[i].atomic_number == 1 and atoms[j].atomic_number == 1]
    if len(o_h) != 2 or len(h_h) != 1 or len(atoms) not in (3, 4):
        raise ValueError("Water template is not a rigid three-site or four-site water")
    d_oh, d_hh = o_h[0] * 0.1, h_h[0] * 0.1
    names = [f"OW_{water}", f"HW_{water}", f"HW_{water}"] + ([f"EP_{water}"] if len(atoms) == 4 else [])
    ions = [("NA", f"Na_{water}", sodium_template), ("CL", f"Cl_{water}", chloride_template)]
    types, seen = [], set()
    for type_name, atom in [*zip(names, atoms, strict=True), *[(t, tpl[1][0]) for _, t, tpl in ions]]:
        if type_name not in seen:
            seen.add(type_name)
            sigma, eps = _lj_gromacs(atom)
            types.append(
                f"{type_name:<10s} {atom.atomic_number:5d} {atom.mass:11.5f} {0.0:11.5f}  A "
                f"{sigma:21.15e} {eps:21.15e}"
            )
    lines = ["[ moleculetype ]", "SOL  2", "", "[ atoms ]"]
    for i, (type_name, atom) in enumerate(zip(names, atoms, strict=True), 1):
        gro_name = ("OW", "HW1", "HW2", "MW")[i - 1]
        lines.append(f"{i} {type_name} 1 SOL {gro_name} 1 {float(atom.charge):.15g} {float(atom.mass):.6f}")
    lines += [
        "", "#ifndef FLEXIBLE", "[ settles ]", f"1 1 {d_oh:.10f} {d_hh:.10f}", "#else", "[ bonds ]",
        f"1 2 1 {d_oh:.10f} 462750.4", f"1 3 1 {d_oh:.10f} 462750.4", f"2 3 1 {d_hh:.10f} 462750.4", "#endif",
    ]
    if len(atoms) == 4:
        weight = _site_weight(water_template)
        lines += ["", "[ virtual_sites3 ]", f"4 1 2 3 1 {weight:.10f} {weight:.10f}"]
    everyone = range(1, len(atoms) + 1)
    lines += ["", "[ exclusions ]"]
    lines += [" ".join(map(str, [i, *(j for j in everyone if j != i)])) for i in everyone]
    for mol, type_name, template in ions:
        atom = template[1][0]
        lines += [
            "", "[ moleculetype ]", f"{mol}  1", "", "[ atoms ]",
            f"1 {type_name} 1 {mol} {mol} 1 {float(atom.charge):.1f} {float(atom.mass):.6f}",
        ]
    return types, "\n".join(lines) + "\n"


# Atoms and parameters of each bonded term, for the comparison of molecules with the same names.
_TERMS = {
    "bonds": (2, ("k", "req")),
    "angles": (3, ("k", "theteq")),
    "dihedrals": (4, ("phi_k", "per", "phase", "scee", "scnb")),
    "impropers": (4, ("psi_k", "psi_eq")),
}


def _molecule_types(structure):
    """First atom of each molecule type, in the order ParmEd writes them; None if equal names hide other terms.

    ParmEd writes one ``[ moleculetype ]`` for molecules with the same names, charges and Lennard-Jones terms,
    without comparing their bonded terms.
    """
    groups = structure.split()
    firsts: dict[int, int] = {}
    for atom in structure.atoms:
        firsts.setdefault(atom.marked - 1, atom.idx)
    terms: dict[int, list] = {number: [] for number in firsts}
    for kind, (size, names) in _TERMS.items():
        for term in getattr(structure, kind):
            number = term.atom1.marked - 1
            ids = [getattr(term, f"atom{n}").idx - firsts[number] for n in range(1, size + 1)]
            improper = kind == "impropers" or getattr(term, "improper", False)
            if not improper:  # the order of an improper carries meaning
                ids = min(ids, ids[::-1])
            flags = (improper, getattr(term, "ignore_end", False))
            for value in term.type if isinstance(term.type, list) else [term.type]:
                terms[number].append((kind, *ids, *flags, *(round(float(getattr(value, n)), 6) for n in names)))
    for _, members in groups:
        if len({tuple(sorted(terms[number])) for number in members}) != 1:
            return None
    return [firsts[min(members)] for _, members in groups]


def _write_gromacs(solute, paths, water, templates, counts, xyz, dims):
    """Solute topology through ParmEd; ions and water appended from the template parameters."""
    import parmed as pmd

    from .topology import _upgrade_gromacs_precision

    water_template, sodium_template, chloride_template = templates
    n_water, n_sodium, n_chloride = counts
    converted = pmd.gromacs.GromacsTopologyFile.from_structure(solute)
    starts = _molecule_types(converted)
    converted.write(str(paths["top"]), combine=None if starts else "all")
    _upgrade_gromacs_precision(paths["top"], paths["top"], solute, converted, molecule_starts=starts or (0,))
    types, molecules = _water_itp(water, water_template, sodium_template, chloride_template)
    text = paths["top"].read_text()
    head, _, tail = text.partition("[ moleculetype ]")
    head = head.rstrip() + "\n" + "\n".join(types) + "\n\n"
    body, marker, system = ("[ moleculetype ]" + tail).partition("[ system ]")
    if not marker or system.count("[ molecules ]") != 1:
        raise ValueError("Unexpected GROMACS topology layout from ParmEd")
    system = system.rstrip() + "\n"
    for name, number in (("NA", n_sodium), ("CL", n_chloride), ("SOL", n_water)):
        if number:
            system += f"{name:<18s} {number}\n"
    paths["top"].write_text(head + body + molecules + "\n" + marker + system)

    labels = [(a.residue.idx + 1, a.residue.name, a.name) for a in solute.atoms]
    resid = len(solute.residues)
    for template, number, resname in (
        (sodium_template, n_sodium, "NA"), (chloride_template, n_chloride, "CL"), (water_template, n_water, "SOL")
    ):
        names = ("OW", "HW1", "HW2", "MW") if resname == "SOL" else (resname,)
        for _ in range(number):
            resid += 1
            labels += [(resid, resname, names[i]) for i in range(len(template[1]))]
    gro = ["Solvated graphene oxide (unequilibrated)", str(len(labels))]
    for serial, ((residue, resname, name), position) in enumerate(zip(labels, xyz, strict=True), 1):
        x, y, z = position / 10.0
        gro.append(f"{residue % 100000:5d}{resname[:5]:<5s}{name[:5]:>5s}{serial % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}")
    gro.append("".join(f"{v / 10.0:10.5f}" for v in dims))
    paths["gro"].write_text("\n".join(gro) + "\n")


def _box_warnings(dims, extent, fixed, limits, explicit_box):
    """Warnings on the box; ``fixed`` lists the axes along which the solute is covalently periodic."""
    warnings = []
    periodic, ribbon = len(fixed) > 0, len(fixed) == 1
    rc = RECOMMENDED_CUTOFF_ANGSTROM
    if limits["max_cutoff_gromacs_openmm_A"] < rc:
        smallest = limits["smallest_edge_after_equilibration_A"]
        repeat = min((float(dims[k]) for k in fixed), default=np.inf)
        if repeat <= smallest + 0.05:
            cause, remedy = f"small cell: the in-plane repeat is {smallest} A", "build a larger periodic model"
        else:
            axis = "z edge" if periodic else "smallest edge"
            cause = f"thin box: the {axis} is expected to shrink to about {smallest} A"
            remedy = "use a larger --buffer or --box"
        warnings.append(
            f"{cause}, so GROMACS/OpenMM need a cutoff of at most {limits['max_cutoff_gromacs_openmm_A']} A "
            f"(recommended {rc:g} A) and pmemd.cuda a cut of at most {limits['max_cut_pmemd_cuda_A']} A; {remedy}"
        )
    elif limits["max_cut_pmemd_cuda_A"] < 9.0:
        warnings.append(
            f"pmemd.cuda will need cut <= {limits['max_cut_pmemd_cuda_A']} A with this box (smallest edge after "
            f"equilibration about {limits['smallest_edge_after_equilibration_A']} A)"
        )
    if ribbon:
        if explicit_box:
            warnings.append(
                "a ribbon can roll about its long axis and meet its periodic image in this box; without --box "
                "both free edges are the ribbon cross-section + 2 x buffer"
            )
        warnings.append(
            "covalently periodic ribbon: sander, pmemd and pmemd.cuda do not apply the minimum image to bonded "
            "terms across the cell; run these files with GROMACS or OpenMM, or use --pmemd-periodic"
        )
    elif periodic:
        warnings.append(
            f"sheet and its periodic image are separated by {dims[2] - extent[2]:.1f} A of water "
            "(a hydrated stacked geometry); increase the z edge for an isolated interface"
        )
        warnings.append(
            "covalently periodic sheet: sander, pmemd and pmemd.cuda do not apply the minimum image to bonded "
            "terms across the cell; run these files with GROMACS or OpenMM, or use --pmemd-periodic"
        )
    elif explicit_box and np.min(dims) < flake_diameter_from_extent(extent) + 2.0 * rc:
        warnings.append(
            "a finite sheet can rotate and meet its periodic image in this box; without --box the builder "
            "uses a cube of edge diameter + 2 x buffer, or restrain the sheet orientation"
        )
    return warnings


def flake_diameter_from_extent(extent) -> float:
    return float(np.linalg.norm(np.asarray(extent, float)))


def _load_amber_pair(topology, coordinates, *, cell_from_restart=False):
    """Check that the prmtop and initial restart describe the same simulation cell.

    After dynamics the restart holds the current cell and the prmtop the initial one:
    ``cell_from_restart`` takes the cell of the restart, which must then have one.
    """
    import parmed as pmd

    # Loading both together lets the restart silently replace BOX_DIMENSIONS.
    dry = pmd.load_file(str(topology))
    restart = pmd.load_file(str(coordinates))
    if not hasattr(restart, "coordinates") or np.asarray(restart.coordinates).size != 3 * len(dry.atoms):
        raise ValueError(f"Expected one frame of {len(dry.atoms)} atoms (Amber restart) in {coordinates}")
    if cell_from_restart:
        if dry.box is not None and restart.box is None:
            raise ValueError("The topology has a periodic cell and the coordinates have none; use the restart")
        dry.box = restart.box
    if ((dry.box is None) != (restart.box is None)
            or (dry.box is not None and not np.allclose(dry.box, restart.box, atol=1e-5, rtol=0))):
        raise ValueError("Amber topology and coordinates specify different cells")
    xyz = np.asarray(restart.coordinates, dtype=float).reshape(-1, 3)
    if len(xyz) != len(dry.atoms) or not np.isfinite(xyz).all():
        raise ValueError("Expected one finite coordinate triplet per atom")
    return dry, xyz


def _keep_radius_label(dry, wet) -> None:
    """Carry the name of the GB radii over: ParmEd keeps the radii and drops the label.

    ``snapshot`` and ``complex`` need it to dock on a frame of the solvated run and start again.
    """
    label = dry.parm_data.get("RADIUS_SET")
    if label:
        wet.parm_data["RADIUS_SET"] = list(label)
    before = [(atom.solvent_radius, atom.screen) for atom in dry.atoms]
    after = [(atom.solvent_radius, atom.screen) for atom in wet.atoms[: len(dry.atoms)]]
    if not np.allclose(before, after, atol=1e-6, rtol=0):
        raise ValueError("Solvation changed the GB radii of the solute")


def solvate_amber(
    topology,
    coordinates,
    output_dir,
    *,
    water="opc",
    buffer=None,
    box=None,
    ion_molar=DEFAULT_ION_MOLAR,
    periodic_cell=None,
    pmemd_cut=None,
    seed=0,
    tleap="tleap",
    template_dir=None,
    cell_from_restart=False,
    solute_xyz=None,
):
    """Write a solvated Amber topology (and the GROMACS equivalent) next to the dry system."""
    import parmed as pmd

    from .complexes import require_standard_exclusions
    from .topology import _verify_standard_lorentz_berthelot_lj

    validate_solvation_request(water, buffer, box, ion_molar)
    output_dir = Path(output_dir).resolve()
    if output_dir.exists():
        raise FileExistsError(f"Choose a fresh solvation output directory: {output_dir}")

    dry, stored_xyz = _load_amber_pair(topology, coordinates, cell_from_restart=cell_from_restart)
    # Coordinates with other periodic images of the same atoms, or those of the file.
    solute_xyz = stored_xyz if solute_xyz is None else np.asarray(solute_xyz, dtype=float)
    _verify_standard_lorentz_berthelot_lj(dry, target="solvated")
    require_standard_exclusions(dry)
    solute = dry.copy(pmd.Structure)
    # A finite flake is recentered in a new solvent box. A periodic sheet
    # already has covalent bonds to its images, so its xy repeat is fixed.
    fixed = np.zeros(3, dtype=bool)
    if periodic_cell is not None:
        xy = np.asarray(periodic_cell, dtype=float)
        # NaN marks the free in-plane axis of a ribbon, whose dry edge is only vacuum.
        fixed[:2] = ~np.isnan(xy) if xy.shape == (2,) else False
        if (solute.box is None or not fixed.any() or not np.all(np.isfinite(xy[fixed[:2]]))
                or np.any(xy[fixed[:2]] <= 0)
                or not np.allclose(np.asarray(solute.box[:3])[fixed], xy[fixed[:2]], atol=1e-5, rtol=0)):
            raise ValueError("periodic_cell must match the dry topology and coordinates in x and y")
    ribbon = int(fixed.sum()) == 1
    pairs = sorted(tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in solute.bonds)
    endpoints = np.asarray(pairs, dtype=int).reshape(-1, 2)
    vectors = solute_xyz[endpoints[:, 1]] - solute_xyz[endpoints[:, 0]]
    if solute.box is not None:
        if not np.allclose(solute.box[3:], 90.0, atol=1e-5, rtol=0):
            raise ValueError("Solvation requires orthogonal dry cells")
        lengths = np.asarray(solute.box[:3])
        images = np.rint(vectors / lengths)
        if periodic_cell is None and np.any(images):
            raise ValueError("Dry bonds cross the cell. Pass periodic_cell for xy sheets or unwrap a finite solute")
        if np.any(images[:, ~fixed]):
            raise ValueError("Dry bonds cross the cell along an axis that periodic_cell marks as free")
        vectors -= images * lengths
    dims, shift, notes = plan_box(
        solute_xyz, periodic_cell=periodic_cell, buffer=buffer, box=box, pmemd_cut=pmemd_cut
    )
    solute_xyz = solute_xyz + shift

    with tempfile.TemporaryDirectory() as scratch:
        if template_dir is None:
            template_dir = scratch
            make_water_templates(template_dir, water, tleap)
        template_dir = Path(template_dir)
        water_box = pmd.load_file(str(template_dir / "box.prmtop"), xyz=str(template_dir / "box.inpcrd"))
        ions = pmd.load_file(str(template_dir / "ions.prmtop"), xyz=str(template_dir / "ions.inpcrd"))
        water_dims = np.array(water_box.box[:3], dtype=float)
        sites = len(water_box.residues[0].atoms)
        molecules = np.array(water_box.coordinates, dtype=float).reshape(-1, sites, 3)
        if water_box.residues[0].atoms[0].atomic_number != 8:
            raise ValueError("Water template must list oxygen first")
        water_template = _template_molecule(water_box.residues[0])
        molecules = _place_virtual_sites(molecules, water_template)
        by_charge = {round(r.atoms[0].charge): r for r in ions.residues}
        sodium_template, chloride_template = _template_molecule(by_charge[1]), _template_molecule(by_charge[-1])

    is_h = np.array([a.atomic_number == 1 for a in solute.atoms])
    molecules = remove_overlaps(tile_water(molecules, water_dims, dims), solute_xyz, is_h, dims)
    net_charge = float(sum(a.charge for a in solute.atoms))
    n_sodium, n_chloride = ion_counts(len(molecules), net_charge, ion_molar)
    chosen = choose_ion_sites(molecules[:, 0, :], solute_xyz, dims, n_sodium + n_chloride, seed)
    ion_xyz = molecules[chosen, 0, :].reshape(-1, 3)
    molecules = np.delete(molecules, chosen, axis=0)

    n_solute = len(solute.atoms)
    reference = [(a.type, a.charge, a.rmin, a.epsilon) for a in solute.atoms]
    solute.coordinates = solute_xyz
    solute.box = [*dims.tolist(), 90.0, 90.0, 90.0]
    combined = solute.copy(pmd.Structure)
    bond_types: dict = {}
    for template, number in (
        (sodium_template, n_sodium), (chloride_template, n_chloride), (water_template, len(molecules))
    ):
        _append_molecules(combined, template, number, bond_types)
    xyz = np.vstack([solute_xyz, ion_xyz, molecules.reshape(-1, 3)])
    combined.coordinates = xyz
    combined.box = [*dims.tolist(), 90.0, 90.0, 90.0]
    names = [a.name for a in combined.atoms]
    amber = pmd.amber.AmberParm.from_structure(_detach_extra_point_children(combined))
    if [a.name for a in amber.atoms] != names:
        raise ValueError("ParmEd reordered atoms while assembling the solvated topology")
    _keep_radius_label(dry, amber)

    output_dir.mkdir(parents=True)
    try:
        paths = {k: output_dir / f"go_solv.{k}" for k in ("prmtop", "inpcrd", "pdb", "top", "gro")}
        amber.save(str(paths["prmtop"]))
        amber.coordinates = xyz
        amber.box = combined.box
        amber.save(str(paths["inpcrd"]), format="rst7")
        reloaded = pmd.load_file(str(paths["prmtop"]), xyz=str(paths["inpcrd"]))
        pmd.formats.PDBFile.write(_detach_extra_point_children(reloaded), str(paths["pdb"]))
        kept = [(a.type, a.charge, a.rmin, a.epsilon) for a in reloaded.atoms[:n_solute]]
        if any(k[0] != r[0] or not np.allclose(k[1:], r[1:], atol=1e-6, rtol=0) for k, r in zip(kept, reference, strict=True)):
            raise ValueError("Solvation changed solute atom types, charges or Lennard-Jones parameters")
        if (reloaded.ptr("IFBOX") != 1 or reloaded.box is None
                or not np.allclose(reloaded.box[:3], dims, atol=1e-5, rtol=0)):
            raise ValueError("Solvated topology lost the requested periodic box")
        wet_pairs = sorted(tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in reloaded.bonds
                           if min(b.atom1.idx, b.atom2.idx) < n_solute)
        if wet_pairs != pairs:
            raise ValueError("Solvation changed the solute bond graph")
        wet_xyz = reloaded.coordinates
        wet_vectors = wet_xyz[endpoints[:, 1]] - wet_xyz[endpoints[:, 0]]
        wet_vectors -= np.rint(wet_vectors / dims) * dims
        if not np.allclose(wet_vectors, vectors, atol=1e-5, rtol=0):
            raise ValueError("Solvation changed a minimum-image solute bond vector")
        for kind in ("angles", "dihedrals", "cmaps"):
            if len(getattr(reloaded, kind)) != len(getattr(solute, kind)):
                raise ValueError(f"Solvation changed the number of solute {kind}")
        total = float(sum(a.charge for a in reloaded.atoms))
        if len(reloaded.atoms) != len(xyz) or abs(total) > 0.01:
            raise ValueError(f"Solvated topology is inconsistent: {len(reloaded.atoms)} atoms, {total:.4f} e")
        if solute.cmaps:
            # GROMACS looks CMAP tables up by atom type; ff19SB gives one type a table per residue.
            del paths["top"], paths["gro"]
            notes.append("no GROMACS files: the solute has CMAP terms (ff19SB), which a GROMACS topology cannot "
                         "hold residue by residue; use the Amber files")
        else:
            _write_gromacs(
                solute, paths, water, (water_template, sodium_template, chloride_template),
                (len(molecules), n_sodium, n_chloride), xyz, dims,
            )
    except Exception:
        shutil.rmtree(output_dir, ignore_errors=True)
        raise

    extent = np.ptp(solute_xyz, axis=0)
    limits = engine_limits(dims, extent, periodic_cell is not None)
    volume_l = float(np.prod(dims)) * 1e-27
    result = {
        "water_model": water,
        "ion_parameters": WATER_MODELS[water][2],
        "box_angstrom": [round(float(v), 4) for v in dims],
        "periodic_sheet": periodic_cell is not None,
        "periodic_axes": [axis for axis, repeat in zip("xyz", fixed, strict=True) if repeat],
        "box_rule": (
            "explicit --box"
            if box is not None
            else "ribbon: repeat along its axis, both free edges = cross-section diameter + 2 x buffer"
            if ribbon
            else "periodic: cell in-plane, z = sheet thickness + 2 x buffer"
            if periodic_cell is not None
            else "finite: cube of edge = solute diameter + 2 x buffer (orientation-independent buffer)"
        ),
        "buffer_angstrom": None if box is not None else float(buffer or DEFAULT_BUFFER_ANGSTROM),
        "notes": notes,
        "engine_limits": limits,
        "padding_per_axis_angstrom": [
            None if fixed[axis] else round(float(dims[axis] - extent[axis]) / 2.0, 2)
            for axis in range(3)
        ],
        "n_water": len(molecules),
        "n_na": n_sodium,
        "n_cl": n_chloride,
        "requested_salt_molar": float(ion_molar),
        "salt_pairs_per_box_volume_molar": round(min(n_sodium, n_chloride) / 6.02214076e23 / volume_l, 4),
        "solute_net_charge": round(net_charge, 6),
        "n_atoms": len(reloaded.atoms),
        "ion_seed": seed,
        "state": "unequilibrated: minimize, then equilibrate density before production",
        "warnings": _box_warnings(dims, extent, np.flatnonzero(fixed), limits, box is not None),
        "files": {key: str(path) for key, path in paths.items()},
    }
    (output_dir / "solvation.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def covalent_repeats(coordinates, bonds, box):
    """Axes along which a molecule is bonded to its own image, its atoms (empty for finite solutes), and the cells
    to add to every atom to make the molecules whole along the other axes.

    A bond that crosses the cell is not enough: a finite molecule can be stored in two halves. The graph is
    walked bond by bond, and an axis repeats when a closed path returns to the same atom in another image.
    """
    xyz, box = np.asarray(coordinates, dtype=float), np.asarray(box, dtype=float)
    neighbours: list[list[int]] = [[] for _ in xyz]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)
    image = np.full(xyz.shape, np.nan)
    axes: set[int] = set()
    repeating: set[int] = set()
    for root in range(len(xyz)):
        if not np.isnan(image[root, 0]):
            continue
        image[root] = 0.0
        stack, members, winding = [root], [root], set()
        while stack:
            atom = stack.pop()
            for other in neighbours[atom]:
                expected = image[atom] - np.rint((xyz[other] - xyz[atom]) / box)
                if np.isnan(image[other, 0]):
                    image[other] = expected
                    stack.append(other)
                    members.append(other)
                else:
                    winding.update(np.flatnonzero(expected != image[other]).tolist())
        if winding:
            axes |= winding
            repeating.update(members)
            image[np.ix_(members, sorted(winding))] = 0.0
    return sorted(axes), sorted(repeating), image


def solvate_existing(topology, coordinates, output_dir, *, water="opc", buffer=None, box=None,
                     ion_molar=DEFAULT_ION_MOLAR, pmemd_periodic=None, seed=0, tleap="tleap", template_dir=None):
    """Put an existing dry Amber system in water: a sheet, a ribbon, a flake or an assembled complex.

    The cell comes from the coordinates, so a sheet relaxed with a moving cell keeps its current one. Whether the
    solute is finite, a ribbon or a sheet is read from its bonds.
    """
    dry, xyz = _load_amber_pair(topology, coordinates, cell_from_restart=True)
    if any(atom.atomic_number <= 0 for atom in dry.atoms) or any(
        residue.name.upper() in ("WAT", "HOH", "SOL", "TIP3", "TIP4", "TIP5") for residue in dry.residues
    ):
        raise ValueError("The system already contains water; extract the dry solute first (go.py snapshot)")
    axes, members, moved = [], [], []
    if dry.box is not None:
        if not np.allclose(dry.box[3:], 90.0, atol=1e-5, rtol=0):
            raise ValueError("Solvation requires orthogonal dry cells")
        bonds = [(b.atom1.idx, b.atom2.idx) for b in dry.bonds]
        lengths = np.asarray(dry.box[:3], dtype=float)
        axes, members, images = covalent_repeats(xyz, bonds, lengths)
        from .snapshot import gather_molecules

        xyz, moved = gather_molecules(xyz + images * lengths, bonds, np.diag(lengths), periodic_axes=axes)
    if 2 in axes:
        raise ValueError("The solute repeats along z; only sheets and ribbons lying in xy can be solvated")
    if pmemd_periodic and not axes:
        raise ValueError("--pmemd-periodic applies to periodic sheets and ribbons; a finite solute runs in pmemd as written")
    if pmemd_periodic and members != list(range(len(members))):
        raise ValueError("--pmemd-periodic needs the periodic sheet as the first molecule of the topology")
    cell = None
    if axes:
        cell = np.array([dry.box[axis] if axis in axes else np.nan for axis in (0, 1)])
    result = solvate_amber(
        topology, coordinates, output_dir, water=water, buffer=buffer, box=box, ion_molar=ion_molar,
        periodic_cell=cell, pmemd_cut=PMEMD_CUT_ANGSTROM if pmemd_periodic else None, seed=seed, tleap=tleap,
        template_dir=template_dir, cell_from_restart=True, solute_xyz=xyz,
    )
    if moved:
        result["notes"].append(f"{len(moved)} molecule(s) moved by whole cells to the image next to the largest one")
        (Path(result["files"]["prmtop"]).parent / "solvation.json").write_text(json.dumps(result, indent=2) + "\n")
    result["n_solute_atoms"] = len(dry.atoms)
    result["n_periodic_atoms"] = len(members)
    return result


def add_gromacs_water(top, water) -> dict:
    """Define a water model and its ions in a dry GROMACS topology of the builder; no molecule is added.

    ``gmx solvate -p`` and ``gmx genion -p`` then append SOL, NA and CL to ``[ molecules ]``.
    """
    from .water_definitions import WATER_DEFINITIONS

    if water not in WATER_DEFINITIONS:
        raise ValueError(f"Unsupported water model {water!r}; expected one of {tuple(WATER_DEFINITIONS)}")
    types, molecules = WATER_DEFINITIONS[water]
    top = Path(top)
    text = top.read_text()
    include, system = f'#include "{top.with_suffix(".itp").name}"\n', "[ system ]"
    if text.count(include) != 1 or text.count(system) != 1 or "[ moleculetype ]" in text:
        raise ValueError(f"Unexpected layout of the GROMACS topology {top}")
    text = text.replace(include, f"; {water} water and its ions, from AmberTools\n{types}\n{include}")
    top.write_text(text.replace(system, f"{molecules}\n{system}"))
    return {
        "water_model": water,
        "ion_parameters": WATER_MODELS[water][2],
        "gromacs_steps": [
            f"gmx solvate -cp {top.stem}.gro -cs {'spc216.gro' if water == 'tip3p' else 'tip4p.gro'} "
            f"-p {top.name} -o solv.gro",
            f"gmx grompp -f ions.mdp -c solv.gro -p {top.name} -o ions.tpr",
            f"gmx genion -s ions.tpr -p {top.name} -o ionized.gro -pname NA -nname CL -neutral -conc 0.15",
        ],
    }


def restore_solute(topology, solvated_topology, solvated_coordinates, output_dir) -> dict:
    """Put the parameters of ``topology`` back into a system that LEaP built around the same solute.

    LEaP rebuilds the sheet from atom types and loses the averaged impropers and the bond-by-bond lengths.
    Water, ions, box and every coordinate come from the LEaP system. The solute atoms must be the first
    ones there; their order inside each residue may differ.
    """
    import parmed as pmd

    from .complexes import require_standard_exclusions
    from .topology import _verify_standard_lorentz_berthelot_lj

    output_dir = Path(output_dir).resolve()
    if output_dir.exists():
        raise FileExistsError(f"Choose a fresh solvation output directory: {output_dir}")
    dry = pmd.load_file(str(topology))
    wet, xyz = _load_amber_pair(solvated_topology, solvated_coordinates)
    if wet.box is None:
        raise ValueError("The LEaP system has no periodic box: solvate it with solvateBox or solvateOct")
    for part in (dry, wet):
        _verify_standard_lorentz_berthelot_lj(part, target="solvated")
    require_standard_exclusions(dry)
    n = len(dry.atoms)
    key = [(atom.residue.idx, atom.residue.name, atom.name, atom.atomic_number) for atom in dry.atoms]
    where = {(a.residue.idx, a.residue.name, a.name, a.atomic_number): a.idx for a in wet.atoms[:n]}
    if len(set(key)) != n or set(key) != set(where):
        raise ValueError("The first atoms of the LEaP system are not the atoms of this topology "
                         "(residue number, residue name, atom name)")
    order = [where[item] for item in key]
    if any((bond.atom1.idx < n) != (bond.atom2.idx < n) for bond in wet.bonds):
        raise ValueError("The LEaP system has bonds between the solute and other molecules")
    position = {old: new for new, old in enumerate(order)}
    bonds = sorted(tuple(sorted((b.atom1.idx, b.atom2.idx))) for b in dry.bonds)
    leap_bonds = sorted(
        tuple(sorted((position[b.atom1.idx], position[b.atom2.idx]))) for b in wet.bonds if b.atom1.idx < n
    )
    if bonds != leap_bonds:
        raise ValueError("The LEaP system bonds the solute atoms differently")
    solute = dry.copy(pmd.Structure)
    rest = _detach_extra_point_children(wet)[list(range(n, len(wet.atoms)))]
    combined = _detach_extra_point_children(solute + _detach_extra_point_children(rest))
    positions = np.vstack([xyz[order], xyz[n:]])
    combined.coordinates, combined.box = positions, list(wet.box)
    amber = pmd.amber.AmberParm.from_structure(_detach_extra_point_children(combined))
    names = [atom.name for atom in dry.atoms] + [atom.name for atom in wet.atoms[n:]]
    if [atom.name for atom in amber.atoms] != names:
        raise ValueError("ParmEd reordered atoms while restoring the solute")
    _keep_radius_label(dry, amber)
    output_dir.mkdir(parents=True)
    try:
        paths = {kind: output_dir / f"go_solv.{kind}" for kind in ("prmtop", "inpcrd")}
        amber.save(str(paths["prmtop"]))
        amber.coordinates, amber.box = positions, combined.box
        amber.save(str(paths["inpcrd"]), format="rst7")
        check = pmd.load_file(str(paths["prmtop"]), xyz=str(paths["inpcrd"]))
        for start, stop, source in ((0, n, dry.atoms), (n, len(names), wet.atoms[n:])):
            found = [(a.charge, a.rmin, a.epsilon) for a in check.atoms[start:stop]]
            if not np.allclose(found, [(a.charge, a.rmin, a.epsilon) for a in source], atol=1e-6, rtol=0):
                raise ValueError("Restoring the solute changed charges or Lennard-Jones parameters")
        for kind in ("bonds", "angles", "dihedrals", "cmaps"):
            kept = sum(1 for term in getattr(wet, kind) if term.atom1.idx >= n)
            if len(getattr(check, kind)) != len(getattr(dry, kind)) + kept:
                raise ValueError(f"Restoring the solute changed the number of {kind}")
        if not np.allclose(check.box, wet.box, atol=1e-4, rtol=0) or check.ptr("IFBOX") != wet.ptr("IFBOX"):
            raise ValueError("Restoring the solute changed the box")
    except Exception:
        shutil.rmtree(output_dir, ignore_errors=True)
        raise
    charge = float(sum(atom.charge for atom in check.atoms))
    result = {
        "source": "LEaP system with the solute parameters restored",
        "solute_topology": str(Path(topology).resolve()),
        "leap_topology": str(Path(solvated_topology).resolve()),
        "n_solute_atoms": n,
        "n_atoms": len(names),
        "box_angstrom_degrees": [round(float(v), 4) for v in check.box],
        "net_charge": round(charge, 4),
        "warnings": [f"the system is not neutral ({charge:+.2f} e)"] if abs(charge) > 0.05 else [],
        "state": "unequilibrated: minimize, then equilibrate density before production",
        "files": {kind: str(path) for kind, path in paths.items()},
    }
    (output_dir / "solvation.json").write_text(json.dumps(result, indent=2) + "\n")
    return result
