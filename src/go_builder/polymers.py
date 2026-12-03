"""Representative polymer grafts: crosslinked amino-beta-cyclodextrin and branched PEI.

Epichlorohydrin-crosslinked amino-beta-cyclodextrin polymer

Composition follows Trifoglio et al., J. Mater. Chem. A 2026, 14, 4468
(doi 10.1039/D5TA08410E) and its supplement: mono-6-amino-beta-cyclodextrin
units crosslinked with epichlorohydrin, about 70 % cyclodextrin by weight,
average 25 kDa (about 15 units, the default). One amine per ring follows the cited
synthesis (Hada et al., Carbohydr. Polym. 2022, 293, 119736: mono-azido rings
polymerised with epichlorohydrin, then reduced). Neither reports the connectivity.
Assumed here: a random tree of glyceryl-ether bridges (one or two units long)
between randomly chosen hydroxyls, and the remaining epichlorohydrin as dangling
-CH2-CH(OH)-CH2OH arms. One amine reacts with the sheet; the others are
ammonium (the state at pH 7). The 3D shape is one seeded MMFF relaxation (water-
like dielectric, 78.5, with a wall on the sheet side of the donor nitrogen) of an
assembled starting guess, not an equilibrated conformation.

Branched polyethylenimine
The reported GO-PEI synthesis uses branched PEI of Mw 25 kDa and Mn 10 kDa (Mantovani
et al., Chem. Commun. 2021, 57, 3765, doi 10.1039/D1CC00704A). Here: a random tree of
-CH2CH2- links between nitrogens with primary = tertiary + 2 amines and the rest
secondary, which approaches the nominal 25:50:25 ratio only at larger sizes. The
branching pattern is assumed.
One primary amine reacts with the sheet and stays neutral; the others follow an
experimental titration curve of branched PEI (protonation.py). Which ones take the
protons is a rule of the builder: primary first, then secondary, tertiary last,
fewer charged neighbours first within a class. It is motivated by ethylene-spaced
polyamines in water (tris(2-aminoethyl)amine: log K 10.08, 9.55, 8.41 on the
primary and 2.16 on the central tertiary N; Nurchi et al., J. Inorg. Biochem.
2019, 194, 26, doi 10.1016/j.jinorgbio.2019.02.006) and agrees with the states
assumed in a simulation of hyperbranched PEI based on titration data (Kim et al.,
Macromolecules 2018, 51, 2187, doi 10.1021/acs.macromol.7b02573).
The shape is built like the cyclodextrin polymer.
"""

from __future__ import annotations

import heapq
import math
import random
import tempfile
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

CD_WEIGHT_FRACTION = 0.70
DEFAULT_UNITS = 15
MAX_UNITS = 20
PEI_DEFAULT_UNITS = 232  # nitrogens, about 10 kDa (the reported Mn)
PEI_MAX_UNITS = 600  # 580 is about 25 kDa (the reported Mw)
_PEI_REPEAT_MASS = 43.07  # C2H5N
# Tetrahedral environment of the donor nitrogen at the origin; its transfer H is on +z.
_DONOR_CARBON = (1.386, 0.0, -0.490)
_DONOR_HYDROGEN = (-0.481, 0.833, -0.340)
_GLYCERYL_MASS = 74.08  # C3H6O2 added per dangling or chain-extending unit
_BRIDGE_MASS = 56.06  # C3H4O added by a one-unit bridge between two hydroxyls
_UNIT_MASS = 1134.0  # mono-6-amino-beta-cyclodextrin
_RELAX_CUTOFF = 12.0  # A, nonbonded cutoff for the assembly relaxation
_RELAX_ROUNDS = 3  # the pair list is rebuilt between rounds
_RELAX_STEPS = 700
_WALL_OFFSET = 0.3  # A, allowed height next to the donor N (see _above_ceiling)
_WALL_DROP = 2.8  # A, further fall of the ceiling between the two lateral distances below
_WALL_RAMP = (1.5, 6.0)  # A
_WALL_TOLERANCE = 0.8  # A, largest rise accepted after relaxation
_WALL_FORCE = 5.0  # kcal/mol/A^2
_ATTEMPTS = 8  # new random assemblies tried before giving up
_BOND_LIMITS = {("C", "C"): (1.30, 1.65), ("C", "O"): (1.32, 1.56), ("C", "N"): (1.30, 1.60)}  # A


def _unit_templates(smiles: str, seed: int):
    """(donor unit, ammonium unit) as RDKit molecules with explicit H and coordinates."""
    from .fragments import _relax

    units = []
    for charge in (0, 1):
        mol = Chem.MolFromSmiles(smiles)
        nitrogen = next(a for a in mol.GetAtoms() if a.GetSymbol() == "N")
        if charge:
            nitrogen.SetFormalCharge(1)
        mol = Chem.AddHs(mol)
        parameters = AllChem.ETKDGv3()
        parameters.randomSeed = seed % 2147483647
        if AllChem.EmbedMolecule(mol, parameters) != 0:
            raise ValueError("RDKit could not embed the cyclodextrin unit")
        _relax(mol, 0, 78.5)
        units.append(mol)
    return units


def _relax_assembly(mol, nitrogen, hydrogen):
    """MMFF energy with a limited-memory optimiser and a nonbonded cutoff.

    RDKit's own minimiser keeps a dense 3N x 3N matrix, which is too slow for the
    thousands of atoms of a polymer. The donor nitrogen and the three atoms bonded
    to it stay where they are, so the direction of the N-H that will point at the
    sheet is exact; a one-sided harmonic wall (_ceiling) along it keeps the polymer
    clear of the sheet.
    """
    from scipy.optimize import minimize

    properties = AllChem.MMFFGetMoleculeProperties(mol)
    properties.SetMMFFDielectricConstant(78.5)
    conformer = mol.GetConformer()
    x = np.array(conformer.GetPositions()).ravel()
    normal = conformer.GetPositions()[hydrogen] - conformer.GetPositions()[nitrogen]
    normal /= np.linalg.norm(normal)
    walled = _walled_atoms(mol, nitrogen)
    fixed = [nitrogen, *(n.GetIdx() for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors())]
    for _ in range(_RELAX_ROUNDS):
        for index, position in enumerate(x.reshape(-1, 3)):
            conformer.SetAtomPosition(index, [float(v) for v in position])
        field = AllChem.MMFFGetMoleculeForceField(
            mol, properties, nonBondedThresh=_RELAX_CUTOFF, confId=conformer.GetId()
        )
        field.Initialize()

        def energy(values, field=field):
            flat = values.tolist()
            xyz = values.reshape(-1, 3)
            excess, outward = _above_ceiling(xyz, nitrogen, normal)
            excess = excess * walled
            push = 2.0 * _WALL_FORCE * excess[:, None] * outward
            # Energy first: RDKit's gradient reuses the distances cached by that call.
            total = field.CalcEnergy(flat) + _WALL_FORCE * float(excess @ excess)
            gradient = np.array(field.CalcGrad(flat)).reshape(-1, 3) + push
            gradient[fixed] = 0.0
            return total, gradient.ravel()

        x = minimize(
            energy, x, jac=True, method="L-BFGS-B", options={"maxiter": _RELAX_STEPS}
        ).x
    for index, position in enumerate(x.reshape(-1, 3)):
        conformer.SetAtomPosition(index, [float(v) for v in position])


def _threaded(mol):
    """Bonds passing through the inside of a small ring they do not belong to."""
    xyz = mol.GetConformer().GetPositions()
    rings = [list(r) for r in mol.GetRingInfo().AtomRings() if len(r) <= 8]
    if not rings:
        return 0
    bonds = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()])
    starts, ends = xyz[bonds[:, 0]], xyz[bonds[:, 1]]
    found = 0
    for ring in rings:
        points = xyz[ring]  # in ring order
        centre = points.mean(axis=0)
        u, v, normal = np.linalg.svd(points - centre)[2]
        first, second = (starts - centre) @ normal, (ends - centre) @ normal
        cross = (first * second < 0) & ~np.isin(bonds, ring).any(axis=1)
        if not cross.any():
            continue
        share = first[cross] / (first[cross] - second[cross])
        hit = starts[cross] + share[:, None] * (ends[cross] - starts[cross]) - centre
        x, y = hit @ u, hit @ v
        corner_x, corner_y = (points - centre) @ u, (points - centre) @ v
        next_x, next_y = np.roll(corner_x, -1), np.roll(corner_y, -1)
        spans = (corner_y[None] > y[:, None]) != (next_y[None] > y[:, None])
        with np.errstate(divide="ignore", invalid="ignore"):
            edge = corner_x + (y[:, None] - corner_y) * (next_x - corner_x) / (next_y - corner_y)
        inside = (np.where(spans, x[:, None] < edge, False).sum(axis=1) % 2) == 1
        found += int(inside.sum())
    return found


def _walled_atoms(mol, nitrogen):
    """All atoms except the donor nitrogen and the atoms bonded to it."""
    walled = np.ones(mol.GetNumAtoms(), dtype=bool)
    walled[nitrogen] = False
    for neighbor in mol.GetAtomWithIdx(nitrogen).GetNeighbors():
        walled[neighbor.GetIdx()] = False
    return walled


def _ceiling(relative, normal):
    """Height above the ceiling, lateral offset and ceiling slope for positions relative to N.

    Heights are measured along `normal`, towards the sheet (the carbon bonded to the
    nitrogen sits at about +1.47 A). The ceiling starts at _WALL_OFFSET next to the
    nitrogen and drops by _WALL_DROP a few A away, so that the rest of the polymer
    stays clear of the carbons and oxygen groups of the sheet.
    """
    normal = np.asarray(normal, dtype=float)
    height = relative @ normal
    sideways = relative - np.outer(height, normal)
    distance = np.linalg.norm(sideways, axis=1)
    near, far = _WALL_RAMP
    ceiling = _WALL_OFFSET - _WALL_DROP * np.clip((distance - near) / (far - near), 0.0, 1.0)
    slope = np.where((distance > near) & (distance < far), _WALL_DROP / (far - near), 0.0)
    return height - ceiling, sideways / np.maximum(distance, 1e-8)[:, None], slope


def _rise(relative, normal):
    return _ceiling(np.atleast_2d(relative), normal)[0]


def _above_ceiling(xyz, nitrogen, normal):
    """How far each atom rises above its allowed height, and the gradient of that excess."""
    excess, unit, slope = _ceiling(xyz - xyz[nitrogen], normal)
    return np.maximum(excess, 0.0), np.asarray(normal, dtype=float) + slope[:, None] * unit


def _protrusion(mol, nitrogen, hydrogen):
    """Largest rise above the ceiling of any walled atom, along the final donor N-H."""
    xyz = mol.GetConformer().GetPositions()
    normal = xyz[hydrogen] - xyz[nitrogen]
    excess, _ = _above_ceiling(xyz, nitrogen, normal / np.linalg.norm(normal))
    return float((excess * _walled_atoms(mol, nitrogen)).max())


def _hydroxyls(mol):
    return [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetSymbol() == "O"
        and sum(n.GetSymbol() == "H" for n in a.GetNeighbors()) == 1
        and a.GetDegree() == 2
    ]


def _align(source, target):
    source = source / np.linalg.norm(source)
    target = target / np.linalg.norm(target)
    axis = np.cross(source, target)
    cosine = float(source @ target)
    if np.linalg.norm(axis) < 1e-8:
        if cosine > 0:
            return np.eye(3)
        axis = np.cross(source, [1.0, 0.0, 0.0] if abs(source[0]) < 0.9 else [0.0, 1.0, 0.0])
        return _spin(axis / np.linalg.norm(axis), math.pi)
    return _spin(axis / np.linalg.norm(axis), math.atan2(np.linalg.norm(axis), cosine))


def _spin(axis, angle):
    skew = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + math.sin(angle) * skew + (1 - math.cos(angle)) * (skew @ skew)


def _perpendicular(direction, rng):
    probe = np.array([rng.gauss(0, 1) for _ in range(3)])
    probe -= (probe @ direction) * direction
    return probe / np.linalg.norm(probe)


class _Assembly:
    def __init__(self):
        self.mol = Chem.RWMol()
        self.position: list[np.ndarray] = []
        self.new: list[int] = []
        self.stripped: list[int] = []

    def add_unit(self, template, coordinates):
        offset = self.mol.GetNumAtoms()
        self.mol.InsertMol(template)
        self.position += list(coordinates)
        return offset

    def add(self, symbol, position, bonded):
        index = self.mol.AddAtom(Chem.Atom(symbol))
        self.position.append(np.asarray(position, dtype=float))
        self.mol.AddBond(bonded, index, Chem.BondType.SINGLE)
        self.new.append(index)
        return index

    def heavy(self):
        return np.array(
            [p for i, p in enumerate(self.position) if self.mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
        )

    def glyceryl(self, start, end, rng):
        """-CH2-CH(OH)-CH2- from `start` towards the point `end`; returns the last CH2."""
        origin = self.position[start]
        step = (end - origin) / 4.0
        direction = step / np.linalg.norm(step)
        side = _perpendicular(direction, rng)
        first = self.add("C", origin + step + 0.5 * side, start)
        middle = self.add("C", origin + 2 * step - 0.5 * side, first)
        self.add("O", self.position[middle] - 1.35 * side + 0.2 * np.cross(direction, side), middle)
        return self.add("C", origin + 3 * step + 0.5 * side, middle)


def poly_cyclodextrin(units: int = DEFAULT_UNITS, seed: int = 0) -> dict:
    """Graft fragment for a crosslinked amino-beta-cyclodextrin polymer of `units` rings."""
    from scipy.spatial import cKDTree

    from .reagents import _cyclodextrin_smiles

    if isinstance(units, bool) or not isinstance(units, int) or not 2 <= units <= MAX_UNITS:
        raise ValueError(f"POLY-BCD needs between 2 and {MAX_UNITS} cyclodextrin units")
    smiles = _cyclodextrin_smiles(0)
    epichlorohydrin_mass = units * _UNIT_MASS * (1 - CD_WEIGHT_FRACTION) / CD_WEIGHT_FRACTION
    for attempt in range(_ATTEMPTS):
        rng = random.Random(seed + 7919 * attempt)
        donor_unit, ammonium_unit = _unit_templates(smiles, seed + attempt)
        assembly = _Assembly()
        base = donor_unit.GetConformer().GetPositions()
        nitrogen = next(a.GetIdx() for a in donor_unit.GetAtoms() if a.GetSymbol() == "N")
        protons = [
            n.GetIdx() for n in donor_unit.GetAtomWithIdx(nitrogen).GetNeighbors()
            if n.GetSymbol() == "H"
        ]  # fmt: skip
        # The sheet will lie beyond one donor hydrogen: grow everything else behind it.
        proton = min(protons, key=lambda h: ((base - base[nitrogen]) @ (base[h] - base[nitrogen])).max())
        normal = base[proton] - base[nitrogen]
        normal /= np.linalg.norm(normal)
        origin = base[nitrogen]

        def behind(points):
            """Whether new atoms start below the ceiling that the relaxation enforces."""
            return bool((_rise(points - origin, normal) <= 0.0).all())

        assembly.add_unit(donor_unit, base)
        placed = [(0, donor_unit)]
        free = {(0, o) for o in _hydroxyls(donor_unit)}
        bridges, spent, children = [], 0.0, {0: 0}
        template = ammonium_unit.GetConformer().GetPositions()
        template_oh = _hydroxyls(ammonium_unit)
        failed = False
        while len(placed) < units and not failed:
            for _ in range(600):
                parent_offset, oxygen = rng.choice(
                    sorted(site for site in free if children[site[0]] < 3)
                )
                start = assembly.position[parent_offset + oxygen]
                mol = dict(placed)[parent_offset]
                size = mol.GetNumAtoms()
                centre = np.mean(assembly.position[parent_offset : parent_offset + size], axis=0)
                outward = start - centre
                outward /= np.linalg.norm(outward)
                direction = outward + 0.6 * np.array([rng.gauss(0, 1) for _ in range(3)])
                direction /= np.linalg.norm(direction)
                length = rng.choice((1, 1, 2))
                end = start + direction * (4.6 if length == 1 else 7.5)
                child_oh = rng.choice(template_oh)
                inward = template.mean(axis=0) - template[child_oh]
                turn = _spin(direction, rng.uniform(0, 2 * math.pi)) @ _align(inward, direction)
                moved = (template - template[child_oh]) @ turn.T + end
                heavy = np.array(
                    [moved[a.GetIdx()] for a in ammonium_unit.GetAtoms() if a.GetAtomicNum() > 1]
                )
                if not behind(moved) or cKDTree(assembly.heavy()).query(heavy)[0].min() < 3.0:
                    continue
                offset = assembly.add_unit(ammonium_unit, moved)
                # Bridge chain between the two hydroxyl oxygens.
                current = parent_offset + oxygen
                for segment in range(length):
                    goal = start + (end - start) * (segment + 1) / length
                    last = assembly.glyceryl(current, goal, rng)
                    if segment < length - 1:
                        current = assembly.add("O", (assembly.position[last] + goal) / 2, last)
                assembly.mol.AddBond(last, offset + child_oh, Chem.BondType.SINGLE)
                assembly.stripped += [parent_offset + oxygen, offset + child_oh]
                free.remove((parent_offset, oxygen))
                free |= {(offset, o) for o in template_oh if o != child_oh}
                children[parent_offset] += 1
                children[offset] = 1
                placed.append((offset, ammonium_unit))
                bridges.append(length)
                spent += _BRIDGE_MASS + _GLYCERYL_MASS * (length - 1)
                break
            else:
                failed = True
        if failed:
            continue
        pendants = max(0, round((epichlorohydrin_mass - spent) / _GLYCERYL_MASS))
        added = 0
        sites = sorted(free)
        rng.shuffle(sites)
        for offset, oxygen in sites:
            if added == pendants:
                break
            start = assembly.position[offset + oxygen]
            mol = dict(placed)[offset]
            centre = np.mean(assembly.position[offset : offset + mol.GetNumAtoms()], axis=0)
            outward = (start - centre) / np.linalg.norm(start - centre)
            for _ in range(12):
                direction = outward + 0.7 * np.array([rng.gauss(0, 1) for _ in range(3)])
                direction /= np.linalg.norm(direction)
                points = np.array([start + direction * d for d in (1.3, 2.6, 3.9, 5.0)])
                if behind(points) and cKDTree(assembly.heavy()).query(points[1:])[0].min() > 2.2:
                    break
            else:
                continue
            last = assembly.glyceryl(offset + oxygen, start + direction * 4.6, rng)
            assembly.add("O", assembly.position[last] + 1.4 * _perpendicular(direction, rng), last)
            assembly.stripped.append(offset + oxygen)
            added += 1
        if added < pendants:
            continue
        mol = _finish(assembly)
        conformer = mol.GetConformer()
        # Relax the whole assembly (nothing is held fixed), then check that one side of the
        # donor nitrogen stayed clear for the sheet; otherwise try another assembly.
        guess = conformer.GetPositions()
        anchor = max(
            (n.GetIdx() for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors() if n.GetSymbol() == "H"),
            key=lambda h: float((guess[h] - guess[nitrogen]) @ normal),
        )
        _relax_assembly(mol, nitrogen, anchor)
        proton = anchor
        if _strained(mol) or _threaded(mol) or (_protrusion(mol, nitrogen, proton) > _WALL_TOLERANCE and attempt < _ATTEMPTS - 1):
            continue
        break
    else:
        raise ValueError(f"Could not assemble a {units}-unit cyclodextrin polymer; try another seed")
    fragment = _as_fragment(mol, nitrogen, proton, seed)
    weight = units * _UNIT_MASS
    total = weight + spent + _GLYCERYL_MASS * added
    metadata = fragment["metadata"]
    metadata["label"] = f"POLY-BCD{units}"
    pendant = sorted(a["id"] for a in fragment["atoms"] if a["element"] == "N" and a["formal_charge"] == 1)
    random.Random(seed).shuffle(pendant)
    metadata["polymer"] = {
        "protonation_order": pendant,
        "name": f"POLY-BCD{units}",
        "kind": "cyclodextrin",
        "units": units,
        "bridge_lengths": bridges,
        "dangling_arms": added,
        "cyclodextrin_weight_fraction": round(weight / total, 3),
        "approximate_molar_mass_g_mol": round(total),
        "connectivity": "assumed random tree; not reported by the source",
        "source_doi": "10.1039/D5TA08410E",
        "attempt": attempt,
        "seed": seed,
    }
    metadata["source"]["path"] = "generated"
    return fragment


def _strained(mol):
    """Bonds left at an implausible length, e.g. by a chain threaded through a ring."""
    xyz = mol.GetConformer().GetPositions()
    bad = 0
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        pair = tuple(sorted((bond.GetBeginAtom().GetSymbol(), bond.GetEndAtom().GetSymbol())))
        low, high = _BOND_LIMITS.get(pair, (0.85, 1.2))  # others: bonds to hydrogen
        bad += not low <= float(np.linalg.norm(xyz[i] - xyz[j])) <= high
    return bad


def _as_fragment(mol, nitrogen, proton, seed):
    """Graft fragment of an assembled molecule that already carries its coordinates."""
    from .fragments import prepare_fragment

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "polymer.sdf"
        writer = Chem.SDWriter(str(path))
        writer.SetForceV3000(True)
        writer.write(mol)
        writer.close()
        return prepare_fragment(
            path, attachment_atom=nitrogen + 1, transfer_hydrogen=proton + 1, seed=seed,
            optimize=False, allow_undefined_stereo=True,
        )["fragment"]  # fmt: skip


def _random_tree(units, rng):
    """Neighbour lists of a random tree with primary = tertiary + 2 nitrogens."""
    tertiary = max(0, round(units / 4) - 1)
    degrees = [1] * (tertiary + 2) + [2] * (units - 2 * tertiary - 2) + [3] * tertiary
    rng.shuffle(degrees)
    sequence = [node for node, degree in enumerate(degrees) for _ in range(degree - 1)]
    rng.shuffle(sequence)
    open_degree = list(degrees)
    leaves = [node for node, degree in enumerate(degrees) if degree == 1]
    heapq.heapify(leaves)
    neighbors = [[] for _ in range(units)]

    def link(a, b):
        neighbors[a].append(b)
        neighbors[b].append(a)

    for node in sequence:
        link(heapq.heappop(leaves), node)
        open_degree[node] -= 1
        if open_degree[node] == 1:
            heapq.heappush(leaves, node)
    link(heapq.heappop(leaves), heapq.heappop(leaves))
    return neighbors


def _protonation_order(neighbors, donor, rng):
    """Pendant nitrogens in the order they take a proton: primary, secondary, tertiary.

    Within one class, nitrogens with fewer charged neighbours go first (see the
    sources in the module docstring).
    """
    tie = [rng.random() for _ in neighbors]
    left = [node for node in range(len(neighbors)) if node != donor]
    charged, order = set(), []
    while left:
        node = min(
            left,
            key=lambda n: (len(neighbors[n]), sum(m in charged for m in neighbors[n]), tie[n]),
        )
        left.remove(node)
        charged.add(node)
        order.append(node)
    return order


def _grow_tree(neighbors, donor, rng):
    """Atoms and starting coordinates of the tree, grown away from the sheet side (+z)."""
    symbols, position, bonds = ["N"], [np.zeros(3)], []
    atom = {donor: 0}
    queue = [(donor, None, np.array(_DONOR_CARBON) / np.linalg.norm(_DONOR_CARBON))]
    while queue:
        node, parent, heading = queue.pop(0)
        start = position[atom[node]]
        for child in neighbors[node]:
            if child == parent:
                continue
            existing = np.array(position)
            near = {atom[node]} | {b for a, b in bonds if a == atom[node]}
            near |= {a for a, b in bonds if b == atom[node]}
            others = existing[[i for i in range(len(existing)) if i not in near]]
            for trial in range(90):
                if node == donor and trial == 0:
                    direction = heading.copy()
                else:
                    direction = 0.6 * heading + np.array([rng.gauss(0, 0.8) for _ in range(3)])
                    direction[2] -= 0.35
                    direction /= np.linalg.norm(direction)
                side = _perpendicular(direction, rng)
                points = np.array(
                    [start + direction * along + side * across
                     for along, across in ((1.22, 0.42), (2.45, -0.42), (3.68, 0.42))]
                )  # fmt: skip
                if node == donor:
                    points[0] = _DONOR_CARBON
                if (_rise(points, (0.0, 0.0, 1.0)) > 0.0).any():
                    continue
                needed = 2.4 if trial < 45 else 1.8
                if not len(others) or np.linalg.norm(others[None] - points[:, None], axis=2).min() > needed:
                    break
            else:
                # Crowded: keep the last direction, folded behind the sheet side.
                points[:, 2] -= np.maximum(_rise(points, (0.0, 0.0, 1.0)), 0.0)
            previous = atom[node]
            for symbol, point in zip(("C", "C", "N"), points, strict=True):
                symbols.append(symbol)
                position.append(point)
                bonds.append((previous, len(symbols) - 1))
                previous = len(symbols) - 1
            atom[child] = previous
            queue.append((child, node, direction))
    return symbols, position, bonds, atom


def branched_pei(units: int = PEI_DEFAULT_UNITS, seed: int = 0) -> dict:
    """Graft fragment for a branched polyethylenimine with `units` nitrogens, at pH 7."""
    from .protonation import pei_protonated_fraction

    if isinstance(units, bool) or not isinstance(units, int) or not 4 <= units <= PEI_MAX_UNITS:
        raise ValueError(f"PEI needs between 4 and {PEI_MAX_UNITS} nitrogens")
    for attempt in range(_ATTEMPTS):
        rng = random.Random(seed + 7919 * attempt)
        neighbors = _random_tree(units, rng)
        donor = rng.choice([node for node, found in enumerate(neighbors) if len(found) == 1])
        order = _protonation_order(neighbors, donor, rng)
        symbols, position, bonds, atom = _grow_tree(neighbors, donor, rng)
        charged = {atom[n] for n in order[: int(pei_protonated_fraction(7.0) * len(order) + 0.5)]}
        editable = Chem.RWMol()
        for index, symbol in enumerate(symbols):
            new = Chem.Atom(symbol)
            if index in charged:
                new.SetFormalCharge(1)
            editable.AddAtom(new)
        for a, b in bonds:
            editable.AddBond(a, b, Chem.BondType.SINGLE)
        mol = editable.GetMol()
        conformer = Chem.Conformer(len(symbols))
        for index, point in enumerate(position):
            conformer.SetAtomPosition(index, [float(v) for v in point])
        mol.AddConformer(conformer, assignId=True)
        Chem.SanitizeMol(mol)
        mol = Chem.AddHs(mol, addCoords=True)
        anchor, other = [n.GetIdx() for n in mol.GetAtomWithIdx(0).GetNeighbors() if n.GetSymbol() == "H"]
        mol.GetConformer().SetAtomPosition(anchor, [0.0, 0.0, 1.02])
        mol.GetConformer().SetAtomPosition(other, list(_DONOR_HYDROGEN))
        _relax_assembly(mol, 0, anchor)
        proton = anchor
        if _strained(mol) or _threaded(mol) or (_protrusion(mol, 0, proton) > _WALL_TOLERANCE and attempt < _ATTEMPTS - 1):
            continue
        break
    else:
        raise ValueError(f"Could not assemble a PEI with {units} nitrogens; try another seed")
    fragment = _as_fragment(mol, 0, proton, seed)
    degrees = [len(found) for found in neighbors]
    metadata = fragment["metadata"]
    metadata["label"] = f"PEI{units}"
    metadata["polymer"] = {
        "name": f"PEI{units}",
        "kind": "branched_pei",
        "units": units,
        "amines": {"primary": degrees.count(1), "secondary": degrees.count(2),
                   "tertiary": degrees.count(3)},
        "approximate_molar_mass_g_mol": round(units * _PEI_REPEAT_MASS),
        "protonation_order": [atom[node] + 1 for node in order],
        "connectivity": "assumed random tree; branching pattern not reported",
        "source_doi": "10.1039/D1CC00704A",
        "attempt": attempt,
        "seed": seed,
    }
    metadata["source"]["path"] = "generated"
    return fragment


def _finish(assembly: _Assembly):
    """Drop the hydrogens of bridged oxygens, add hydrogens to new atoms, sanitize."""
    mol = assembly.mol
    drop = []
    for oxygen in assembly.stripped:
        drop.append(
            next(n.GetIdx() for n in mol.GetAtomWithIdx(oxygen).GetNeighbors() if n.GetSymbol() == "H")
        )
    conformer = Chem.Conformer(mol.GetNumAtoms())
    for index, position in enumerate(assembly.position):
        conformer.SetAtomPosition(index, [float(v) for v in position])
    mol.RemoveAllConformers()
    mol.AddConformer(conformer, assignId=True)
    # Removing from the back keeps lower indices (including the donor N) unchanged.
    for index in sorted(drop, reverse=True):
        mol.RemoveAtom(index)
    removed = sorted(drop)
    new = [i - sum(d < i for d in removed) for i in assembly.new]
    final = mol.GetMol()
    Chem.SanitizeMol(final)
    final = Chem.AddHs(final, addCoords=True, onlyOnAtoms=new)
    Chem.AssignStereochemistryFrom3D(final, replaceExistingTags=False)
    return final
