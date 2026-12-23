"""Explicit, atom-conserving anti epoxide opening for starting geometries.

Grafting: a neutral amine/alcohol/thiol donor supplies its own explicit
transfer hydrogen. Hydrolysis: one water gives a trans-1,2-diol made of two
ordinary builder hydroxyl groups. Both change the graph and place an anti
initial geometry; neither is a reaction-path, transition-state, kinetic, or
force-field calculation.
"""

from __future__ import annotations

import copy
import itertools
import math
import random

import numpy as np

from .build import (
    _add_atom,
    _collision_free,
    _integer,
    _minimum_image,
    _score_candidate_atoms,
    _set_site,
    _SpatialGrid,
)
from .errors import PlacementError
from .graft_residues import assign_graft_residues
from .model import adjacency, canonical_bond, electronic_summary, validate_model

REACTIONS = ("graft", "hydrolysis")
# Whole-placement restarts used at build time when one greedy pass falls short.
GRAFT_CYCLES = 4
HYDROLYSIS_CYCLES = 16
DEFAULT_COOPERATIVITY_RADIUS = 5.0
# Build-time search per epoxide: shuffled sample of regiochemistry, rotation about
# the new bond, rigid shape, donor tilt and which donor H is transferred.
BUILD_TRIALS = 720
BUILD_ANGLES = 24
BUILD_TILTS = (0.0, 0.3, -0.3)
# One trial of a fragment of thousands of atoms takes about a second, so its search is
# bounded: if it does not fit, say so within minutes instead of trying for hours.
LARGE_FRAGMENT_ATOMS = 1000
LARGE_TRIALS_PER_SITE = 40
LARGE_FAILED_TRIALS = 240  # failed trials in a row before giving up
# Both limits grow with the number of rigid shapes, so that each gets several tries.


def _validated_fragment(fragment):
    if (
        not isinstance(fragment, dict)
        or not {"atoms", "bonds", "attachment_atom", "transfer_hydrogen"} <= fragment.keys()
    ):
        raise ValueError(
            "Provide explicit fragment atoms/bonds, attachment_atom and transfer_hydrogen"
        )
    donor = fragment["attachment_atom"]
    proton = fragment["transfer_hydrogen"]
    graph = {
        "schema_version": 1,
        "name": "nucleophile",
        "atoms": copy.deepcopy(fragment["atoms"]),
        "bonds": copy.deepcopy(fragment["bonds"]),
        "cell": [[100, 0, 0], [0, 100, 0], [0, 0, 100]],
        "pbc": [False] * 3,
        "metadata": copy.deepcopy(fragment.get("metadata", {})),
    }
    for atom in graph["atoms"]:
        if "formal_charge" not in atom:
            raise ValueError("Fragment atoms require explicit formal_charge")
    report = validate_model(graph)
    if report["connected_components"] != 1:
        raise ValueError("Nucleophile fragment must be connected")
    atoms = {a["id"]: a for a in graph["atoms"]}
    ns = adjacency(graph)
    if donor not in atoms or proton not in atoms or donor == proton:
        raise ValueError("Attachment and transfer-H IDs must exist and be distinct")
    if (
        atoms[proton]["element"] != "H"
        or atoms[proton]["formal_charge"] != 0
        or len(ns[proton]) != 1
        or ns[proton][0][0] != donor
    ):
        raise ValueError("Transfer hydrogen must be neutral H bonded to attachment atom")
    element = atoms[donor]["element"]
    required = {"N": 3, "O": 2, "S": 2}.get(element)
    if (
        required is None
        or atoms[donor]["formal_charge"] != 0
        or len(ns[donor]) != required
        or any(n[2] != 1 for n in ns[donor])
    ):
        raise ValueError(
            "Supported donors are explicit neutral amines, alcohols or thiols with a transferable attached H"
        )
    # Reject incomplete fragments instead of silently inventing missing H or
    # protonation/charge states. Charged remote groups are allowed if explicit.
    for identifier, atom in atoms.items():
        order = sum(n[2] for n in ns[identifier])
        charge = atom["formal_charge"]
        element = atom["element"]
        allowed = {
            "H": {0: {1}},
            "C": {0: {4, 4.5}},
            "N": {0: {3}, 1: {4}},
            "O": {0: {2}, -1: {1}},
            # 4 and 6 cover remote sulfoxides, sulfones and sulfonates.
            "S": {0: {2, 4, 6}, -1: {1}},
            "F": {0: {1}},
            "Cl": {0: {1}},
            "Br": {0: {1}},
            "I": {0: {1}},
        }
        if order not in allowed.get(element, {}).get(charge, set()):
            raise ValueError(
                f"Unsupported/incomplete fragment valence or charge at atom {identifier}"
            )
    return graph, donor, proton


def _rotation(source, target):
    source = np.array(source, dtype=float)
    target = np.array(target, dtype=float)
    source /= np.linalg.norm(source)
    target /= np.linalg.norm(target)
    cross = np.cross(source, target)
    cosine = float(np.dot(source, target))
    if cosine > 1 - 1e-10:
        return np.eye(3)
    if cosine < -1 + 1e-10:
        axis = np.cross(source, [1, 0, 0])
        if np.linalg.norm(axis) < 1e-8:
            axis = np.cross(source, [0, 1, 0])
        axis /= np.linalg.norm(axis)
        return 2 * np.outer(axis, axis) - np.eye(3)
    matrix = np.array(
        [[0, -cross[2], cross[1]], [cross[2], 0, -cross[0]], [-cross[1], cross[0], 0]]
    )
    return np.eye(3) + matrix + matrix @ matrix / (1 + cosine)


def _passes_export_screen(model, moved_ids):
    """1-4+ contact screen of the integrity gate, restricted to the atoms just placed."""
    ns = adjacency(model)
    cell = np.zeros((3, 3)) if model["cell"] is None else np.array(model["cell"], dtype=float)
    pbc = model["pbc"]
    inv_cell = np.linalg.inv(cell) if any(pbc) else None
    ids = np.array([a["id"] for a in model["atoms"]])
    coords = np.array([a["position"] for a in model["atoms"]], dtype=float)
    elements = np.array([a["element"] for a in model["atoms"]])
    atoms = {a["id"]: a for a in model["atoms"]}
    for identifier in moved_ids:
        first = {j for j, _, _ in ns[identifier]}
        second = {k for j in first for k, _, _ in ns[j]}
        keep = ids != identifier
        if not _score_candidate_atoms(
            [(np.array(atoms[identifier]["position"]), atoms[identifier]["element"], first, second)],
            coords[keep],
            ids[keep],
            elements[keep],
            pbc=pbc,
            cell=cell,
            inv_cell=inv_cell,
        )[0]:
            return False
    return True


def _open_one(
    model, group, fragment, donor, proton, attacked, angle, product_geometry=False, resid=None,
    tilt=0.0,
):
    atoms = {a["id"]: a for a in model["atoms"]}
    oxygen = group["oxygen_id"]
    carbons = group["site_ids"]
    retained = next(i for i in carbons if i != attacked)
    ns = adjacency(model)
    if {n[0] for n in ns[oxygen]} != set(carbons) or atoms[oxygen]["element"] != "O":
        raise ValueError("Epoxide metadata does not match intact explicit C-O-C graph")
    if any(len(ns[c]) != 4 for c in carbons):
        raise ValueError("Epoxide carbon must have four explicit neighbors before opening")
    cell = np.zeros((3, 3)) if model["cell"] is None else np.array(model["cell"])
    oxygen_image = next(image for j, image, _ in ns[retained] if j == oxygen)
    retained_position = np.array(atoms[retained]["position"])
    original_vector = np.array(atoms[oxygen]["position"]) + oxygen_image @ cell - retained_position
    attack_oxygen_image = next(image for j, image, _ in ns[attacked] if j == oxygen)
    original_attacked_co = (
        np.array(atoms[oxygen]["position"])
        + attack_oxygen_image @ cell
        - np.array(atoms[attacked]["position"])
    )
    incoming_axis = original_attacked_co / np.linalg.norm(original_attacked_co)
    carbon_vectors = [
        np.array(atoms[j]["position"]) + image @ cell - retained_position
        for j, image, _ in ns[retained]
        if atoms[j]["element"] == "C"
    ]
    if len(carbon_vectors) != 3:
        raise ValueError("Epoxide opening needs three sheet-carbon neighbors per basal carbon")
    normal = np.cross(carbon_vectors[1] - carbon_vectors[0], carbon_vectors[2] - carbon_vectors[0])
    norm = np.linalg.norm(normal)
    if norm < 1e-8:
        raise ValueError("Epoxide local sheet normal is undefined")
    normal /= norm
    projection = float(np.dot(original_vector, normal))
    if abs(projection) < 0.1:
        raise ValueError("Epoxide face is undefined")
    if projection < 0:
        normal *= -1
    if product_geometry:
        # Tetrahedral product guess, as for builder hydroxyls: both carbons
        # pucker to their own substituent and bond along the sheet normal.
        normal, _ = _local_plane(retained, ns, atoms, cell)
        if np.dot(original_vector, normal) < 0:
            normal = -normal
        for carbon, side in ((retained, 1), (attacked, -1)):
            _, points = _local_plane(carbon, ns, atoms, cell)
            height = float(np.median(points @ normal))
            atoms[carbon]["position"] = (
                np.array(atoms[carbon]["position"]) + normal * (height + 0.25 * side)
            ).tolist()
        retained_position = np.array(atoms[retained]["position"])
        incoming_axis = normal.copy()
    face = (1 if normal[2] > 0 else -1) if abs(normal[2]) > 1e-8 else group.get("face", 1)
    # Keep original oxygen on its original face and retain the existing
    # periodic bond image to the carbon that keeps the C-O bond.
    atoms[oxygen]["position"] = (retained_position + normal * 1.43 - oxygen_image @ cell).tolist()
    model["bonds"] = [b for b in model["bonds"] if {b["a"], b["b"]} != {attacked, oxygen}]
    attachment_length = {"N": 1.47, "O": 1.43, "S": 1.81}[
        next(a["element"] for a in fragment["atoms"] if a["id"] == donor)
    ]
    attachment_position = np.array(atoms[attacked]["position"]) - incoming_axis * attachment_length
    fragment_atoms = {a["id"]: a for a in fragment["atoms"]}
    origin = np.array(fragment_atoms[donor]["position"])
    hvector = np.array(fragment_atoms[proton]["position"]) - origin
    # The consumed donor-H direction points toward the carbon. Rotation about
    # that axis searches fragment torsions while fixing the anti face.
    rotate = _rotation(hvector, incoming_axis)
    skew = np.array(
        [
            [0, -incoming_axis[2], incoming_axis[1]],
            [incoming_axis[2], 0, -incoming_axis[0]],
            [-incoming_axis[1], incoming_axis[0], 0],
        ]
    )
    torsion = np.eye(3) + math.sin(angle) * skew + (1 - math.cos(angle)) * (skew @ skew)
    if tilt:
        # Bend the donor substituents about an axis normal to the new bond; the
        # torsion scan then covers every azimuth of this bend.
        side = np.cross(incoming_axis, [1.0, 0.0, 0.0])
        if np.linalg.norm(side) < 1e-6:
            side = np.cross(incoming_axis, [0.0, 1.0, 0.0])
        rotate = _axis_rotation(side / np.linalg.norm(side), tilt) @ rotate
    mapping = {}
    used_names = set()
    if resid is None:
        resid = max(a.get("resid", 1) for a in model["atoms"]) + 1
    for atom in fragment["atoms"]:
        position = attachment_position + torsion @ rotate @ (np.array(atom["position"]) - origin)
        name = atom.get("name") or f"{atom['element']}{atom['id']}"
        if name in used_names:
            name = f"{atom['element']}{atom['id']}"
        if name in used_names:
            raise ValueError("Fragment atom names must be unique within its residue")
        used_names.add(name)
        identifier = _add_atom(
            model,
            atom["element"],
            position,
            name,
            "NUC",
            resid,
            role="nucleophile",
            junction=True,
            fragment_atom_id=atom["id"],
            epoxide_group_id=group["id"],
        )
        mapping[atom["id"]] = identifier
        model["atoms"][-1]["formal_charge"] = atom["formal_charge"]
        model["atoms"][-1]["metadata"]["fragment_atom_metadata"] = copy.deepcopy(
            atom.get("metadata", {})
        )
    for bond in fragment["bonds"]:
        if proton in (bond["a"], bond["b"]):
            continue
        new_bond = canonical_bond(mapping[bond["a"]], mapping[bond["b"]], bond["order"])
        new_bond["metadata"] = {"fragment_bond_metadata": copy.deepcopy(bond.get("metadata", {}))}
        model["bonds"].append(new_bond)
    attachment = mapping[donor]
    transferred = mapping[proton]
    model["bonds"].append(canonical_bond(attacked, attachment))
    # All atoms including transfer H are retained. The H changes its explicit
    # covalent partner and is positioned in the oxygen coordinate frame.
    new_atoms = {a["id"]: a for a in model["atoms"]}
    carbon_image = next(image for j, image, _ in ns[retained] if j == attacked)
    tangent = np.array(atoms[attacked]["position"]) + carbon_image @ cell - retained_position
    tangent -= normal * np.dot(tangent, normal)
    tangent /= np.linalg.norm(tangent)
    new_atoms[transferred]["position"] = (
        np.array(new_atoms[oxygen]["position"]) + 0.84 * tangent + 0.485 * normal
    ).tolist()
    new_atoms[transferred]["metadata"]["role"] = "transferred_hydrogen"
    model["bonds"].append(canonical_bond(oxygen, transferred))
    for identifier in carbons + [oxygen]:
        new_atoms[identifier]["atom_type"] = None
        new_atoms[identifier]["charge"] = None
        new_atoms[identifier]["metadata"].update(junction=True, group="opened_epoxide")
        new_atoms[identifier]["resname"] = "OPN"
    group.update(
        type="opened_epoxide",
        attachment_id=attachment,
        attacked_carbon_id=attacked,
        retained_carbon_id=retained,
        transferred_hydrogen_id=transferred,
        atom_ids=group["atom_ids"] + list(mapping.values()),
    )
    event = {
        "operation": "open_epoxide",
        "group_id": group["id"],
        "attacked_carbon_id": attacked,
        "retained_carbon_id": retained,
        "oxygen_id": oxygen,
        "attachment_id": attachment,
        "transferred_hydrogen_id": transferred,
        "oxygen_face": face,
        "attack_face": -face,
        "original_oxygen_side_normal": normal.tolist(),
        "fragment_atom_mapping": {str(k): v for k, v in mapping.items()},
        "geometry_status": "constructed_unrelaxed",
        "fragment_preparation": copy.deepcopy(fragment.get("metadata", {})),
    }
    model["metadata"]["events"].append(event)
    placed = set(mapping.values()) | {oxygen}
    if not _collision_free(model, placed):
        return False
    if not product_geometry:
        return True
    return _passes_export_screen(model, placed | {retained, attacked})


def sheet_size_nm(model) -> tuple[float, float]:
    """In-plane scaffold size: the periodic cell, or the carbon bounding box."""
    carbons = np.array(
        [a["position"][:2] for a in model["atoms"] if a["metadata"].get("role") == "sheet_carbon"]
        or [a["position"][:2] for a in model["atoms"]]
    )
    extent = np.ptp(carbons, axis=0) / 10.0
    for axis in (0, 1):
        if model["pbc"][axis]:
            extent[axis] = np.linalg.norm(model["cell"][axis]) / 10.0
    return float(extent[0]), float(extent[1])


def _enlarge_hint(model, requested: int, obtained: int) -> str:
    lx, ly = sheet_size_nm(model)
    if obtained <= 0:
        return (
            f"SHEET TOO SMALL OR UNSUITABLE: no site is usable on this {lx:.1f} x {ly:.1f} nm sheet; "
            "rebuild it larger or with more basal epoxides."
        )
    scale = math.sqrt(requested / obtained) * 1.1
    return (
        f"SHEET TOO SMALL: {requested} requested, {obtained} possible on {lx:.1f} x {ly:.1f} nm. "
        f"Rebuild it larger, about --size {lx * scale:.1f} {ly * scale:.1f} (nm, area-scaling estimate)."
    )


def _epoxide_center(model, group, atoms):
    positions = [np.array(atoms[i]["position"], dtype=float) for i in group["site_ids"]]
    delta = positions[-1] - positions[0]
    return positions[0] + _minimum_image(delta[None, :], model)[0] / 2.0


def _site_order(model, order, rng, cooperativity, radius):
    """Yield epoxide group IDs to try.

    With zero cooperativity this is the pre-shuffled random order. Otherwise the
    next site is drawn with weight exp(cooperativity * n), n being the number of
    already reacted carbons within `radius` of the epoxide: positive values grow
    patches from random nuclei, negative values spread the reactions out.
    """
    if not cooperativity:
        yield from order
        return
    remaining = list(order)
    while remaining:
        atoms = {a["id"]: a for a in model["current"]["atoms"]}
        sheet = model["current"]
        reacted = [
            atoms[e["attacked_carbon_id"]]["position"]
            for e in sheet["metadata"].get("events", [])
            if e.get("operation") in ("open_epoxide", "hydrolyse_epoxide")
        ]
        groups = {g["id"]: g for g in sheet["metadata"]["groups"]}
        weights = []
        for identifier in remaining:
            if reacted:
                center = _epoxide_center(sheet, groups[identifier], atoms)
                distance = np.linalg.norm(
                    _minimum_image(np.array(reacted) - center, sheet), axis=1
                )
                neighbors = int(np.sum(distance <= radius))
            else:
                neighbors = 0
            weights.append(math.exp(max(-50.0, min(50.0, cooperativity * neighbors))))
        index = rng.choices(range(len(remaining)), weights=weights)[0]
        yield remaining.pop(index)


def _cooperativity(recipe):
    value = recipe.get("cooperativity", 0.0)
    radius = recipe.get("cooperativity_radius", DEFAULT_COOPERATIVITY_RADIUS)
    for label, number in (("cooperativity", value), ("cooperativity_radius", radius)):
        if isinstance(number, bool) or not isinstance(number, (int, float)) or not math.isfinite(number):
            raise ValueError(f"{label} must be a finite number")
    if radius <= 0:
        raise ValueError("cooperativity_radius must be positive (angstrom)")
    if value and recipe.get("id") is not None:
        raise ValueError("cooperativity chooses sites and cannot be combined with explicit id")
    return float(value), float(radius)


def _select_epoxides(recipe, groups, rng, model):
    """Resolve count / fraction / id into (explicit, ordered group IDs, requested count)."""
    explicit = recipe.get("id") is not None
    if recipe.get("fraction") is not None and (explicit or recipe.get("count") is not None):
        raise ValueError("Use exactly one of fraction, count or id")
    if explicit:
        selected = recipe["id"]
        ids = {g["id"] for g in groups}
        if (
            not isinstance(selected, list)
            or any(type(i) is not int or i not in ids for i in selected)
            or len(set(selected)) != len(selected)
        ):
            raise ValueError("id must list distinct available epoxide group IDs")
        if "count" in recipe and _integer(recipe["count"], "count") != len(selected):
            raise ValueError("count must match the number of id entries")
        return True, list(selected), len(selected)
    if recipe.get("fraction") is not None:
        fraction = recipe["fraction"]
        if (
            isinstance(fraction, bool)
            or not isinstance(fraction, (int, float))
            or not 0 < fraction <= 1
        ):
            raise ValueError("fraction must be a number in (0, 1]")
        count = math.floor(fraction * len(groups) + 0.5)
        if count == 0:
            raise PlacementError(
                f"fraction {fraction} of {len(groups)} intact basal epoxide(s) rounds to zero",
                requested={"fraction": fraction},
                capacity={"available_epoxides": len(groups)},
                attempts=0,
                suggestions=[
                    "SHEET TOO SMALL for this fraction: rebuild it larger, or give a count or a larger fraction."
                ],
            )
    else:
        count = _integer(recipe.get("count", 1), "count")
    if count > len(groups):
        raise PlacementError(
            "Requested opening count exceeds available epoxides",
            requested={"grafts": count},
            capacity={"available_epoxides": len(groups)},
            attempts=0,
            suggestions=[
                _enlarge_hint(model, count, len(groups)),
                "Reduce count or build a larger sheet with more epoxide groups.",
                "Check that previously opened rings are not counted as available sites.",
            ],
        )
    # A count selects any feasible site. Keep searching other intact epoxides
    # when the first site's geometry clashes.
    selected = rng.sample([g["id"] for g in groups], len(groups)) if count else []
    return False, selected, count


def _local_plane(carbon, ns, atoms, cell):
    """Unit normal and points (relative to carbon) of the nearby unfunctionalized sheet.

    The normal of the three direct neighbours is tilted by the puckered epoxide
    partner, so fit the sp2 carbons within three bonds instead.
    """

    def in_sheet(j):
        role = atoms[j]["metadata"].get("role")
        if role is None:  # imported topologies carry no roles
            return atoms[j]["element"] == "C" and sum(atoms[k]["element"] == "C" for k, _, _ in ns[j]) >= 2
        return role == "sheet_carbon"

    offsets = {carbon: np.zeros(3)}
    frontier = [carbon]
    planar = []
    for _ in range(3):
        following = []
        for current in frontier:
            for j, image, _order in ns[current]:
                if j in offsets or not in_sheet(j):
                    continue
                offsets[j] = offsets[current] + (
                    np.array(atoms[j]["position"])
                    + image @ cell
                    - np.array(atoms[current]["position"])
                )
                following.append(j)
                if atoms[j]["metadata"].get("hybridization", "sp3" if len(ns[j]) == 4 else "sp2") != "sp3":
                    planar.append(offsets[j])
        frontier = following
    # Few sp2 carbons, or all of them on one line (lattice points off a line give at least about 0.5 A):
    # fit every nearby sheet carbon.
    for points in (planar, [v for j, v in offsets.items() if j != carbon]):
        if len(points) < 3:
            continue
        points = np.array(points)
        _, singular, axes = np.linalg.svd(points - points.mean(axis=0))
        if singular[1] > 0.3:
            return axes[2], points
    raise ValueError("Epoxide local sheet normal is undefined")


def _hydrolysis_geometry(model, group, attacked, ns, atoms, grid):
    """Return trans-diol coordinates for one regiochemistry, or None if it clashes."""
    oxygen = group["oxygen_id"]
    retained = next(i for i in group["site_ids"] if i != attacked)
    cell = np.zeros((3, 3)) if model["cell"] is None else np.array(model["cell"], dtype=float)
    pbc = model["pbc"]
    inv_cell = np.linalg.inv(cell) if any(pbc) else None
    position = {i: np.array(atoms[i]["position"], dtype=float) for i in (retained, attacked)}
    oxygen_image = next(image for j, image, _ in ns[retained] if j == oxygen)
    carbon_image = next(image for j, image, _ in ns[retained] if j == attacked)
    to_oxygen = (
        np.array(atoms[oxygen]["position"]) + oxygen_image @ cell - position[retained]
    )
    if sum(atoms[j]["element"] == "C" for j, _, _ in ns[retained]) != 3:
        raise ValueError("Epoxide opening needs three sheet-carbon neighbors per basal carbon")
    normal, _ = _local_plane(retained, ns, atoms, cell)
    projection = float(np.dot(to_oxygen, normal))
    if abs(projection) < 0.1:
        raise ValueError("Epoxide face is undefined")
    if projection < 0:
        normal = -normal
    face = (1 if normal[2] > 0 else -1) if abs(normal[2]) > 1e-8 else group.get("face", 1)
    sides = {retained: 1, attacked: -1}
    carbons = {}
    for c in (retained, attacked):
        _, points = _local_plane(c, ns, atoms, cell)
        height = float(np.median(points @ normal))
        carbons[c] = position[c] + normal * (height + 0.25 * sides[c])
    # Same puckered C-C window as builder-placed hydroxyls.
    for c, other, image in ((retained, attacked, carbon_image), (attacked, retained, -carbon_image)):
        for j, bond_image, _ in ns[c]:
            if atoms[j]["element"] != "C":
                continue
            end = carbons[other] if j == other else np.array(atoms[j]["position"])
            shift = image if j == other else bond_image
            if not 1.40 <= np.linalg.norm(end + shift @ cell - carbons[c]) <= 1.56:
                return None
    oxygens = {c: carbons[c] + normal * 1.43 * sides[c] for c in carbons}
    local_coords, local_ids, local_elements = grid.query_radius(position[retained], 8.0)
    keep = ~np.isin(local_ids, (retained, attacked, oxygen))
    coords = list(local_coords[keep])
    ids = list(local_ids[keep])
    elements = list(local_elements[keep])

    def score(candidates):
        return _score_candidate_atoms(
            candidates,
            np.asarray(coords),
            np.asarray(ids),
            np.asarray(elements),
            pbc=pbc,
            cell=cell,
            inv_cell=inv_cell,
        )

    for c in carbons:
        neighbors = {j for j, _, _ in ns[c]}
        second = {k for j in neighbors for k, _, _ in ns[j]} - {c}
        if not score(
            [(carbons[c], "C", neighbors, second), (oxygens[c], "O", {c}, neighbors)]
        )[0]:
            return None
    helper = np.array([1.0, 0.0, 0.0])
    if abs(normal[0]) > 0.9:
        helper = np.array([0.0, 1.0, 0.0])
    e1 = helper - normal * np.dot(helper, normal)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    theta = math.radians(108.5)
    # Temporary negative IDs make the first hydroxyl visible to the second.
    marker = {retained: (-1, -2, -3), attacked: (-4, -5, -6)}
    for c in carbons:
        coords += [carbons[c], oxygens[c]]
        ids += [marker[c][0], marker[c][1]]
        elements += ["C", "O"]
    hydrogens = {}
    for c in (retained, attacked):
        own_c, own_o, own_h = marker[c]
        best = None
        for azimuth in range(0, 360, 30):
            phi = math.radians(azimuth)
            h = oxygens[c] + 0.97 * (
                math.sin(theta) * (math.cos(phi) * e1 + math.sin(phi) * e2)
                - math.cos(theta) * sides[c] * normal
            )
            ok, min_14, min_non12 = score([(h, "H", {own_o}, {own_c})])
            if ok and (best is None or (min_14, min_non12) > best[0]):
                best = ((min_14, min_non12), h)
        if best is None:
            return None
        hydrogens[c] = best[1]
        coords.append(best[1])
        ids.append(own_h)
        elements.append("H")
    return {
        "retained": retained,
        "attacked": attacked,
        "carbons": carbons,
        "oxygens": oxygens,
        "hydrogens": hydrogens,
        "face": face,
        "normal": normal,
    }


def _hydrolyse(model: dict, recipe: dict, seed: int, report_seed: int, cycle: int) -> dict:
    """Anti hydrolysis of intact basal epoxides into two standard OH groups each."""
    if recipe.get("fragment") is not None:
        raise ValueError("Hydrolysis uses water and takes no fragment; use reaction='graft'")
    rng = random.Random(seed)
    out = copy.deepcopy(model)
    metadata = out["metadata"]
    groups = [g for g in metadata.get("groups", []) if g["type"] == "epoxide"]
    explicit, candidates, requested = _select_epoxides(recipe, groups, rng, model)
    cooperativity, radius = _cooperativity(recipe)
    metadata.setdefault("events", [])
    metadata.setdefault("next_atom_id", max(a["id"] for a in out["atoms"]) + 1)
    atoms = {a["id"]: a for a in out["atoms"]}
    ns = adjacency(out)
    cell = np.zeros((3, 3)) if out["cell"] is None else np.array(out["cell"], dtype=float)
    # When every candidate must open, none of its original bridging
    # oxygens survives in place. Insert each oxygen at its product position
    # before trying the next site. Keep all optional and unselected rings.
    required = set(candidates) if requested == len(candidates) else set()
    moving = {g["oxygen_id"] for g in groups if g["id"] in required}
    fixed = [a for a in out["atoms"] if a["id"] not in moving]
    grid = _SpatialGrid(
        [a["position"] for a in fixed],
        [a["id"] for a in fixed],
        [a["element"] for a in fixed],
        out["pbc"],
        cell,
        np.linalg.inv(cell) if any(out["pbc"]) else None,
    )
    next_group = max((g["id"] for g in metadata.get("groups", [])), default=0) + 1
    next_resid = max(a.get("resid", 1) for a in out["atoms"]) + 1
    removed_bonds = set()
    opened = []
    sheet = {"current": out}
    for group_id in _site_order(sheet, candidates, rng, cooperativity, radius):
        if len(opened) == requested:
            break
        group = next(g for g in metadata["groups"] if g["id"] == group_id)
        oxygen = group["oxygen_id"]
        if {n[0] for n in ns[oxygen]} != set(group["site_ids"]) or atoms[oxygen]["element"] != "O":
            raise ValueError("Epoxide metadata does not match intact explicit C-O-C graph")
        if any(len(ns[c]) != 4 for c in group["site_ids"]):
            raise ValueError("Epoxide carbon must have four explicit neighbors before opening")
        sites = list(group["site_ids"])
        rng.shuffle(sites)
        geometry = None
        for attacked in sites:
            geometry = _hydrolysis_geometry(out, group, attacked, ns, atoms, grid)
            if geometry is not None:
                break
        if geometry is None:
            if explicit:
                raise PlacementError(
                    f"No collision-free anti hydrolysis for epoxide group {group_id}",
                    requested={"grafts": requested},
                    achieved={"grafts": len(opened)},
                    capacity={"available_epoxides": len(groups)},
                    attempts=len(sites),
                    suggestions=["Choose different id sites or a lower oxidation level."],
                )
            continue
        retained, attacked = geometry["retained"], geometry["attacked"]
        face = geometry["face"]
        group_ids = {retained: group_id, attacked: next_group}
        resids = {retained: atoms[oxygen]["resid"], attacked: next_resid}
        next_group += 1
        next_resid += 1
        removed_bonds.add(frozenset((retained, oxygen)))
        removed_bonds.add(frozenset((attacked, oxygen)))
        new_bonds = []
        new_ids = {}
        for c in (retained, attacked):
            _set_site(
                out, c, "CL", "HYD", resids[c], group_ids[c], "OH", True,
                by_id=atoms, bond_by_atom={c: []},
            )
            atoms[c].update(
                position=geometry["carbons"][c].tolist(), atom_type=None, charge=None
            )
            grid.update_pos(c, atoms[c]["position"])
            tags = {"role": "group", "group_id": group_ids[c], "group": "OH"}
            if c == retained:
                o_id = oxygen
                atoms[o_id].update(
                    name="OL",
                    resname="HYD",
                    resid=resids[c],
                    position=geometry["oxygens"][c].tolist(),
                    atom_type=None,
                    charge=None,
                    metadata=dict(tags),
                )
            else:
                o_id = _add_atom(
                    out, "O", geometry["oxygens"][c], "OL", "HYD", resids[c], **tags
                )
                atoms[o_id] = out["atoms"][-1]
            if c == retained and o_id not in moving:
                grid.update_pos(o_id, atoms[o_id]["position"])
            else:
                grid.add(o_id, atoms[o_id]["position"], "O")
            h_id = _add_atom(out, "H", geometry["hydrogens"][c], "HL", "HYD", resids[c], **tags)
            atoms[h_id] = out["atoms"][-1]
            grid.add(h_id, atoms[h_id]["position"], "H")
            new_ids[c] = (o_id, h_id)
            new_bonds += [canonical_bond(c, o_id), canonical_bond(o_id, h_id)]
        zero = np.zeros(3, dtype=int)
        for c in (retained, attacked):
            ns[c] = [n for n in ns[c] if n[0] != oxygen]
        ns[oxygen] = []
        for bond in new_bonds:
            ns.setdefault(bond["a"], []).append((bond["b"], zero, 1.0))
            ns.setdefault(bond["b"], []).append((bond["a"], zero, 1.0))
        # Drop the old C-O bonds before appending the (possibly re-formed) one.
        out["bonds"] = [b for b in out["bonds"] if frozenset((b["a"], b["b"])) not in removed_bonds]
        removed_bonds.clear()
        out["bonds"] += new_bonds
        index = metadata["groups"].index(group)
        records = [
            {
                "id": group_ids[c],
                "type": "OH",
                "site_ids": [c],
                "atom_ids": [c, *new_ids[c]],
                "oxygen_id": new_ids[c][0],
                "face": face if c == retained else -face,
            }
            for c in (retained, attacked)
        ]
        metadata["groups"][index] = records[0]
        metadata["groups"].append(records[1])
        metadata["events"].append(
            {
                "operation": "hydrolyse_epoxide",
                "group_id": group_id,
                "new_group_id": group_ids[attacked],
                "retained_carbon_id": retained,
                "attacked_carbon_id": attacked,
                "oxygen_id": oxygen,
                "water_oxygen_id": new_ids[attacked][0],
                "hydrogen_ids": [new_ids[retained][1], new_ids[attacked][1]],
                "oxygen_face": face,
                "attack_face": -face,
                "geometry_status": "constructed_unrelaxed",
            }
        )
        opened.append(group_id)
    if len(opened) != requested:
        raise PlacementError(
            f"No collision-free exact hydrolysis found: requested {requested}, found {len(opened)}",
            requested={"grafts": requested},
            achieved={"grafts": len(opened)},
            capacity={"available_epoxides": len(groups)},
            attempts=len(candidates),
            suggestions=[
                _fraction_hint() if recipe.get("fraction") is not None
                else _enlarge_hint(model, requested, len(opened)),
                "Reduce count/fraction, lower the oxidation level or try another seed.",
            ],
        )
    if opened:
        metadata["geometry_status"] = "constructed_unrelaxed"
        metadata.pop("parameterized", None)
    metadata.setdefault("functionalization_history", []).append(
        {
            "reaction": "anti_epoxide_hydrolysis",
            "mode": _selection_mode(recipe),
            "seed": report_seed,
            "placement_cycle": cycle,
            "cooperativity": cooperativity,
            "cooperativity_radius": radius,
            "available_epoxides": len(groups),
            "requested_count": requested,
            "placed_count": len(opened),
            "actual_fraction": len(opened) / len(groups) if groups else 0.0,
            "selected_epoxide_ids": opened,
            "placement": "shuffled_sites_with_builder_hydroxyl_steric_screen",
        }
    )
    metadata.update(electronic_summary(out))
    validate_model(out)
    elements = [a["element"] for a in out["atoms"]]
    before = [a["element"] for a in model["atoms"]]
    if (
        elements.count("O") != before.count("O") + len(opened)
        or elements.count("H") != before.count("H") + 2 * len(opened)
        or len(elements) != len(before) + 3 * len(opened)
        or sum(a.get("formal_charge", 0) for a in out["atoms"])
        != sum(a.get("formal_charge", 0) for a in model["atoms"])
    ):
        raise ValueError("Hydrolysis failed atom/charge conservation")
    return out


def _fraction_hint():
    return (
        "A fraction scales with the sheet, so a larger sheet of the same oxidation will not help: "
        "reduce the fraction or the oxidation level."
    )


def _selection_mode(recipe):
    if recipe.get("id") is not None:
        return "explicit_sites"
    return "fraction" if recipe.get("fraction") is not None else "random_count"


def _protonate_junction(model, nitrogen, resid, product_geometry) -> bool:
    """Add one H to the grafted nitrogen (formal charge +1) if it fits."""
    atoms = {a["id"]: a for a in model["atoms"]}
    ns = adjacency(model)
    cell = np.zeros((3, 3)) if model["cell"] is None else np.array(model["cell"], dtype=float)
    origin = np.array(atoms[nitrogen]["position"], dtype=float)
    directions = []
    for j, image, _ in ns[nitrogen]:
        vector = np.array(atoms[j]["position"]) + image @ cell - origin
        directions.append(vector / np.linalg.norm(vector))
    if len(directions) != 3:
        raise ValueError("Junction protonation expects a three-coordinate grafted nitrogen")
    lone = -np.sum(directions, axis=0)
    if np.linalg.norm(lone) < 0.3:
        lone = np.cross(directions[1] - directions[0], directions[2] - directions[0])
    lone /= np.linalg.norm(lone)
    names = {a.get("name") for a in model["atoms"] if a.get("resid") == resid}
    name = "HP"
    index = 1
    while name in names:
        name = f"HP{index}"
        index += 1
    identifier = _add_atom(
        model,
        "H",
        origin + 1.02 * lone,
        name,
        atoms[nitrogen]["resname"],
        resid,
        role="junction_proton",
        junction=True,
    )
    model["bonds"].append(canonical_bond(nitrogen, identifier))
    atoms[nitrogen]["formal_charge"] += 1
    event = model["metadata"]["events"][-1]
    event["junction_proton_id"] = identifier
    if not _collision_free(model, {identifier}):
        return False
    return not product_geometry or _passes_export_screen(model, {identifier})


def _local_submodel(model, group, radius):
    """Copy of the atoms within `radius` of one epoxide; trials run on this crop."""
    coords = np.array([a["position"] for a in model["atoms"]], dtype=float)
    center = next(a for a in model["atoms"] if a["id"] == group["site_ids"][0])["position"]
    near = np.linalg.norm(_minimum_image(coords - np.array(center), model), axis=1) <= radius
    atoms = [a for a, keep in zip(model["atoms"], near, strict=True) if keep]
    ids = {a["id"] for a in atoms}
    bonds = [b for b in model["bonds"] if b["a"] in ids and b["b"] in ids]
    return atoms, bonds


def _clone_trial(model, atoms, bonds, group):
    return {
        "schema_version": model["schema_version"],
        "name": model["name"],
        "pbc": model["pbc"],
        "cell": model["cell"],
        "atoms": [
            {**a, "position": list(a["position"]), "metadata": dict(a["metadata"])} for a in atoms
        ],
        "bonds": [dict(b) for b in bonds],
        "metadata": {
            "events": [],
            "next_atom_id": model["metadata"]["next_atom_id"],
            "groups": [copy.deepcopy(group)],
        },
    }


def _merge_trial(model, trial, group):
    """Apply an accepted local trial to the full sheet."""
    first_new = model["metadata"]["next_atom_id"]
    changed = set(group["site_ids"]) | {group["oxygen_id"]}
    local = {a["id"]: a for a in trial["atoms"]}
    for index, atom in enumerate(model["atoms"]):
        if atom["id"] in changed:
            model["atoms"][index] = local[atom["id"]]
    model["atoms"] += [a for a in trial["atoms"] if a["id"] >= first_new]
    attacked = trial["metadata"]["events"][-1]["attacked_carbon_id"]
    broken = {attacked, group["oxygen_id"]}
    model["bonds"] = [b for b in model["bonds"] if {b["a"], b["b"]} != broken]
    model["bonds"] += [b for b in trial["bonds"] if b["a"] >= first_new or b["b"] >= first_new]
    group.clear()
    group.update(trial["metadata"]["groups"][0])
    model["metadata"]["events"].append(trial["metadata"]["events"][-1])
    model["metadata"]["next_atom_id"] = trial["metadata"]["next_atom_id"]


def _donor_bond_rotamers(fragment, donor):
    """Add 120/240 degree turns about each acyclic donor-substituent bond."""
    atoms = {a["id"]: a for a in fragment["atoms"]}
    ns = {i: set() for i in atoms}
    for bond in fragment["bonds"]:
        ns[bond["a"]].add(bond["b"])
        ns[bond["b"]].add(bond["a"])
    variants = [fragment]
    for neighbor in sorted(ns[donor]):
        if atoms[neighbor]["element"] == "H" or len(ns[neighbor]) < 2:
            continue
        branch, stack = {neighbor}, [neighbor]
        while stack:
            current = stack.pop()
            for j in ns[current]:
                if j not in branch and not (current == neighbor and j == donor):
                    branch.add(j)
                    stack.append(j)
        if donor in branch:  # ring through the donor: no free rotation
            continue
        origin = np.array(atoms[neighbor]["position"], dtype=float)
        axis = origin - np.array(atoms[donor]["position"], dtype=float)
        axis /= np.linalg.norm(axis)
        turned = []
        for base in variants:
            for angle in (2 * math.pi / 3, 4 * math.pi / 3):
                shape = copy.deepcopy(base)
                for atom in shape["atoms"]:
                    if atom["id"] in branch and atom["id"] != neighbor:
                        atom["position"] = (
                            origin
                            + _axis_rotation(axis, angle) @ (np.array(atom["position"]) - origin)
                        ).tolist()
                turned.append(shape)
        variants += turned
    return variants


def _transfer_hydrogens(fragment, donor, proton):
    """Equivalent donor H atoms: swapping them samples the other nitrogen invertomer."""
    elements = {a["id"]: a["element"] for a in fragment["atoms"]}
    others = [
        b["b"] if b["a"] == donor else b["a"]
        for b in fragment["bonds"]
        if donor in (b["a"], b["b"])
    ]
    return [proton] + sorted(i for i in others if elements[i] == "H" and i != proton)


def _axis_rotation(axis, angle):
    skew = np.array(
        [[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]]
    )
    return np.eye(3) + math.sin(angle) * skew + (1 - math.cos(angle)) * (skew @ skew)


def _conformers(recipe_fragment, fragment):
    """The validated fragment followed by any extra rigid conformers."""
    shapes = [fragment]
    for index, positions in enumerate(recipe_fragment.get("conformers") or []):
        if len(positions) != len(fragment["atoms"]) or any(len(p) != 3 for p in positions):
            raise ValueError(f"fragment conformer {index} must give one xyz per atom, in atom order")
        shape = copy.deepcopy(fragment)
        for atom, position in zip(shape["atoms"], positions, strict=True):
            atom["position"] = [float(v) for v in position]
        shapes.append(shape)
    return shapes


def open_epoxides(model: dict, recipe: dict, *, product_geometry: bool = False) -> dict:
    """Return a copy with explicit anti opening of intact basal epoxides.

    `reaction` is "graft" (default) or "hydrolysis". Choose sites with exactly
    one of `count` (default 1), `fraction` of intact basal epoxides, or `id`
    (explicit group IDs); `seed` makes the choice reproducible.

    graft: provide `fragment` containing atoms, bonds, attachment_atom and
    transfer_hydrogen. Fragment atoms need explicit positions and
    formal_charge. Complete neutral N/O/S donor chemistry is supported; no
    reaction is inferred from a molecule name. New junctions require
    parameterization before Amber/GROMACS preparation.

    hydrolysis: no fragment. Each epoxide becomes a trans-1,2-diol made of two
    groups identical in naming and metadata to builder-placed hydroxyls.

    Hydrolysis always places tetrahedral products under the builder 1-4+
    contact screen. Grafting by default keeps the sheet carbons fixed, attacks
    along the backside of the broken C-O bond and rejects hard overlaps only.
    `product_geometry` (used by build_sheet) instead puckers both carbons,
    bonds along the sheet normal and applies the 1-4+ screen, so that the
    result passes the pre-export integrity gate.
    """
    validate_model(model)
    if not isinstance(recipe, dict):
        raise ValueError("Opening recipe must be a dictionary")
    unknown = set(recipe) - {
        "reaction", "count", "fraction", "id", "fragment", "seed",
        "cooperativity", "cooperativity_radius", "protonate_junction", "mix",
        "junction_fraction", "protonation",
    }
    if unknown:
        raise ValueError(
            f"Unknown opening recipe keys: {sorted(unknown)}; "
            "use reaction, count, fraction, id, fragment, seed, cooperativity, "
            "cooperativity_radius, protonate_junction and mix"
        )
    reaction = recipe.get("reaction", "graft")
    if reaction not in REACTIONS:
        raise ValueError(f"reaction must be one of {list(REACTIONS)}, got {reaction!r}")
    seed = _integer(recipe.get("seed", model.get("metadata", {}).get("seed", 0)), "seed")
    _cooperativity(recipe)
    if reaction == "hydrolysis":
        if recipe.get("protonate_junction"):
            raise ValueError("protonate_junction applies to grafted nitrogen only")
        # Multiple fixed sites can require a different choice of attacked
        # carbon at an earlier ring. Keep the requested sites and their order.
        ids = recipe.get("id")
        single = isinstance(ids, list) and len(ids) == 1
        cycles = 1 if single else HYDROLYSIS_CYCLES
        return _placement_cycles(
            lambda cycle_seed, cycle: _hydrolyse(model, recipe, cycle_seed, seed, cycle),
            seed,
            cycles,
        )
    cycles = GRAFT_CYCLES if product_geometry and not _only_large_fragments(recipe) else 1
    return _placement_cycles(
        lambda cycle_seed, cycle: _graft(model, recipe, cycle_seed, seed, cycle, product_geometry),
        seed,
        cycles,
    )


def _is_large(fragment) -> bool:
    return len((fragment or {}).get("atoms") or []) > LARGE_FRAGMENT_ATOMS


def _only_large_fragments(recipe) -> bool:
    entries = recipe.get("mix") or [recipe]
    return all(_is_large(entry.get("fragment")) for entry in entries if isinstance(entry, dict))


def _spread_over_shapes(trials):
    """The same trials, taking the rigid shapes in turn."""
    by_shape: dict = {}
    for trial in trials:
        by_shape.setdefault(id(trial[2]), []).append(trial)
    return [t for turn in itertools.zip_longest(*by_shape.values()) for t in turn if t is not None]


def _placement_cycles(run, seed, cycles):
    """Repeat the whole placement with new site orders until the requested number fits.

    Cycle 0 uses the user seed unchanged; later cycles derive seeds from it.
    """
    best = None
    for cycle in range(cycles):
        try:
            return run(seed + cycle * 1009, cycle)
        except PlacementError as exc:
            if not exc.attempts:
                raise
            if best is None or (exc.achieved or {}).get("grafts", 0) > (best.achieved or {}).get(
                "grafts", 0
            ):
                best = exc
    if cycles > 1:
        best.attempts_cycles = cycles
        best.suggestions.append(f"{cycles} independent placement cycles were tried.")
    raise best


def _component(entry, product_geometry):
    """Validated search data for one nucleophile."""
    fragment, donor, proton = _validated_fragment(entry.get("fragment"))
    shapes = _conformers(entry["fragment"], fragment)
    supplied = len(shapes)
    if product_geometry:
        shapes = [v for shape in shapes for v in _donor_bond_rotamers(shape, donor)]
    protonate = entry.get("protonate_junction", False)
    if type(protonate) is not bool:
        raise ValueError("protonate_junction must be true or false")
    if protonate and next(a for a in fragment["atoms"] if a["id"] == donor)["element"] != "N":
        raise ValueError("protonate_junction applies to a nitrogen donor only")
    junction = entry.get("junction_fraction")
    if junction is not None:
        if isinstance(junction, bool) or not isinstance(junction, (int, float)) or not 0 <= junction <= 1:
            raise ValueError("junction_fraction must be between 0 and 1")
        if "protonate_junction" in entry:
            raise ValueError("Give protonate_junction or junction_fraction, not both")
        if junction and next(a for a in fragment["atoms"] if a["id"] == donor)["element"] != "N":
            raise ValueError("junction_fraction applies to a nitrogen donor only")
        protonate = junction > 0
    reach = max(
        np.linalg.norm(
            np.array([a["position"] for a in shape["atoms"]], dtype=float)
            - np.array(next(a for a in shape["atoms"] if a["id"] == donor)["position"]),
            axis=1,
        ).max()
        for shape in shapes
    )
    ratio = entry.get("ratio", 1)
    if isinstance(ratio, bool) or not isinstance(ratio, (int, float)) or not ratio > 0:
        raise ValueError("mix ratio must be a positive number")
    return {
        "fragment": fragment,
        "donor": donor,
        "protons": _transfer_hydrogens(fragment, donor, proton) if product_geometry else [proton],
        "shapes": shapes,
        "supplied": supplied,
        "protonate": protonate,
        "junction_fraction": junction,
        "protonation": entry.get("protonation"),
        "group": entry.get("group"),
        "reach": reach,
        "ratio": float(ratio),
        "label": fragment.get("metadata", {}).get("label"),
    }


def _largest_remainder(weights, count):
    total = sum(weights)
    exact = [count * w / total for w in weights]
    quota = [math.floor(v) for v in exact]
    leftovers = sorted(range(len(exact)), key=lambda i: (quota[i] - exact[i], i))
    for index in leftovers[: count - sum(quota)]:
        quota[index] += 1
    return quota


def _quotas(components, count):
    """Largest-remainder split of the requested grafts by the product ratio.

    Components sharing a `group` (protonation variants of one nucleophile) are
    first counted together, so that variants never distort the mixture ratio.
    """
    members: dict = {}
    for index, component in enumerate(components):
        key = component.get("group")
        members.setdefault(("own", index) if key is None else ("group", key), []).append(index)
    totals = _largest_remainder(
        [sum(components[i]["ratio"] for i in m) for m in members.values()], count
    )
    quota = [0] * len(components)
    for total, indices in zip(totals, members.values(), strict=True):
        shares = _largest_remainder([components[i]["ratio"] for i in indices], total)
        for index, share in zip(indices, shares, strict=True):
            quota[index] = share
    return quota


def _junction_flags(components, quotas, rng):
    """Which copies of each component get the junction proton.

    The integer number of protonated junctions is fixed per nucleophile (all
    its protonation variants together) and then shared among the variants, so
    that rounding happens once.
    """
    members: dict = {}
    for index, component in enumerate(components):
        if component["junction_fraction"] is not None:
            key = component.get("group")
            members.setdefault(("own", index) if key is None else ("group", key), []).append(index)
    protonated = {}
    for indices in members.values():
        expected = [components[i]["junction_fraction"] * quotas[i] for i in indices]
        total = math.floor(sum(expected) + 0.5)
        shares = [math.floor(v + 1e-9) for v in expected]
        order = sorted(range(len(indices)), key=lambda k: (shares[k] - expected[k], k))
        for k in order:
            if sum(shares) >= total:
                break
            if shares[k] < quotas[indices[k]]:
                shares[k] += 1
        protonated.update(zip(indices, shares, strict=True))
    flags = []
    for index, (component, copies) in enumerate(zip(components, quotas, strict=True)):
        if index not in protonated:
            flags.append([component["protonate"]] * copies)
            continue
        chosen = [True] * protonated[index] + [False] * (copies - protonated[index])
        if 0 < protonated[index] < copies:
            rng.shuffle(chosen)
        flags.append(chosen)
    return flags


def _graft(model, recipe, seed, report_seed, cycle, product_geometry):
    mixed = recipe.get("mix") is not None
    if mixed:
        if any(k in recipe for k in ("fragment", "protonate_junction", "junction_fraction")):
            raise ValueError("With mix, fragment and protonate_junction belong to each component")
        if not isinstance(recipe["mix"], list) or len(recipe["mix"]) < 2:
            raise ValueError("mix must list at least two components")
        components = [_component(entry, product_geometry) for entry in recipe["mix"]]
    else:
        components = [_component(recipe, product_geometry)]
    rng = random.Random(seed)
    groups = [g for g in model.get("metadata", {}).get("groups", []) if g["type"] == "epoxide"]
    explicit_sites, selected, requested_count = _select_epoxides(recipe, groups, rng, model)
    cooperativity, radius = _cooperativity(recipe)
    opened = []
    attempted_orientations = 0
    out = copy.deepcopy(model)
    out["metadata"].setdefault("events", [])
    out["metadata"].setdefault("next_atom_id", max(a["id"] for a in out["atoms"]) + 1)
    quotas = _quotas(components, requested_count)
    assignment = [i for i, n in enumerate(quotas) for _ in range(n)]
    if mixed:
        rng.shuffle(assignment)
    flags = _junction_flags(components, quotas, rng)
    used, protons_added = [], [0] * len(components)
    placed = [0] * len(components)
    next_resid = max(a.get("resid", 1) for a in out["atoms"]) + 1
    sheet = {"current": out}
    failed_in_a_row, gave_up = 0, 0
    for group_id in _site_order(sheet, selected, rng, cooperativity, radius):
        if len(opened) == requested_count:
            break
        success = False
        which = assignment[len(opened)]
        component = components[which]
        shapes, donor, protons = component["shapes"], component["donor"], component["protons"]
        large = len(shapes[0]["atoms"]) > LARGE_FRAGMENT_ATOMS
        per_site = max(LARGE_TRIALS_PER_SITE, 2 * len(shapes))
        budget = max(LARGE_FAILED_TRIALS, 3 * per_site)
        if large and failed_in_a_row >= budget:
            gave_up = budget
            break
        protonate, reach = flags[which][placed[which]], component["reach"]
        proton = protons[0]
        group = next(g for g in out["metadata"]["groups"] if g["id"] == group_id)
        attack_sites = list(group["site_ids"])
        rng.shuffle(attack_sites)
        offset = rng.random() * math.pi / 60
        # Standalone opening scans both regioisomeric attacks every 3 degrees; build-time
        # placement samples up to BUILD_TRIALS combinations of a coarser (15 degree) grid.
        # cycling through the supplied conformers. A finite grid can still miss
        # a narrower window; failures remain explicit and do not relax the
        # collision criterion.
        if product_geometry:
            space = (len(attack_sites), BUILD_ANGLES, len(shapes), len(BUILD_TILTS), len(protons))
            picks = rng.sample(range(math.prod(space)), min(BUILD_TRIALS, math.prod(space)))
            trials = []
            for pick in picks:
                a, k, shape, t, h = np.unravel_index(pick, space)
                trials.append(
                    (
                        attack_sites[a],
                        offset + k * 2 * math.pi / BUILD_ANGLES,
                        shapes[shape],
                        BUILD_TILTS[t],
                        protons[h],
                    )
                )
        else:
            trials = [
                (attacked, offset + k * math.pi / 60, shapes[(k + cycle) % len(shapes)], 0.0, proton)
                for k in range(120)
                for attacked in attack_sites
            ]
        if large:
            trials = _spread_over_shapes(trials)[:per_site]
        crop_atoms, crop_bonds = _local_submodel(out, group, reach + 12.0)
        for attacked, angle, shape, tilt, transferred in trials:
            attempted_orientations += 1
            failed_in_a_row += large
            trial = _clone_trial(out, crop_atoms, crop_bonds, group)
            if not _open_one(
                trial, trial["metadata"]["groups"][0], shape, donor, transferred, attacked, angle,
                product_geometry, next_resid, tilt,
            ):
                continue
            if protonate and not _protonate_junction(
                trial, trial["metadata"]["events"][-1]["attachment_id"], next_resid, product_geometry
            ):
                continue
            _merge_trial(out, trial, group)
            success = True
            if large:
                failed_in_a_row = 0
            break
        if success:
            opened.append(group_id)
            used.append(component)
            placed[which] += 1
            protons_added[which] += protonate
            event = out["metadata"]["events"][-1]
            event["fragment_label"] = component["label"]
            next_resid += assign_graft_residues(out, event, shape, next_resid)
        elif explicit_sites:
            raise PlacementError(
                f"No collision-free anti opening found for epoxide group {group_id}",
                requested={"grafts": requested_count},
                achieved={"grafts": len(opened)},
                capacity={"available_epoxides": len(groups)},
                attempts=attempted_orientations,
                suggestions=[
                    "Choose different id sites, a lower loading or a larger sheet.",
                    "Try another fragment conformation; rigid attachment orientations were exhausted.",
                ],
            )
    if len(opened) != requested_count:
        raise PlacementError(
            f"No collision-free exact opening found: requested {requested_count}, "
            f"found {len(opened)} within site/torsion search",
            requested={"grafts": requested_count},
            achieved={"grafts": len(opened)},
            capacity={"available_epoxides": len(groups)},
            attempts=attempted_orientations,
            suggestions=[
                *(
                    [f"Search budget exhausted: it stops after {gave_up} failed trials of this "
                     "large fragment; use a larger sheet (see --list-reagents for polymers)."]
                    if gave_up else []
                ),
                _fraction_hint() if recipe.get("fraction") is not None
                else _enlarge_hint(model, requested_count, len(opened)),
                "Increase the sheet size or reduce the requested loading.",
                "Try another seed or fragment conformation; sites and rigid torsions were searched.",
            ],
        )
    selected = opened
    if selected:
        out["metadata"]["requires_parameterization"] = True
        out["metadata"]["parameterization_status"] = "new_covalent_junction_unparameterized"
        out["metadata"]["geometry_status"] = "constructed_unrelaxed"
        # A topology/charge assignment on the starting graph is invalidated.
        out["metadata"].pop("parameterized", None)
    out["metadata"].setdefault("functionalization_history", []).append(
        {
            "reaction": "anti_epoxide_opening",
            "mode": _selection_mode(recipe),
            "seed": report_seed,
            "placement_cycle": cycle,
            "cooperativity": cooperativity,
            "cooperativity_radius": radius,
            "conformers": [c["supplied"] for c in components],
            "searched_shapes": [len(c["shapes"]) for c in components],
            "protonate_junction": any(protons_added),
            "junction_protonated": sum(protons_added),
            "fragment_label": " : ".join(str(c["label"] or "fragment") for c in components)
            if mixed
            else components[0]["label"],
            "mixture": [
                {
                    "label": c["label"],
                    "ratio": c["ratio"],
                    "placed": n,
                    "protonate_junction": bool(h),
                    "junction_protonated": h,
                }
                for c, n, h in zip(components, placed, protons_added, strict=True)
            ],
            "available_epoxides": len(groups),
            "requested_count": requested_count,
            "placed_count": len(selected),
            "actual_fraction": len(selected) / len(groups) if groups else 0.0,
            "selected_epoxide_ids": selected,
            **(
                {
                    "protonation": [
                        {"label": c["label"], "placed": n, "junction_protonated": h,
                         **c["protonation"]}
                        for c, n, h in zip(components, placed, protons_added, strict=True)
                        if c["protonation"]
                    ]
                }
                if any(c["protonation"] for c in components)
                else {}
            ),
            "placement": "shuffled_sites_with_steric_rejection_and_rigid_fragment_torsion_search",
        }
    )
    out["metadata"].update(electronic_summary(out))
    validate_model(out)
    added_protons = sum(protons_added)
    expected_atoms = (
        len(model["atoms"]) + sum(len(c["fragment"]["atoms"]) for c in used) + added_protons
    )
    expected_charge = (
        sum(a.get("formal_charge", 0) for a in model["atoms"])
        + sum(a["formal_charge"] for c in used for a in c["fragment"]["atoms"])
        + added_protons
    )
    if (
        len(out["atoms"]) != expected_atoms
        or sum(a.get("formal_charge", 0) for a in out["atoms"]) != expected_charge
    ):
        raise ValueError("Opening failed atom/charge conservation")
    return out
