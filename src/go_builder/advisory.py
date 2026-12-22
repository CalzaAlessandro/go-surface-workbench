"""Objective local-crowding descriptors, implicit-solvent advisory, and radii-matched AMBER templates."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .electronic import analyze_aromatic_electronic_structure
from .model import _minimum_image_delta, adjacency

# Graphene sheet area per carbon atom from r_CC = 1.42 A: (3*sqrt(3)/4) * 1.42^2 / 100 nm^2
AREA_PER_SHEET_CARBON_NM2 = 0.026195

BASAL_GROUP_TYPES = frozenset({"OH", "epoxide", "opened_epoxide"})

RADII_COMPATIBLE_TEMPLATES: dict[str, tuple[str, ...]] = {
    "mbondi": ("mmpbsa_gb1.in", "sander_sp_gb1_icosa.mdin"),
    "mbondi2": (
        "mmpbsa_gb2.in",
        "mmpbsa_pb.in",
        "sander_sp_gb2_icosa.mdin",
        "sander_sp_pb.mdin",
    ),
    "bondi": ("mmpbsa_gb7.in", "sander_sp_gb7_icosa.mdin"),
    "mbondi3": ("mmpbsa_gb8.in", "sander_sp_gb8_icosa.mdin"),
}

_IGB_FOR_RADII = {
    "mbondi": 1,
    "mbondi2": 2,
    "bondi": 7,
    "mbondi3": 8,
}


# Carboxylates on edge carbons fewer than three bonds apart sit 2.5-3 A apart; the
# spacing rule of the placement keeps them beyond 4 A until it runs out of sites.
CLOSE_CARBOXYLATES_ANGSTROM = 4.0
# The most oxidised sheet of the GOX8 table (docs/LAYERONE_PRESETS.md) has 19
# carboxyls on 595 carbons at O/C 0.43. Small flakes have more edge per carbon, so
# the share of edge carbons must be high as well (GOX8-P935: about one in ten).
MANY_CARBOXYLATES_PER_CARBON = 19 / 595
MANY_CARBOXYLATES_PER_EDGE_CARBON = 0.2
# Phenols have a pKa near 10: from here at least a tenth of them would be ionised.
HIGH_PH = 9.0


def _count_text(counts: dict[str, int]) -> str:
    return ", ".join(f"{name}={n}" for name, n in counts.items()) or "none"


def requested_and_built_groups(model: dict[str, Any]) -> tuple[dict[str, int], dict[str, int]]:
    """Group counts asked for and placed, before any epoxide reaction."""
    metadata = model["metadata"]
    built = next(
        (e["group_counts"] for e in metadata.get("events", ()) if e.get("operation") == "build_sheet"),
        {},
    )
    requested = metadata.get("composition", {}).get("requested_group_counts", built)
    return tuple({g: n for g, n in counts.items() if n} for counts in (requested, built))


def _carboxylate_warning(model, carbons, by_id, neighbours) -> str | None:
    sites = [g for g in model["metadata"]["groups"] if g["type"] == "COO"]
    if len(sites) < 2:
        return None
    points = np.array(
        [
            next(by_id[i]["position"] for i in g["atom_ids"] if by_id[i]["name"] == "C4")
            for g in sites
        ],
        dtype=float,
    )
    cell = np.asarray(model["cell"], dtype=float)
    delta = points[:, None] - points[None]
    if any(model["pbc"]):
        delta = _minimum_image_delta(delta, model["pbc"], cell, np.linalg.inv(cell))
    gaps = np.linalg.norm(delta, axis=2) + np.diag(np.full(len(sites), np.inf))
    closest = float(gaps.min())
    n_close = int((gaps.min(axis=1) < CLOSE_CARBOXYLATES_ANGSTROM).sum())
    n_edge = sum(1 for i in carbons if len(neighbours[i] & carbons) == 2)
    n_carbon = sum(1 for a in model["atoms"] if a["element"] == "C")
    per_carbon, per_edge = len(sites) / n_carbon, len(sites) / max(1, n_edge)
    many = (
        per_carbon > MANY_CARBOXYLATES_PER_CARBON
        and per_edge > MANY_CARBOXYLATES_PER_EDGE_CARBON
    )
    if not many and not n_close:
        return None
    density = len(sites) / (len(carbons) * AREA_PER_SHEET_CARBON_NM2)
    return (
        f"Crowded carboxylates: {len(sites)} COO- on {n_edge} edge carbons "
        f"({100 * per_carbon:.1f} % of all C, -{density:.2f} e/nm²), closest C···C {closest:.2f} Å, "
        f"{n_close} within {CLOSE_CARBOXYLATES_ANGSTROM:g} Å of another. Neighbours this crowded "
        "would not all be ionised, and the model ignores that. "
        + (
            "Ask for fewer carboxyls or a larger sheet (the most oxidised GOX8 sheet has "
            f"{100 * MANY_CARBOXYLATES_PER_CARBON:.1f} % of all C)."
            if many
            else "Try another seed or ask for fewer carboxyls."
        )
    )


def assess_built_sheet(model: dict[str, Any]) -> tuple[list[str], dict[str, Any]]:
    """Return the warnings of a freshly built sheet and a short surface description."""
    metadata = model["metadata"]
    recipe = metadata.get("recipe", {})
    report = metadata.get("composition", {})
    by_id = {a["id"]: a for a in model["atoms"]}
    neighbours = {i: {n for n, _, _ in bonds} for i, bonds in adjacency(model).items()}
    carbons = {
        i for i, a in by_id.items()
        if a["element"] == "C" and a["metadata"].get("role") == "sheet_carbon"
    }
    messages: list[str] = []

    wanted, got = report.get("requested_O_over_C"), report.get("actual_O_over_C")
    if isinstance(wanted, (int, float)) and abs(got - wanted) > max(0.02, 0.05 * wanted):
        messages.append(
            f"Requested O/C {wanted:.3f}, built {got:.3f}: the sheet is too small or too crowded to "
            "reach the target accurately; rebuild it larger or relax the group preferences."
        )
    requested, built = requested_and_built_groups(model)
    if report.get("protonation"):
        # Which carboxyls are ionised is not part of the request.
        requested, built = (
            {**{g: n for g, n in c.items() if g not in ("COOH", "COO")},
             "carboxyl": c.get("COOH", 0) + c.get("COO", 0)}
            for c in (requested, built)
        )
    if requested != built:
        messages.append(
            f"The groups asked for did not all fit. Requested: {_count_text(requested)}. Built: "
            f"{_count_text(built)}. Enlarge the sheet, lower O/C or change the group preferences "
            "to get closer to the request."
        )

    grafts = any(
        step.get("reaction", "graft") == "graft" for step in recipe.get("functionalize") or []
    )
    protonation = report.get("protonation", {})
    if protonation.get("mode") == "nothing_to_titrate" and not grafts:
        stated = (
            f"pH {protonation['ph']:g}" if protonation["ph"] is not None
            else "The deprotonation fraction"
        )
        messages.append(
            f"{stated} has nothing to titrate: the composition has no carboxyls, and none were "
            "added. Name 'carboxyl' in the priority or preferences to include them."
        )
    ph = protonation.get("ph")
    ph = recipe.get("ph") if ph is None else ph
    neutral = sorted({g["type"] for g in metadata["groups"]} & {"OH", "phenol"})
    if ph is not None and ph >= HIGH_PH and neutral:
        messages.append(
            f"At pH {ph:g} phenols (pKa near 10) start to lose protons and some hydroxyls may "
            f"follow, but this model keeps every {' and '.join(neutral)} neutral. The real sheet "
            "is probably more negative than this one."
        )
    crowded = _carboxylate_warning(model, carbons, by_id, neighbours)
    if crowded:
        messages.append(crowded)

    pi = analyze_aromatic_electronic_structure(model, compute_huckel=False)
    unpaired = pi["n_aromatic_sp2_carbons"] - 2 * pi["kekule_matched_bonds"]
    if unpaired:
        messages.append(
            f"{unpaired} sp2 carbon(s) cannot be paired in any Kekulé structure (a radical pattern "
            "in the bond graph). Build with --clar, or clar = true in a recipe, to avoid them."
        )

    hydroxyls = [g["site_ids"][0] for g in metadata["groups"] if g["type"] == "OH"]
    oxidised = {i for i in carbons if any(by_id[n]["element"] == "O" for n in neighbours[i])}
    isolated = sum(1 for site in hydroxyls if not neighbours[site] & oxidised)
    surface = {
        "hydroxyls": len(hydroxyls),
        "isolated_hydroxyls": isolated,
        "isolated_hydroxyl_fraction": isolated / len(hydroxyls) if hydroxyls else None,
        "clean_area_fraction": pi["intact_sp2_ring_fraction"],
        "definitions": (
            "isolated: no neighbouring carbon bonded to oxygen; clean area: share of carbon "
            "hexagons without an oxidised carbon"
        ),
    }
    return messages, surface


def _sheet_normal(coords: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return deterministic PCA centroid and unit sheet normal."""
    if len(coords) == 0:
        return np.zeros(3, dtype=float), np.array([0.0, 0.0, 1.0], dtype=float)
    center = coords.mean(axis=0)
    if len(coords) < 3:
        return center, np.array([0.0, 0.0, 1.0], dtype=float)
    centered = coords - center
    cov = np.cov(centered, rowvar=False)
    eigvals, eigvecs = np.linalg.eigh(cov)
    normal = np.asarray(eigvecs[:, int(np.argmin(eigvals))], dtype=float)
    norm = float(np.linalg.norm(normal))
    if norm < 1e-12:
        return center, np.array([0.0, 0.0, 1.0], dtype=float)
    normal /= norm
    if abs(normal[2]) >= 0.1:
        if normal[2] < 0.0:
            normal = -normal
    else:
        dom = int(np.argmax(np.abs(normal)))
        if normal[dom] < 0.0:
            normal = -normal
    return center, normal


def _same_face_neighbours(
    positions: np.ndarray,
    faces: np.ndarray,
    cell: Any,
    pbc: list[bool] | tuple[bool, bool, bool],
    *,
    radius: float = 4.5,
    chunk: int = 256,
) -> tuple[np.ndarray, np.ndarray]:
    """Nearest same-face distance (inf if alone) and same-face count within radius, per atom.

    Rows are processed in blocks so memory grows linearly with the number of atoms.
    """
    n = len(positions)
    nearest = np.full(n, np.inf)
    within = np.zeros(n, dtype=int)
    cell_arr = None
    if cell is not None and any(pbc):
        candidate = np.asarray(cell, dtype=float)
        if candidate.shape == (3, 3) and abs(float(np.linalg.det(candidate))) >= 1e-8:
            cell_arr = candidate
    inv_cell = np.linalg.inv(cell_arr) if cell_arr is not None else None
    for start in range(0, n, chunk):
        stop = min(start + chunk, n)
        diffs = positions[start:stop, None, :] - positions[None, :, :]
        if cell_arr is not None:
            frac = diffs @ inv_cell
            for axis, periodic in enumerate(pbc):
                if periodic:
                    frac[..., axis] -= np.round(frac[..., axis])
            diffs = frac @ cell_arr
        dists = np.linalg.norm(diffs, axis=-1)
        same = faces[start:stop, None] == faces[None, :]
        same[np.arange(stop - start), np.arange(start, stop)] = False
        dists[~same] = np.inf
        nearest[start:stop] = dists.min(axis=1)
        within[start:stop] = np.sum(dists <= radius, axis=1)
    return nearest, within


def _extract_basal_oxygens(
    model: dict[str, Any],
    by_id: dict[int, dict[str, Any]],
    scaffold_ids: set[int],
    center: np.ndarray,
    normal: np.ndarray,
) -> tuple[list[tuple[int, str, int]], int]:
    """Identify basal oxygen atoms as (atom_id, kind, face) plus opened-epoxide count."""
    metadata = model.get("metadata", {})
    groups = metadata.get("groups") or []

    def _face_for_atom(atom_id: int, declared_face: Any = None) -> int:
        pos = np.asarray(by_id[atom_id]["position"], dtype=float)
        proj = float(np.dot(pos - center, normal))
        if abs(proj) >= 1e-6:
            return 1 if proj >= 0.0 else -1
        if declared_face in (1, -1):
            return int(declared_face)
        return 1

    basal: list[tuple[int, str, int]] = []
    seen_oids: set[int] = set()
    n_opened = 0

    for group in groups:
        if not isinstance(group, dict):
            continue
        gtype = group.get("type")
        if gtype not in BASAL_GROUP_TYPES:
            continue
        if gtype == "opened_epoxide":
            n_opened += 1
        oid = group.get("oxygen_id")
        if oid is None:
            for aid in group.get("atom_ids") or ():
                if aid in by_id and by_id[aid]["element"] == "O":
                    oid = aid
                    break
        if oid in by_id and oid not in seen_oids:
            seen_oids.add(int(oid))
            basal.append((int(oid), str(gtype), _face_for_atom(int(oid), group.get("face"))))

    if basal or groups:
        return basal, n_opened

    # Pure-graph fallback when metadata["groups"] is absent or empty.
    adj = adjacency(model)
    for atom in model["atoms"]:
        if atom["element"] != "O":
            continue
        oid = int(atom["id"])
        nbrs = [int(nid) for nid, _img, _ord in adj.get(oid, [])]
        scaffold_nbrs = [nid for nid in nbrs if nid in scaffold_ids]
        if len(scaffold_nbrs) == 2 and len(nbrs) == 2:
            c1, c2 = scaffold_nbrs
            c1_nbrs = {int(nid) for nid, _img, _ord in adj.get(c1, [])}
            # Edge epoxides (EPH/EPT) have a carbon with fewer than three scaffold neighbours.
            interior = all(
                sum(1 for nid, _img, _ord in adj.get(c, []) if int(nid) in scaffold_ids) >= 3
                for c in (c1, c2)
            )
            if c2 in c1_nbrs and interior:
                basal.append((oid, "epoxide", _face_for_atom(oid)))
        elif len(scaffold_nbrs) == 1:
            cid = scaffold_nbrs[0]
            c_atom = by_id[cid]
            c_hybrid = c_atom.get("metadata", {}).get("hybridization")
            is_basal_c = c_hybrid == "sp3" or len(adj.get(cid, [])) == 4
            if not is_basal_c:
                continue
            other_nbrs = [nid for nid in nbrs if nid != cid]
            if len(other_nbrs) == 1 and by_id[other_nbrs[0]]["element"] == "H":
                basal.append((oid, "OH", _face_for_atom(oid)))
            elif len(other_nbrs) == 1:
                basal.append((oid, "opened_epoxide", _face_for_atom(oid)))
                n_opened += 1

    return basal, n_opened


def compute_crowding_descriptors(model: dict[str, Any]) -> dict[str, Any]:
    """Compute objective basal crowding, stoichiometry, and thickness descriptors for a GO model."""
    atoms = model["atoms"]
    by_id = {int(a["id"]): a for a in atoms}

    scaffold_carbons = [
        a for a in atoms if a.get("metadata", {}).get("role") == "sheet_carbon"
    ]
    if not scaffold_carbons:
        adj = adjacency(model)
        scaffold_carbons = [
            a
            for a in atoms
            if a["element"] == "C"
            and sum(1 for nid, _img, _ord in adj.get(a["id"], []) if by_id[nid]["element"] == "C")
            >= 2
        ]
    scaffold_ids = {int(a["id"]) for a in scaffold_carbons}
    n_scaffold_c = len(scaffold_carbons)
    area_nm2 = AREA_PER_SHEET_CARBON_NM2 * n_scaffold_c

    scaffold_coords = (
        np.asarray([a["position"] for a in scaffold_carbons], dtype=float)
        if scaffold_carbons
        else np.asarray([a["position"] for a in atoms], dtype=float)
    )
    center, normal = _sheet_normal(scaffold_coords)

    all_coords = np.asarray([a["position"] for a in atoms], dtype=float)
    if len(all_coords) > 0:
        proj = (all_coords - center) @ normal
        lz_angstrom = float(np.max(proj) - np.min(proj))
    else:
        lz_angstrom = 0.0

    n_c = sum(1 for a in atoms if a["element"] == "C")
    n_o = sum(1 for a in atoms if a["element"] == "O")
    o_over_c = float(n_o / n_c) if n_c > 0 else 0.0
    c_over_o = float(n_c / n_o) if n_o > 0 else None

    basal, n_opened_epoxide = _extract_basal_oxygens(model, by_id, scaffold_ids, center, normal)

    n_oh_up = sum(1 for _oid, kind, face in basal if kind == "OH" and face == 1)
    n_oh_down = sum(1 for _oid, kind, face in basal if kind == "OH" and face == -1)
    n_epx_up = sum(1 for _oid, kind, face in basal if kind == "epoxide" and face == 1)
    n_epx_down = sum(1 for _oid, kind, face in basal if kind == "epoxide" and face == -1)
    n_up = sum(1 for _oid, _kind, face in basal if face == 1)
    n_down = sum(1 for _oid, _kind, face in basal if face == -1)

    def _per_face_density(c_up: int, c_down: int) -> dict[str, float]:
        if area_nm2 <= 0.0:
            return {"up": 0.0, "down": 0.0, "max_face": 0.0, "total": 0.0}
        up_d = c_up / area_nm2
        down_d = c_down / area_nm2
        return {
            "up": round(up_d, 4),
            "down": round(down_d, 4),
            "max_face": round(max(up_d, down_d), 4),
            "total": round((c_up + c_down) / area_nm2, 4),
        }

    sigma_o = _per_face_density(n_up, n_down)
    sigma_oh = _per_face_density(n_oh_up, n_oh_down)
    sigma_epx = _per_face_density(n_epx_up, n_epx_down)

    same_face_nn: list[float] = []
    crowded_count = 0
    max_neighbors_4p5 = 0

    if basal:
        o_positions = np.asarray([by_id[oid]["position"] for oid, _k, _f in basal], dtype=float)
        o_faces = np.asarray([face for _oid, _k, face in basal], dtype=int)
        nearest, within = _same_face_neighbours(
            o_positions, o_faces, model.get("cell"), model.get("pbc", [False, False, False])
        )
        paired = np.isfinite(nearest)
        same_face_nn = nearest[paired].tolist()
        crowded_count = int(np.sum(nearest <= 3.5))
        max_neighbors_4p5 = int(within.max())

    if same_face_nn:
        nn_arr = np.asarray(same_face_nn, dtype=float)
        d_nn_mean: float | None = round(float(np.mean(nn_arr)), 4)
        d_nn_p10: float | None = round(float(np.percentile(nn_arr, 10.0)), 4)
        d_nn_min: float | None = round(float(np.min(nn_arr)), 4)
        f_crowded_3p5 = round(float(crowded_count / len(basal)), 4)
    else:
        d_nn_mean = None
        d_nn_p10 = None
        d_nn_min = None
        f_crowded_3p5 = 0.0

    # Heuristic labels for reporting only; the thresholds are not validated against QM or experiment.
    if not basal:
        crowding_regime = "none"
    elif f_crowded_3p5 >= 0.45 or sigma_o["max_face"] >= 2.5 or max_neighbors_4p5 >= 4:
        crowding_regime = "crowded"
    elif f_crowded_3p5 >= 0.15 or sigma_o["max_face"] >= 1.0 or max_neighbors_4p5 >= 2:
        crowding_regime = "moderate"
    else:
        crowding_regime = "sparse"

    return {
        "n_atoms": len(atoms),
        "n_carbon": n_c,
        "n_oxygen": n_o,
        "n_scaffold_carbon": n_scaffold_c,
        "scaffold_area_nm2": round(area_nm2, 6),
        "o_over_c": round(o_over_c, 6),
        "c_over_o": round(c_over_o, 6) if c_over_o is not None else None,
        "lz_angstrom": round(lz_angstrom, 4),
        "sheet_normal": [round(float(x), 6) for x in normal],
        "n_basal_o": len(basal),
        "n_basal_o_up": n_up,
        "n_basal_o_down": n_down,
        "n_oh_up": n_oh_up,
        "n_oh_down": n_oh_down,
        "n_epoxide_up": n_epx_up,
        "n_epoxide_down": n_epx_down,
        "n_opened_epoxide": n_opened_epoxide,
        "sigma_O": sigma_o,
        "sigma_OH": sigma_oh,
        "sigma_epx": sigma_epx,
        "d_nn_oo_mean_angstrom": d_nn_mean,
        "d_nn_oo_p10_angstrom": d_nn_p10,
        "d_nn_oo_min_angstrom": d_nn_min,
        "f_crowded_3p5A": f_crowded_3p5,
        "max_same_face_O_4p5A": max_neighbors_4p5,
        "crowding_regime": crowding_regime,
    }


def format_implicit_solvent_advisory(
    descriptors: dict[str, Any] | None = None,
    *,
    grafted: bool = False,
    periodic: bool = False,
) -> list[str]:
    """Return a concise AMBER implicit-solvent and PB/GB operational advisory.

    Without descriptors (for example a docked complex) only the general lines are returned.
    """
    lines: list[str] = []
    regime = "unspecified"
    n_opened = 0
    if descriptors is not None:
        regime = descriptors.get("crowding_regime", "none")
        o_over_c = float(descriptors.get("o_over_c") or 0.0)
        c_over_o = descriptors.get("c_over_o")
        co_str = f"{c_over_o:.2f}" if c_over_o is not None else "inf"
        sigma_max = float(descriptors.get("sigma_O", {}).get("max_face") or 0.0)
        n_up = int(descriptors.get("n_basal_o_up") or 0)
        n_down = int(descriptors.get("n_basal_o_down") or 0)
        n_opened = int(descriptors.get("n_opened_epoxide") or 0)
        f_35 = float(descriptors.get("f_crowded_3p5A") or 0.0)
        d_min = descriptors.get("d_nn_oo_min_angstrom")
        dnn_str = f"{d_min:.2f} A" if d_min is not None else "n/a"
        max45 = int(descriptors.get("max_same_face_O_4p5A") or 0)
        lines.append(
            f"Crowding [{regime}]: O/C={o_over_c:.3f} (C/O={co_str}), "
            f"sigma_O_max={sigma_max:.2f}/nm^2 (up={n_up}, down={n_down}, opened_epx={n_opened}), "
            f"f_3.5A={f_35:.2f}, d_nn_min={dnn_str}, max_4.5A={max45}."
        )

    if periodic:
        lines.append(
            "Solvent/PBC: 3D-PBC sheet detected — NEVER run standard GB/PBSA on periodic "
            "topologies (implicit solvent requires nonperiodic finite clusters); strip PBC or use explicit water."
        )
    else:
        lines.append(
            "Solvent choice: no implicit model is validated against experiment for GO. PBSA (mbondi2, inp=1, "
            "radiopt=0) is useful as a numerical comparator; ion binding on charged GO depends strongly on the "
            "implicit model and on the pose protocol. Always match PBRadii to igb."
        )

    lines.append(
        "Nonpolar area differs between outputs: MMPBSA.py GB totals use LCPO (surften=0.0072), its &decomp "
        "per-residue terms use ICOSA, and the sander single points written here use gbsa=2 ICOSA with "
        "surften=0.005. Do not mix them; use gbsa=0 for sander minimization or MD (LCPO gbsa=1 has crashed "
        "on densely stacked GO/graphene dimers)."
    )
    lines.append(
        "Salt: Molar in MMPBSA.py (saltcon/istrng, e.g. 0.15), mM in sander &pb (istrng=150.0). Salt-sensitive "
        "PB in MMPBSA.py needs use_sander=1 and eneopt=1, cutnb=12.0; &decomp makes MMPBSA.py drop eneopt and "
        "cutnb, so decomposition inputs are written separately and are not comparable with the main PB totals."
    )

    if grafted or n_opened > 0:
        lines.append(
            "Grafting/Params: epoxide-opened grafts set requires_parameterization=True; "
            "gaff2_v3/v3.1 do not cover the new junction, which needs dedicated types/charges/frcmod; "
            "verify matching PBRadii across receptor+ligand."
        )
    else:
        lines.append(
            "Topology/Opt-in: build writes no .in/.mdin files; PBRadii-matched templates are written only "
            "with --write-solvent-templates on `amber` or `complex`."
        )
    return lines


def _salt_text(value: float, min_digits: int = 4) -> str:
    """Fixed-point salt value that never rounds a small accepted concentration to zero."""
    return np.format_float_positional(round(float(value), 12), unique=True, min_digits=min_digits)


def _decomp_block() -> list[str]:
    return ["&decomp", "   idecomp=1, dec_verbose=0, csv_format=0,", "/"]


def _mmpbsa_gb_text(
    igb: int,
    radii: str,
    *,
    salt_molar: float,
    decomp: bool,
    header_note: str,
) -> str:
    salt = _salt_text(salt_molar)
    fluorine = (
        ["# WARNING: GB8/mbondi3 was out of domain for fluorinated solutes (PFAS) in our GO tests."]
        if igb == 8
        else []
    )
    note = (
        ["# Per-residue decomposition: its surface terms use ICOSA, so their sum differs from the LCPO total."]
        if decomp
        else []
    )
    lines = [
        f"# MMPBSA.py GB input (igb={igb}, PBRadii={radii}, saltcon={salt} M)",
        f"# {header_note}",
        *fluorine,
        *note,
        "# Keep PBRadii in tleap/ParmEd synchronized with igb; MMPBSA.py saltcon is in Molar.",
        "&general",
        "   startframe=1, verbose=1, keep_files=0,",
        "   use_sander=1,",
        "/",
        "&gb",
        f"   igb={igb}, saltcon={salt},",
        "/",
    ]
    if decomp:
        lines.extend(_decomp_block())
    return "\n".join(lines) + "\n"


def _mmpbsa_pb_text(*, salt_molar: float, decomp: bool) -> str:
    salt = _salt_text(salt_molar)
    if decomp:
        notes = [
            "# Per-residue decomposition. MMPBSA.py drops eneopt and cutnb when &decomp is present, so this runs",
            "# the default energy protocol: do not compare its totals with mmpbsa_pb.in or use it for salt effects.",
        ]
        energy = ""
    else:
        notes = [
            "# Salt: MMPBSA.py applies istrng (Molar) here with use_sander=1 + eneopt=1 + cutnb>0.",
            "# With eneopt=1 the reaction-field energy is folded into EEL and no separate EPB row is reported:",
            "# compare TOTAL values, and compare salt and no-salt runs with the same eneopt.",
        ]
        energy = " eneopt=1, cutnb=12.0,"
    lines = [
        f"# MMPBSA.py PBSA input (PBRadii=mbondi2, inp=1, radiopt=0, istrng={salt} M)",
        *notes,
        "# MMPBSA.py names the dielectrics indi/exdi (sander uses epsin/epsout). scale=2.86 is a 0.35 A grid.",
        "&general",
        "   startframe=1, verbose=1, keep_files=0,",
        "   use_sander=1,",
        "/",
        "&pb",
        f"   inp=1, radiopt=0,{energy} istrng={salt},",
        "   indi=1.0, exdi=80.0, fillratio=4.0, scale=2.86,",
        "/",
    ]
    if decomp:
        lines.extend(_decomp_block())
    return "\n".join(lines) + "\n"


def _sander_gb_icosa_text(igb: int, radii: str, *, salt_molar: float) -> str:
    salt = _salt_text(salt_molar)
    return "\n".join(
        [
            f"Single-point GB{igb} ICOSA (PBRadii={radii}, saltcon={salt} M); for trajectories set imin=5, maxcyc=1",
            "&cntrl",
            "   imin=1, maxcyc=0,",
            "   ntb=0, ntc=1, ntf=1,",
            f"   igb={igb}, saltcon={salt},",
            "   cut=999.0, rgbmax=999.0,",
            "   ! SP/MMPBSA ONLY: ICOSA gbsa=2 gives nonpolar area without LCPO gbsa=1 GO segfaults.",
            "   ! NEVER use gbsa=2 for forces/MD (no analytical derivatives); use gbsa=0 for MD/minimization.",
            "   gbsa=2, surften=0.005,",
            "/",
            "",
        ]
    )


def _sander_pb_text(*, salt_molar: float) -> str:
    salt_mm = _salt_text(salt_molar * 1000.0, min_digits=1)
    return "\n".join(
        [
            f"Single-point PBSA (PBRadii=mbondi2, inp=1, eneopt=1, cutnb=12.0, istrng={salt_mm} mM)",
            "&cntrl",
            "   imin=1, maxcyc=0,",
            "   ntb=0, ntc=1, ntf=1,",
            "   ipb=2, inp=1, igb=10,",
            "/",
            "&pb",
            "   ! Standalone sander &pb istrng is in mM (unlike Molar in MMPBSA.py).",
            "   ! With eneopt=1 sander prints EPB = 0.0000: the reaction-field energy is included in EEL.",
            f"   radiopt=0, eneopt=1, cutnb=12.0, istrng={salt_mm},",
            "   epsin=1.0, epsout=80.0, space=0.35, fillratio=4.0, accept=0.001, maxitn=1000,",
            "/",
            "",
        ]
    )


def validate_template_request(radii: str | None = None, salt_molar: float = 0.0) -> float:
    """Reject an unusable template request; call before creating any output directory."""
    if radii is not None and radii not in RADII_COMPATIBLE_TEMPLATES:
        raise ValueError(
            f"Unsupported PBRadii {radii!r}; expected one of {tuple(RADII_COMPATIBLE_TEMPLATES)}"
        )
    salt = float(salt_molar)
    if not np.isfinite(salt) or salt < 0.0:
        raise ValueError("salt_molar must be a finite non-negative float")
    return salt


def write_implicit_solvent_templates(
    output_dir: str | Path,
    *,
    radii: str,
    include_decomp: bool = False,
    salt_molar: float = 0.0,
    descriptors: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Write radii-matched AMBER implicit-solvent input templates under output_dir/solvent_templates.

    include_decomp adds separate *_decomp.in inputs; the main templates never change with it.
    """
    salt = validate_template_request(radii, salt_molar)

    templates_dir = Path(output_dir) / "solvent_templates"
    templates_dir.mkdir(parents=True, exist_ok=True)

    igb = _IGB_FOR_RADII[radii]
    regime = (descriptors or {}).get("crowding_regime", "unspecified")
    gb_note = f"Crowding regime={regime}; generated only for verified PBRadii={radii}."

    contents: dict[str, str] = {}
    for filename in RADII_COMPATIBLE_TEMPLATES[radii]:
        if filename == f"mmpbsa_gb{igb}.in":
            contents[filename] = _mmpbsa_gb_text(
                igb, radii, salt_molar=salt, decomp=False, header_note=gb_note
            )
        elif filename == "mmpbsa_pb.in":
            contents[filename] = _mmpbsa_pb_text(salt_molar=salt, decomp=False)
        elif filename == f"sander_sp_gb{igb}_icosa.mdin":
            contents[filename] = _sander_gb_icosa_text(igb, radii, salt_molar=salt)
        elif filename == "sander_sp_pb.mdin":
            contents[filename] = _sander_pb_text(salt_molar=salt)
        else:
            raise AssertionError(f"Unhandled template filename {filename!r}")
    if include_decomp:
        contents[f"mmpbsa_gb{igb}_decomp.in"] = _mmpbsa_gb_text(
            igb, radii, salt_molar=salt, decomp=True, header_note=gb_note
        )
        if "mmpbsa_pb.in" in contents:
            contents["mmpbsa_pb_decomp.in"] = _mmpbsa_pb_text(salt_molar=salt, decomp=True)

    written: dict[str, str] = {}
    for filename, content in contents.items():
        path = templates_dir / filename
        path.write_text(content)
        written[filename] = str(path)

    result = {
        "radii": radii,
        "directory": str(templates_dir),
        "salt_molar": salt,
        "include_decomp": bool(include_decomp),
        "templates": written,
        "advisory": format_implicit_solvent_advisory(descriptors),
    }
    if descriptors is not None:
        result["crowding"] = descriptors
    return result
