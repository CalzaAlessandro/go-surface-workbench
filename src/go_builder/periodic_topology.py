"""Direct periodic Amber/GROMACS/OpenMM topology writers for GO Workbench (Block 5).

Builds covalently periodic (and finite) ``gaff2_v3`` ParmEd / AmberParm / GROMACS /
OpenMM topologies directly from the authoritative JSON molecular graph and
provenance-verified ``GO_gaff2_v3.frcmod`` parameters without invoking ``tleap``.

Every periodic bond, angle, proper 1-4 dihedral, improper torsion, and nonbonded
exclusion is validated against Minimum Image Convention (MIC) unambiguity prior
to writing output files.
"""

from __future__ import annotations

import contextlib
import hashlib
import math
import os
import re
import tempfile
from collections import defaultdict, deque
from copy import deepcopy
from itertools import combinations, permutations
from pathlib import Path
from typing import Any

import numpy as np

from .bond_rules import bond_adjustments, outside_fit_notice, parse_bond_rule
from .ff_v3 import (
    BOND_RULE_PRESETS,
    DEFAULT_AMBER_PRESET,
    EPX_COLOR_TYPES,
    PATCH_PARENTS,
    PERIODIC_BOND_R0_SHIFT_A,
    assign_gaff2_v3,
    assign_gaff2_v31,
    assign_gaff2_v32,
    assignment_preset,
    base_preset,
    preset_notice,
    resolve_force_field_preset,
    verify_v3_bundle,
    verify_v31_bundle,
    verify_v32_bundle,
)
from .model import _parse_int_image

ATOMIC_NUMBERS = {"C": 6, "H": 1, "O": 8}
ATOMIC_MASSES = {"C": 12.01, "H": 1.008, "O": 16.00}

_BOND_RE = re.compile(r"^([A-Za-z0-9]{1,2})\s*-\s*([A-Za-z0-9]{1,2})\s+(.+)$")
_ANGLE_RE = re.compile(
    r"^([A-Za-z0-9]{1,2})\s*-\s*([A-Za-z0-9]{1,2})\s*-\s*([A-Za-z0-9]{1,2})\s+(.+)$"
)
_DIHE_RE = re.compile(
    r"^([A-Za-z0-9*X ]{1,2})-([A-Za-z0-9*X ]{1,2})-([A-Za-z0-9*X ]{1,2})-([A-Za-z0-9*X ]{1,2})\s+(.+)$"
)


def _cell_lengths_angles(cell: np.ndarray) -> tuple[list[float], list[float], list[float]]:
    """Return box lengths (A), angles (deg), and perpendicular face heights (A)."""
    a_vec, b_vec, c_vec = cell[0], cell[1], cell[2]
    la = float(np.linalg.norm(a_vec))
    lb = float(np.linalg.norm(b_vec))
    lc = float(np.linalg.norm(c_vec))

    def _ang(u: np.ndarray, lu: float, v: np.ndarray, lv: float) -> float:
        cos_val = float(np.clip(np.dot(u, v) / (lu * lv), -1.0, 1.0))
        return math.degrees(math.acos(cos_val))

    alpha = _ang(b_vec, lb, c_vec, lc)
    beta = _ang(a_vec, la, c_vec, lc)
    gamma = _ang(a_vec, la, b_vec, lb)

    vol = abs(float(np.linalg.det(cell)))
    heights = [
        vol / float(np.linalg.norm(np.cross(cell[(i + 1) % 3], cell[(i + 2) % 3])))
        for i in range(3)
    ]
    return [la, lb, lc], [alpha, beta, gamma], heights


def _mic_vector(delta: np.ndarray, pbc: list[bool], cell: np.ndarray, inv_cell: np.ndarray) -> np.ndarray:
    """Apply Minimum Image Convention along periodic lattice axes."""
    if not any(pbc):
        return np.array(delta, dtype=float)
    frac = delta @ inv_cell
    for ax in range(3):
        if pbc[ax]:
            frac[..., ax] -= np.rint(frac[..., ax])
    return frac @ cell


def load_v3_frcmod_parameters(
    reference_dir: str | Path | None = None,
    verified_bundle: dict[str, Any] | None = None,
    *,
    preset: str = DEFAULT_AMBER_PRESET,
) -> dict[str, Any]:
    """Load the selected v3-family frcmod tables after bundle verification."""
    resolved_preset = resolve_force_field_preset(preset)
    if resolved_preset == "gaff2_current":
        raise ValueError("The direct topology writer supports the gaff2_v3 family only")
    if verified_bundle is not None:
        bundle = verified_bundle
    else:
        verify = {
            "gaff2_v3": verify_v3_bundle,
            "gaff2_v3.1": verify_v31_bundle,
            "gaff2_v3.2": verify_v32_bundle,
        }[base_preset(resolved_preset)]
        bundle = verify(reference_dir, preset=resolved_preset)
    frcmod_name = Path(bundle["frcmod_path"]).name
    text = bundle["frcmod_bytes"].decode("utf-8")

    masses: dict[str, tuple[float, float]] = {}
    bonds: dict[tuple[str, str], tuple[float, float]] = {}
    angles: dict[tuple[str, str, str], tuple[float, float]] = {}
    dihe_specific: dict[tuple[str, str, str, str], list[tuple[float, float, float, int]]] = defaultdict(list)
    dihe_wildcard: dict[tuple[str, str], list[tuple[float, float, float, int]]] = defaultdict(list)
    impropers: list[tuple[str, str, str, str, float, float, int]] = []
    nonbon: dict[str, tuple[float, float]] = {}

    section: str | None = None
    for idx, raw_line in enumerate(text.splitlines(), 1):
        stripped = raw_line.strip()
        if idx == 1 and stripped not in {"MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"}:
            continue
        if not stripped:
            continue
        if stripped in {"MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"}:
            section = stripped
            continue
        if section is None or stripped.startswith((";", "#", "!")):
            continue

        if section == "MASS":
            parts = stripped.split()
            if len(parts) < 2:
                raise ValueError(f"Malformed MASS entry in {frcmod_name}: {raw_line!r}")
            masses[parts[0]] = (float(parts[1]), float(parts[2]) if len(parts) > 2 else 0.0)
        elif section == "BOND":
            m = _BOND_RE.match(stripped)
            if not m:
                raise ValueError(f"Malformed BOND entry in {frcmod_name}: {raw_line!r}")
            t1, t2 = sorted((m.group(1).strip(), m.group(2).strip()))
            vals = m.group(3).split()
            bonds[(t1, t2)] = (float(vals[0]), float(vals[1]))
        elif section == "ANGLE":
            m = _ANGLE_RE.match(stripped)
            if not m:
                raise ValueError(f"Malformed ANGLE entry in {frcmod_name}: {raw_line!r}")
            a, b, c = m.group(1).strip(), m.group(2).strip(), m.group(3).strip()
            vals = m.group(4).split()
            angles[(min(a, c), b, max(a, c))] = (float(vals[0]), float(vals[1]))
        elif section == "DIHE":
            m = _DIHE_RE.match(raw_line.rstrip())
            if not m:
                raise ValueError(f"Malformed DIHE entry in {frcmod_name}: {raw_line!r}")
            t1, t2, t3, t4 = (m.group(k).strip() for k in range(1, 5))
            vals = m.group(5).split()
            idivf, pk, phase, pn_raw = float(vals[0]), float(vals[1]), float(vals[2]), float(vals[3])
            per = abs(int(round(pn_raw)))
            if per <= 0:
                raise ValueError(f"Unsupported dihedral periodicity {pn_raw!r} in {frcmod_name}")
            term = (idivf, pk, phase, per)
            if t1 == "X" and t4 == "X":
                dihe_wildcard[(min(t2, t3), max(t2, t3))].append(term)
            else:
                fwd = (t1, t2, t3, t4)
                rev = (t4, t3, t2, t1)
                dihe_specific[min(fwd, rev)].append(term)
        elif section == "IMPROPER":
            m = _DIHE_RE.match(raw_line.rstrip())
            if not m:
                raise ValueError(f"Malformed IMPROPER entry in {frcmod_name}: {raw_line!r}")
            t1, t2, t3, t4 = (m.group(k).strip() for k in range(1, 5))
            vals = m.group(5).split()
            pk, phase, pn_raw = float(vals[0]), float(vals[1]), float(vals[2])
            impropers.append((t1, t2, t3, t4, pk, phase, abs(int(round(pn_raw)))))
        elif section == "NONBON":
            if stripped in {"END", "RE"}:
                continue
            parts = stripped.split()
            if len(parts) < 3:
                raise ValueError(f"Malformed NONBON entry in {frcmod_name}: {raw_line!r}")
            nonbon[parts[0]] = (float(parts[1]), float(parts[2]))

    # Never allow even a correctly hashed GO bundle to introduce host types.
    from .topology import _V30_LEAP_ATOM_TYPES, _V31_LEAP_ATOM_TYPES, _V32_LEAP_ATOM_TYPES

    allowed = {
        "gaff2_v3": _V30_LEAP_ATOM_TYPES,
        "gaff2_v3.1": _V31_LEAP_ATOM_TYPES,
        "gaff2_v3.2": _V32_LEAP_ATOM_TYPES,
    }[base_preset(resolved_preset)].keys()
    if masses.keys() != allowed or nonbon.keys() != allowed:
        raise ValueError(f"{frcmod_name}: MASS and NONBON must use exactly the dedicated GO atom types")
    for section_rows in (bonds, angles, dihe_specific, dihe_wildcard):
        if any(set(row) - allowed for row in section_rows):
            raise ValueError(f"{frcmod_name}: bonded term outside dedicated GO atom types")
    for a, b, c, d, *_ in impropers:
        if c not in allowed or d not in allowed or {a, b} - allowed - {"X"}:
            raise ValueError(f"{frcmod_name}: improper outside dedicated GO atom types")
    expected = "I2_full_average" if resolved_preset in PATCH_PARENTS else None
    if bundle["provenance"]["conventions"].get("improper_convention") != expected:
        raise ValueError(f"Incorrect improper convention for {resolved_preset}")
    if (resolved_preset in BOND_RULE_PRESETS) != (bundle["bond_rule_bytes"] is not None):
        raise ValueError(f"Bond rule missing or unexpected for {resolved_preset}")

    return {
        "bundle": bundle,
        "masses": masses,
        "bonds": bonds,
        "angles": angles,
        "dihe_specific": dict(dihe_specific),
        "dihe_wildcard": dict(dihe_wildcard),
        "impropers": impropers,
        "nonbon": nonbon,
        "bond_rule": parse_bond_rule(bundle["bond_rule_bytes"]) if bundle["bond_rule_bytes"] else None,
    }


def validate_periodic_model(model: dict[str, Any], *, require_periodic: bool = True) -> dict[str, Any]:
    """Validate periodic lattice cell, covalent graph, and 1-2/1-3/1-4 MIC unambiguity."""
    from .topology import _check_go_bond_length, _validate_graph

    _validate_graph(model)
    pbc_raw = model.get("pbc")
    if not isinstance(pbc_raw, (list, tuple)) or len(pbc_raw) != 3 or not all(
        isinstance(x, bool) for x in pbc_raw
    ):
        raise ValueError(f"Model 'pbc' must be a list of 3 booleans, got {pbc_raw!r}")
    pbc = [bool(x) for x in pbc_raw]
    is_periodic = any(pbc)
    if require_periodic and not is_periodic:
        raise ValueError(
            "Model is non-periodic (pbc=[False, False, False]); use standard finite export or supply a periodic model"
        )

    raw_cell = model.get("cell")
    if is_periodic and raw_cell is None:
        raise ValueError("Periodic model requires a valid 3x3 'cell' matrix")

    cell: np.ndarray | None = None
    inv_cell: np.ndarray | None = None
    lengths: list[float] | None = None
    angles: list[float] | None = None
    heights: list[float] | None = None
    min_periodic_height = math.inf

    if raw_cell is not None:
        cell = np.asarray(raw_cell, dtype=float)
        if cell.shape != (3, 3) or not np.all(np.isfinite(cell)):
            raise ValueError("Model 'cell' must be a finite 3x3 matrix")
        if float(np.linalg.det(cell)) <= 1e-6:
            raise ValueError("Model 'cell' must be right-handed with positive volume")
        if (
            cell[0, 0] <= 0.0
            or cell[1, 1] <= 0.0
            or cell[2, 2] <= 0.0
            or abs(cell[0, 1]) > 1e-8
            or abs(cell[0, 2]) > 1e-8
            or abs(cell[1, 2]) > 1e-8
        ):
            raise ValueError(
                "Periodic 'cell' must be in standard lower-triangular right-handed Cartesian form "
                "(a along +x, b in xy plane with by>0, cz>0)"
            )
        inv_cell = np.linalg.inv(cell)
        lengths, angles, heights = _cell_lengths_angles(cell)
        if is_periodic:
            min_periodic_height = min(heights[ax] for ax in range(3) if pbc[ax])

    atoms = model["atoms"]
    n_atoms = len(atoms)
    id_to_idx = {int(a["id"]): i for i, a in enumerate(atoms)}
    coords = np.asarray([a["position"] for a in atoms], dtype=float)

    if is_periodic:
        # Engines repeat the box on every axis: a ribbon must not touch its image across the free one.
        spread = np.ptp(coords @ inv_cell, axis=0)
        for ax in (0, 1):
            gap = (1.0 - spread[ax]) * heights[ax]
            if not pbc[ax] and gap < 3.0:
                raise ValueError(
                    f"The cell leaves {gap:.2f} A between the ribbon and its image along {'xy'[ax]}, where it is not "
                    "periodic. Build the ribbon again, or enlarge that edge of 'cell'"
                )

    adj: list[list[int]] = [[] for _ in range(n_atoms)]
    bond_image: dict[tuple[int, int], np.ndarray] = {}
    max_bond_mic_err = 0.0
    n_periodic_bonds = 0

    for b in model["bonds"]:
        i, j = id_to_idx[int(b["a"])], id_to_idx[int(b["b"])]
        img = _parse_int_image(b.get("image"), pbc, f"bond ({b['a']}, {b['b']})")
        if any(img):
            n_periodic_bonds += 1
        img_arr = np.asarray(img, dtype=int)
        if (i, j) in bond_image:
            raise ValueError(f"Duplicate bond entry between atoms {b['a']} and {b['b']}")
        bond_image[(i, j)] = img_arr
        bond_image[(j, i)] = -img_arr
        adj[i].append(j)
        adj[j].append(i)

        if cell is not None and inv_cell is not None:
            dr_exp = coords[j] + img_arr.astype(float) @ cell - coords[i]
            d_exp = float(np.linalg.norm(dr_exp))
            dr_mic = _mic_vector(dr_exp, pbc, cell, inv_cell)
            err = float(np.linalg.norm(dr_exp - dr_mic))
            max_bond_mic_err = max(max_bond_mic_err, err)
            if is_periodic and d_exp >= 0.5 * min_periodic_height:
                raise ValueError(
                    f"Periodic cell is too small for unambiguous bond ({b['a']}, {b['b']}): "
                    f"bond length {d_exp:.3f} A >= 0.5 * min box height ({0.5 * min_periodic_height:.3f} A)"
                )
            if d_exp <= 0.5 or err > 1e-5:
                raise ValueError(
                    f"Bond ({b['a']}, {b['b']}) vector with image {img} disagrees with MIC geometry "
                    f"(len={d_exp:.4f} A, mic_err={err:.2e} A)"
                )
        else:
            d_exp = float(np.linalg.norm(coords[j] - coords[i]))
        _check_go_bond_length(atoms[i]["element"], atoms[j]["element"], d_exp, b["a"], b["b"])

    if is_periodic and cell is not None and inv_cell is not None:
        # Shortest bond-graph distances <= 3 across periodic lattice
        graph_dist: dict[tuple[int, int], int] = {}
        for start in range(n_atoms):
            dist_map = {start: 0}
            dq = deque([start])
            while dq:
                u = dq.popleft()
                du = dist_map[u]
                if du == 3:
                    continue
                for v in adj[u]:
                    if v not in dist_map:
                        dist_map[v] = du + 1
                        dq.append(v)
                        if start < v:
                            graph_dist[(start, v)] = dist_map[v]

        # Enforce unique lattice shift and strict MIC consistency across all 1-2, 1-3, 1-4 paths
        canonical_shift: dict[tuple[int, int], tuple[int, int, int]] = {}
        for (i, j), s in bond_image.items():
            if i < j:
                canonical_shift[(i, j)] = (int(s[0]), int(s[1]), int(s[2]))

        def _check_shift(u: int, v: int, s_uv: np.ndarray, kind: str) -> None:
            key = (u, v) if u < v else (v, u)
            s_canon = s_uv if u < v else -s_uv
            s_tup = (int(s_canon[0]), int(s_canon[1]), int(s_canon[2]))
            prev = canonical_shift.get(key)
            if prev is not None and prev != s_tup:
                raise ValueError(
                    f"Ambiguous periodic lattice winding across {kind} paths between atoms "
                    f"{atoms[key[0]]['id']} and {atoms[key[1]]['id']}: shifts {prev} vs {s_tup}"
                )
            canonical_shift.setdefault(key, s_tup)
            dr_exp = coords[key[1]] + s_canon.astype(float) @ cell - coords[key[0]]
            dr_mic = _mic_vector(coords[key[1]] - coords[key[0]], pbc, cell, inv_cell)
            err = float(np.linalg.norm(dr_exp - dr_mic))
            if err > 1e-4 or float(np.linalg.norm(dr_exp)) >= 0.5 * min_periodic_height:
                raise ValueError(
                    f"Periodic cell violates half-box MIC unambiguity on {kind} pair "
                    f"({atoms[key[0]]['id']}, {atoms[key[1]]['id']}): "
                    f"d={np.linalg.norm(dr_exp):.3f} A, half_height={0.5 * min_periodic_height:.3f} A"
                )

        # 1-3 angles (i - j - k)
        for j in range(n_atoms):
            nbs = adj[j]
            for a_i in range(len(nbs)):
                for a_k in range(a_i + 1, len(nbs)):
                    i, k = nbs[a_i], nbs[a_k]
                    if i == k:
                        raise ValueError("Degenerate periodic angle with identical endpoints")
                    s_ik = bond_image[(i, j)] + bond_image[(j, k)]
                    _check_shift(i, k, s_ik, "1-3 angle")

        # 1-4 dihedrals (i - j - k - m_idx, 4 distinct atoms)
        for (j, k), s_jk in bond_image.items():
            if j >= k:
                continue
            for i in adj[j]:
                if i == k:
                    continue
                s_ij = bond_image[(i, j)]
                for m_idx in adj[k]:
                    if m_idx in (i, j):
                        continue
                    pair = (min(i, m_idx), max(i, m_idx))
                    if graph_dist.get(pair, 99) <= 3:
                        s_im = s_ij + s_jk + bond_image[(k, m_idx)]
                        _check_shift(i, m_idx, s_im, "1-4 dihedral")

    # Covalently infinite means some bond cycle closes on a non-zero lattice image. A finite
    # molecule merely written across a cell face has image bonds but no such cycle.
    offsets: list = [None] * n_atoms
    infinite: list[int] = []
    for start in range(n_atoms):
        if offsets[start] is not None:
            continue
        offsets[start] = np.zeros(3, dtype=int)
        queue = deque([start])
        component, closes = [start], False
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                shifted = offsets[u] + bond_image[(u, v)]
                if offsets[v] is None:
                    offsets[v] = shifted
                    queue.append(v)
                    component.append(v)
                elif np.any(offsets[v] != shifted):
                    closes = True
        if closes:
            infinite += component

    return {
        "is_periodic": is_periodic,
        "pbc": pbc,
        "n_periodic_bonds": n_periodic_bonds,
        "covalently_infinite": bool(infinite),
        "infinite_atom_ids": sorted(model["atoms"][k]["id"] for k in infinite),
        "box_lengths_A": lengths,
        "box_angles_deg": angles,
        "box_heights_nm": [0.1 * h for h in heights] if heights is not None else None,
        "min_box_height_nm": 0.1 * min(heights) if heights is not None else None,
        "min_periodic_height_nm": (0.1 * min_periodic_height) if math.isfinite(min_periodic_height) else None,
        "max_bond_mic_err_A": max_bond_mic_err,
    }


def _match_improper(
    c_idx: int,
    neighbors: list[int],
    atom_types: list[str],
    rules: list[tuple[str, str, str, str, float, float, int]],
) -> tuple[int, int, int, int, float, float, int] | None:
    """Match a degree-3 central atom deterministically to its single Amber improper rule."""
    if len(neighbors) != 3:
        return None
    tc = atom_types[c_idx]
    sorted_nbs = sorted(neighbors, key=lambda idx: (atom_types[idx], idx))
    for t1, t2, t3, t4, pk, phase, per in rules:
        if t3 != tc:
            continue
        for pos_d, nd in enumerate(sorted_nbs):
            if t4 not in ("X", atom_types[nd]):
                continue
            rem = [sorted_nbs[k] for k in range(3) if k != pos_d]
            na, nb = min(rem), max(rem)
            matches_ab = (t1 in ("X", atom_types[na]) and t2 in ("X", atom_types[nb]))
            matches_ba = (t1 in ("X", atom_types[nb]) and t2 in ("X", atom_types[na]))
            if matches_ab:
                return (na, nb, c_idx, nd, pk, phase, per)
            if matches_ba:
                return (nb, na, c_idx, nd, pk, phase, per)
    return None


def _average_impropers(
    c_idx: int,
    neighbors: list[int],
    atom_types: list[str],
    rules: list[tuple[str, str, str, str, float, float, int]],
) -> list[tuple[int, int, int, int, float, float, int]]:
    """Averaged impropers of one sp2 centre, independent of atom order and epoxide colour.

    The first rule in file order that matches a neighbour fixes the coefficients. Its force constant
    is divided over both orientations of every neighbour allowed by a rule with those coefficients.
    """
    if len(neighbors) != 3:
        return []

    def blind(atom_type: str) -> str:
        return "E" if atom_type in EPX_COLOR_TYPES else atom_type

    nbs = sorted(neighbors)
    mine: list[tuple[str, tuple[float, float, int]]] = []
    for t1, t2, t3, t4, pk, phase, per in rules:
        if t3 != atom_types[c_idx]:
            continue
        if (t1, t2) != ("X", "X") or t4 == "X":
            raise ValueError(f"Averaged impropers need X-X-t3-t4 rules, got {t1}-{t2}-{t3}-{t4}")
        mine.append((blind(t4), (pk, phase, per)))
    coeff = next((c for fourth, c in mine if any(blind(atom_types[d]) == fourth for d in nbs)), None)
    if coeff is None:
        return []
    allowed = {fourth for fourth, c in mine if c == coeff}
    winners = [d for d in nbs if blind(atom_types[d]) in allowed]
    pk, phase, per = coeff
    quartets = []
    for d in winners:
        a, b = (i for i in nbs if i != d)
        for x, y in ((a, b), (b, a)):
            quartets.append((x, y, c_idx, d, pk / (2 * len(winners)), phase, per))
    return quartets


def _improper_rules(text: str) -> list[tuple[str, str, str, str, float, float, int]]:
    """IMPROPER rows of a frcmod file: four atom types (centre third), force constant, phase, periodicity."""
    rules, section = [], None
    for line in text.splitlines()[1:]:
        if line.strip()[:4] in {"MASS", "BOND", "ANGL", "DIHE", "IMPR", "NONB", "HBON", "CMAP", "LJED"}:
            section = line.strip()[:4]
        elif not line.strip():
            section = None
        elif section == "IMPR" and line.lstrip()[0] not in "#;!":
            m = _DIHE_RE.match(line.rstrip())
            try:
                pk, phase, per = (float(v) for v in m.group(5).split()[:3])
            except (AttributeError, ValueError) as exc:
                raise ValueError(f"Malformed IMPROPER entry in the junction frcmod: {line!r}") from exc
            rules.append((*(m.group(k).strip() for k in range(1, 5)), pk, phase, abs(int(round(per)))))
    return rules


def _improper_centre(term: Any) -> Any:
    """Central atom of an improper read from a prmtop: third, or second when the file holds it reversed.

    A prmtop cannot hold atom 1 in third or fourth place, so such a quartet is written backwards.
    """
    quartet = (term.atom1, term.atom2, term.atom3, term.atom4)
    for atom in (term.atom3, term.atom2):
        if all(other in atom.bond_partners for other in quartet if other is not atom):
            return atom
    raise ValueError(f"Improper without a central atom: {[a.idx + 1 for a in quartet]}")


def _junction_impropers(
    c_idx: int, neighbors: list[int], atom_types: list[str],
    rules: list[tuple[str, str, str, str, float, float, int]],
) -> list[tuple[int, int, int, int, float, float, int]] | None:
    """Rule of the junction frcmod for this centre, averaged over every order of neighbours it allows.

    The rule with the fewest wildcards wins, then the first in the file. Rows that repeat its types add
    periodicities; a repeated periodicity replaces the earlier row.
    """
    for want in sorted((rule[:4] for rule in rules if rule[2] == atom_types[c_idx]), key=lambda w: w.count("X")):
        orders = [(a, b, d) for a, b, d in permutations(sorted(neighbors))
                  if all(t in ("X", atom_types[i]) for t, i in ((want[0], a), (want[1], b), (want[3], d)))]
        if orders:
            terms = {per: (pk, phase) for *types, pk, phase, per in rules if tuple(types) == want}
            return [(a, b, c_idx, d, pk / len(orders), phase, per)
                    for per, (pk, phase) in terms.items() for a, b, d in orders]
    return None


def average_sheet_impropers(
    parm: Any,
    rules: list[tuple[str, str, str, str, float, float, int]],
    junction_rules: list[tuple[str, str, str, str, float, float, int]] = (),
) -> dict[str, int]:
    """Replace the improper LEaP wrote at each sp2 centre of the sheet by the averaged set, in place.

    LEaP writes one improper per centre, and its quartet and rule follow the atom order. A rule of the
    junction frcmod comes before those of the preset. Centres of the grafted molecule keep what LEaP wrote.
    """
    import parmed as pmd

    sheet_types = {rule[2] for rule in rules}
    types = [a.type for a in parm.atoms]
    averaged, from_junction = {}, 0
    for atom in parm.atoms:
        if atom.type not in sheet_types or len(atom.bond_partners) != 3:
            continue
        neighbours = [a.idx for a in atom.bond_partners]
        own = _junction_impropers(atom.idx, neighbours, types, junction_rules)
        from_junction += own is not None
        averaged[atom.idx] = _average_impropers(atom.idx, neighbours, types, rules) if own is None else own
    kept = []
    for term in parm.dihedrals:
        if term.improper and _improper_centre(term).idx in averaged:
            term.delete()
        else:
            kept.append(term)
    parm.dihedrals[:] = kept
    parm.dihedrals.changed = True
    cache: dict[tuple[float, float, int], Any] = {}
    for quartets in averaged.values():
        for a, b, c, d, pk, phase, per in quartets:
            if pk == 0.0:
                continue
            if (pk, phase, per) not in cache:
                cache[pk, phase, per] = pmd.DihedralType(pk, per, phase, scee=0.0, scnb=0.0, list=parm.dihedral_types)
                parm.dihedral_types.append(cache[pk, phase, per])
            parm.dihedrals.append(pmd.Dihedral(*(parm.atoms[i] for i in (a, b, c, d)), improper=True, ignore_end=True,
                                               type=cache[pk, phase, per]))
    parm.remake_parm()
    return {"averaged_centres": sum(map(bool, averaged.values())), "centres_set_by_junction_frcmod": from_junction}


def _verify_epoxide_angles(parm: Any, *, grafted: bool = False) -> None:
    """Check the final angle table against bonded triangles, independently of colour.

    A grafted molecule may hold an epoxide of its own, with other atom types: ``grafted`` skips it.
    """
    rings = {}
    for oxygen in parm.atoms:
        if oxygen.atomic_number != 8 or (grafted and oxygen.type != "gp"):
            continue
        pair = oxygen.bond_partners
        triangle = (len(pair) == 2 and all(c.atomic_number == 6 for c in pair)
                    and pair[0] in pair[1].bond_partners)
        if triangle != (oxygen.type == "gp"):
            raise ValueError(f"Inconsistent epoxide connectivity at oxygen {oxygen.idx}")
        if triangle:
            ring = frozenset((oxygen, *pair))
            for atom in ring:
                if atom in rings:
                    raise ValueError(f"Overlapping epoxides at atom {atom.idx}")
                rings[atom] = ring
    if not rings:
        return

    expected = {}
    for center, ring in rings.items():
        for a, c in combinations(center.bond_partners, 2):
            expected[center, frozenset((a, c))] = a in ring and c in ring
    for term in parm.angles:
        a, b, c = term.atom1, term.atom2, term.atom3
        if b not in rings:
            continue
        inner = expected.pop((b, frozenset((a, c))), None)
        if inner is None or term.type is None:
            raise ValueError(f"Unexpected, duplicate or untyped epoxide angle at atom {b.idx}")
        theta, k = term.type.theteq, term.type.k
        if not (math.isfinite(k) and k > 0 and (0 < theta < 90 if inner else 90 < theta < 180)):
            raise ValueError(f"Invalid {'internal' if inner else 'external'} epoxide angle "
                             f"{a.idx}-{b.idx}-{c.idx}: theta={theta}, k={k}")
    if expected:
        raise ValueError(f"Missing epoxide angle at atom {next(iter(expected))[0].idx}")


def build_v3_parmed_structure(
    model: dict[str, Any],
    *,
    preset: str = DEFAULT_AMBER_PRESET,
    charge_model: str = "auto",
    custom_charges: str | Path | dict[str, Any] | list[float] | np.ndarray | None = None,
    reference_dir: str | Path | None = None,
    current_reference_dir: str | Path | None = None,
    allow_finite: bool = False,
) -> tuple[Any, dict[str, Any], dict[str, Any]]:
    """Build a parameterized ParmEd AmberParm directly from a GO graph and ``gaff2_v3``/``gaff2_v3.1`` frcmod."""
    import parmed as pmd

    resolved_preset = resolve_force_field_preset(preset)
    if resolved_preset == "gaff2_current":
        raise ValueError("The direct topology writer supports the gaff2_v3 family only")
    cell_meta = validate_periodic_model(model, require_periodic=not allow_finite)
    frc = load_v3_frcmod_parameters(reference_dir=reference_dir, preset=resolved_preset)
    bundle = frc["bundle"]
    frcmod_name = Path(bundle["frcmod_path"]).name
    base = assignment_preset(model, resolved_preset)
    if base in ("gaff2_v3.1", "gaff2_v3.2"):
        assign_edge = assign_gaff2_v31 if base == "gaff2_v3.1" else assign_gaff2_v32
        assigned = assign_edge(
            model,
            reference_dir=reference_dir,
            verified_bundle=bundle,
            charge_model=charge_model,
            custom_charges=custom_charges,
            preset=resolved_preset,
        )
    else:
        assigned = assign_gaff2_v3(
            model,
            reference_dir=reference_dir,
            verified_bundle=bundle,
            charge_model=charge_model,
            custom_charges=custom_charges,
            current_reference_dir=current_reference_dir,
            preset=resolved_preset,
        )

    from .topology import _residue_map

    residues = _residue_map(assigned)
    assigned["atoms"].sort(key=lambda atom: residues[(atom["resid"], atom["resname"])])

    atoms = assigned["atoms"]
    n_atoms = len(atoms)
    id_to_idx = {int(a["id"]): i for i, a in enumerate(atoms)}
    atom_types_list = [str(a["atom_type"]) for a in atoms]

    structure = pmd.Structure()
    pmd_atom_types: dict[str, pmd.AtomType] = {}
    pmd_atoms: list[pmd.Atom] = []
    for type_idx, atype in enumerate(sorted(set(atom_types_list)), 1):
        mass_val = frc["masses"].get(atype, (ATOMIC_MASSES["C"], 0.0))[0]
        el_guess = next(a["element"] for a in atoms if a["atom_type"] == atype)
        z_num = ATOMIC_NUMBERS[el_guess]
        if atype not in frc["nonbon"]:
            raise ValueError(f"Missing NONBON LJ parameters for v3 atom type {atype!r}")
        rmin_half, eps = frc["nonbon"][atype]
        at_obj = pmd.AtomType(atype, type_idx, mass_val, z_num)
        at_obj.set_lj_params(eps, rmin_half)
        pmd_atom_types[atype] = at_obj

    for atom in atoms:
        atype = str(atom["atom_type"])
        z_num = ATOMIC_NUMBERS[atom["element"]]
        mass_val = frc["masses"].get(atype, (ATOMIC_MASSES[atom["element"]], 0.0))[0]
        p_atom = pmd.Atom(
            name=str(atom["name"]),
            type=atype,
            atomic_number=z_num,
            mass=mass_val,
            charge=float(atom["charge"]),
        )
        p_atom.atom_type = pmd_atom_types[atype]
        structure.add_atom(p_atom, str(atom["resname"]), int(atom["resid"]))
        pmd_atoms.append(p_atom)

    # Bonds + adjacency
    r0_shift = PERIODIC_BOND_R0_SHIFT_A.get(resolved_preset, {})
    shift_applied = bool(r0_shift and cell_meta.get("covalently_infinite"))
    shifted_bonds: dict[str, dict] = {}
    adj: list[list[int]] = [[] for _ in range(n_atoms)]
    infinite_ids = set(cell_meta.get("infinite_atom_ids", ()))
    bond_type_cache: dict[tuple, pmd.BondType] = {}
    adjustments = [("type", 0.0, 1.0)] * len(assigned["bonds"])
    if frc["bond_rule"]:
        adjustments = bond_adjustments(
            [a["element"] for a in atoms],
            atom_types_list,
            [(id_to_idx[int(b["a"])], id_to_idx[int(b["b"])],
              _parse_int_image(b.get("image"), model["pbc"], "bond")) for b in assigned["bonds"]],
            frc["bond_rule"],
            cell_lengths=cell_meta["box_lengths_A"] if cell_meta["is_periodic"] else (1.0, 1.0, 1.0),
        )
    bond_classes: dict[str, list[float]] = {}
    for b, (bond_class, r0_change, k_factor) in zip(assigned["bonds"], adjustments, strict=True):
        i, j = id_to_idx[int(b["a"])], id_to_idx[int(b["b"])]
        adj[i].append(j)
        adj[j].append(i)
        bk = (min(atom_types_list[i], atom_types_list[j]), max(atom_types_list[i], atom_types_list[j]))
        # A finite molecule sharing the box with a periodic sheet keeps the released r0.
        shift = int(b["a"]) in infinite_ids and bk in r0_shift
        type_key = (bk, shift, round(r0_change, 6), round(k_factor, 6))
        if type_key not in bond_type_cache:
            if bk not in frc["bonds"]:
                raise ValueError(f"Missing BOND parameters in {frcmod_name} for {bk[0]}-{bk[1]}")
            kb, req = frc["bonds"][bk]
            if shift:
                original, req = req, req + r0_shift[bk]
                shifted_bonds["-".join(bk)] = {"r0_original_A": original, "r0_applied_A": req, "n_bonds": 0}
            kb, req = kb * type_key[3], req + type_key[2]
            bt = pmd.BondType(kb, req, list=structure.bond_types)
            structure.bond_types.append(bt)
            bond_type_cache[type_key] = bt
        structure.bonds.append(pmd.Bond(pmd_atoms[i], pmd_atoms[j], type=bond_type_cache[type_key]))
        bond_classes.setdefault(bond_class, []).append(bond_type_cache[type_key].req)
        if shift:
            shifted_bonds["-".join(bk)]["n_bonds"] += 1

    # Angles (i < k around center j)
    angle_type_cache: dict[tuple[str, str, str], pmd.AngleType] = {}
    for j in range(n_atoms):
        nbs = sorted(adj[j])
        tj = atom_types_list[j]
        for a_i in range(len(nbs)):
            for a_k in range(a_i + 1, len(nbs)):
                i, k = nbs[a_i], nbs[a_k]
                ti, tk = atom_types_list[i], atom_types_list[k]
                ak = (min(ti, tk), tj, max(ti, tk))
                if ak not in angle_type_cache:
                    if ak not in frc["angles"]:
                        raise ValueError(
                            f"Missing ANGLE parameters in {frcmod_name} for {ak[0]}-{ak[1]}-{ak[2]}"
                        )
                    ka, theteq = frc["angles"][ak]
                    at = pmd.AngleType(ka, theteq, list=structure.angle_types)
                    structure.angle_types.append(at)
                    angle_type_cache[ak] = at
                structure.angles.append(
                    pmd.Angle(pmd_atoms[i], pmd_atoms[j], pmd_atoms[k], type=angle_type_cache[ak])
                )

    # Shortest graph distance up to 3 (true 1-4 detection)
    dist3_pairs: set[tuple[int, int]] = set()
    for start in range(n_atoms):
        gdist = {start: 0}
        dq = deque([start])
        while dq:
            u = dq.popleft()
            du = gdist[u]
            if du == 3:
                continue
            for v in adj[u]:
                if v not in gdist:
                    nd = du + 1
                    gdist[v] = nd
                    dq.append(v)
                    if nd == 3 and start < v:
                        dist3_pairs.add((start, v))

    # Proper dihedrals (canonical simple 3-bond paths i-j-k-m_idx, 4 distinct atoms)
    seen_dihe_paths: set[tuple[int, int, int, int]] = set()
    active_14_assigned: set[tuple[int, int]] = set()
    dihe_type_cache: dict[tuple[float, int, float, float, float], pmd.DihedralType] = {}

    def _get_dihe_type(phi_k: float, per: int, phase: float, scee: float, scnb: float) -> pmd.DihedralType:
        dt_key = (phi_k, per, phase, scee, scnb)
        if dt_key not in dihe_type_cache:
            dt = pmd.DihedralType(phi_k, per, phase, scee=scee, scnb=scnb, list=structure.dihedral_types)
            structure.dihedral_types.append(dt)
            dihe_type_cache[dt_key] = dt
        return dihe_type_cache[dt_key]

    proper_candidates: list[tuple[int, int, int, int]] = []
    for j in range(n_atoms):
        for k in adj[j]:
            if j == k:
                continue
            for i in adj[j]:
                if i == k:
                    continue
                for m_idx in adj[k]:
                    if m_idx in (i, j):
                        continue
                    fwd = (i, j, k, m_idx)
                    rev = (m_idx, k, j, i)
                    canon = min(fwd, rev)
                    if canon not in seen_dihe_paths:
                        seen_dihe_paths.add(canon)
                        proper_candidates.append(canon)

    for i, j, k, m_idx in sorted(proper_candidates):
        t4_fwd = (atom_types_list[i], atom_types_list[j], atom_types_list[k], atom_types_list[m_idx])
        t4_rev = tuple(reversed(t4_fwd))
        terms = frc["dihe_specific"].get(min(t4_fwd, t4_rev))
        if terms is None:
            wk = (min(atom_types_list[j], atom_types_list[k]), max(atom_types_list[j], atom_types_list[k]))
            terms = frc["dihe_wildcard"].get(wk)
        if not terms:
            raise ValueError(
                f"Missing DIHE parameters in {frcmod_name} for {'-'.join(t4_fwd)}"
            )
        end_pair = (min(i, m_idx), max(i, m_idx))
        needs_active_14 = end_pair in dist3_pairs and end_pair not in active_14_assigned
        if needs_active_14:
            active_14_assigned.add(end_pair)
        for term_idx, (idivf, pk, phase, per) in enumerate(terms):
            is_last_term = term_idx == len(terms) - 1
            ignore_end = not (needs_active_14 and is_last_term)
            dt = _get_dihe_type(pk / idivf, per, phase, 1.2, 2.0)
            structure.dihedrals.append(
                pmd.Dihedral(
                    pmd_atoms[i],
                    pmd_atoms[j],
                    pmd_atoms[k],
                    pmd_atoms[m_idx],
                    improper=False,
                    ignore_end=ignore_end,
                    type=dt,
                )
            )

    if active_14_assigned != dist3_pairs:
        raise ValueError(
            f"1-4 dihedral assignment incomplete: assigned {len(active_14_assigned)} of {len(dist3_pairs)} dist-3 pairs"
        )

    # Improper dihedrals (centre is atom3): one quartet per sp2 centre, or the averaged set
    convention = bundle["provenance"]["conventions"].get("improper_convention")
    if convention not in (None, "I2_full_average"):
        raise ValueError(f"Unknown improper convention {convention!r} in {frcmod_name} provenance")
    n_impropers = 0
    for c_idx in range(n_atoms):
        if convention:
            matched = _average_impropers(c_idx, adj[c_idx], atom_types_list, frc["impropers"])
        else:
            single = _match_improper(c_idx, adj[c_idx], atom_types_list, frc["impropers"])
            matched = [] if single is None else [single]
        for na, nb, nc, nd, pk, phase, per in matched:
            dt = _get_dihe_type(pk, per, phase, 0.0, 0.0)
            structure.dihedrals.append(
                pmd.Dihedral(
                    pmd_atoms[na],
                    pmd_atoms[nb],
                    pmd_atoms[nc],
                    pmd_atoms[nd],
                    improper=True,
                    ignore_end=True,
                    type=dt,
                )
            )
            n_impropers += 1

    notice = outside_fit_notice({c: len(v) for c, v in bond_classes.items()})
    bond_rule_notice = {"bond_rule_notice": notice} if notice else {}

    structure.coordinates = np.asarray([a["position"] for a in atoms], dtype=float)
    if cell_meta["is_periodic"]:
        structure.box = [*cell_meta["box_lengths_A"], *cell_meta["box_angles_deg"]]

    amber_parm = pmd.amber.AmberParm.from_structure(structure)
    amber_parm.rediscover_molecules(fix_broken=False)
    if resolved_preset in PATCH_PARENTS:
        _verify_epoxide_angles(amber_parm)

    meta = {
        **cell_meta,
        "frcmod_sha256": bundle["frcmod_sha256"],
        "bundle_provenance_sha256": bundle["provenance_sha256"],
        "atom_count": len(amber_parm.atoms),
        "bond_count": len(amber_parm.bonds),
        "angle_count": len(amber_parm.angles),
        "proper_dihedral_count": sum(1 for d in amber_parm.dihedrals if not d.improper),
        "improper_dihedral_count": n_impropers,
        "improper_convention": convention or "single",
        "dist3_14_pair_count": len(dist3_pairs),
        "periodic_lattice_correction": {
            "applied": shift_applied,
            "bond_r0_shift_A": {"-".join(k): v for k, v in r0_shift.items()} if shift_applied else {},
            "shifted_bonds": shifted_bonds,
            "reason": (
                "calibrated on pristine periodic graphene (C-C 1.420 A instead of 1.403 A); oxidized "
                "sheets (O/C 0.25-0.33) still expanded 1.1-1.7 % over the built cell with a free plane; "
                "finite molecules unchanged"
            )
            if r0_shift
            else f"{resolved_preset} declares no lattice shift: finite and periodic sheets share one r0",
        },
        "bond_rule": {
            "applied": frc["bond_rule"] is not None,
            "classes": {
                k: {"n_bonds": len(v), "r0_min_A": round(min(v), 6), "r0_max_A": round(max(v), 6)}
                for k, v in sorted(bond_classes.items())
            } if frc["bond_rule"] else {},
            **bond_rule_notice,
        },
        "topology_index_to_model_id": [int(a["id"]) for a in atoms],
        "model_id_to_topology_index": id_to_idx,
    }
    return amber_parm, assigned, meta


def _resolve_periodic_cutoff_nm(cell_meta: dict[str, Any], cutoff_nm: float | None) -> float:
    min_h = cell_meta.get("min_box_height_nm")
    if min_h is None:
        raise ValueError("Periodic box height unavailable for cutoff validation")
    max_allowed = 0.5 * float(min_h)
    if cutoff_nm is None:
        candidate = min(1.0, math.floor(0.45 * float(min_h) * 1000.0) / 1000.0)
        if candidate <= 0.0:
            raise ValueError(f"Periodic cell height ({min_h:.4f} nm) is too small")
        return float(candidate)
    val = float(cutoff_nm)
    if not math.isfinite(val) or val <= 0.0:
        raise ValueError("cutoff_nm must be positive and finite")
    if val >= max_allowed:
        raise ValueError(
            f"PME cutoff_nm={val} must be strictly less than half the periodic box height ({max_allowed:.6f} nm)"
        )
    return val


def _check_exported_mic_bonds(model: dict[str, Any], coords_ang: np.ndarray, id_to_idx: dict[int, int]) -> float:
    cell = np.asarray(model["cell"], dtype=float)
    inv_cell = np.linalg.inv(cell)
    pbc = [bool(x) for x in model["pbc"]]
    orig_xyz = np.asarray([a["position"] for a in model["atoms"]], dtype=float)
    max_err = 0.0
    for b in model["bonds"]:
        i, j = id_to_idx[int(b["a"])], id_to_idx[int(b["b"])]
        d_gro = float(np.linalg.norm(_mic_vector(coords_ang[j] - coords_ang[i], pbc, cell, inv_cell)))
        img = np.asarray(b.get("image", [0, 0, 0]), dtype=float)
        d_orig = float(np.linalg.norm(orig_xyz[j] + img @ cell - orig_xyz[i]))
        err = abs(d_gro - d_orig)
        max_err = max(max_err, err)
        if err > 0.02 or d_gro >= 2.2:
            raise ValueError(
                f"Exported GRO MIC bond check failed on ({b['a']}, {b['b']}): "
                f"gro_mic={d_gro:.4f} A, model={d_orig:.4f} A"
            )
    return max_err


def export_periodic_gromacs(
    model: dict[str, Any],
    output_prefix: str | Path,
    *,
    preset: str = DEFAULT_AMBER_PRESET,
    charge_model: str = "auto",
    charges_json: str | Path | None = None,
    reference_dir: str | Path | None = None,
    current_reference_dir: str | Path | None = None,
    cutoff_nm: float | None = None,
    overwrite: bool = False,
) -> dict[str, Any]:
    """Export a covalently periodic GO model directly to GROMACS with ``periodic-molecules = yes``."""
    import parmed as pmd

    from .topology import (
        ENGINE_SOURCES,
        _json,
        _output_path,
        _upgrade_gromacs_precision,
        _verify_parameter_roundtrip,
        _verify_supported_amber_terms,
    )

    resolved_preset = resolve_force_field_preset(preset)
    if overwrite:
        raise ValueError("overwrite is unsupported; choose a fresh prefix")
    if charges_json is not None and charge_model != "custom":
        raise ValueError(f"charges_json requires charge_model='custom' (got {charge_model!r})")

    prefix = Path(output_prefix).resolve()
    paths = {
        "top": _output_path(prefix, ".top"),
        "itp": _output_path(prefix, ".itp"),
        "gro": _output_path(prefix, ".gro"),
        "mdp": prefix.parent / f"{prefix.name}_periodic.mdp",
        "manifest": _output_path(prefix, ".manifest.json"),
        "provenance": _output_path(prefix, ".provenance.json"),
    }
    if any(p.exists() for p in paths.values()):
        raise FileExistsError("Periodic GROMACS export files already exist; choose a fresh prefix")

    amber_parm, assigned, meta = build_v3_parmed_structure(
        model,
        preset=resolved_preset,
        charge_model=charge_model,
        custom_charges=charges_json,
        reference_dir=reference_dir,
        current_reference_dir=current_reference_dir,
        allow_finite=False,
    )
    resolved_cutoff = _resolve_periodic_cutoff_nm(meta, cutoff_nm)
    _verify_supported_amber_terms(amber_parm, target="GROMACS", allow_explicit_exclusions=False)
    converted = pmd.gromacs.GromacsTopologyFile.from_structure(amber_parm)

    created_dirs: list[Path] = []
    cur_dir = prefix.parent
    while not cur_dir.exists():
        created_dirs.append(cur_dir)
        if cur_dir.parent == cur_dir:
            break
        cur_dir = cur_dir.parent
    prefix.parent.mkdir(parents=True, exist_ok=True)
    published: list[Path] = []
    try:
        with tempfile.TemporaryDirectory(dir=prefix.parent, prefix=f".{prefix.name}.tmp.") as stage_dir_str:
            stage_dir = Path(stage_dir_str)
            staged = {key: stage_dir / fp.name for key, fp in paths.items()}
            converted.write(str(staged["top"]), molfile=str(staged["itp"]), combine="all")
            top_text = staged["top"].read_text(encoding="utf-8").replace(
                f'"{staged["itp"]}"', f'"{paths["itp"].name}"'
            )
            header_note = "; GO Workbench direct periodic GROMACS topology (requires periodic-molecules = yes)\n"
            staged["top"].write_text(header_note + top_text, encoding="utf-8")

            bonds_upgraded = _upgrade_gromacs_precision(
                staged["top"], staged["itp"], amber_parm, converted
            )
            amber_parm.save(str(staged["gro"]), overwrite=False)
            roundtrip = pmd.load_file(str(staged["top"]), xyz=str(staged["gro"]))
            verification = _verify_parameter_roundtrip(
                amber_parm, roundtrip, top_path=staged["top"]
            )
            max_mic_bond_err = _check_exported_mic_bonds(
                assigned,
                np.asarray(roundtrip.coordinates, dtype=float),
                meta["model_id_to_topology_index"],
            )
            verification["max_gro_mic_bond_err_A"] = max_mic_bond_err
            verification["periodic_molecules"] = True

            mdp_text = "\n".join(
                [
                    "; Ready-to-use GROMACS energy-minimization MDP for covalently periodic GO",
                    "integrator               = steep",
                    "emtol                    = 100.0",
                    "emstep                   = 0.005",
                    "nsteps                   = 5000",
                    "pbc                      = xyz",
                    "periodic-molecules       = yes",
                    "cutoff-scheme            = Verlet",
                    "coulombtype              = PME",
                    f"rcoulomb                 = {resolved_cutoff:.4f}",
                    "vdwtype                  = Cut-off",
                    "vdw-modifier             = None",
                    f"rvdw                     = {resolved_cutoff:.4f}",
                    "DispCorr                 = EnerPres",
                    "",
                ]
            )
            staged["mdp"].write_text(mdp_text, encoding="utf-8")

            ff_meta = assigned.get("metadata", {}).get("force_field", {})
            prov = {
                "schema_version": 1,
                "format": "gromacs_periodic",
                "preset": ff_meta.get("preset", "gaff2_v3"),
                "charge_model": ff_meta.get("charge_model"),
                "frcmod_sha256": meta["frcmod_sha256"],
                "bundle_provenance_sha256": meta["bundle_provenance_sha256"],
                "itp_bond_precision_upgraded": bonds_upgraded,
                "cutoff_nm": resolved_cutoff,
                "periodic_metadata": {
                    k: meta[k]
                    for k in (
                        "pbc",
                        "n_periodic_bonds",
                        "box_lengths_A",
                        "box_angles_deg",
                        "box_heights_nm",
                        "max_bond_mic_err_A",
                    )
                },
                "outputs": {k: str(v) for k, v in paths.items() if k != "provenance"},
            }
            _json(staged["provenance"], prov)
            result = {
                **{k: str(v) for k, v in paths.items()},
                "status": "exported",
                "parameterized": True,
                "direct_periodic": True,
                "periodic_molecules": "yes",
                "cutoff_nm": resolved_cutoff,
                "roundtrip_verified": verification,
                "itp_bond_precision_upgraded": bonds_upgraded,
                "preset": ff_meta.get("preset", "gaff2_v3"),
                **preset_notice(resolved_preset),
                "charge_model": ff_meta.get("charge_model"),
                "periodic_lattice_correction": meta["periodic_lattice_correction"],
                "bond_rule": meta["bond_rule"],
                "atom_count": meta["atom_count"],
                "bond_count": meta["bond_count"],
                "angle_count": meta["angle_count"],
                "proper_dihedral_count": meta["proper_dihedral_count"],
                "improper_dihedral_count": meta["improper_dihedral_count"],
                "net_charge": float(sum(a["charge"] for a in assigned["atoms"])),
                "engine_sources": ENGINE_SOURCES,
            }
            _json(staged["manifest"], result)
            for key in ("top", "itp", "gro", "mdp", "provenance", "manifest"):
                os.link(staged[key], paths[key])
                published.append(paths[key])
    except Exception:
        for fp in published:
            with contextlib.suppress(FileNotFoundError):
                fp.unlink()
        for d in created_dirs:
            with contextlib.suppress(OSError):
                d.rmdir()
        raise
    return result


def export_periodic_openmm(
    model: dict[str, Any],
    output_xml: str | Path,
    *,
    preset: str = DEFAULT_AMBER_PRESET,
    nonbonded_method: str = "PME",
    cutoff_nm: float | None = None,
    charge_model: str = "auto",
    charges_json: str | Path | None = None,
    reference_dir: str | Path | None = None,
    current_reference_dir: str | Path | None = None,
    overwrite: bool = False,
    _force_pure_python: bool = False,
) -> dict[str, Any]:
    """Export a covalently periodic GO model directly to an OpenMM ``<System>`` XML."""
    from .topology import (
        ENGINE_SOURCES,
        _amber_parm_to_openmm_xml,
        _json,
        _output_path,
    )

    resolved_preset = resolve_force_field_preset(preset)
    if overwrite:
        raise ValueError("overwrite is unsupported; choose a fresh output path")
    if nonbonded_method != "PME":
        raise ValueError(
            f"Periodic covalent OpenMM export requires nonbonded_method='PME' (got {nonbonded_method!r})"
        )
    if charges_json is not None and charge_model != "custom":
        raise ValueError(f"charges_json requires charge_model='custom' (got {charge_model!r})")

    xml_path = Path(output_xml).resolve()
    paths = {
        "xml": xml_path,
        "pdb": _output_path(xml_path, ".pdb"),
        "inpcrd": _output_path(xml_path, ".inpcrd"),
        "manifest": _output_path(xml_path, ".manifest.json"),
        "provenance": _output_path(xml_path, ".provenance.json"),
    }
    if any(p.exists() for p in paths.values()):
        raise FileExistsError("Periodic OpenMM export files already exist; choose a fresh output path")

    amber_parm, assigned, meta = build_v3_parmed_structure(
        model,
        preset=resolved_preset,
        charge_model=charge_model,
        custom_charges=charges_json,
        reference_dir=reference_dir,
        current_reference_dir=current_reference_dir,
        allow_finite=False,
    )
    resolved_cutoff = _resolve_periodic_cutoff_nm(meta, cutoff_nm)
    xml_text, counts = _amber_parm_to_openmm_xml(
        amber_parm,
        nonbonded_method="PME",
        cutoff_nm=resolved_cutoff,
        periodic_covalent=True,
    )

    serializer = "pure_python_periodic_amber_xml"
    if not _force_pure_python:
        try:
            import openmm

            system = openmm.XmlSerializer.deserialize(xml_text)
            if system.getNumParticles() != len(amber_parm.atoms):
                raise RuntimeError("Periodic OpenMM XML round-trip particle count mismatch")
            serializer = f"pure_python_periodic_amber_xml+openmm_{openmm.__version__}_verified"
        except ImportError:
            pass

    created_dirs: list[Path] = []
    cur_dir = xml_path.parent
    while not cur_dir.exists():
        created_dirs.append(cur_dir)
        if cur_dir.parent == cur_dir:
            break
        cur_dir = cur_dir.parent
    xml_path.parent.mkdir(parents=True, exist_ok=True)
    published: list[Path] = []
    try:
        with tempfile.TemporaryDirectory(dir=xml_path.parent, prefix=f".{xml_path.name}.tmp.") as stage_dir_str:
            stage_dir = Path(stage_dir_str)
            staged = {key: stage_dir / fp.name for key, fp in paths.items()}
            xml_bytes = xml_text.encode("utf-8")
            staged["xml"].write_bytes(xml_bytes)
            amber_parm.save(str(staged["pdb"]), overwrite=False)
            amber_parm.save(str(staged["inpcrd"]), overwrite=False)

            ff_meta = assigned.get("metadata", {}).get("force_field", {})
            prov = {
                "schema_version": 1,
                "format": "openmm_periodic_system_xml",
                "preset": ff_meta.get("preset", "gaff2_v3"),
                "charge_model": ff_meta.get("charge_model"),
                "frcmod_sha256": meta["frcmod_sha256"],
                "bundle_provenance_sha256": meta["bundle_provenance_sha256"],
                "nonbonded_method": "PME",
                "cutoff_nm": resolved_cutoff,
                "uses_periodic_bonded": True,
                "exceptions_use_periodic": True,
                "serializer": serializer,
                "counts": counts,
                "periodic_metadata": {
                    k: meta[k]
                    for k in ("pbc", "n_periodic_bonds", "box_lengths_A", "box_angles_deg", "box_heights_nm")
                },
                "outputs": {k: str(v) for k, v in paths.items() if k != "provenance"},
            }
            _json(staged["provenance"], prov)
            result = {
                **{k: str(v) for k, v in paths.items()},
                "status": "exported",
                "parameterized": True,
                "direct_periodic": True,
                "output": str(xml_path),
                "serializer": serializer,
                "nonbonded_method": "PME",
                "cutoff_nm": resolved_cutoff,
                "uses_periodic_bonded": True,
                "exceptions_use_periodic": True,
                "xml_sha256": hashlib.sha256(xml_bytes).hexdigest(),
                "preset": ff_meta.get("preset", "gaff2_v3"),
                **preset_notice(resolved_preset),
                "charge_model": ff_meta.get("charge_model"),
                "periodic_lattice_correction": meta["periodic_lattice_correction"],
                "bond_rule": meta["bond_rule"],
                "atom_count": counts["atoms"],
                "bond_count": counts["bonds"],
                "angle_count": counts["angles"],
                "torsion_count": counts["torsions"],
                "exception_count": counts["exceptions"],
                "net_charge": float(sum(a["charge"] for a in assigned["atoms"])),
                "engine_sources": ENGINE_SOURCES,
            }
            _json(staged["manifest"], result)
            for key in ("xml", "pdb", "inpcrd", "provenance", "manifest"):
                os.link(staged[key], paths[key])
                published.append(paths[key])
    except Exception:
        for fp in published:
            with contextlib.suppress(FileNotFoundError):
                fp.unlink()
        for d in created_dirs:
            with contextlib.suppress(OSError):
                d.rmdir()
        raise
    return result


def export_periodic_amber(
    model: dict[str, Any],
    output_dir: str | Path,
    *,
    preset: str = DEFAULT_AMBER_PRESET,
    charge_model: str = "auto",
    charges_json: str | Path | None = None,
    reference_dir: str | Path | None = None,
    current_reference_dir: str | Path | None = None,
    radii: str = "mbondi2",
    overwrite: bool = False,
) -> dict[str, Any]:
    """Export a covalently periodic GO model directly to Amber ``prmtop`` and ``inpcrd``."""
    return _export_direct_amber(
        model, output_dir, periodic=True, preset=preset, charge_model=charge_model,
        charges_json=charges_json, reference_dir=reference_dir, current_reference_dir=current_reference_dir,
        radii=radii, overwrite=overwrite,
    )


def _export_direct_amber(
    model, output_dir, *, periodic, preset, charge_model, charges_json, reference_dir,
    radii, current_reference_dir=None, overwrite=False,
):
    """Write the same explicit bonded expansion for finite and periodic sheets."""
    if not periodic:
        # A finite sheet may sit in a box of its own (an imported topology). The dry file has none.
        if any(any(bond.get("image") or ()) for bond in model["bonds"]):
            raise ValueError("Periodic sheets require --direct-periodic")
        model = {**model, "pbc": [False] * 3, "cell": None}
    import parmed as pmd

    from .topology import (
        ENGINE_SOURCES,
        _json,
        _sha,
        _write_amber_provenance,
    )

    resolved_preset = resolve_force_field_preset(preset)
    if overwrite:
        raise ValueError("overwrite is unsupported; choose a fresh output directory")
    if radii not in ("bondi", "mbondi", "mbondi2", "mbondi3"):
        raise ValueError("Unsupported GB radii set")
    if charges_json is not None and charge_model != "custom":
        raise ValueError(f"charges_json requires charge_model='custom' (got {charge_model!r})")

    out_dir = Path(output_dir).resolve()
    if out_dir.exists():
        raise FileExistsError(f"Choose a fresh Amber output directory: {out_dir}")

    amber_parm, assigned, meta = build_v3_parmed_structure(
        model,
        preset=resolved_preset,
        charge_model=charge_model,
        custom_charges=charges_json,
        reference_dir=reference_dir,
        current_reference_dir=current_reference_dir,
        allow_finite=not periodic,
    )
    pmd.tools.changeRadii(amber_parm, radii).execute()

    created_dirs: list[Path] = []
    cur_dir = out_dir
    while not cur_dir.exists():
        created_dirs.append(cur_dir)
        if cur_dir.parent == cur_dir:
            break
        cur_dir = cur_dir.parent
    out_dir.mkdir(parents=True)
    try:
        top_path = out_dir / "go.prmtop"
        crd_path = out_dir / "go.inpcrd"
        amber_parm.save(str(top_path), overwrite=False)
        amber_parm.save(str(crd_path), overwrite=False)
        if not periodic:
            amber_parm.save(str(out_dir / "go.pdb"), overwrite=False)

        reloaded = pmd.load_file(str(top_path), xyz=str(crd_path))
        if resolved_preset in PATCH_PARENTS:
            _verify_epoxide_angles(reloaded)
        if bool(reloaded.ptr("IFBOX")) != periodic:
            raise ValueError("Amber prmtop IFBOX disagrees with sheet periodicity")
        mols = list(reloaded.parm_data.get("ATOMS_PER_MOLECULE") or [])
        if periodic and mols != [len(reloaded.atoms)]:
            raise ValueError(
                f"Periodic sheet must remain a single macromolecule in prmtop, got ATOMS_PER_MOLECULE={mols}"
            )
        expected_q = np.asarray([float(a["charge"]) for a in assigned["atoms"]], dtype=float)
        reloaded_q = np.asarray([float(a.charge) for a in reloaded.atoms], dtype=float)
        if not np.allclose(expected_q, reloaded_q, atol=1e-6, rtol=0):
            raise ValueError("Amber prmtop charge round-trip drift beyond 1e-6 e")

        if [a.type for a in reloaded.atoms] != [a["atom_type"] for a in assigned["atoms"]]:
            raise ValueError("Amber prmtop atom type round-trip mismatch")
        if sum(d.improper for d in reloaded.dihedrals) != meta["improper_dihedral_count"]:
            raise ValueError("Amber prmtop improper round-trip mismatch")
        assigned_copy = deepcopy(assigned)
        _json(out_dir / "assigned_model.json", assigned_copy)
        top_sha = _sha(top_path)
        crd_sha = _sha(crd_path)
        prov_path = _write_amber_provenance(
            out_dir,
            preset=resolved_preset,
            frcmod_name=f"GO_{resolved_preset}.frcmod",
            frcmod_sha256=meta["frcmod_sha256"],
            assigned=assigned,
            radii=radii,
            topology_sha256=top_sha,
            coordinates_sha256=crd_sha,
        )
        ff_meta = assigned.get("metadata", {}).get("force_field", {})
        result = {
            "status": "parameterized",
            "direct_periodic": periodic,
            "writer": "direct",
            "go_frcmod_sha256": meta["frcmod_sha256"],
            "custom_combination": bool(ff_meta.get("custom_combination", False)),
            "improper_convention": meta["improper_convention"],
            "preset": ff_meta.get("preset", "gaff2_v3"),
            **preset_notice(resolved_preset),
            "charge_model": ff_meta.get("charge_model"),
            "periodic_lattice_correction": meta["periodic_lattice_correction"],
            "bond_rule": meta["bond_rule"],
            "parameterized": True,
            "topology": str(top_path),
            "coordinates": str(crd_path),
            "assigned_model": str(out_dir / "assigned_model.json"),
            "provenance": str(prov_path),
            "radii_set": radii,
            "ifbox": int(reloaded.ptr("IFBOX")),
            "atoms_per_molecule": mols,
            "atom_mapping": {str(i): aid for i, aid in enumerate(meta["topology_index_to_model_id"], 1)},
            "atom_count": meta["atom_count"],
            "bond_count": meta["bond_count"],
            "angle_count": meta["angle_count"],
            "proper_dihedral_count": meta["proper_dihedral_count"],
            "improper_dihedral_count": meta["improper_dihedral_count"],
            "net_charge": float(expected_q.sum()),
            "topology_sha256": top_sha,
            "coordinates_sha256": crd_sha,
            "periodic_note": (
                "For covalently periodic sheets, iwrap=0 alone does not handle bonded images. "
                "Use the periodic OpenMM writer or GROMACS with periodic-molecules=yes. "
                "The restricted pmemd preparation changes boundary terms."
            ),
            "engine_sources": ENGINE_SOURCES,
        }
        if resolved_preset in PATCH_PARENTS.values():
            result["improper_limitation"] = (
                "Historical preset with order-dependent impropers and colour-dependent angles."
            )
        if not periodic:
            del result["periodic_note"]
            from .topology import gbsa_readiness, import_amber

            result["gbsa"] = gbsa_readiness(import_amber(top_path, crd_path))
        _json(out_dir / "manifest.json", result)
        return result
    except Exception:
        for fp in out_dir.glob("*"):
            with contextlib.suppress(OSError):
                fp.unlink()
        for d in created_dirs:
            with contextlib.suppress(OSError):
                d.rmdir()
        raise
