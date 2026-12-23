"""Bond terms that depend on the bond graph, not only on the two atom types.

A preset may ship ``BOND_RULE.json`` beside its frcmod. The frcmod still gives r0 and K for each
pair of atom types; the rule adds to r0, and multiplies K, bond by bond:

- aromatic C-C (both carbons ``ga`` or ``gb``): ``offset + slope * (P - P_ref)``, with P the Hueckel
  bond order of the sheet's own pi network. The ring carbons of phenol, ether and lactone (``g2``,
  ``g5``, ``gv``) belong to that network, with one electron each like the others;
- C-C between an sp3 carbon and another sp3 or an aromatic carbon, outside the epoxide ring: one
  shift per class;
- epoxide C-C: r0 shift and K factor by the number of oxygenated carbons bonded to the pair, and for
  an isolated epoxide by whether another oxygenated carbon lies within three C-C bonds;
- epoxide C-O: a common shift, plus or minus an asymmetry when one carbon of the pair has more
  oxygenated neighbours than the other;
- C-OH on sp3 carbon: by the number of oxygenated neighbours.

"Oxygenated" means an sp3 carbon that carries OH or an epoxide oxygen. A C=O carbon does not count:
no molecule in the fit has one beside an sp3 carbon. That C-C bond, and every bond of an epoxide with
a C-H ring carbon (sheet or pore edge), keep the frcmod values: see ``OUTSIDE_FIT``. So does every
bond with an atom of a phenol, ether, lactone or lactol, ring bonds included. One exception: the bond
between a ``ga``/``gb`` ring carbon and the CH2 of a five-membered lactone takes the sp3-aromatic shift,
as in the study these terms come from. The sp3 carbons of lactone and lactol carry an oxygen and count
as oxygenated for the epoxides and hydroxyls near them.

The same rule and numbers serve finite and covalently periodic sheets. Coordinates never enter.
LEaP and the static force-field files look bonds up by atom type and cannot express any of this.
"""

from __future__ import annotations

import json
import math
from collections import Counter, deque
from typing import Any

import numpy as np

AROMATIC_TYPES = ("ga", "gb", "g2", "g5", "gv")
# Atom types that only an added edge group has. A bond between two groups counts for the first one here.
GROUP_TYPES = {
    "phenol": ("g2", "g3", "g4"),
    "ether": ("g5", "g7", "gf"),
    "lactone": ("gl", "gn", "gs", "gv", "g8", "g9"),
    "lactol": ("k1", "k2", "k3", "k4", "k5", "k6", "k7"),
}
# Bond orders of an infinite pi network are summed over a Gamma-centred mesh that is at least this
# long in real space; 80 A leaves less than 1e-5 A in r0 (tests/test_bond_rules.py).
K_MESH_LENGTH_A = 80.0
# Connected pi networks with more carbons than this use ``_LayeredBlock`` instead of diagonalization.
# Both give the same r0 within 1e-12 A; at this size diagonalization still costs only 0.1-0.3 s.
DENSE_LIMIT = 1000
SOLVER_MEMORY_BYTES = 64e6

CARBONYL, EDGE_EPOXIDE = "C-C:sp3-carbonyl", "epoxide:edge"
# Patterns no molecule of the fit has. Their bonds keep the values of the atom types.
OUTSIDE_FIT = {
    CARBONYL: "join an sp3 carbon to a C=O carbon; C=O does not count as an oxygenated neighbour",
    EDGE_EPOXIDE: "belong to edge epoxides (a ring carbon with H)",
    **{f"group:{g}": f"belong to {g} groups" for g in GROUP_TYPES},
}
LACTONE_CH2 = "group:lactone_ring-CH2"  # outside the fit too, but with the sp3-sp2 shift

_SHAPE: dict[str, dict[str, Any]] = {
    "aromatic_CC": dict.fromkeys(("offset_A", "slope_A", "reference_order", "kT_beta")),
    "sp3_CC_shift_A": dict.fromkeys(("sp3-sp3", "epoxide-sp2", "sp3-sp2")),
    "epoxide_CC": {
        k: ("r0_shift_A", "k_factor") for k in ("isolated_oxygen_near", "isolated", "one_neighbour", "crowded")
    },
    "epoxide_CO_shift_A": dict.fromkeys(("common", "asymmetry")),
    "hydroxyl_CO_shift_A": dict.fromkeys(("no_neighbour", "one_neighbour", "crowded")),
}


def outside_fit_notice(counts: dict[str, int]) -> str:
    """What to tell the user about the bonds of each class that no molecule of the fit has; may be empty."""
    parts = []
    kept = [f"{counts[c]} bond(s) {text}" for c, text in OUTSIDE_FIT.items() if c in counts]
    if kept:
        parts.append("outside the fit of the bond rule, kept at the values of the atom types: " + "; ".join(kept))
    if LACTONE_CH2 in counts:
        parts.append(f"Also outside the fit: {counts[LACTONE_CH2]} bond(s) between a ring carbon and the CH2 of a "
                     "lactone, given the shift of other sp3-aromatic bonds")
    weak = [g for g in ("phenol", "ether", "lactone") if f"group:{g}" in counts]
    if weak:
        parts.append(f"The charges of {', '.join(weak)} bind water too weakly")
    if "group:lactol" in counts:
        parts.append("The lactol terms are provisional, and its charges bind water too weakly in TIP3P")
    return ". ".join(parts)


def _unique(pairs):
    out = dict(pairs)
    if len(out) != len(pairs):
        raise ValueError("Duplicate key in the bond rule")
    return out


def parse_bond_rule(raw: bytes | str | dict[str, Any]) -> dict[str, Any]:
    """Read a rule; every number must be there, finite, and nothing else may be."""
    rule = raw if isinstance(raw, dict) else json.loads(raw, object_pairs_hook=_unique)
    if not isinstance(rule, dict) or rule.get("rule") != "huckel_bond_order_v1":
        raise ValueError("Unknown bond rule; this version knows 'huckel_bond_order_v1'")

    def check(where, table, keys):
        if not isinstance(table, dict) or set(table) != set(keys):
            raise ValueError(f"Bond rule: {where} must hold exactly {sorted(keys)}")
        return table

    for section, shape in _SHAPE.items():
        table = check(section, rule.get(section), shape)
        for key, inner in shape.items():
            values = [table[key]] if inner is None else check(f"{section}.{key}", table[key], inner).values()
            for value in values:
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                    raise ValueError(f"Bond rule: {section}.{key} is not a finite number")
    if rule["aromatic_CC"]["kT_beta"] <= 0 or any(v["k_factor"] <= 0 for v in rule["epoxide_CC"].values()):
        raise ValueError("Bond rule: kT_beta and every k_factor must be positive")
    if set(rule) - set(_SHAPE) - {"rule", "status", "source"}:
        raise ValueError(f"Bond rule: unknown entries {sorted(set(rule) - set(_SHAPE) - {'rule', 'status', 'source'})}")
    return rule


def _components(n: int, neighbours: list[list[int]]) -> list[list[int]]:
    seen, out = [False] * n, []
    for start in range(n):
        if seen[start]:
            continue
        seen[start], queue, part = True, deque([start]), []
        while queue:
            i = queue.popleft()
            part.append(i)
            for j in neighbours[i]:
                if not seen[j]:
                    seen[j] = True
                    queue.append(j)
        out.append(part)
    return out


def _winding(n: int, edges: list[tuple[int, int]], images: np.ndarray) -> np.ndarray:
    """Images after moving every atom next to its neighbours: non-zero only where the network is infinite."""
    adjacency: list[list[tuple[int, int, int]]] = [[] for _ in range(n)]
    for e, (i, j) in enumerate(edges):
        adjacency[i].append((j, e, 1))
        adjacency[j].append((i, e, -1))
    shift = np.zeros((n, images.shape[1]), int)
    seen = [False] * n
    for start in range(n):
        if seen[start]:
            continue
        seen[start], queue = True, deque([start])
        while queue:
            i = queue.popleft()
            for j, e, sign in adjacency[i]:
                if not seen[j]:
                    seen[j] = True
                    shift[j] = shift[i] + sign * images[e]
                    queue.append(j)
    pairs = np.asarray(edges, int).reshape(-1, 2)
    return images + shift[pairs[:, 0]] - shift[pairs[:, 1]]


def _layers(neighbours: list[list[int]]) -> list[list[int]]:
    """Shells of equal graph distance from an atom at the end of a connected graph.

    A bond joins atoms of one shell or of two consecutive shells, so the pi Hamiltonian is block
    tridiagonal. No bond inside a shell means that the network is alternant (bipartite).
    """
    best: list[list[int]] = []
    start = 0
    for _ in range(4):  # from the far end of the previous attempt, while the work decreases
        seen, shells = {start}, [[start]]
        while shells[-1]:
            shells.append([])
            for i in shells[-2]:
                for j in neighbours[i]:
                    if j not in seen:
                        seen.add(j)
                        shells[-1].append(j)
        shells.pop()
        if best and sum(len(s) ** 3 for s in shells) >= sum(len(s) ** 3 for s in best):
            break
        best, start = shells, min(shells[-1], key=lambda i: (len(neighbours[i]), i))
    return best


def _fermi_poles(reach: float) -> tuple[np.ndarray, np.ndarray]:
    """``z, r`` with ``1/(1 + exp(x)) = 1/2 - sum(r * 2x / (x^2 + z^2))`` within 1e-10 for ``|x| <= reach``.

    Partial fractions of the continued fraction of the Fermi function:
    T. Ozaki, Phys. Rev. B 75, 035123 (2007), doi:10.1103/PhysRevB.75.035123.
    """
    k = np.arange(1, 2 * max(12, math.ceil(reach / 4)))
    side = np.diag(0.5 / np.sqrt(4.0 * k**2 - 1), 1)
    values, vectors = np.linalg.eigh(side + side.T)
    positive = values > 0
    return 1 / values[positive], (vectors[0, positive] / (2 * values[positive])) ** 2


class _LayeredBlock:
    """Bond orders of a large connected network from its resolvent, without eigenvectors.

    The Fermi function is a sum over poles, and each pole needs only the elements of
    ``(H - z)^-1`` on atoms and bonds. Block elimination along the shells of ``_layers`` gives them
    without truncation: time grows as atoms x (shell size)^2 and memory as atoms x shell size.
    """

    def __init__(self, neighbours, i, j, phase, kT):
        self.kT, self.reach = kT, max(map(len, neighbours))  # no level lies beyond the highest degree
        layers = _layers(neighbours)
        n = len(neighbours)
        layer, place = np.zeros(n, int), np.zeros(n, int)
        for q, atoms in enumerate(layers):
            layer[atoms], place[atoms] = q, np.arange(len(atoms))
        self.n, self.sizes = n, [len(atoms) for atoms in layers]
        self.alternant = bool(np.all(layer[i] != layer[j]))
        self.forward = layer[i] <= layer[j]  # edges are stored from the lower shell to the upper one
        low = np.where(self.forward, i, j)
        high = np.where(self.forward, j, i)
        value = np.where(self.forward, -phase, -np.conj(phase))
        self.inside, self.across, self.links = [], [], []
        order = np.argsort(layer[low], kind="stable")
        bounds = np.searchsorted(layer[low][order], np.arange(len(layers) + 1))
        for q, size in enumerate(self.sizes):
            mine = order[bounds[q] : bounds[q + 1]]
            same = layer[high[mine]] == q
            here, up = mine[same], mine[~same]
            block = np.zeros((size, size), phase.dtype)
            np.add.at(block, (place[low[here]], place[high[here]]), value[here])
            self.inside.append((here, place[low[here]], place[high[here]], block + np.conj(block.T)))
            a, b, v = place[low[up]], place[high[up]], value[up]
            self.across.append((up, a, b))
            if q + 1 < len(layers):  # bonds of each atom of the next shell with this one, padded with zeros
                rank = np.zeros(len(b), int)
                seen: Counter = Counter()
                for e, atom in enumerate(b.tolist()):
                    rank[e] = seen[atom]
                    seen[atom] += 1
                index = np.zeros((rank.max() + 1, self.sizes[q + 1]), int)
                weight = np.zeros(index.shape, phase.dtype)
                index[rank, b], weight[rank, b] = a, v
                self.links.append((index, weight))

    def solve(self, mu: float) -> tuple[float, np.ndarray]:
        """Electrons, and the density matrix element of each edge for one spin."""
        z, residues = _fermi_poles((self.reach + abs(mu)) / self.kT)
        z = z * self.kT
        complex_needed = not self.alternant or np.iscomplexobj(self.inside[0][3])
        room = sum(s * s for s in self.sizes) * (16 if complex_needed else 8)
        step = max(1, int(SOLVER_MEMORY_BYTES // room))
        electrons, element = float(self.n), np.zeros(len(self.forward), self.inside[0][3].dtype)
        for first in range(0, len(z), step):
            part = slice(first, first + step)
            trace, pairs = self._resolvent(mu, z[part], residues[part])
            electrons -= 4 * self.kT * trace
            element -= self.kT * pairs
        return electrons, np.where(self.forward, element, np.conj(element))

    def _resolvent(self, mu, z, residues):
        def right(g, link):  # g @ H(shell, next shell)
            return sum(g[:, :, index] * weight for index, weight in zip(*link, strict=True))

        def left(g, link):  # H(next shell, shell) @ g
            return sum(g[:, index, :] * np.conj(weight)[:, None] for index, weight in zip(*link, strict=True))

        # An alternant network at mu = 0: scaling one sublattice by i turns H - iz into a matrix that
        # is Hermitian, and real where H is, with -z and +z on the diagonal of the two sublattices.
        # The elements between bonded atoms do not change.
        real = self.alternant and mu == 0
        kept, previous = [], None
        for q, (_, _, _, block) in enumerate(self.inside):
            diagonal = (z if q % 2 else -z) if real else -mu - 1j * z
            matrix = block + diagonal[:, None, None] * np.eye(len(block))
            if q:
                matrix = matrix - left(right(previous, self.links[q - 1]), self.links[q - 1])
            previous = np.linalg.inv(matrix)
            kept.append(previous)

        trace, pairs = 0.0, np.zeros(len(self.forward), self.inside[0][3].dtype)
        real_h = not np.iscomplexobj(pairs)

        def add(edges, one, other):  # G(z) + G(z)^dagger; both are symmetric when H is real
            total = residues @ (one + np.conj(other))
            pairs[edges] = total.real if real_h else total

        g = None
        for q in reversed(range(len(self.sizes))):
            if g is None:
                g = kept.pop()
            else:
                edges, a, b = self.across[q]
                alone = kept.pop()
                out, back = right(alone, self.links[q]), left(alone, self.links[q])
                product = out @ g
                add(edges, -product[:, a, b], -np.einsum("pek,pke->pe", g[:, b, :], back[:, :, a]))
                g = alone + product @ back
            edges, a, b, _ = self.inside[q]
            if len(edges):
                add(edges, g[:, a, b], g[:, b, a])
            if not real:
                trace += float(residues @ np.einsum("pkk->p", g).real)
        return trace, pairs


def huckel_bond_orders(
    n: int,
    edges: list[tuple[int, int]],
    images: np.ndarray | None = None,
    lengths: tuple[float, ...] = (),
    *,
    kT: float = 0.05,
    mesh_length: float = K_MESH_LENGTH_A,
) -> np.ndarray:
    """Pi bond order of each edge of one molecule: alpha = 0, beta = -1, one electron per carbon.

    ``images`` and ``lengths`` describe the cell of a covalently periodic network. The occupation is
    Fermi-Dirac at ``kT`` (units of |beta|), with one chemical potential for the whole molecule.
    """
    if not edges:
        return np.zeros(0)
    image = np.zeros((len(edges), 1), int) if images is None else np.asarray(images, int)
    size = np.ones(image.shape[1]) if images is None else np.asarray(lengths, float)
    image = _winding(n, edges, image)
    neighbours: list[list[int]] = [[] for _ in range(n)]
    for i, j in edges:
        neighbours[i].append(j)
        neighbours[j].append(i)

    layered = []  # (weight, solver, edge numbers, phases) of the blocks too large for ``states``
    states = []  # (weight, energies, vectors, edge numbers, i, j, phases)
    block_of = np.zeros(n, int)
    blocks = _components(n, neighbours)
    local = np.zeros(n, int)
    for b, part in enumerate(blocks):
        block_of[part] = b
        local[part] = np.arange(len(part))
    pairs = np.asarray(edges, int)
    for b, part in enumerate(blocks):
        numbers = np.flatnonzero(block_of[pairs[:, 0]] == b)
        i, j, r = local[pairs[numbers, 0]], local[pairs[numbers, 1]], image[numbers]
        mesh = [max(1, math.ceil(mesh_length / s)) if r[:, d].any() else 1 for d, s in enumerate(size)]
        weights: Counter = Counter()
        for k in np.ndindex(*mesh):  # k and -k give the same bond orders
            weights[min(k, tuple(-q % m for q, m in zip(k, mesh, strict=True)))] += 1 / math.prod(mesh)
        for k, weight in weights.items():
            phase = np.exp(2j * np.pi * (r @ (np.array(k) / mesh)))
            if np.allclose(phase.imag, 0, atol=1e-12):
                phase = phase.real
            if len(part) > DENSE_LIMIT:
                near = [[int(local[q]) for q in neighbours[p]] for p in part]
                layered.append((weight, _LayeredBlock(near, i, j, phase, kT), numbers, phase))
                continue
            h = np.zeros((len(part), len(part)), phase.dtype)
            np.add.at(h, (i, j), -phase)
            np.add.at(h, (j, i), -np.conj(phase))
            energies, vectors = np.linalg.eigh(h)
            states.append((weight, energies, vectors, numbers, i, j, phase))

    def filling(mu):
        return [1 / (1 + np.exp(np.clip((s[1] - mu) / kT, -700, 700))) for s in states]

    order = np.zeros(len(edges))
    if layered:
        from scipy.optimize import brentq

        found: dict[float, list[np.ndarray]] = {}

        def excess(mu):
            results = [solver.solve(mu) for _, solver, _, _ in layered]
            found[mu] = [element for _, element in results]
            electrons = 2 * sum(s[0] * f.sum() for s, f in zip(states, filling(mu), strict=True))
            return electrons + sum(s[0] * count for s, (count, _) in zip(layered, results, strict=True)) - n

        mu, at_zero = 0.0, excess(0.0)  # an alternant molecule stops here
        if abs(at_zero) > 1e-9 * n:
            side = -math.copysign(0.02, at_zero)
            while excess(side) * at_zero > 0:
                mu, side = side, 2 * side
            mu = brentq(excess, mu, side, xtol=1e-9)
            if mu not in found:
                excess(mu)
        for (weight, _, numbers, phase), element in zip(layered, found[mu], strict=True):
            order[numbers] += 2 * weight * np.real(element * np.conj(phase))
    else:
        low, high = -4.0, 4.0
        for _ in range(100):
            mu = (low + high) / 2
            electrons = 2 * sum(s[0] * f.sum() for s, f in zip(states, filling(mu), strict=True))
            if abs(electrons - n) < 1e-11 * n:
                break
            low, high = (mu, high) if electrons < n else (low, mu)
    for (weight, _, v, numbers, i, j, phase), f in zip(states, filling(mu), strict=True):
        order[numbers] += 2 * weight * np.real(np.einsum("ek,k,ek->e", v[i], f, np.conj(v[j])) * np.conj(phase))
    return order


def bond_adjustments(
    elements: list[str],
    atom_types: list[str],
    bonds: list[tuple[int, int, tuple[int, ...]]],
    rule: dict[str, Any],
    *,
    cell_lengths: tuple[float, ...] = (1.0, 1.0, 1.0),
) -> list[tuple[str, float, float]]:
    """``(class, r0 shift in A, K factor)`` for each bond ``(i, j, image)``, in the given order."""
    n = len(elements)
    adj: list[list[int]] = [[] for _ in range(n)]
    for i, j, _ in bonds:
        adj[i].append(j)
        adj[j].append(i)
    carbon = [e == "C" for e in elements]
    oxygen = [e == "O" for e in elements]
    sp3 = [carbon[i] and len(adj[i]) == 4 for i in range(n)]
    oxygenated = [sp3[i] and any(oxygen[k] for k in adj[i]) for i in range(n)]
    aromatic = [t in AROMATIC_TYPES for t in atom_types]
    group = [next((g for g, types in GROUP_TYPES.items() if t in types), None) for t in atom_types]
    partner: dict[int, int] = {}
    for o in range(n):
        if oxygen[o] and len(adj[o]) == 2:
            a, b = adj[o]
            if carbon[a] and carbon[b] and b in adj[a]:
                partner[a], partner[b] = b, a

    edge_epoxide = {c for c, p in partner.items() if any(elements[k] == "H" for k in adj[c] + adj[p])}

    def neighbours(c, other=None):
        return sum(oxygenated[k] for k in adj[c] if k != other)

    def oxygen_near(i, j):
        seen, front = {i, j}, {i, j}
        for _ in range(3):
            front = {k for c in front for k in adj[c] if carbon[k]} - seen
            seen |= front
        return any(oxygenated[k] for k in seen - {i, j})

    level = ("no_neighbour", "one_neighbour", "crowded")
    sp3_shift, co, oh = rule["sp3_CC_shift_A"], rule["epoxide_CO_shift_A"], rule["hydroxyl_CO_shift_A"]
    out: list[tuple[str, float, float]] = [("type", 0.0, 1.0)] * len(bonds)
    pi_bonds = []
    kept = set()
    for number, (i, j, _) in enumerate(bonds):
        if aromatic[i] and aromatic[j]:
            pi_bonds.append(number)
        if (group[i] or group[j]) and "H" not in (elements[i], elements[j]):
            kept.add(number)
            if {atom_types[i], atom_types[j]} in ({"g8", "ga"}, {"g8", "gb"}):
                out[number] = (LACTONE_CH2, sp3_shift["sp3-sp2"], 1.0)
            else:
                out[number] = ("group:" + next(g for g in GROUP_TYPES if g in (group[i], group[j])), 0.0, 1.0)
        elif carbon[i] and carbon[j]:
            if partner.get(i) == j and i in edge_epoxide:
                out[number] = (EDGE_EPOXIDE, 0.0, 1.0)
            elif partner.get(i) == j:
                count = neighbours(i, j) + neighbours(j, i)
                key = level[min(2, count)] if count else "isolated_oxygen_near" if oxygen_near(i, j) else "isolated"
                term = rule["epoxide_CC"][key]
                out[number] = (f"epoxide_CC:{key}", term["r0_shift_A"], term["k_factor"])
            elif sp3[i] and sp3[j]:
                out[number] = ("sp3_CC:sp3-sp3", sp3_shift["sp3-sp3"], 1.0)
            elif (sp3[i] and aromatic[j]) or (sp3[j] and aromatic[i]):
                key = "epoxide-sp2" if (i if sp3[i] else j) in partner else "sp3-sp2"
                out[number] = (f"sp3_CC:{key}", sp3_shift[key], 1.0)
            elif sp3[i] != sp3[j] and any(oxygen[k] and len(adj[k]) == 1 for k in adj[j if sp3[i] else i]):
                out[number] = (CARBONYL, 0.0, 1.0)
        elif (carbon[i] and oxygen[j]) or (carbon[j] and oxygen[i]):
            c, o = (i, j) if carbon[i] else (j, i)
            if c in edge_epoxide and o in adj[partner[c]]:
                out[number] = (EDGE_EPOXIDE, 0.0, 1.0)
            elif c in partner and o in adj[partner[c]]:
                tilt = int(np.sign(neighbours(c, partner[c]) - neighbours(partner[c], c)))
                name = {-1: "fewer_neighbours", 0: "equal", 1: "more_neighbours"}[tilt]
                out[number] = (f"epoxide_CO:{name}", co["common"] + tilt * co["asymmetry"], 1.0)
            elif sp3[c] and any(elements[k] == "H" for k in adj[o]):
                key = level[min(2, neighbours(c))]
                out[number] = (f"hydroxyl_CO:{key}", oh[key], 1.0)

    # Bond orders, one covalent molecule at a time: a second sheet in the box changes nothing.
    arom = rule["aromatic_CC"]
    molecule = np.zeros(n, int)
    for m, part in enumerate(_components(n, adj)):
        molecule[part] = m
    for m in sorted({int(molecule[bonds[b][0]]) for b in pi_bonds}):
        mine = [b for b in pi_bonds if molecule[bonds[b][0]] == m]
        index = {a: q for q, a in enumerate(i for i in range(n) if aromatic[i] and molecule[i] == m)}
        order = huckel_bond_orders(
            len(index),
            [(index[bonds[b][0]], index[bonds[b][1]]) for b in mine],
            np.array([bonds[b][2] for b in mine], int),
            cell_lengths,
            kT=arom["kT_beta"],
        )
        for b, p in zip(mine, order, strict=True):
            if b in kept:
                continue
            out[b] = ("aromatic_CC", arom["offset_A"] + arom["slope_A"] * (float(p) - arom["reference_order"]), 1.0)
    return out
