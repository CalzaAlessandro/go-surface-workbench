"""Bonded assignment under changes of labels that leave the molecule unchanged.

Atom order, bond order, bond direction, atom IDs and any valid colouring of the epoxide units
describe the same chemistry. The patch presets must be independent of all of them. The released
presets are frozen: two angle classes depend on the colouring and their single improper quartets
depend on writer order, kept here as ``xfail(strict=True)``.
"""

import copy
import math
import random

import numpy as np
import pytest

from go_builder import periodic_topology as writer
from go_builder.build import build_sheet

COLOURS = ("gx", "gy", "gz", "ge")
RELEASED = ("gaff2_v3", "gaff2_v3.1", "gaff2_v3.2")
PATCHED = ("gaff2_v3.0.1", "gaff2_v3.1.1", "gaff2_v3.2.1")
PRESETS = RELEASED + PATCHED
ASSIGNERS = {preset: name for presets in (RELEASED, PATCHED) for preset, name in
             zip(presets, ("assign_gaff2_v3", "assign_gaff2_v31", "assign_gaff2_v32"), strict=True)}
EDGE_GROUPS = {"phenol": 3, "ether": 1, "lactone": 1, "OH": 6, "epoxide": 6, "COO": 2}
LACTOL_GROUPS = {"lactol": 3, "OH": 6, "epoxide": 6, "COO": 2, "carbonyl": 2}
SPECS = {
    "finite": {"nx": 8, "ny": 8, "groups": {"epoxide": 20, "OH": 10}, "seed": 3, "clar": False},
    "periodic": {"lx_nm": 2.5, "ly_nm": 2.5, "pbc": [True, True, False], "vacuum": 40.0,
                 "groups": {"epoxide": 20, "OH": 8}, "seed": 5, "clar": False},
    "edges": {"nx": 9, "ny": 9, "groups": EDGE_GROUPS, "seed": 4, "clar": False},
    "lactol": {"nx": 9, "ny": 9, "groups": LACTOL_GROUPS, "seed": 2, "clar": False},
    # its 2x and 3x replicas are coloured differently from the cell
    "dense_periodic": {"lx_nm": 2.5, "ly_nm": 2.5, "pbc": [True, True, False], "vacuum": 40.0,
                       "groups": {"epoxide": 30}, "seed": 4, "clar": False},
}
CASES = [(preset, name) for preset in PRESETS for name in ("finite", "periodic")] + [
    (preset, name) for preset, name in
    (("gaff2_v3.1", "edges"), ("gaff2_v3.2", "edges"), ("gaff2_v3.2", "lactol"),
     ("gaff2_v3.1.1", "edges"), ("gaff2_v3.2.1", "edges"), ("gaff2_v3.2.1", "lactol"))]
FROZEN_ANGLE = "frozen released preset: angle rows differ with the colour labels"
FROZEN_IMPROPER = "frozen released preset: the improper quartet follows writer order"


def _presets(frozen_reason):
    """All presets; the released ones are expected to fail."""
    defect = pytest.mark.xfail(strict=True, raises=AssertionError, reason=frozen_reason)
    return [pytest.param(p, marks=defect) for p in RELEASED] + list(PATCHED)


def _model(name, noise_A=0.05):
    model = build_sheet(SPECS[name])
    rng = random.Random(11)
    for atom in model["atoms"]:
        atom["position"] = [x + rng.gauss(0.0, noise_A) for x in atom["position"]]
    return model


# ----------------------------------------------------------------------------- interventions
def _shuffle_atoms(model, rng):
    rng.shuffle(model["atoms"])
    return {a["id"]: a["id"] for a in model["atoms"]}


def _shuffle_bonds(model, rng):
    rng.shuffle(model["bonds"])
    return {a["id"]: a["id"] for a in model["atoms"]}


def _reverse_bonds(model, rng):
    for bond in model["bonds"]:
        if rng.random() < 0.5:
            bond["a"], bond["b"] = bond["b"], bond["a"]
            if "image" in bond:
                bond["image"] = [-s for s in bond["image"]]
    return {a["id"]: a["id"] for a in model["atoms"]}


def _relabel_ids(model, rng):
    old = [a["id"] for a in model["atoms"]]
    new = rng.sample(old, len(old))
    table = dict(zip(old, new))
    for atom in model["atoms"]:
        atom["id"] = table[atom["id"]]
    for bond in model["bonds"]:
        bond["a"], bond["b"] = table[bond["a"]], table[bond["b"]]
    return {new_id: old_id for old_id, new_id in table.items()}


def _all_labels(model, rng):
    _shuffle_atoms(model, rng)
    _shuffle_bonds(model, rng)
    _reverse_bonds(model, rng)
    return _relabel_ids(model, rng)


INTERVENTIONS = {"atom_order": _shuffle_atoms, "bond_order": _shuffle_bonds,
                 "bond_direction": _reverse_bonds, "atom_ids": _relabel_ids, "all": _all_labels}


# ------------------------------------------------------------------------------- observation
def _bond_vector(model, pos):
    """Return vector(i, j) between bonded atoms, using the image stored on the bond."""
    cell = np.asarray(model["cell"], dtype=float) if any(model.get("pbc", [])) else np.zeros((3, 3))
    images = {}
    for bond in model["bonds"]:
        shift = np.asarray(bond.get("image", [0, 0, 0]), dtype=float) @ cell
        images[(bond["a"], bond["b"])] = shift
        images[(bond["b"], bond["a"])] = -shift
    return lambda i, j: pos[j] + images[(i, j)] - pos[i]


def _improper_energy(vector, path, k, per, phase_deg):
    a, b, c, d = path
    pa, pb, pc, pd = vector(c, a), vector(c, b), np.zeros(3), vector(c, d)
    b0, b1, b2 = pa - pb, pc - pb, pd - pc
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    phi = math.atan2(float(np.cross(b1, v) @ w), float(v @ w))
    return k * (1.0 + math.cos(per * phi - math.radians(phase_deg)))


def _observe(model, preset, back=None):
    """Assigned terms keyed by atom ID; ``back`` maps current IDs to reference IDs."""
    parm, assigned, _ = writer.build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    current = [a["id"] for a in assigned["atoms"]]
    back = back or {i: i for i in current}
    ids = [back[i] for i in current]
    pos = {back[a["id"]]: np.asarray(a["position"], dtype=float) for a in model["atoms"]}
    renamed = {"cell": model.get("cell"), "pbc": model.get("pbc", []),
               "bonds": [{**b, "a": back[b["a"]], "b": back[b["b"]]} for b in model["bonds"]]}
    vector = _bond_vector(renamed, pos)
    types = {i: atom.type for i, atom in zip(ids, parm.atoms)}
    atoms = {i: ("E" if a.type in COLOURS else a.type, a.charge, a.mass, a.rmin, a.epsilon)
             for i, a in zip(ids, parm.atoms)}
    bonds = {frozenset((ids[b.atom1.idx], ids[b.atom2.idx])): (b.type.k, b.type.req) for b in parm.bonds}
    angles = {}
    for term in parm.angles:
        a, b, c = (ids[x.idx] for x in (term.atom1, term.atom2, term.atom3))
        angles[(min(a, c), b, max(a, c))] = (term.type.k, term.type.theteq)
    propers, pairs14, impropers = {}, {}, {}
    for term in parm.dihedrals:
        path = tuple(ids[x.idx] for x in (term.atom1, term.atom2, term.atom3, term.atom4))
        coeff = (term.type.phi_k, term.type.per, term.type.phase)
        if term.improper:
            entry = impropers.setdefault(path[2], {"coeff": [], "energy": 0.0})
            entry["coeff"] = sorted([*entry["coeff"], coeff])
            entry["energy"] += _improper_energy(vector, path, *coeff)
        else:
            propers.setdefault(min(path, path[::-1]), []).append(coeff)
            if not term.ignore_end:
                pairs14[frozenset((path[0], path[3]))] = (term.type.scee, term.type.scnb)
    propers = {path: sorted(terms) for path, terms in propers.items()}
    return {"types": types, "atoms": atoms, "bonds": bonds, "angles": angles,
            "propers": propers, "pairs14": pairs14, "impropers": impropers}


def _colour_class(obs, key):
    """Name the two angle classes whose rows depend on colour, else None."""
    ends = (obs["types"][key[0]], obs["types"][key[2]])
    centre = obs["types"][key[1]]
    if not all(t in COLOURS for t in ends):
        return None
    if centre == "ga":
        return "epoxide-ga-epoxide"
    # three different epoxide units: the centre differs from both ends
    if centre in COLOURS and centre not in ends:
        return "three-unit epoxide carbons"
    return None


def _assert_label_independent_terms(reference, other):
    assert reference["atoms"].keys() == other["atoms"].keys()
    for i, values in reference["atoms"].items():
        assert values[0] == other["atoms"][i][0]
        assert values[1:] == pytest.approx(other["atoms"][i][1:], abs=1e-9)
    for name in ("bonds", "propers", "pairs14"):
        assert reference[name] == other[name], name


# ------------------------------------------------------------------------------- recolouring
def _epoxide_units(model, types):
    neighbours = {}
    for bond in model["bonds"]:
        neighbours.setdefault(bond["a"], []).append(bond["b"])
        neighbours.setdefault(bond["b"], []).append(bond["a"])
    units = {o: tuple(sorted(j for j in neighbours[o] if types[j] in COLOURS))
             for o, t in types.items() if t == "gp"}
    owner = {c: o for o, carbons in units.items() for c in carbons}
    adjacent = {o: {owner[j] for c in carbons for j in neighbours[c] if j in owner} - {o}
                for o, carbons in units.items()}
    return units, owner, adjacent


def _random_colouring(adjacent, rng):
    for _ in range(200):
        colour = {}
        for unit in rng.sample(sorted(adjacent), len(adjacent)):
            free = [c for c in COLOURS if c not in {colour.get(v) for v in adjacent[unit]}]
            if not free:
                break
            colour[unit] = rng.choice(free)
        if len(colour) == len(adjacent):
            return colour
    raise AssertionError("no valid recolouring found")


def _observe_recoloured(monkeypatch, model, preset, units, colour):
    name = ASSIGNERS[preset]
    original = getattr(writer, name)

    def recoloured(*args, **kwargs):
        assigned = original(*args, **kwargs)
        wanted = {c: colour[o] for o, carbons in units.items() if o in colour for c in carbons}
        for atom in assigned["atoms"]:
            if atom["id"] in wanted:
                atom["atom_type"] = wanted[atom["id"]]
        return assigned

    with monkeypatch.context() as patch:
        patch.setattr(writer, name, recoloured)
        return _observe(model, preset)


# ----------------------------------------------------------- terms that are already invariant
@pytest.mark.parametrize("preset,name", CASES)
@pytest.mark.parametrize("intervention", sorted(INTERVENTIONS))
def test_labels_do_not_change_charges_lj_bonds_propers_or_other_angles(preset, name, intervention):
    model = _model(name)
    reference = _observe(model, preset)
    changed = copy.deepcopy(model)
    back = INTERVENTIONS[intervention](changed, random.Random(1))
    other = _observe(changed, preset, back)
    _assert_label_independent_terms(reference, other)
    assert reference["angles"].keys() == other["angles"].keys()
    for key, row in reference["angles"].items():
        if preset in PATCHED or _colour_class(reference, key) is None:
            assert other["angles"][key] == row, key
    # which atoms form an improper quartet may change (see below), its coefficients may not
    assert {c: t["coeff"] for c, t in reference["impropers"].items()} == {
        c: t["coeff"] for c, t in other["impropers"].items()}


@pytest.mark.parametrize("preset,name", CASES)
def test_valid_recolouring_touches_at_most_the_two_released_angle_classes(monkeypatch, preset, name):
    model = _model(name)
    reference = _observe(model, preset)
    units, _, adjacent = _epoxide_units(model, reference["types"])
    assert units
    rng = random.Random(2)
    for _ in range(3):
        other = _observe_recoloured(monkeypatch, model, preset, units, _random_colouring(adjacent, rng))
        _assert_label_independent_terms(reference, other)
        for key, row in reference["angles"].items():
            if preset in PATCHED or (
                    _colour_class(reference, key) is None and _colour_class(other, key) is None):
                assert other["angles"][key] == row, key


@pytest.mark.parametrize("preset", PRESETS)
def test_planar_pristine_improper_energy_does_not_depend_on_atom_order(preset):
    model = build_sheet({"nx": 3, "ny": 3, "seed": 1})
    for atom in model["atoms"]:  # the constructed geometry puts some edge H out of the plane
        atom["position"][2] = 0.0
    changed = copy.deepcopy(model)
    _shuffle_atoms(changed, random.Random(1))
    for obs in (_observe(model, preset), _observe(changed, preset)):
        assert obs["impropers"]
        assert max(abs(t["energy"]) for t in obs["impropers"].values()) < 1e-10


# ------------------------------------------------------------------------- known dependences
def _recoloured_end(monkeypatch, preset, wanted_class):
    """Recolour one end unit of an angle so that its two ends go from equal to different colour,
    or back, keeping the colouring valid."""
    model = _model("finite")
    reference = _observe(model, preset)
    units, owner, adjacent = _epoxide_units(model, reference["types"])
    for key in sorted(reference["angles"]):
        if _colour_class(reference, key) != wanted_class:
            continue
        first, last = owner[key[0]], owner[key[2]]
        same = reference["types"][key[0]] == reference["types"][key[2]]
        colour = {o: reference["types"][c[0]] for o, c in units.items()}
        taken = {colour[v] for v in adjacent[last]}
        if same:
            options = [c for c in COLOURS if c not in taken and c != colour[first]]
        else:
            options = [colour[first]] if colour[first] not in taken else []
        if options:
            colour[last] = options[0]
            return key, reference, _observe_recoloured(monkeypatch, model, preset, units, colour)
    pytest.fail(f"fixture has no recolourable {wanted_class} angle")


@pytest.mark.parametrize("preset", _presets(FROZEN_ANGLE))
@pytest.mark.parametrize("angle_class", ["three-unit epoxide carbons", "epoxide-ga-epoxide"])
def test_angle_between_separate_epoxides_does_not_depend_on_colour(monkeypatch, preset, angle_class):
    key, reference, other = _recoloured_end(monkeypatch, preset, angle_class)
    assert other["angles"][key] == reference["angles"][key]


@pytest.mark.parametrize("preset", _presets(FROZEN_IMPROPER))
def test_improper_energy_does_not_depend_on_atom_order(preset):
    model = build_sheet({"nx": 2, "ny": 2, "seed": 1})
    by_id = {a["id"]: a for a in model["atoms"]}
    by_id[6]["position"][0] += 0.10
    by_id[6]["position"][2] += 0.25
    by_id[17]["position"][2] += 0.20
    swapped = copy.deepcopy(model)
    rows = {a["id"]: i for i, a in enumerate(swapped["atoms"])}
    i, j = rows[3], rows[6]
    swapped["atoms"][i], swapped["atoms"][j] = swapped["atoms"][j], swapped["atoms"][i]
    reference, other = _observe(model, preset), _observe(swapped, preset)
    _assert_label_independent_terms(reference, other)
    for centre, term in reference["impropers"].items():
        assert other["impropers"][centre]["energy"] == pytest.approx(term["energy"], abs=1e-8), centre


@pytest.mark.parametrize("preset", _presets(FROZEN_IMPROPER))
def test_improper_energy_does_not_depend_on_epoxide_colour(monkeypatch, preset):
    model = _model("finite")
    reference = _observe(model, preset)
    units, _, adjacent = _epoxide_units(model, reference["types"])
    rng = random.Random(4)
    for _ in range(5):
        other = _observe_recoloured(monkeypatch, model, preset, units, _random_colouring(adjacent, rng))
        for centre, term in reference["impropers"].items():
            assert other["impropers"][centre]["energy"] == pytest.approx(term["energy"], abs=1e-8), centre


# ------------------------------------------------------------------------- periodic supercell
def _replicate(model, copies, axis=0):
    """Repeat a periodic model along one lattice vector."""
    big = copy.deepcopy(model)
    cell = np.asarray(model["cell"], dtype=float)
    span = max(a["id"] for a in model["atoms"]) + 1
    big["cell"][axis] = (cell[axis] * copies).tolist()
    if "formal_charge" in big["metadata"]:
        big["metadata"]["formal_charge"] *= copies
    big["atoms"], big["bonds"], back = [], [], {}
    for n in range(copies):
        for atom in model["atoms"]:
            clone = copy.deepcopy(atom)
            clone["id"] = atom["id"] + n * span
            clone["resid"] = atom["resid"] + n * (max(a["resid"] for a in model["atoms"]) + 1)
            clone["position"] = (np.asarray(atom["position"]) + n * cell[axis]).tolist()
            big["atoms"].append(clone)
            back[clone["id"]] = (atom["id"], n)
        for bond in model["bonds"]:
            image = list(bond.get("image", [0, 0, 0]))
            wraps, target = divmod(n + image[axis], copies)
            image[axis] = wraps
            big["bonds"].append({**bond, "a": bond["a"] + n * span, "b": bond["b"] + target * span,
                                 "image": image})
    return big, back


def _supercell_pair(preset, copies, name="periodic"):
    model = _model(name)
    base = _observe(model, preset)
    big, back = _replicate(model, copies)
    return base, _observe(big, preset), back


@pytest.mark.parametrize("preset", PRESETS)
@pytest.mark.parametrize("copies", [2, 3])
def test_supercell_repeats_charges_bonds_and_propers(preset, copies):
    base, big, back = _supercell_pair(preset, copies, "dense_periodic")
    for i, values in big["atoms"].items():
        assert values[0] == base["atoms"][back[i][0]][0]
        assert values[1:] == pytest.approx(base["atoms"][back[i][0]][1:], abs=1e-9)
    for key, row in big["bonds"].items():
        assert row == base["bonds"][frozenset(back[i][0] for i in key)]
    assert len(big["bonds"]) == copies * len(base["bonds"])
    for path, terms in big["propers"].items():
        original = tuple(back[i][0] for i in path)
        assert terms == base["propers"][min(original, original[::-1])]
    assert len(big["propers"]) == copies * len(base["propers"])


@pytest.mark.parametrize("preset", _presets(FROZEN_ANGLE))
def test_supercell_repeats_angles(preset):
    for copies in (2, 3):
        base, big, back = _supercell_pair(preset, copies, "dense_periodic")
        for (a, b, c), row in big["angles"].items():
            a0, b0, c0 = (back[i][0] for i in (a, b, c))
            assert row == base["angles"][(min(a0, c0), b0, max(a0, c0))]


@pytest.mark.parametrize("preset", _presets(FROZEN_IMPROPER))
def test_supercell_repeats_improper_energies(preset):
    for copies in (2, 3):
        base, big, back = _supercell_pair(preset, copies)
        for centre, term in big["impropers"].items():
            assert term["energy"] == pytest.approx(base["impropers"][back[centre][0]]["energy"], abs=1e-8)


@pytest.mark.parametrize("preset", PATCHED)
def test_anionic_pore_invariance(preset):
    """The same physical site receives identical charge in any periodic representation."""
    model = build_sheet(dict(nx=5, ny=8, pbc=[True, True, False], seed=109, clar=True,
                             groups=dict(COO=2, epoxide=2, OH=2),
                             holes=[dict(center=[2.13 * 5, 1.229756 * 8], radius=4.0)]))
    base = _observe(model, preset)
    rng = random.Random(13)
    for axis in (None, 0, 1):
        copies = 1 if axis is None else 2
        other, back = _replicate(model, copies, axis=axis or 0)
        offsets = {}
        for atom in other["atoms"]:
            shift = np.array([rng.randint(-1, 1), rng.randint(-1, 1), 0])
            atom["position"] = (atom["position"] + shift @ other["cell"]).tolist()
            offsets[atom["id"]] = shift
        for bond in other["bonds"]:
            bond["image"] = (bond["image"] + offsets[bond["a"]] - offsets[bond["b"]]).tolist()
        obs = _observe(other, preset, _all_labels(other, rng))
        assert math.fsum(v[1] for v in obs["atoms"].values()) == pytest.approx(-2 * copies, abs=1e-12)
        for i, values in obs["atoms"].items():
            assert values[1] == base["atoms"][back[i][0]][1]
        assert len(obs["angles"]) == copies * len(base["angles"])
        for (i, j, k), row in obs["angles"].items():
            a, b, c = (back[x][0] for x in (i, j, k))
            assert row == base["angles"][min(a, c), b, max(a, c)]
