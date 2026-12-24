"""The numbers each packaged preset writes, frozen, and compared with the parameter source.

``data/preset_numbers.json`` holds five distorted sheets and, for every preset, what the builder
wrote for them before the presets were made to declare their own lattice shift: charges, bond
terms, term counts and energies. The energies come from the evaluator below, not from an engine.
Regenerate it only when a preset is meant to change: ``python tests/test_preset_numbers.py``.

The second half reads the exported Amber, GROMACS, LAMMPS and OpenMM files without the package and
compares every term with the preset's frcmod, read here by a separate parser.
"""

import hashlib
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
import parmed as pmd
import pytest

from go_builder.bond_rules import bond_adjustments, parse_bond_rule
from go_builder.composition import resolve_composition
from go_builder.ff import assign_current_fragments
from go_builder.ff_v3 import BOND_RULE_PRESETS, FORCE_FIELD_PRESETS, _resolve_reference_dir
from go_builder.lammps_export import export_lammps, export_periodic_lammps
from go_builder.periodic_topology import (
    build_v3_parmed_structure,
    export_periodic_amber,
    export_periodic_gromacs,
    export_periodic_openmm,
)
from go_builder.topology import export_gromacs, export_openmm

DATA = Path(__file__).parent / "data" / "preset_numbers.json"
STORED = json.loads(DATA.read_text()) if DATA.is_file() else {"sheets": {}, "numbers": {}}
V30, V31, V32 = (("gaff2_v3", "gaff2_v3.0.1"), ("gaff2_v3.1", "gaff2_v3.1.1"), ("gaff2_v3.2", "gaff2_v3.2.1"))
CANDIDATE = ("gaff2_v4-candidate",)  # one r0 per bond, no lattice shift
SHEETS = {
    "finite_core": V30 + V31 + V32 + CANDIDATE,
    "finite_edge": V31 + V32 + CANDIDATE,
    "finite_lactol": V32 + CANDIDATE,
    "periodic_core": V30 + V31 + V32 + CANDIDATE,
    # a pore with phenol, ether, lactone, lactol and COOH; epoxides and OH on the plane
    "periodic_groups": CANDIDATE,
}
CASES = [(preset, sheet) for sheet, presets in SHEETS.items() for preset in presets]
LATTICE_SHIFT_A = {("ga", "ga"): 0.0195}  # every preset without a bond rule, covalently periodic sheets only
COULOMB = 332.0637  # kcal A / (mol e^2)
KJ = 4.184


def _sheet(name):
    """Full builder model of a stored sheet."""
    raw = STORED["sheets"][name]
    return {
        "schema_version": 1, "name": name, "pbc": raw["pbc"], "cell": raw["cell"], "metadata": {},
        "atoms": [{"id": i, "element": e, "name": name, "resname": resname, "resid": int(resid),
                   "position": xyz, "formal_charge": q, "metadata": {}}
                  for i, (e, (name, resname, resid), xyz, q) in enumerate(zip(
                      raw["elements"], (label.split(":") for label in raw["labels"].split()), raw["xyz"],
                      raw["formal"], strict=True), 1)],
        "bonds": [{"a": a, "b": b, "order": o, "image": s} for a, b, o, s in raw["bonds"]],
    }  # fmt: skip


# ------------------------------------------------------------------------------ frozen numbers
def _energies(parm):
    """Energy terms in kcal/mol; nonbonded over nearest images within half the smallest edge."""
    x = np.asarray(parm.coordinates, dtype=float)
    box = None if parm.box is None else np.asarray(parm.box[:3], dtype=float)
    assert box is None or np.allclose(parm.box[3:], 90.0)

    def delta(i, j):
        d = x[j] - x[i]
        return d if box is None else d - np.rint(d / box) * box

    out = dict.fromkeys(("bond", "angle", "proper", "improper", "lj14", "coulomb14", "lj", "coulomb"), 0.0)
    excluded = set()
    for b in parm.bonds:
        excluded.add(frozenset((b.atom1.idx, b.atom2.idx)))
        out["bond"] += b.type.k * (np.linalg.norm(delta(b.atom1.idx, b.atom2.idx)) - b.type.req) ** 2
    for a in parm.angles:
        excluded.add(frozenset((a.atom1.idx, a.atom3.idx)))
        u, v = delta(a.atom2.idx, a.atom1.idx), delta(a.atom2.idx, a.atom3.idx)
        theta = math.acos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1.0, 1.0))
        out["angle"] += a.type.k * (theta - math.radians(a.type.theteq)) ** 2

    def pair(i, j):
        r = np.linalg.norm(delta(i, j))
        ai, aj = parm.atoms[i], parm.atoms[j]
        s6 = ((ai.rmin + aj.rmin) / r) ** 6
        return math.sqrt(ai.epsilon * aj.epsilon) * (s6 * s6 - 2.0 * s6), COULOMB * ai.charge * aj.charge / r

    for d in parm.dihedrals:
        i, j, k, m = (d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx)
        b0, b1, b2 = -delta(i, j), delta(j, k), delta(k, m)
        b1 = b1 / np.linalg.norm(b1)
        v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
        phi = math.atan2(np.cross(b1, v) @ w, v @ w)
        out["improper" if d.improper else "proper"] += d.type.phi_k * (
            1.0 + math.cos(d.type.per * phi - math.radians(d.type.phase)))
        if not d.ignore_end:
            excluded.add(frozenset((i, m)))
            lj, coulomb = pair(i, m)
            out["lj14"] += lj / d.type.scnb
            out["coulomb14"] += coulomb / d.type.scee
    cutoff = math.inf if box is None else 0.5 * box.min()
    for i, j in combinations(range(len(x)), 2):
        if frozenset((i, j)) not in excluded and np.linalg.norm(delta(i, j)) < cutoff:
            lj, coulomb = pair(i, j)
            out["lj"] += lj
            out["coulomb"] += coulomb
    return {key: round(float(value), 6) for key, value in out.items()}


def _numbers(preset, sheet, reference=None):
    if preset == "gaff2_current":
        atoms = assign_current_fragments(_sheet(sheet), reference)["atoms"]
        return {"frcmod_sha256": hashlib.sha256((reference / "GO_gaff2.frcmod").read_bytes()).hexdigest(),
                "types": " ".join(a["atom_type"] for a in atoms),
                "charges_e": [round(a["charge"], 6) for a in atoms]}  # fmt: skip
    parm, _, meta = build_v3_parmed_structure(_sheet(sheet), preset=preset, allow_finite=True)
    bonds = {}
    for b in parm.bonds:
        pair = "-".join(sorted((b.atom1.type, b.atom2.type)))
        if preset in BOND_RULE_PRESETS:
            pair = "{}-{}".format(*sorted((b.atom1.idx, b.atom2.idx)))
        bonds[pair] = [round(b.type.k, 6), round(b.type.req, 6)]
    return {
        "frcmod_sha256": meta["frcmod_sha256"],
        "types": " ".join(a.type for a in parm.atoms),
        "charges_e": [round(a.charge, 6) for a in parm.atoms],
        "bonds_k_r0": dict(sorted(bonds.items())),
        "terms": [len(parm.bonds), len(parm.angles),
                  sum(not d.improper for d in parm.dihedrals), sum(d.improper for d in parm.dihedrals)],
        "energies_kcal_mol": _energies(parm),
    }


def test_every_preset_has_frozen_numbers():
    """A new preset needs a row here; a removed one must be removed on purpose."""
    assert {preset for preset, _ in CASES} | {"gaff2_current"} == set(FORCE_FIELD_PRESETS)


def test_legacy_numbers_are_unchanged(legacy_reference):
    now, stored = _numbers("gaff2_current", "finite_core", legacy_reference), STORED["numbers"]["gaff2_current/finite_core"]
    assert (now["frcmod_sha256"], now["types"]) == (stored["frcmod_sha256"], stored["types"])
    assert now["charges_e"] == pytest.approx(stored["charges_e"], abs=1.1e-6)


@pytest.mark.parametrize("preset,sheet", CASES)
def test_preset_numbers_are_unchanged(preset, sheet):
    stored, now = STORED["numbers"][f"{preset}/{sheet}"], _numbers(preset, sheet)
    assert now.keys() == stored.keys()
    for key in stored.keys() - {"charges_e", "energies_kcal_mol", "bonds_k_r0"}:
        assert now[key] == stored[key], key
    assert now["charges_e"] == pytest.approx(stored["charges_e"], abs=1.1e-6)
    if "bonds_k_r0" in stored:
        assert now["bonds_k_r0"].keys() == stored["bonds_k_r0"].keys()
        for pair, values in stored["bonds_k_r0"].items():
            assert now["bonds_k_r0"][pair] == pytest.approx(values, abs=1e-6), pair
        assert now["energies_kcal_mol"] == pytest.approx(stored["energies_kcal_mol"], abs=1e-4)


def test_default_carboxyl_pka_is_unchanged():
    """At pH = pKa half of the carboxyls are ionized."""
    recipe = {"nx": 10, "ny": 10, "seed": 1}
    _, report = resolve_composition(recipe, o_over_c=0.3, preferences={"OH": 1, "COOH": 1}, ph=4.5)
    assert report["protonation"]["assumed_pka"] == 4.5
    assert report["protonation"]["target_deprotonation_fraction"] == pytest.approx(0.5)


# --------------------------------------------------------- exported files against the frcmod
def _frcmod(preset):
    """Bonded and Lennard-Jones rows of a preset, read without the package's parser."""
    text = (_resolve_reference_dir(preset) / f"GO_{preset}.frcmod").read_text()
    blocks = {}
    for block in re.split(r"\n\s*\n", text):
        for title in ("BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"):
            head, _, body = block.partition(title + "\n")
            if body and not head.strip().startswith(("BOND", "ANGL", "DIHE", "IMPR", "NONB")):
                blocks[title] = body.splitlines()
    assert blocks.keys() == {"BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"}

    def rows(title, n):
        width = 3 * n - 1
        return [([t.strip() for t in line[:width].split("-")], [float(v) for v in re.findall(
            r"(?<![\w.])[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?(?![\w.])", line[width:])]) for line in blocks[title]]  # fmt: skip

    proper = defaultdict(list)
    for types, (divisor, k, phase, per, *_) in rows("DIHE", 4):
        proper[min(tuple(types), tuple(reversed(types)))].append((k / divisor, int(abs(per)), phase))
    return {
        "bond": {tuple(sorted(t)): v[:2] for t, v in rows("BOND", 2)},
        "angle": {(min(t[0], t[2]), t[1], max(t[0], t[2])): v[:2] for t, v in rows("ANGLE", 3)},
        "proper": proper,
        "improper": [(t, v[0], int(abs(v[2])), v[1]) for t, v in rows("IMPROPER", 4)],
        "lj": {line.split()[0]: tuple(map(float, line.split()[1:3])) for line in blocks["NONBON"]
               if line.strip() and line.split()[0] != "END"},
    }  # fmt: skip


def _expected(preset, model, types, ids):
    """Every term the preset prescribes for the bond graph; atoms numbered as in the topology."""
    source = _frcmod(preset)
    index = {atom_id: i for i, atom_id in enumerate(ids)}
    pairs = [tuple(sorted((index[b["a"]], index[b["b"]]))) for b in model["bonds"]]
    near = defaultdict(set)
    for i, j in pairs:
        near[i].add(j)
        near[j].add(i)
    periodic = any(model["pbc"])
    out = {"bond": {}, "angle": {}, "proper": {}, "improper": {}}
    for i, j in pairs:
        key = tuple(sorted((types[i], types[j])))
        k, r0 = source["bond"][key]
        shift = periodic and preset not in BOND_RULE_PRESETS
        out["bond"][i, j] = (k, r0 + (LATTICE_SHIFT_A.get(key, 0.0) if shift else 0.0))
    if preset in BOND_RULE_PRESETS:  # the rule itself is tested in test_bond_rules.py
        rule = parse_bond_rule((_resolve_reference_dir(preset) / "BOND_RULE.json").read_bytes())
        element = {a["id"]: a["element"] for a in model["atoms"]}
        rows = [(index[b["a"]], index[b["b"]], tuple(b["image"])) for b in model["bonds"]]
        lengths = [math.dist(v, (0, 0, 0)) for v in model["cell"]] if periodic else (1.0, 1.0, 1.0)
        terms = bond_adjustments([element[i] for i in ids], types, rows, rule, cell_lengths=lengths)
        for pair, (_, change, factor) in zip(pairs, terms, strict=True):
            k, r0 = out["bond"][pair]
            out["bond"][pair] = (k * factor, r0 + change)
    for j, around in near.items():
        for i, k in combinations(sorted(around), 2):
            out["angle"][i, j, k] = source["angle"][min(types[i], types[k]), types[j], max(types[i], types[k])]
    for j, k in pairs:
        for i in near[j] - {k}:
            for m in near[k] - {i, j}:
                quartet = tuple(types[n] for n in (i, j, k, m))
                rows = source["proper"].get(min(quartet, quartet[::-1])) or source["proper"].get(
                    ("X", *sorted((types[j], types[k])), "X"))
                assert rows, quartet
                if any(row[0] for row in rows):  # a zero term may or may not be written
                    out["proper"][min((i, j, k, m), (m, k, j, i))] = sorted(row for row in rows if row[0])
    for centre, around in near.items():
        if len(around) != 3:
            continue
        seen = {types[n] for n in around}
        colours = {"gx", "gy", "gz", "ge"}
        seen |= colours if seen & colours else set()
        rule = next((r for r in source["improper"] if r[0][2] == types[centre] and r[0][3] in seen), None)
        if rule:  # total force constant per centre, whatever the number of quartets
            out["improper"][centre] = rule[1:]
    out["lj"] = [source["lj"][t] for t in types]
    return out


def _torsions(terms, near):
    """Split (i, j, k, m, k_phi, per, phase, improper) rows into the layout of ``_expected``."""
    proper, improper = defaultdict(list), defaultdict(list)
    for i, j, k, m, force, per, phase, is_improper in terms:
        if is_improper:
            (centre,) = [a for a in (i, j, k, m) if near[a] >= {i, j, k, m} - {a}]
            improper[centre].append((force, per, phase))
        elif force:
            proper[min((i, j, k, m), (m, k, j, i))].append((force, per, phase))
    summed = {}
    for centre, rows in improper.items():
        ((per, phase),) = {r[1:] for r in rows}
        assert len({round(r[0], 4) for r in rows}) == 1  # equal shares
        summed[centre] = (sum(r[0] for r in rows), per, phase)
    return {key: sorted(rows) for key, rows in proper.items()}, summed


def _near(bonds):
    near = defaultdict(set)
    for i, j in bonds:
        near[i].add(j)
        near[j].add(i)
    return near


def _angle_key(i, j, k):
    return min(i, k), j, max(i, k)


def _read_amber(files):
    parm = pmd.load_file(files["topology"], xyz=files["coordinates"])
    bonds = {tuple(sorted((b.atom1.idx, b.atom2.idx))): (b.type.k, b.type.req) for b in parm.bonds}
    proper, improper = _torsions(
        [(d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx, d.type.phi_k, d.type.per, d.type.phase, d.improper)
         for d in parm.dihedrals], _near(bonds))  # fmt: skip
    return {"bond": bonds, "proper": proper, "improper": improper,
            "angle": {_angle_key(a.atom1.idx, a.atom2.idx, a.atom3.idx): (a.type.k, a.type.theteq)
                      for a in parm.angles},
            "charge": [a.charge for a in parm.atoms], "lj": [(a.rmin, a.epsilon) for a in parm.atoms]}  # fmt: skip


def _read_gromacs(files):
    sections = defaultdict(list)
    for key in ("top", "itp"):
        section = None
        for line in Path(files[key]).read_text().splitlines():
            line = line.split(";")[0].strip()
            if line.startswith("["):
                section = line.strip("[] ")
            elif line and not line.startswith("#"):
                sections[section].append(line.split())
    assert sections["defaults"][0][:2] == ["1", "2"]
    lj = {r[0]: (float(r[-2]) * 10.0 * 2 ** (1 / 6) / 2.0, float(r[-1]) / KJ) for r in sections["atomtypes"]}
    bonds = {tuple(sorted((int(r[0]) - 1, int(r[1]) - 1))): (float(r[4]) / (2 * 100 * KJ), float(r[3]) * 10)
             for r in sections["bonds"]}  # fmt: skip
    # function 4 is the periodic improper; ParmEd may also write a zero-force function 9 row
    proper, improper = _torsions(
        [(*(int(v) - 1 for v in r[:4]), float(r[6]) / KJ, int(r[7]), float(r[5]), r[4] == "4")
         for r in sections["dihedrals"]], _near(bonds))  # fmt: skip
    return {"bond": bonds, "proper": proper, "improper": improper,
            "angle": {_angle_key(*(int(v) - 1 for v in r[:3])): (float(r[5]) / (2 * KJ), float(r[4]))
                      for r in sections["angles"]},
            "charge": [float(r[6]) for r in sections["atoms"]],
            "lj": [lj[r[1]] for r in sections["atoms"]]}  # fmt: skip


def _read_lammps(files):
    sections, section = defaultdict(list), None
    for line in Path(files["data"]).read_text().splitlines()[1:]:
        text = line.split("#")[0].strip()
        if re.fullmatch(r"[A-Z][A-Za-z ]+", text):
            section = text
        elif text and section:
            sections[section].append(text.split())
    coefficients = {name: {r[0]: r[1:] for r in rows} for name, rows in sections.items() if name.endswith("Coeffs")}

    def terms(name, atoms):
        for row in sections[name]:
            yield tuple(int(v) - 1 for v in row[2:2 + atoms]), coefficients[name[:-1] + " Coeffs"][row[1]]

    bonds = {tuple(sorted(atoms)): (float(c[0]), float(c[1])) for atoms, c in terms("Bonds", 2)}
    rows = [(*atoms, float(c[1 + 3 * n]), int(c[2 + 3 * n]), float(c[3 + 3 * n]), False)
            for atoms, c in terms("Dihedrals", 4) for n in range(int(c[0]))]  # fmt: skip
    rows += [(*atoms, float(c[0]), int(c[2]), 180.0 if c[1] == "-1" else 0.0, True)
             for atoms, c in terms("Impropers", 4)]  # fmt: skip
    proper, improper = _torsions(rows, _near(bonds))
    atoms = sorted(sections["Atoms"], key=lambda r: int(r[0]))
    lj = {t: (float(c[1]) * 2 ** (1 / 6) / 2.0, float(c[0])) for t, c in coefficients["Pair Coeffs"].items()}
    return {"bond": bonds, "proper": proper, "improper": improper,
            "angle": {_angle_key(*atoms): (float(c[0]), float(c[1])) for atoms, c in terms("Angles", 3)},
            "charge": [float(r[3]) for r in atoms], "lj": [lj[r[2]] for r in atoms]}  # fmt: skip


def _read_openmm(files):
    root = ET.parse(files["xml"]).getroot()
    force = {f.attrib["type"]: f for f in root.iter("Force")}
    rows = {name: [{k: float(v) for k, v in e.attrib.items()} for e in force[name].iter(tag)] for name, tag in (
        ("HarmonicBondForce", "Bond"), ("HarmonicAngleForce", "Angle"), ("PeriodicTorsionForce", "Torsion"),
        ("NonbondedForce", "Particle"))}  # fmt: skip
    bonds = {tuple(sorted((int(r["p1"]), int(r["p2"])))): (r["k"] / (2 * 100 * KJ), r["d"] * 10)
             for r in rows["HarmonicBondForce"]}  # fmt: skip
    near, torsions = _near(bonds), []
    for r in rows["PeriodicTorsionForce"]:
        i, j, k, m = (int(r[f"p{n}"]) for n in range(1, 5))
        chain = j in near[i] and k in near[j] and m in near[k]
        torsions.append((i, j, k, m, r["k"] / KJ, int(r["periodicity"]), math.degrees(r["phase"]), not chain))
    proper, improper = _torsions(torsions, near)
    return {"bond": bonds, "proper": proper, "improper": improper,
            "angle": {_angle_key(int(r["p1"]), int(r["p2"]), int(r["p3"])): (r["k"] / (2 * KJ), math.degrees(r["a"]))
                      for r in rows["HarmonicAngleForce"]},
            "charge": [r["q"] for r in rows["NonbondedForce"]],
            "lj": [(r["sig"] * 10 * 2 ** (1 / 6) / 2, r["eps"] / KJ) for r in rows["NonbondedForce"]]}  # fmt: skip


READERS = {"amber": _read_amber, "gromacs": _read_gromacs, "lammps": _read_lammps, "openmm": _read_openmm}


def _export(engine, preset, model, folder):
    """Files of one engine, by the route a user would take for this sheet."""
    if any(model["pbc"]):
        if engine == "amber":
            return export_periodic_amber(model, folder / "amber", preset=preset)
        if engine == "openmm":
            return export_periodic_openmm(model, folder / "go.xml", preset=preset)
        writer = export_periodic_gromacs if engine == "gromacs" else export_periodic_lammps
        return writer(model, folder / "go", preset=preset)
    parm, _, _ = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    pair = {"topology": str(folder / "go.prmtop"), "coordinates": str(folder / "go.inpcrd")}
    parm.save(pair["topology"])
    parm.save(pair["coordinates"])
    if engine == "amber":
        return pair
    if engine == "openmm":
        return export_openmm(*pair.values(), folder / "x" / "go.xml")
    return (export_gromacs if engine == "gromacs" else export_lammps)(*pair.values(), folder / "x" / "go")


@pytest.mark.parametrize("engine", READERS)
@pytest.mark.parametrize("preset,sheet", CASES)
def test_exported_terms_match_the_frcmod(engine, preset, sheet, tmp_path):
    model = _sheet(sheet)
    parm, assigned, _ = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    wanted = _expected(preset, model, [a.type for a in parm.atoms], [a["id"] for a in assigned["atoms"]])
    found = READERS[engine](_export(engine, preset, model, tmp_path))
    for term in ("bond", "angle", "proper", "improper"):
        assert found[term].keys() == wanted[term].keys(), term
        for key, values in wanted[term].items():
            np.testing.assert_allclose(found[term][key], values, rtol=2e-6, atol=1e-5, err_msg=f"{term} {key}")
    np.testing.assert_allclose(found["lj"], wanted["lj"], rtol=1e-5, atol=1e-7)
    # charges: against the frozen numbers, which hold the topology order
    stored = STORED["numbers"][f"{preset}/{sheet}"]["charges_e"]
    np.testing.assert_allclose(found["charge"], stored, rtol=0, atol=1.1e-6)


@pytest.mark.parametrize("preset,sheet", CASES)
def test_openmm_energies_match_the_frozen_ones(preset, sheet, tmp_path):
    """The exported System, evaluated by OpenMM. Periodic nonbonded terms use PME and are left out."""
    openmm = pytest.importorskip("openmm")
    from openmm import unit

    model = _sheet(sheet)
    files = _export("openmm", preset, model, tmp_path)
    system = openmm.XmlSerializer.deserialize(Path(files["xml"]).read_text())
    group = {f"{f.getName()}": n for n, f in enumerate(system.getForces())}
    for n, f in enumerate(system.getForces()):
        f.setForceGroup(n)
    context = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    parm, _, _ = build_v3_parmed_structure(model, preset=preset, allow_finite=True)
    context.setPositions(np.asarray(parm.coordinates) * 0.1)

    def energy(name):
        state = context.getState(getEnergy=True, groups={group[name]})
        return state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)

    e = STORED["numbers"][f"{preset}/{sheet}"]["energies_kcal_mol"]
    assert energy("HarmonicBondForce") == pytest.approx(e["bond"], abs=2e-3)
    assert energy("HarmonicAngleForce") == pytest.approx(e["angle"], abs=2e-3)
    assert energy("PeriodicTorsionForce") == pytest.approx(e["proper"] + e["improper"], abs=2e-3)
    if not any(model["pbc"]):
        nonbonded = e["lj14"] + e["coulomb14"] + e["lj"] + e["coulomb"]
        assert energy("NonbondedForce") == pytest.approx(nonbonded, abs=2e-2)


if __name__ == "__main__":
    legacy = {k: v for k, v in STORED["numbers"].items() if k.startswith("gaff2_current/")}  # its files are external
    STORED["numbers"] = {f"{p}/{s}": _numbers(p, s) for p, s in CASES} | legacy
    rows = [f' "{kind}": {{\n' + ",\n".join(f'  "{k}": {json.dumps(v)}' for k, v in STORED[kind].items()) + "\n }"
            for kind in ("sheets", "numbers")]  # fmt: skip
    DATA.write_text("{\n" + ",\n".join(rows) + "\n}\n")
    sys.stdout.write(f"wrote {DATA}\n")
