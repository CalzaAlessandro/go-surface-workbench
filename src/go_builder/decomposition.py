"""Analysis-only Amber topologies with finer residues for per-residue decomposition.

A *decomposition view* is a copy of a prmtop in which only the residue boundaries and
residue names differ. Atoms, order, charges, types, bonded terms, exclusions and GB radii
are the ones of the input, so energies are unchanged and the same trajectory is used;
MM/GBSA ``idecomp`` then reports one row per new residue. Radii were assigned when the
input topology was written (``mbondi3`` reads residue and atom names at that moment), so
renaming residues here does not alter them.

Atoms of one group that are not contiguous become several residues with the same name;
the group map written next to each view says which rows to add up. Use these topologies
for analysis only, and apply the same template to complex, receptor and ligand.
"""

from __future__ import annotations

import csv
import re
import tomllib
from pathlib import Path

import numpy as np
from parmed.amber import AmberFormat, AmberParm

AMINO_ACIDS = (
    "GLY ALA VAL LEU ILE PRO PHE TRP MET SER THR CYS CYM TYR ASN GLN ASP ASH GLU GLH LYS LYN "
    "ARG HIS HIE HID HIP NHE"
).split()
_BACKBONE = re.compile(r"^(N|H|H1|H2|H3|CA|HA|HA2|HA3|C|O|OXT)$")
_EPOXIDES = {name: {"EPC": ("CY", "CZ"), "EPO": ("OE",)} for name in ("EPX", "EP2", "EP3", "EP4")}
_EPOXIDES |= {name: {"EPC": ("CZ", "CK", "HK"), "EPO": ("OE",)} for name in ("EPH", "EH2", "EH3", "EH4")}
_EPOXIDES |= {name: {"EPC": ("CP", "CK", "HK", "HP"), "EPO": ("OE",)} for name in ("EPT", "ET2", "ET3", "ET4")}
# residue name -> {group label: atom names}; labels are at most four characters
GO_GROUPS: dict[str, dict[str, tuple[str, ...]]] = {
    **_EPOXIDES,
    "HYD": {"HYC": ("CL",), "HYO": ("OL", "HL")},
    "CAB": {"CAC": ("CN",), "CAO": ("ON",)},
    "CBX": {"CXA": ("CY",), "CXH": ("C4", "OJ", "OK", "HK")},
    "CBD": {"CXA": ("CY",), "COO": ("C4", "OJ", "OK")},
    "PHN": {"PHC": ("C2",), "PHO": ("O3", "H4")},
    "ETH": {"ETC": ("C5", "C6"), "ETO": ("OF",)},
    "EF1": {"ETC": ("C5", "C6", "H7"), "ETO": ("OF",)},
    "EF2": {"ETC": ("C5", "C6", "H7", "H8"), "ETO": ("OF",)},
    **{name: {"LCC": ("CI", "HI", "CV", "C8", "H9", "HA"), "LCO": ("CL", "ON"), "LOR": ("OS",)}
       for name in ("LA5", "LA6", "LC5", "LC6")},
    "LL5": {"LLC": ("CI", "CJ", "CL", "HL", "C8", "H9", "HA"), "LOR": ("OS",), "LLH": ("OL", "HO")},
}  # fmt: skip
_SOLVENT_AND_IONS = frozenset(
    "WAT HOH SOL TIP3 TP3 SPC OPC OPC3 T4P T5P Na+ Cl- K+ Li+ Rb+ Cs+ F- Br- I- MG Mg2+ CA Ca2+ Zn2+ NA CL".split()
)
# graft residues split by the chemistry of each atom
GRAFT_RESIDUES = ("OPN", "PEG", "PEI", "BCD", "PBC", "ALK", "DAM", "EDA", "DET", "DMN", "QDM", "BUA", "OCA",
                  "DDA", "ODA", "BZA", "ANL", "PPD", "ETA", "CSN", "CSS", "TAU", "SFA", "DPM", "AMM", "MME",
                  "MOL")  # fmt: skip


def _functional_labels(residue_name, atoms):
    """One label per atom of a graft residue, from its bonded neighbourhood."""
    inside = {a.idx for a in atoms}
    labels: dict[int, str] = {}
    heavy = [a for a in atoms if a.atomic_number != 1]
    nbr = lambda a, z: [b for b in a.bond_partners if b.atomic_number == z]
    if residue_name == "OPN":
        for a in heavy:
            labels[a.idx] = "OPNC" if a.atomic_number == 6 else "OPNO"
    else:
        carboxyl = {a.idx for a in heavy if a.atomic_number == 6
                    and sum(1 for o in nbr(a, 8) if len(o.bond_partners) == 1) >= 2}  # fmt: skip
        for a in heavy:
            z = a.atomic_number
            if z == 7:
                carbons = len(nbr(a, 6))
                charged = len(a.bond_partners) == 4
                labels[a.idx] = ("NP" if charged else "N") + str(min(carbons, 4))
            elif z == 8:
                if any(b.idx in carboxyl for b in a.bond_partners):
                    labels[a.idx] = "COO"
                elif nbr(a, 16):
                    labels[a.idx] = "SO3"
                elif nbr(a, 1):
                    labels[a.idx] = "OHG"
                else:
                    labels[a.idx] = "ETR" if len(nbr(a, 6)) == 2 else "OXO"
            elif z == 16:
                labels[a.idx] = "SO3" if len(nbr(a, 8)) >= 3 else "SUL"
            elif a.idx in carboxyl:
                labels[a.idx] = "COO"
            else:
                labels[a.idx] = "CAR" if len(a.bond_partners) == 3 else "CHN"
    for a in atoms:
        if a.atomic_number == 1:
            parent = next((b.idx for b in a.bond_partners if b.idx in inside), None)
            label = labels.get(parent, residue_name[:4])
            labels[a.idx] = "OPNO" if residue_name == "OPN" else label
    return [labels[a.idx] for a in atoms]


def _read_template(path):
    if path is None:
        return {}
    data = tomllib.loads(Path(path).read_text(encoding="utf-8"))
    unknown = set(data) - {"defaults", "amino_acids", "group"}
    if unknown:
        raise ValueError(f"Unknown key(s) in decomposition template: {sorted(unknown)}")
    for rule in data.get("group", []):
        extra = set(rule) - {"label", "residue", "residues", "atoms"}
        if extra or not rule.get("label") or ("residue" not in rule and "residues" not in rule):
            raise ValueError("Each [[group]] needs a label and residue = name or residues = [numbers]"
                             + (f"; unknown keys {sorted(extra)}" if extra else ""))  # fmt: skip
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]{0,3}", str(rule["label"])):
            raise ValueError(f"Group label {rule['label']!r} must be 1-4 letters or digits starting with a letter "
                             "(Amber masks read digits as residue numbers)")
    return data


def _protected_residues(structure):
    """Indices of solvent and ion residues: masks such as ``:WAT`` must keep finding them.

    Recognised by name, by position after the last solute residue, and by structure (a free
    water molecule or a free single atom), whatever the residue is called.
    """
    protected = {r.idx for r in structure.residues if r.name in _SOLVENT_AND_IONS}
    for residue in structure.residues:
        atoms = [a for a in residue.atoms if a.atomic_number > 0]
        inside = {a.idx for a in residue.atoms}
        free = all(b.idx in inside for a in residue.atoms for b in a.bond_partners)
        if free and (sorted(a.atomic_number for a in atoms) == [1, 1, 8]
                     or (len(residue.atoms) == 1 and not residue.atoms[0].bond_partners)):  # fmt: skip
            protected.add(residue.idx)
    pointers = getattr(structure, "parm_data", {}).get("SOLVENT_POINTERS")
    if pointers:  # first entry: last solute residue
        protected |= set(range(pointers[0], len(structure.residues)))
    return protected


def atom_groups(structure, *, template=None, defaults=None, amino_acids=None, offset=0):
    """Group label of every atom: built-in rules first, then the template's [[group]] rules."""
    data = _read_template(template)
    defaults = data.get("defaults", True) if defaults is None else defaults
    amino_acids = data.get("amino_acids", "residue") if amino_acids is None else amino_acids
    if amino_acids not in ("residue", "backbone_sidechain"):
        raise ValueError("amino_acids must be 'residue' or 'backbone_sidechain'")
    labels = [a.residue.name for a in structure.atoms]
    protected = _protected_residues(structure)
    for residue in structure.residues:
        name, atoms = residue.name, list(residue.atoms)
        if residue.idx in protected:
            continue
        if defaults and name in GO_GROUPS:
            table = {atom: label for label, names in GO_GROUPS[name].items() for atom in names}
            if any(a.name not in table for a in atoms):
                continue  # same name, different residue (e.g. an imported molecule): keep it whole
            for a in atoms:
                labels[a.idx] = table[a.name]
        elif defaults and name in GRAFT_RESIDUES and any(
            b.residue is not residue for a in atoms for b in a.bond_partners
        ):  # a free molecule with the name of a graft (antechamber calls every ligand MOL) stays whole
            for a, label in zip(atoms, _functional_labels(name, atoms), strict=True):
                labels[a.idx] = label
        elif amino_acids == "backbone_sidechain" and name in AMINO_ACIDS:
            parents = {a.idx: a.name for a in atoms}
            for a in atoms:
                anchor = a.name
                if a.atomic_number == 1:
                    anchor = next((parents[b.idx] for b in a.bond_partners if b.idx in parents), a.name)
                labels[a.idx] = "BB" if _BACKBONE.match(anchor) else "SC"
    if defaults:  # before 0.3.0 the hydroxyl hydrogen of an opened epoxide stayed in the graft residue
        for residue in structure.residues:
            if residue.name != "OPN" or residue.idx in protected:
                continue
            for oxygen in (a for a in residue.atoms if a.atomic_number == 8):
                for h in oxygen.bond_partners:
                    if h.atomic_number == 1 and h.residue.idx != residue.idx:
                        labels[h.idx] = "OPNO"
    matched_rules = set()
    solvent_names = _SOLVENT_AND_IONS | {structure.residues[i].name for i in protected}
    for number, rule in enumerate(data.get("group", [])):
        if str(rule["label"]) in solvent_names:
            raise ValueError(
                f"Group label {rule['label']!r} is a solvent or ion name: stripping masks would catch solute atoms"
            )
        names = set(rule.get("atoms", []))
        for index, residue in enumerate(structure.residues, 1):
            if "residue" in rule and residue.name != rule["residue"]:
                continue
            if "residues" in rule and index + offset not in rule["residues"]:
                continue
            for a in residue.atoms:
                if not names or a.name in names:
                    if residue.idx in protected:
                        raise ValueError(
                            f"Group {rule['label']!r} matches solvent or ion residue {residue.name}; "
                            "renaming those breaks stripping masks"
                        )
                    labels[a.idx] = str(rule["label"])
                    matched_rules.add(number)
    unused = [data["group"][i]["label"] for i in range(len(data.get("group", []))) if i not in matched_rules]
    new = {labels[a.idx] for r in structure.residues for a in r.atoms if labels[a.idx] != r.name}
    clash = new & {r.name for r in structure.residues}
    if clash:
        raise ValueError(
            f"Group label(s) {sorted(clash)} are already residue names of this topology: a residue mask "
            "would select other atoms as well. Rename those residues or choose other labels"
        )
    return labels, unused


def _mask_start(masks, path):
    """First complex residue of a component, from `complex` masks and its file name; else None."""
    stem = Path(path).stem.lower()
    numbered = re.fullmatch(r"lig(?:and)?_0*([0-9]+)", stem)
    if numbered and 0 < int(numbered.group(1)) <= len(masks.get("ligands", [])):
        mask = masks["ligands"][int(numbered.group(1)) - 1]
    else:
        key = {"rec": "receptor", "receptor": "receptor", "lig": "ligand", "ligand": "ligand"}.get(stem)
        mask = masks.get(key) if key else None
    found = re.fullmatch(r":([0-9]+)(?:-[0-9]+)?", mask or "")
    return int(found.group(1)) if found else None


def residue_offsets(topologies, template, masks=None):
    """Shift that turns each topology's residue numbers into those of the first one (the complex).

    Template rules written with ``residues = [numbers]`` refer to the first topology; without
    such rules every shift is zero. A component is placed from the `complex` masks when its
    file name says what it is (``rec``, ``lig``, ``lig_001``), otherwise by finding its
    residue sequence in the complex, which must then occur exactly once.
    """
    if not any("residues" in rule for rule in _read_template(template).get("group", [])):
        return [0] * len(topologies)
    signatures = [
        [(r.name, tuple(a.name for a in r.atoms)) for r in AmberParm(str(path)).residues] for path in topologies
    ]
    whole, offsets = signatures[0], [0]
    for path, part in zip(topologies[1:], signatures[1:]):
        found = [k for k in range(len(whole) - len(part) + 1) if whole[k : k + len(part)] == part]
        start = _mask_start(masks, path) if masks else None
        if start is not None:
            if start - 1 not in found:
                raise ValueError(f"masks place {Path(path).name} at residue {start}, where the complex differs")
            found = [start - 1]
        if len(found) != 1:
            raise ValueError(
                f"Cannot place {Path(path).name} inside {Path(topologies[0]).name} "
                f"({len(found)} matching residue blocks): pass --masks with files named rec, lig or lig_001, "
                "or select groups by residue name instead of number"
            )
        offsets.append(found[0])
    return offsets


def write_view(topology, output, *, template=None, defaults=None, amino_acids=None, offset=0):
    """Write the decomposition view of one prmtop and its group map; returns a summary."""
    topology, output = Path(topology), Path(output)
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite {output}")
    structure = AmberParm(str(topology))
    labels, unused = atom_groups(
        structure, template=template, defaults=defaults, amino_acids=amino_acids, offset=offset
    )
    raw = AmberFormat(str(topology))
    data = raw.parm_data
    original = [a.residue.idx for a in structure.atoms]
    starts = [0] + [i for i in range(1, len(labels))
                    if original[i] != original[i - 1] or labels[i] != labels[i - 1]]  # fmt: skip
    old_count = len(structure.residues)
    parents = [original[i] for i in starts]
    data["RESIDUE_LABEL"] = [labels[i] for i in starts]
    data["RESIDUE_POINTER"] = [i + 1 for i in starts]
    data["POINTERS"][11] = len(starts)
    data["POINTERS"][28] = max(np.diff([*starts, len(labels)]).max(), 1)  # NMXRS, largest residue
    for flag in ("RESIDUE_NUMBER", "RESIDUE_CHAINID", "RESIDUE_ICODE"):
        if flag in data:
            data[flag] = [data[flag][p] for p in parents]
    if "SOLVENT_POINTERS" in data:  # last solute residue, counted in the new numbering
        last_solute = data["SOLVENT_POINTERS"][0]
        data["SOLVENT_POINTERS"][0] = sum(1 for p in parents if p < last_solute)
    raw.write_parm(str(output))
    rows = []
    for number, (start, end) in enumerate(zip(starts, [*starts[1:], len(labels)]), 1):
        atoms = structure.atoms[start:end]
        residue = atoms[0].residue
        rows.append([number, labels[start], residue.idx + 1, residue.name, start + 1, end,
                     " ".join(a.name for a in atoms)])  # fmt: skip
    table = output.with_name(output.stem + "_groups.csv")
    with table.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["view_residue", "group", "input_residue", "input_name", "first_atom", "last_atom", "atoms"])
        writer.writerows(rows)
    return {
        "input": str(topology), "view": str(output), "group_map": str(table),
        "residues": [old_count, len(starts)],
        "ranges": {i + 1: [parents.index(i) + 1, len(parents) - parents[::-1].index(i)] for i in range(old_count)},
        "unused_rules": unused,
    }  # fmt: skip


def translate_mask(mask: str, ranges: dict[int, list[int]]) -> str:
    """Rewrite a residue mask such as ``:1-120,125`` into the numbering of a view."""
    if not mask.startswith(":") or not re.fullmatch(r":[0-9,\-]+", mask):
        raise ValueError(f"Only plain residue masks are translated, got {mask!r}")
    parts = []
    for item in mask[1:].split(","):
        first, _, last = item.partition("-")
        low, high = ranges[int(first)][0], ranges[int(last or first)][1]
        parts.append(f"{low}-{high}" if high > low else str(low))
    return ":" + ",".join(parts)


def write_template(topology, output):
    """Pre-filled template listing the residues of a topology and the built-in groups."""
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite {output}")
    structure = AmberParm(str(topology))
    seen: dict[str, tuple[list[str], int, int]] = {}
    for index, residue in enumerate(structure.residues, 1):
        names, first, count = seen.get(residue.name, ([a.name for a in residue.atoms], index, 0))
        seen[residue.name] = (names, first, count + 1)
    lines = [
        "# Decomposition view template. Only residue boundaries and names change; energies do not.",
        "# Apply the same file to the complex, receptor and ligand topologies.",
        "defaults = true            # built-in groups for GO oxygen groups and graft residues",
        'amino_acids = "residue"    # or "backbone_sidechain"',
        "",
        "# Add or override groups. Labels: 1-4 letters or digits, starting with a letter; later rules win.",
        '# [[group]]\n# label = "TAIL"\n# residues = [1]            # residue numbers of the input topology\n'
        '# atoms = ["CD", "CE", "NZ"]  # omit to take the whole residue',
        "",
        "# Residues in this topology (name, count, first number, atom names, built-in rule):",
    ]
    for name, (names, first, count) in seen.items():
        if name in GO_GROUPS:
            rule = ", ".join(f"{label}={'+'.join(a for a in atoms if a in names)}"
                             for label, atoms in GO_GROUPS[name].items() if set(atoms) & set(names))  # fmt: skip
        elif name in GRAFT_RESIDUES:
            rule = "split by functional group"
        else:
            rule = "kept whole"
        shown = " ".join(names[:24]) + (" ..." if len(names) > 24 else "")
        lines.append(f"#   {name:<4s} x{count:<5d} first {first:<6d} [{shown}]  -> {rule}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(output)
