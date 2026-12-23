"""Fill-in parameter template for a grafted sheet (``--parameter-templates``).

The sheet atoms that the chosen preset covers are pre-filled; the epoxide junction and the
grafted molecules are left blank. The assignment of the sheet is taken from a reference
copy in which every graft is replaced by a second hydroxyl, so it is a starting point and
not a validated charge set for the grafted sheet. Nothing blank is ever guessed.
"""

from __future__ import annotations

import json
import math
from copy import deepcopy
from pathlib import Path

import numpy as np

from .ff_v3 import (
    BOND_RULE_PRESETS,
    DEFAULT_AMBER_PRESET,
    assign_gaff2_v3,
    assign_gaff2_v31,
    assign_gaff2_v32,
    base_preset,
    graft_preset_error,
    preset_notice,
    resolve_force_field_preset,
)
from .graft_residues import _SIDE_CHAINS
from .model import adjacency, canonical_bond

_ASSIGN = {"gaff2_v3": assign_gaff2_v3, "gaff2_v3.1": assign_gaff2_v31, "gaff2_v3.2": assign_gaff2_v32}
# atoms of the anchored amino acid whose protein force-field charges do not apply: the amine and its CA
_ANCHOR_REFIT = {"N", "H", "H1", "H2", "CA", "HA", "HA2", "HA3"}
_PROTEIN_NAMES = {"HIE", "HID", "HIP", "ASH", "GLH", "LYN", "CYM", *_SIDE_CHAINS}


def _reference_sheet(model, events):
    """The same sheet with each graft replaced by a hydroxyl on the attacked carbon."""
    reference = deepcopy(model)
    atoms = {a["id"]: a for a in reference["atoms"]}
    removed, new_atoms, new_bonds = set(), [], []
    next_id = max(atoms) + 1
    for event in events:
        graft = set(event["fragment_atom_mapping"].values()) - {event["transferred_hydrogen_id"]}
        if "junction_proton_id" in event:
            graft.add(event["junction_proton_id"])
        removed |= graft
        carbon = np.array(atoms[event["attacked_carbon_id"]]["position"])
        direction = np.array(atoms[event["attachment_id"]]["position"]) - carbon
        direction /= np.linalg.norm(direction)
        oxygen, hydrogen = carbon + 1.43 * direction, carbon + 1.43 * direction + np.array([0.97, 0.0, 0.0])
        for offset, (element, position) in enumerate((("O", oxygen), ("H", hydrogen))):
            new_atoms.append({"id": next_id + offset, "element": element, "name": f"R{element}", "resname": "REF",
                              "resid": 1, "position": position.tolist(), "formal_charge": 0, "metadata": {}})  # fmt: skip
        new_bonds += [canonical_bond(event["attacked_carbon_id"], next_id, 1), canonical_bond(next_id, next_id + 1, 1)]
        next_id += 2
    reference["atoms"] = [a for a in reference["atoms"] if a["id"] not in removed] + new_atoms
    reference["bonds"] = [b for b in reference["bonds"] if b["a"] not in removed and b["b"] not in removed] + new_bonds
    for atom in reference["atoms"]:
        atom.get("metadata", {}).pop("junction", None)
    metadata = reference["metadata"]
    for key in ("requires_parameterization", "parameterization_status"):
        metadata.pop(key, None)
    metadata["events"] = [e for e in metadata.get("events", []) if e not in events]
    reference["formal_charge"] = sum(a.get("formal_charge", 0) for a in reference["atoms"])
    return reference


def _protein_library(amber_home):
    from parmed.amber import AmberOFFLibrary

    folder = Path(amber_home) / "dat" / "leap" / "lib"
    units = {}
    for name in ("amino12.lib", "aminoct12.lib", "aminont12.lib"):
        if not (folder / name).is_file():
            raise ValueError(f"Protein library not found: {folder / name}")
        units.update(AmberOFFLibrary.parse(str(folder / name)))
    return units


def _library_unit(units, name, names, anchored_at, near=frozenset()):
    """The standard unit describing one built residue, and the atom names to leave blank; else None.

    Only residues whose chemistry the library really has are matched: a residue grafted
    through a side chain, or one that is both N- and C-terminal, is left blank.
    """
    skip = frozenset()
    if anchored_at is not None:
        if anchored_at != "N":
            return None
        skip = _ANCHOR_REFIT | near  # near: whatever the amine touches, e.g. CD of proline
    c_terminal = "OXT" in names
    n_terminal = anchored_at is None and bool(names & {"H1", "H2", "H3"}) and name != "NHE"
    if c_terminal and n_terminal:
        return None
    unit = units.get(("C" if c_terminal else "N" if n_terminal else "") + name)
    if unit is None or {a.name for a in unit.atoms} - skip != names - skip:
        return None
    return unit, skip


def _near_amine(atoms, neighbours, donor):
    """Names of the donor, its neighbours in the same residue and their hydrogens."""
    inside = lambda i: atoms[i]["resid"] == atoms[donor]["resid"]
    first = {donor} | {j for j in neighbours[donor] if inside(j)}
    hydrogens = {h for j in first for h in neighbours[j] if inside(h) and atoms[h]["element"] == "H"}
    return frozenset(atoms[i]["name"] for i in first | hydrogens)


def _prefill_protein(entries, atoms, events, neighbours, amber_home):
    """ff14SB charges (identical in ff19SB) for amino-acid residues the library describes."""
    units = _protein_library(amber_home)
    anchored = {atoms[e["attachment_id"]]["resid"]: atoms[e["attachment_id"]]["name"] for e in events}
    near = {atoms[e["attachment_id"]]["resid"]: _near_amine(atoms, neighbours, e["attachment_id"]) for e in events}
    residues: dict[int, list] = {}
    for atom in atoms.values():
        if atom["resname"] in _PROTEIN_NAMES:
            residues.setdefault(atom["resid"], []).append(atom)
    filled = 0
    for resid, members in residues.items():
        name = members[0]["resname"]
        found = _library_unit(
            units, name, {a["name"] for a in members}, anchored.get(resid), near.get(resid, frozenset())
        )
        if found is None:
            continue
        unit, skip = found
        library = {a.name: a for a in unit.atoms}
        for atom in members:
            if atom["name"] in skip:
                continue
            record = library[atom["name"]]
            entry = entries[atom["id"]]
            entry["charge"] = round(float(record.charge), 6)
            entry["protein_type"] = record.type
            entry["source"] = f"ff14SB {unit.name} (type to be set by you)"
            filled += 1
    return filled


def write_graft_template(model, output_dir, *, preset=DEFAULT_AMBER_PRESET, amber_home=None):
    """Write ``template.json``, ``junction.frcmod`` and ``terms_to_cover.txt``."""
    output_dir = Path(output_dir)
    if output_dir.exists():
        raise FileExistsError(f"Choose a fresh template directory: {output_dir}")
    preset = resolve_force_field_preset(preset)
    if preset in BOND_RULE_PRESETS:
        raise ValueError(graft_preset_error(preset))
    if base_preset(preset) not in _ASSIGN:
        raise ValueError("Graft templates start from a gaff2_v3 preset")
    events = [e for e in model.get("metadata", {}).get("events", []) if e.get("operation") == "open_epoxide"
              and "fragment_atom_mapping" in e]  # fmt: skip
    if not events:
        raise ValueError("The model has no grafted molecule; the packaged presets can be used directly")
    if any(any(b.get("image", [0, 0, 0])) for b in model["bonds"]):
        raise ValueError("Parameter templates are only accepted for finite sheets: this model is covalently periodic")
    if model.get("metadata", {}).get("formal_charges_unknown"):
        raise ValueError(
            "The formal charges of this model are unknown (imported topology), so neither the sheet "
            "assignment nor the charge budget can be set up. Build the sheet with go.py, or set "
            "formal_charge on every atom and remove metadata.formal_charges_unknown"
        )
    assigned = _ASSIGN[base_preset(preset)](_reference_sheet(model, events), preset=preset)
    covered = {a["id"]: a for a in assigned["atoms"]}
    junction = {i for e in events for i in (e["attacked_carbon_id"], e["retained_carbon_id"], e["oxygen_id"],
                                            e["transferred_hydrogen_id"])}  # fmt: skip
    grafted = {i for e in events for i in e["fragment_atom_mapping"].values()}
    grafted |= {e["junction_proton_id"] for e in events if "junction_proton_id" in e}
    atoms = {a["id"]: a for a in model["atoms"]}
    entries = {}
    for atom in model["atoms"]:
        entry = {"id": atom["id"], "element": atom["element"], "name": atom["name"], "resname": atom["resname"],
                 "resid": atom["resid"], "atom_type": None, "charge": None}  # fmt: skip
        if atom["id"] in junction:
            entry["source"] = "junction: fill in"
        elif atom["id"] in grafted:
            entry["source"] = "grafted molecule: fill in"
        else:
            entry.update(atom_type=covered[atom["id"]]["atom_type"], charge=covered[atom["id"]]["charge"],
                         source=f"{preset} on the hydroxyl reference sheet")  # fmt: skip
        entries[atom["id"]] = entry
    neighbours = {i: [j for j, _, _ in found] for i, found in adjacency(model).items()}
    protein = _prefill_protein(entries, atoms, events, neighbours, amber_home) if amber_home else 0

    output_dir.mkdir(parents=True)
    frcmod = output_dir / "junction.frcmod"
    frcmod.write_text("Junction and graft terms (fill in; see terms_to_cover.txt)\nMASS\n\nBOND\n\nANGLE\n\n"
                      "DIHE\n\nIMPROPER\n\nNONBON\n\n", encoding="utf-8")  # fmt: skip

    blank = {i for i, e in entries.items() if e["atom_type"] is None}
    label = lambda i: f"{atoms[i]['resname']}{atoms[i]['resid']}.{atoms[i]['name']}" + (
        f"({entries[i]['atom_type']})" if entries[i]["atom_type"] else "")  # fmt: skip
    bonds = sorted({tuple(sorted((i, j))) for i in blank for j in neighbours[i]})
    angles = sorted({(min(a, c), b, max(a, c)) for b in neighbours for a in neighbours[b] for c in neighbours[b]
                     if a != c and {a, b, c} & blank})  # fmt: skip
    torsions = set()
    for b, c in {(b, c) for b in neighbours for c in neighbours[b] if b < c}:
        for a in neighbours[b]:
            for d in neighbours[c]:
                if a not in (c, d) and d != b and {a, b, c, d} & blank:
                    torsions.add((a, b, c, d))
    # terms that cross from the preset's atoms into the blank region are the ones nobody else provides
    crossing = lambda quad: bool(set(quad) & blank) and bool(set(quad) - blank)
    lines = ["Terms that touch a blank atom. 'CROSS' terms join preset atoms to the part you fill in.", ""]
    # three-coordinate centres touching a blank atom: planar ones usually need an improper (centre third)
    impropers = []
    for centre in sorted(neighbours):
        if len(neighbours[centre]) == 3 and {centre, *neighbours[centre]} & blank:
            i, j, k = sorted(neighbours[centre])
            impropers.append((i, j, centre, k))
    for title, found in (("BONDS", bonds), ("ANGLES", angles), ("TORSIONS", sorted(torsions)),
                         ("IMPROPER CENTRES to check (centre listed third)", impropers)):
        lines.append(f"{title} ({len(found)}, {sum(map(crossing, found))} crossing)")
        lines += [("CROSS " if crossing(t) else "      ") + " - ".join(map(label, t)) for t in found]
        lines.append("")
    (output_dir / "terms_to_cover.txt").write_text("\n".join(lines), encoding="utf-8")

    filled = math.fsum(e["charge"] for e in entries.values() if e["charge"] is not None)
    target = sum(a.get("formal_charge", 0) for a in model["atoms"])
    template = {
        "how_to": "Give every atom an atom_type and a charge, write the terms into junction.frcmod, set "
                  "provenance, then run: go.py amber --model MODEL --preset " + preset
                  + " --parameter-templates template.json --output-dir OUTPUT --run (uv run python go.py ...)",  # fmt: skip
        "provenance": "",
        "frcmod": str(frcmod.resolve()),
        "charge_budget": {"model_formal_charge": target, "prefilled_sum": round(filled, 6),
                          "left_for_blank_atoms": round(target - filled, 6)},
        "atoms": [entries[a["id"]] for a in model["atoms"]],
        "bonds": model["bonds"],
    }
    (output_dir / "template.json").write_text(json.dumps(template, indent=1) + "\n", encoding="utf-8")
    return {
        "template": str(output_dir / "template.json"), "frcmod": str(frcmod),
        "terms": str(output_dir / "terms_to_cover.txt"), "atoms": len(entries), "blank_atoms": len(blank),
        "protein_charges_prefilled": protein, "charge_budget": template["charge_budget"],
        **preset_notice(preset),
    }  # fmt: skip
