"""Residue and atom names for grafted molecules.

A graft is split into chemically meaningful residues so that per-residue analyses
(MM/GBSA decomposition, selections) can tell the parts apart:

* the opened epoxide, including the hydroxyl hydrogen, is the junction residue ``OPN``;
* amino acids and peptides get one residue per amino acid, with the usual three-letter
  codes and PDB atom names (``NHE`` for a C-terminal amide cap);
* other reagents are one residue with their own code; a supplied molecule keeps the
  ``residue_name`` of its metadata, or ``MOL``.

Residue names carry no parameters: grafts still need charges and bonded terms. The
anchored amino acid keeps its usual name (as AMBER does for terminal variants), although
its nitrogen is bonded to the sheet (a secondary amine, tertiary for proline) and its charges
are not those of the standard library.
"""

from __future__ import annotations

import re

# Heavy side-chain atoms as (name, element, bonded names); order defines the search.
_SIDE_CHAINS: dict[str, list[tuple[str, str, tuple[str, ...]]]] = {
    "GLY": [],
    "ALA": [("CB", "C", ("CA",))],
    "VAL": [("CB", "C", ("CA",)), ("CG1", "C", ("CB",)), ("CG2", "C", ("CB",))],
    "LEU": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD1", "C", ("CG",)), ("CD2", "C", ("CG",))],
    "ILE": [("CB", "C", ("CA",)), ("CG1", "C", ("CB",)), ("CG2", "C", ("CB",)), ("CD1", "C", ("CG1",))],
    "PRO": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD", "C", ("CG", "N"))],
    "MET": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("SD", "S", ("CG",)), ("CE", "C", ("SD",))],
    "SER": [("CB", "C", ("CA",)), ("OG", "O", ("CB",))],
    "THR": [("CB", "C", ("CA",)), ("OG1", "O", ("CB",)), ("CG2", "C", ("CB",))],
    "CYS": [("CB", "C", ("CA",)), ("SG", "S", ("CB",))],
    "ASN": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("OD1", "O", ("CG",)), ("ND2", "N", ("CG",))],
    "GLN": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD", "C", ("CG",)), ("OE1", "O", ("CD",)),
            ("NE2", "N", ("CD",))],
    "ASP": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("OD1", "O", ("CG",)), ("OD2", "O", ("CG",))],
    "GLU": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD", "C", ("CG",)), ("OE1", "O", ("CD",)),
            ("OE2", "O", ("CD",))],
    "LYS": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD", "C", ("CG",)), ("CE", "C", ("CD",)),
            ("NZ", "N", ("CE",))],
    "ARG": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD", "C", ("CG",)), ("NE", "N", ("CD",)),
            ("CZ", "C", ("NE",)), ("NH1", "N", ("CZ",)), ("NH2", "N", ("CZ",))],
    "HIS": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("ND1", "N", ("CG",)), ("CD2", "C", ("CG",)),
            ("CE1", "C", ("ND1",)), ("NE2", "N", ("CE1", "CD2"))],
    "PHE": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD1", "C", ("CG",)), ("CD2", "C", ("CG",)),
            ("CE1", "C", ("CD1",)), ("CE2", "C", ("CD2",)), ("CZ", "C", ("CE1", "CE2"))],
    "TYR": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD1", "C", ("CG",)), ("CD2", "C", ("CG",)),
            ("CE1", "C", ("CD1",)), ("CE2", "C", ("CD2",)), ("CZ", "C", ("CE1", "CE2")), ("OH", "O", ("CZ",))],
    "TRP": [("CB", "C", ("CA",)), ("CG", "C", ("CB",)), ("CD1", "C", ("CG",)), ("CD2", "C", ("CG",)),
            ("NE1", "N", ("CD1",)), ("CE2", "C", ("NE1", "CD2")), ("CE3", "C", ("CD2",)),
            ("CZ2", "C", ("CE2",)), ("CZ3", "C", ("CE3",)), ("CH2", "C", ("CZ2", "CZ3"))],
}  # fmt: skip

_REAGENT_CODES = {
    "NH3": "AMM", "BA": "BUA", "OCA": "OCA", "DDA": "DDA", "ODA": "ODA", "BZA": "BZA",
    "ANILINE": "ANL", "PPD": "PPD", "EDA": "EDA", "DETA": "DET", "DMEN": "DMN", "QDMEN": "QDM",
    "ETA": "ETA", "CYSTEAMINE": "CSN", "CYSTEAMINE-S": "CSS", "TAURINE": "TAU",
    "SULFANILATE": "SFA", "DOPAMINE": "DPM", "BCD-NH2": "BCD",
}  # fmt: skip
_REAGENT_FAMILIES = (("POLY-BCD", "PBC"), ("PEI", "PEI"), ("PEG", "PEG"), ("ALKYL", "ALK"),
                     ("DIAMINE", "DAM"), ("BCD-C", "BCD"))  # fmt: skip
DEFAULT_CODE = "MOL"


def reagent_code(name: str) -> str:
    key = name.strip().upper()
    if key in _REAGENT_CODES:
        return _REAGENT_CODES[key]
    return next((code for prefix, code in _REAGENT_FAMILIES if key.startswith(prefix)), DEFAULT_CODE)


def _match_side_chain(code, anchor, heavy, adjacency, elements):
    """{atom id: PDB name} for the side chain of one residue, or None when it does not match."""
    template = _SIDE_CHAINS[code]
    names = dict(anchor)  # name -> atom id for the backbone atoms already known

    def extend(position):
        if position == len(template):
            return True
        name, element, bonded = template[position]
        candidates = set.intersection(*({*adjacency[names[b]]} for b in bonded if b in names))
        for atom in sorted(candidates):
            if atom in heavy and elements[atom] == element and atom not in names.values():
                names[name] = atom
                if extend(position + 1):
                    return True
                del names[name]
        return False

    if not extend(0) or len(names) != len(heavy):
        return None
    return {atom: name for name, atom in names.items()}


def _residue_names(code, heavy, adjacency, elements):
    """PDB names of the heavy atoms of one amino acid, or None."""
    nbr = lambda i, e: [j for j in adjacency[i] if j in heavy and elements[j] == e]
    for carbonyl in sorted(heavy):
        oxygens = nbr(carbonyl, "O")
        # sp2 only: a CH2-O side chain (SER, THR) grafted through its oxygen is four-coordinate
        if elements[carbonyl] != "C" or not oxygens or len(adjacency[carbonyl]) != 3:
            continue
        for ca in nbr(carbonyl, "C"):
            for nitrogen in nbr(ca, "N"):
                backbone = {"N": nitrogen, "CA": ca, "C": carbonyl, "O": oxygens[0]}
                if len(oxygens) == 2:
                    backbone["OXT"] = oxygens[1]
                found = _match_side_chain(code, backbone, heavy, adjacency, elements)
                if found:
                    return found
    return None


def _hydrogen_names(code, named, hydrogens_of):
    """AMBER-style hydrogen names derived from the parent heavy-atom names."""
    out = {}
    for parent, name in named.items():
        found = sorted(hydrogens_of.get(parent, ()))
        if not found:
            continue
        if name == "N":  # the Amber library names of the NHE cap and of N-terminal proline differ
            if code == "NHE":
                labels = ["HN1", "HN2", "HN3"][: len(found)]
            elif code == "PRO" and len(found) == 2:
                labels = ["H2", "H3"]
            else:
                labels = ["H"] if len(found) == 1 else [f"H{i}" for i in range(1, len(found) + 1)]
        else:
            suffix = name[1:]
            if len(found) == 1:
                labels = [f"H{suffix}"]
            else:
                first = 2 if name[0] == "C" and len(found) == 2 else 1
                labels = [f"H{suffix}{i}" for i in range(first, first + len(found))]
        out.update(zip(found, labels, strict=True))
    return out


def _protonation_name(code, named, hydrogens_of, junction):
    """AMBER residue name for the protonation state actually built (HIE/HID/HIP, ASH, ...)."""
    count = {name: len(hydrogens_of.get(atom, ())) for atom, name in named.items()}
    attached = next((name for atom, name in named.items() if atom == junction), None)
    if code == "HIS":
        delta, epsilon = count["ND1"] > 0, count["NE2"] > 0
        return "HIP" if delta and epsilon else "HID" if delta else "HIE"
    if code == "ASP" and (count["OD1"] or count["OD2"]):
        return "ASH"
    if code == "GLU" and (count["OE1"] or count["OE2"]):
        return "GLH"
    if code == "LYS" and attached != "NZ" and count["NZ"] == 2:
        return "LYN"
    if code == "CYS" and attached != "SG" and count["SG"] == 0:
        return "CYM"
    return code


def _amide_cap(heavy, adjacency, elements):
    """Nitrogen of a C-terminal amide: on the carbonyl carbon whose alpha carbon carries the backbone N."""
    nbr = lambda i, e: [j for j in adjacency[i] if elements[j] == e]
    for carbonyl in sorted(heavy):
        if elements[carbonyl] != "C" or len(adjacency[carbonyl]) != 3 or len(nbr(carbonyl, "O")) != 1:
            continue
        for ca in nbr(carbonyl, "C"):
            if ca in heavy and nbr(ca, "N") and len(nbr(carbonyl, "N")) == 1:
                return nbr(carbonyl, "N")[0]
    return None


def _amino_acid_residues(fragment):
    """[(code, heavy fragment ids)] for amino-acid and peptide fragments, else None."""
    metadata = fragment.get("metadata", {})
    elements = {a["id"]: a["element"] for a in fragment["atoms"]}
    if "peptide" in metadata:
        records = metadata["peptide"]["residues"]
        residues = [(r["code"], {i for i in r["heavy_atom_ids"] if i in elements}) for r in records]
        if metadata["peptide"].get("c_term") == "amide":
            code, heavy = residues[-1]
            cap = _amide_cap(heavy, _adjacency(fragment), elements)
            if cap is not None:
                residues[-1] = (code, heavy - {cap})
                residues.append(("NHE", {cap}))
        return residues
    amino = metadata.get("amino_acid")
    if amino and amino["code"] in _SIDE_CHAINS:
        return [(amino["code"], {i for i, e in elements.items() if e != "H"})]
    if amino:  # methyl ester and other derivatives: one residue, original atom names
        return [("MME", {i for i, e in elements.items() if e != "H"})]
    return None


def _adjacency(fragment):
    adjacency = {a["id"]: [] for a in fragment["atoms"]}
    for bond in fragment["bonds"]:
        adjacency[bond["a"]].append(bond["b"])
        adjacency[bond["b"]].append(bond["a"])
    return adjacency


# names with a meaning of their own in the presets, the protein library or water and ion models
_RESERVED = frozenset(
    "GGG GRT HYD CAB CBX CBD EPX EP2 EP3 EP4 EPH EH2 EH3 EH4 EPT ET2 ET3 ET4 PHN ETH EF1 EF2 LA6 LC6 LA5 LC5 "
    "LL5 OPN NHE ACE NME WAT HOH SOL SPC TP3 OPC NA CL MG CA LIG".split()
) | frozenset(_SIDE_CHAINS) | frozenset("HIE HID HIP ASH GLH LYN CYM CYX".split())


def _fallback_code(fragment):
    metadata = fragment.get("metadata", {})
    declared = metadata.get("residue_name")
    if declared is not None:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]{0,2}", str(declared)):
            raise ValueError(f"residue_name must be 1-3 letters or digits, got {declared!r}")
        if str(declared).upper() in _RESERVED:
            raise ValueError(f"residue_name {declared!r} is reserved (GO group, protein, water or ion residue)")
        return str(declared).upper()
    reagent = metadata.get("reagent")
    return reagent_code(reagent["name"]) if reagent else DEFAULT_CODE


def assign_graft_residues(model, event, fragment, first_resid) -> int:
    """Rename the atoms of one accepted graft in place; returns how many residue numbers it used."""
    atoms = {a["id"]: a for a in model["atoms"]}
    mapping = {int(k): v for k, v in event["fragment_atom_mapping"].items()}
    transferred = event["transferred_hydrogen_id"]
    members = [i for i in mapping.values() if i in atoms and i != transferred]
    if "junction_proton_id" in event:
        members.append(event["junction_proton_id"])
    inside = set(members)
    adjacency = {i: [] for i in inside}
    for bond in model["bonds"]:
        if bond["a"] in inside and bond["b"] in inside:
            adjacency[bond["a"]].append(bond["b"])
            adjacency[bond["b"]].append(bond["a"])
    elements = {i: atoms[i]["element"] for i in inside}

    # The hydroxyl hydrogen now belongs to the opened epoxide.
    oxygen = atoms[event["oxygen_id"]]
    hydrogen = atoms[transferred]
    hydrogen.update(resname=oxygen["resname"], resid=oxygen["resid"])
    taken = {a["name"] for a in model["atoms"] if a["resid"] == oxygen["resid"] and a["id"] != transferred}
    hydrogen["name"] = next(n for n in ("HO", "HO1", "HO2", "HO3") if n not in taken)

    plan = _amino_acid_residues(fragment)
    if plan is None:
        for i in inside:
            atoms[i].update(resname=_fallback_code(fragment), resid=first_resid)
        return 1

    hydrogens_of: dict[int, list[int]] = {}
    for i in inside:
        if elements[i] == "H":
            hydrogens_of.setdefault(adjacency[i][0], []).append(i)
    used = 0
    for code, heavy_fragment_ids in plan:
        heavy = {mapping[i] for i in heavy_fragment_ids if mapping.get(i) in inside}
        residue = heavy | {h for p in heavy for h in hydrogens_of.get(p, ())}
        resid = first_resid + used
        used += 1
        named = _residue_names(code, heavy, adjacency, elements) if code in _SIDE_CHAINS else None
        if code == "NHE":
            named = {next(iter(heavy)): "N"}
        anchored = event["attachment_id"] in residue
        for i in residue:
            atoms[i].update(resname=code, resid=resid)
            if anchored:  # bonded to the sheet: the standard library does not describe this residue
                atoms[i].setdefault("metadata", {})["graft_anchor"] = True
        if not named:
            continue  # keep the original, unique fragment atom names
        if code in _SIDE_CHAINS:
            label = _protonation_name(code, named, hydrogens_of, event["attachment_id"])
            for i in residue:
                atoms[i]["resname"] = label
        names = {**named, **_hydrogen_names(code, named, hydrogens_of)}
        if code == "GLY":
            ca = next(i for i, n in named.items() if n == "CA")
            names.update(zip(sorted(hydrogens_of.get(ca, ())), ("HA2", "HA3")))
        for i, name in names.items():
            atoms[i]["name"] = name
        _keep_oxt_after_o(model, residue)
    _sequence_order(model, inside)
    return used


def _sequence_order(model, inside):
    """List the residues of one graft in sequence order, whichever of them is bonded to the sheet.

    Writers emit residues as they first appear; readers join consecutive amino acids by a
    peptide bond. Only the places already taken by this graft are permuted.
    """
    order = model["atoms"]
    slots = [k for k, atom in enumerate(order) if atom["id"] in inside]
    for slot, atom in zip(slots, sorted((order[k] for k in slots), key=lambda a: a["resid"]), strict=True):
        order[slot] = atom


def _keep_oxt_after_o(model, residue):
    """mbondi3 finds the partner of ``OXT`` as the preceding atom: keep ``O`` right before it."""
    order = model["atoms"]
    names = {a["name"]: a for a in order if a["id"] in residue}
    if "OXT" in names and "O" in names:
        terminal = names["OXT"]
        order.remove(terminal)
        order.insert(order.index(names["O"]) + 1, terminal)
