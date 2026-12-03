"""Amino-acid nucleophiles for epoxide-opening grafts.

Each entry is the *reacting* form: a neutral donor atom (the free base that can
attack an epoxide) with carboxylates deprotonated and side chains in their usual
state near neutral pH (Asp/Glu anionic, Lys/Arg cationic, His neutral Nε–H,
Cys/Tyr neutral). At build time the pH (default 7) re-titrates these
forms (protonation.py). The grafted nitrogen stays neutral (a secondary amine,
tertiary for proline)
unless protonate_junction or junction_pka say otherwise.
"""

from __future__ import annotations

# name: (SMILES of the reacting form, 1-based attachment atom)
_ALPHA = {
    "GLY": ("NCC(=O)[O-]", 1),
    "ALA": ("N[C@@H](C)C(=O)[O-]", 1),
    "VAL": ("N[C@@H](C(C)C)C(=O)[O-]", 1),
    "LEU": ("N[C@@H](CC(C)C)C(=O)[O-]", 1),
    "ILE": ("N[C@@H]([C@@H](C)CC)C(=O)[O-]", 1),
    "PRO": ("N1CCC[C@H]1C(=O)[O-]", 1),
    "PHE": ("N[C@@H](Cc1ccccc1)C(=O)[O-]", 1),
    "TRP": ("N[C@@H](Cc1c[nH]c2ccccc12)C(=O)[O-]", 1),
    "MET": ("N[C@@H](CCSC)C(=O)[O-]", 1),
    "SER": ("N[C@@H](CO)C(=O)[O-]", 1),
    "THR": ("N[C@@H]([C@H](O)C)C(=O)[O-]", 1),
    "CYS": ("N[C@@H](CS)C(=O)[O-]", 1),
    "TYR": ("N[C@@H](Cc1ccc(O)cc1)C(=O)[O-]", 1),
    "ASN": ("N[C@@H](CC(N)=O)C(=O)[O-]", 1),
    "GLN": ("N[C@@H](CCC(N)=O)C(=O)[O-]", 1),
    "ASP": ("N[C@@H](CC(=O)[O-])C(=O)[O-]", 1),
    "GLU": ("N[C@@H](CCC(=O)[O-])C(=O)[O-]", 1),
    "LYS": ("N[C@@H](CCCC[NH3+])C(=O)[O-]", 1),
    "ARG": ("N[C@@H](CCCNC(N)=[NH2+])C(=O)[O-]", 1),
    "HIS": ("N[C@@H](Cc1c[nH]cn1)C(=O)[O-]", 1),
    # Reagent used in some syntheses instead of methionine itself.
    "MET-OME": ("N[C@@H](CCSC)C(=O)OC", 1),
}
# Attachment through the side chain; the alpha amine is then the free ammonium.
_SIDE_CHAIN = {
    "LYS": ("NCCCC[C@H]([NH3+])C(=O)[O-]", 1),
    "CYS": ("SC[C@H]([NH3+])C(=O)[O-]", 1),
    "SER": ("OC[C@H]([NH3+])C(=O)[O-]", 1),
    "THR": ("O[C@H](C)[C@H]([NH3+])C(=O)[O-]", 1),
    "TYR": ("Oc1ccc(C[C@H]([NH3+])C(=O)[O-])cc1", 1),
}
_ONE_LETTER = dict(zip("GAVLIPFWMSTCYNQDEKRH", list(_ALPHA)[:20], strict=True))
ATTACH_SITES = ("alpha", "side_chain")
DEFAULT_CONFORMERS = 8


def amino_acid_names() -> list[str]:
    return list(_ALPHA)


def _parse_name(name):
    if not isinstance(name, str) or not name.strip():
        raise ValueError("amino_acid must be a name such as LYS, K or D-LYS")
    text = name.strip().upper()
    mirror = text.startswith("D-")
    if text.startswith(("D-", "L-")):
        text = text[2:]
    code = _ONE_LETTER.get(text, text)
    if code not in _ALPHA:
        raise ValueError(f"Unknown amino acid {name!r}; available: {', '.join(_ALPHA)}")
    if mirror and code == "GLY":
        raise ValueError("Glycine has no D form")
    return code, mirror


def _mirror_smiles(smiles: str) -> str:
    """Invert every tetrahedral tag."""
    return smiles.replace("@@", "\0").replace("@", "@@").replace("\0", "@")


def amino_acid_fragment(
    name: str, *, attach: str = "alpha", seed: int = 0, conformers: int = DEFAULT_CONFORMERS
) -> dict:
    """Return the graft fragment (with extra rigid conformers) for one amino acid.

    `name` is a three- or one-letter code, optionally prefixed with D- (the
    mirror image of the L geometry). Geometry comes from seeded RDKit ETKDG and
    is only a starting shape.
    """
    from .fragments import prepare_fragment

    code, mirror = _parse_name(name)
    if attach not in ATTACH_SITES:
        raise ValueError(f"attach must be one of {list(ATTACH_SITES)}, got {attach!r}")
    table = _ALPHA if attach == "alpha" else _SIDE_CHAIN
    if code not in table:
        raise ValueError(
            f"{code} has no side-chain attachment; available: {', '.join(_SIDE_CHAIN)}"
        )
    smiles, atom = table[code]
    if mirror:
        # The enantiomer is built from its own SMILES, so that coordinates,
        # chirality tags and recorded SMILES all describe the same molecule.
        smiles = _mirror_smiles(smiles)
    fragment = prepare_fragment(
        smiles=smiles, attachment_atom=atom, seed=seed, conformers=conformers, dielectric=78.5
    )["fragment"]
    fragment["metadata"]["label"] = f"{'D' if mirror else 'L'}-{code} ({attach})"
    if code == "GLY":
        fragment["metadata"]["label"] = f"GLY ({attach})"
    fragment["metadata"]["amino_acid"] = {
        "code": code,
        "attach": attach,
        "chirality": None if code == "GLY" else ("D" if mirror else "L"),
        "reacting_form_smiles": smiles,
    }
    return fragment


# Side chains as written inside "N[C@@H](side)C(=O)" (L configuration).
_SIDE = {
    "ALA": "C", "VAL": "C(C)C", "LEU": "CC(C)C", "ILE": "[C@@H](C)CC", "MET": "CCSC",
    "PHE": "Cc1ccccc1", "TRP": "Cc1c[nH]c2ccccc12", "SER": "CO", "THR": "[C@H](O)C",
    "CYS": "CS", "TYR": "Cc1ccc(O)cc1", "ASN": "CC(N)=O", "GLN": "CCC(N)=O",
    "ASP": "CC(=O)[O-]", "GLU": "CCC(=O)[O-]", "LYS": "CCCC[NH3+]",
    "ARG": "CCCNC(N)=[NH2+]", "HIS": "Cc1c[nH]cn1",
}
# Side chains with the neutral donor atom marked by atom map 9.
_DONOR_SIDE = {
    "LYS": "CCCC[NH2:9]", "CYS": "C[SH:9]", "SER": "C[OH:9]", "THR": "[C@H]([OH:9])C",
    "TYR": "Cc1ccc([OH:9])cc1",
}
MAX_PEPTIDE_RESIDUES = 30
C_TERMINI = {"carboxylate": "[O-]", "amide": "N"}


def parse_sequence(sequence: str) -> list[tuple[str, bool]]:
    """[(three-letter code, is_D)] from 'MKa' (lower case = D) or 'Met-Lys-DAla'."""
    if not isinstance(sequence, str) or not sequence.strip():
        raise ValueError("peptide must be a sequence such as MKA or Met-Lys-Ala")
    text = sequence.strip()
    if "-" in text:
        tokens = []
        for token in text.split("-"):
            upper = token.upper()
            mirror = len(upper) == 4 and upper.startswith("D")
            tokens.append((upper[1:] if mirror else upper, mirror))
    elif text.upper() in _ALPHA:
        if all(c in _ONE_LETTER for c in text.upper()):
            letters = "-".join(_ONE_LETTER[c].capitalize() for c in text.upper())
            raise ValueError(
                f"{text!r} is ambiguous: for the single amino acid use aa:{text.upper()}; "
                f"for the one-letter sequence write {letters}"
            )
        tokens = [(text.upper(), False)]
    else:
        tokens = [(c.upper(), c.islower()) for c in text]
        if text.islower():
            raise ValueError("Write L residues in upper case; lower case marks single D residues")
    residues = []
    for code, mirror in tokens:
        code = _ONE_LETTER.get(code, code)
        if code != "GLY" and code not in _SIDE and code != "PRO":
            raise ValueError(f"Unknown residue {code!r} in peptide {sequence!r}")
        residues.append((code, mirror and code != "GLY"))
    if len(residues) > MAX_PEPTIDE_RESIDUES:
        raise ValueError(
            f"Peptides longer than {MAX_PEPTIDE_RESIDUES} residues are not generated; "
            "provide a 3D structure file instead"
        )
    return residues


def peptide_fragment(
    sequence: str,
    *,
    attach="n_term",
    c_term: str = "carboxylate",
    seed: int = 0,
    conformers: int | None = None,
) -> dict:
    """Graft fragment for a linear peptide.

    `attach` is "n_term" (the free N-terminal amine reacts; side chains in their
    usual state near neutral pH) or a 1-based residue number / label such as 2 or
    "K2" naming a LYS, CYS, SER, THR or TYR side chain; the N-terminus is then
    protonated. Conformers are seeded RDKit starting shapes, not a folded
    structure: for a defined secondary structure supply a structure file.
    """
    from rdkit import Chem

    from .fragments import prepare_fragment

    residues = parse_sequence(sequence)
    if c_term not in C_TERMINI:
        raise ValueError(f"c_term must be one of {list(C_TERMINI)}, got {c_term!r}")
    site = None
    if attach not in ("n_term", "alpha"):
        text = str(attach).strip()
        digits = "".join(c for c in text if c.isdigit())
        label = "".join(c for c in text if c.isalpha()).upper()
        if not digits or not 1 <= int(digits) <= len(residues):
            raise ValueError(f"Peptide attach must be n_term or a residue number, got {attach!r}")
        site = int(digits) - 1
        code = residues[site][0]
        if code not in _DONOR_SIDE:
            raise ValueError(f"Residue {site + 1} ({code}) has no nucleophilic side chain")
        if label and _ONE_LETTER.get(label, label) != code:
            raise ValueError(f"Residue {site + 1} is {code}, not {label}")
    pieces, lengths = [], []
    for index, (code, mirror) in enumerate(residues):
        if code == "GLY":
            piece = "NCC(=O)"
        elif code == "PRO":
            piece = "N1CCC[C@H]1C(=O)"
        else:
            side = _DONOR_SIDE[code] if index == site else _SIDE[code]
            piece = f"N[C@@H]({side})C(=O)"
        if mirror:
            piece = _mirror_smiles(piece)
        if index == 0 and site is not None:
            piece = ("[NH2+]" if code == "PRO" else "[NH3+]") + piece[1:]
        probe = Chem.MolFromSmiles(piece.replace(":9", "") + "O")
        lengths.append(probe.GetNumAtoms() - 1)
        pieces.append(piece)
    mol = Chem.MolFromSmiles("".join(pieces) + C_TERMINI[c_term])
    if mol is None:
        raise ValueError(f"Could not assemble peptide {sequence!r}")
    donor = 0
    if site is not None:
        donor = next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomMapNum() == 9)
        mol.GetAtomWithIdx(donor).SetAtomMapNum(0)
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True, rootedAtAtom=donor)
    order = list(mol.GetPropsAsDict(includePrivate=True, includeComputed=True)["_smilesAtomOutputOrder"])
    if conformers is None:
        conformers = DEFAULT_CONFORMERS if len(residues) <= 3 else 4
    fragment = prepare_fragment(
        smiles=smiles, attachment_atom=1, seed=seed, conformers=conformers, dielectric=78.5
    )["fragment"]
    new_id = {old: new + 1 for new, old in enumerate(order)}
    records, start = [], 0
    for index, ((code, mirror), length) in enumerate(zip(residues, lengths, strict=True)):
        if index == len(residues) - 1:
            length = mol.GetNumAtoms() - start
        records.append(
            {
                "number": index + 1,
                "code": code,
                "chirality": "G" if code == "GLY" else ("D" if mirror else "L"),
                "heavy_atom_ids": sorted(new_id[i] for i in range(start, start + length)),
            }
        )
        start += length
    name = "-".join(("D" if mirror else "") + code for code, mirror in residues)
    where = "N-term" if site is None else f"{residues[site][0]}{site + 1} side chain"
    fragment["metadata"]["label"] = f"peptide {name} ({where})"
    fragment["metadata"]["peptide"] = {
        "residues": records,
        "attach": "n_term" if site is None else site + 1,
        "c_term": c_term,
        "reacting_form_smiles": smiles,
    }
    return fragment

