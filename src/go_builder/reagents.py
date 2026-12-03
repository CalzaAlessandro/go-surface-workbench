"""Built-in amine reagents for epoxide-opening grafts (besides the amino acids).

Every entry is the reacting form: one neutral donor, with other basic or acidic
groups in their usual state near neutral pH (pendant aliphatic amines
protonated, sulfonates anionic). The selection covers reagents often used on
graphene oxide; it is not a ranked survey, and it assumes the epoxide-opening
route (no amidation, esterification, silanization or diazonium chemistry).
At build time the pH (default 7) re-titrates these forms (protonation.py). The
grafted nitrogen stays neutral unless `protonate_junction` or `junction_pka` is
set.
"""

from __future__ import annotations

import re
import sys

from rdkit import Chem

# name: (SMILES with the donor atom first, description)
_REAGENTS = {
    "NH3": ("N", "ammonia"),
    "BA": ("NCCCC", "n-butylamine"),
    "OCA": ("NCCCCCCCC", "n-octylamine"),
    "DDA": ("NCCCCCCCCCCCC", "n-dodecylamine"),
    "ODA": ("NCCCCCCCCCCCCCCCCCC", "n-octadecylamine"),
    "BZA": ("NCc1ccccc1", "benzylamine"),
    "ANILINE": ("Nc1ccccc1", "aniline"),
    "PPD": ("Nc1ccc(N)cc1", "p-phenylenediamine"),
    "EDA": ("NCC[NH3+]", "ethylenediamine"),
    "DETA": ("NCC[NH2+]CC[NH3+]", "diethylenetriamine"),
    "DMEN": ("NCC[NH+](C)C", "N,N-dimethylethylenediamine"),
    "QDMEN": ("NCC[N+](C)(C)CCCC", "DMEN quaternized with a butyl group"),
    "ETA": ("NCCO", "ethanolamine"),
    "CYSTEAMINE": ("NCCS", "cysteamine, attached through N"),
    "CYSTEAMINE-S": ("SCC[NH3+]", "cysteamine, attached through S"),
    "TAURINE": ("NCCS(=O)(=O)[O-]", "taurine"),
    "SULFANILATE": ("Nc1ccc(S(=O)(=O)[O-])cc1", "sulfanilic acid anion"),
    "DOPAMINE": ("NCCc1ccc(O)c(O)c1", "dopamine free base"),
    "PEG-NH2": ("NCCOCCOCC[NH3+]", "2,2'-(ethylenedioxy)bis(ethylamine), the GOPY chain"),
    "PEG-OH": ("NCCOCCO", "2-(2-aminoethoxy)ethanol"),
}
# beta-cyclodextrin, PubChem CID 444041 (C42H70O35, all stereocentres defined).
_BETA_CD = (
    "C([C@@H]1[C@@H]2[C@@H]([C@H]([C@H](O1)O[C@@H]3[C@H](O[C@@H]([C@@H]([C@H]3O)O)O[C@@H]4"
    "[C@H](O[C@@H]([C@@H]([C@H]4O)O)O[C@@H]5[C@H](O[C@@H]([C@@H]([C@H]5O)O)O[C@@H]6[C@H]"
    "(O[C@@H]([C@@H]([C@H]6O)O)O[C@@H]7[C@H](O[C@@H]([C@@H]([C@H]7O)O)O[C@@H]8[C@H](O[C@H]"
    "(O2)[C@@H]([C@H]8O)O)CO)CO)CO)CO)CO)CO)O)O)O"
)
# Families whose length is part of the name: pattern, (min, max), SMILES, description.
_FAMILIES = (
    (r"PEG(\d+)-NH2", (1, 60), lambda n: "N" + "CCO" * n + "CC[NH3+]",
     "H2N-(CH2CH2O)n-CH2CH2-NH3+ (n = 2 is PEG-NH2)"),
    (r"PEG(\d+)-OH", (1, 60), lambda n: "N" + "CCO" * n,
     "H2N-(CH2CH2O)n-H (n = 2 is PEG-OH)"),
    (r"PEG(\d+)-OME", (1, 60), lambda n: "N" + "CCO" * n + "C",
     "H2N-(CH2CH2O)n-CH3"),
    (r"ALKYL(\d+)", (1, 30), lambda n: "N" + "C" * n, "H2N-(CH2)(n-1)-CH3, n carbons"),
    (r"DIAMINE(\d+)", (2, 30), lambda n: "N" + "C" * n + "[NH3+]", "H2N-(CH2)n-NH3+"),
    (r"BCD-C(\d+)", (2, 24), None,
     "beta-cyclodextrin with a pendant NH2+-(CH2)n-NH2 arm at one C6"),
)


_TRIFOGLIO_2025 = "10.1039/D5NR00502G"
_TRIFOGLIO_2026 = "10.1039/D5TA08410E"
# Mono-6-amino and mono-6-(alkanediamine) beta-cyclodextrins; connectivity from its supplement.
_TUNIOLI_2023 = "10.1002/chem.202301854"
# Graft sources in a paper that was read, by --graft name. Entries without one are
# common reagents for which no source has been checked yet.
GRAFT_REFERENCES = {
    "aa:LYS": ("10.1039/D2CC03256B", "10.1016/j.mtchem.2024.101936", "10.1021/acsomega.6c07448"),
    "aa:GLU": ("10.1039/D2EW00871H",),
    "aa:MET": ("10.1016/j.mtchem.2024.101936",),
    "aa:MET-OME": ("10.1039/D2EW00871H",),
    "aa:ARG": ("10.1016/j.mtchem.2024.101936",),
    "lib:DMEN": (_TRIFOGLIO_2025,),
    "lib:QDMEN": (_TRIFOGLIO_2025,),
    "lib:OCA": (_TRIFOGLIO_2025,),
    "lib:PEG-NH2": ("10.1016/j.softx.2020.100586 (GOPY model, not a synthesis)",),
    "lib:BCD-NH2": (_TUNIOLI_2023, _TRIFOGLIO_2026 + " (monomer of the polymer)"),
    "lib:BCD-C2": (_TUNIOLI_2023,),
    "lib:BCD-C6": (_TUNIOLI_2023,),
    "lib:BCD-C12": (_TUNIOLI_2023,),
    "lib:PEI": (
        "10.1039/D1CC00704A (GO-PEI synthesis; branched, Mw 25 kDa, Mn 10 kDa)",
        "10.1016/j.jwpe.2020.101170 (titration curve used for protonation)",
    ),
    "lib:POLY-BCD": (
        _TRIFOGLIO_2026 + " (composition; connectivity assumed)",
        "10.1016/j.carbpol.2022.119736 (synthesis: one amine per ring)",
    ),
}


# Measured on one laptop core (Apple silicon) with seed 0: (n, kDa, sheet side nm,
# vacuum A, seconds to generate and graft). A sheet that size held one graft without
# clashes; it is a tested size, not the smallest possible one.
POLYMER_SIZES = {
    "POLY-BCD": (
        (2, 3.2, 7, 100, 5),
        (4, 6.5, 9, 100, 8),
        (6, 9.8, 10, 120, 13),
        (8, 12.9, 11, 120, 19),
        (10, 16.2, 12, 140, 27),
        (12, 19.4, 12, 140, 36),
        (14, 22.7, 13, 160, 47),
        (15, 24.3, 13, 160, 59),
        (16, 25.9, 14, 180, 62),
        (18, 29.1, 15, 200, 84),
        (20, 32.4, 15, 200, 107),
    ),
    "PEI": (
        (35, 1.5, 6, 80, 2),
        (116, 5.0, 10, 120, 6),
        (232, 10.0, 12, 150, 20),
        (350, 15.1, 15, 200, 46),
        (464, 20.0, 16, 220, 72),
        (580, 25.0, 18, 250, 117),
    ),
}


def polymer_size_table() -> list[str]:
    lines = []
    for family, rows in POLYMER_SIZES.items():
        unit = "rings" if family == "POLY-BCD" else "nitrogens"
        lines.append(f"  {family}{{n}}: {unit}, mass, tested sheet side and vacuum, time to generate and graft")
        for n, kda, side, vacuum, seconds in rows:
            time = f"{seconds} s" if seconds < 90 else f"{seconds / 60:.0f} min"
            lines.append(f"    {n:>4}  {kda:>5.1f} kDa  {side:>3} nm  {vacuum:>4} A  {time}")
    return lines


def _announce(family: str, units: int) -> None:
    """Warn before a polymer that takes a while, with a tested sheet size."""
    row = next((r for r in POLYMER_SIZES[family] if r[0] >= units), None)
    if row and row[4] >= 60:
        _, _, side, vacuum, seconds = row
        print(
            f"Building {family}{units}: about {max(1, round(seconds / 60))} min on one laptop core; "
            f"tested on a {side} x {side} nm sheet with {vacuum} A of vacuum. A sheet that "
            "is too small is refused after a bounded search of a few minutes.",
            file=sys.stderr,
            flush=True,
        )


def reagent_names() -> dict[str, str]:
    names = {name: text for name, (_, text) in _REAGENTS.items()}
    names["BCD-NH2"] = "mono-6-amino-6-deoxy-beta-cyclodextrin"
    names["PEI{n}"] = (
        "branched polyethylenimine, n = 4-600 nitrogens (35, 232 or 580 are about 1.5, "
        "10 and 25 kDa; PEI = 232); needs a large sheet"
    )
    names["POLY-BCD{n}"] = (
        "epichlorohydrin-crosslinked amino-beta-cyclodextrin polymer, n = 2-20 rings "
        "(about 1.6 kDa per ring: 4, 8, 12, 15 or 20 rings are about 6, 13, 19, 24 and "
        "32 kDa; POLY-BCD = 15); needs a large sheet"
    )
    for pattern, (low, high), _, text in _FAMILIES:
        label = pattern.replace(r"(\d+)", "{n}")
        names[label] = f"{text}; n = {low}-{high}"
    return names


def _family(key: str):
    for pattern, (low, high), builder, text in _FAMILIES:
        match = re.fullmatch(pattern, key)
        if match:
            length = int(match.group(1))
            if not low <= length <= high:
                raise ValueError(
                    f"{key}: n must be between {low} and {high}; for longer chains provide a "
                    "3D structure file"
                )
            smiles = builder(length) if builder else _cyclodextrin_smiles(length)
            return smiles, text.replace("(n-1)", str(length - 1)), builder is None, length
    return None


def _cyclodextrin_smiles(length: int) -> str:
    mol = Chem.RWMol(Chem.MolFromSmiles(_BETA_CD))
    oxygen = mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2][OX2H]"))[0][1]
    mol.GetAtomWithIdx(oxygen).SetAtomicNum(7)
    donor = oxygen
    if length:
        previous = oxygen
        for _ in range(length):
            carbon = mol.AddAtom(Chem.Atom(6))
            mol.AddBond(previous, carbon, Chem.BondType.SINGLE)
            previous = carbon
        donor = mol.AddAtom(Chem.Atom(7))
        mol.AddBond(previous, donor, Chem.BondType.SINGLE)
        # The linker nitrogen on the sugar is a protonated pendant amine.
        mol.GetAtomWithIdx(oxygen).SetFormalCharge(1)
    Chem.SanitizeMol(mol)
    return Chem.MolToSmiles(mol, isomericSmiles=True, rootedAtAtom=donor, canonical=True)


def reagent_fragment(name: str, *, seed: int = 0, conformers: int | None = None) -> dict:
    """Return the graft fragment for a built-in reagent (case-insensitive name).

    Linker length is part of the name for the families, e.g. PEG12-NH2, ALKYL18,
    DIAMINE6 or BCD-C6. Shapes are seeded RDKit coils, not an equilibrated
    polymer ensemble.
    """
    from .fragments import prepare_fragment

    key = name.strip().upper() if isinstance(name, str) else name
    pei = re.fullmatch(r"PEI(\d*)", key) if isinstance(key, str) else None
    if pei:
        from .polymers import PEI_DEFAULT_UNITS, branched_pei

        units = int(pei.group(1) or PEI_DEFAULT_UNITS)
        _announce("PEI", units)
        fragment = branched_pei(units, seed=seed)
        fragment["metadata"]["reagent"] = {"name": key, "description": reagent_names()["PEI{n}"]}
        return fragment
    polymer = re.fullmatch(r"POLY-BCD(\d*)", key) if isinstance(key, str) else None
    if polymer:
        from .polymers import DEFAULT_UNITS, poly_cyclodextrin

        units = int(polymer.group(1) or DEFAULT_UNITS)
        _announce("POLY-BCD", units)
        fragment = poly_cyclodextrin(units, seed=seed)
        fragment["metadata"]["reagent"] = {
            "name": key,
            "description": reagent_names()["POLY-BCD{n}"],
        }
        return fragment
    length = None
    if key in _REAGENTS:
        smiles, description = _REAGENTS[key]
        default = 8
    elif key == "BCD-NH2":
        smiles, description = _cyclodextrin_smiles(0), reagent_names()[key]
        default = 4
    elif isinstance(key, str) and (found := _family(key)):
        smiles, description, ring, length = found
        default = 4 if ring or len(smiles) > 30 else 8
    else:
        raise ValueError(f"Unknown reagent {name!r}; available: {', '.join(reagent_names())}")
    conformers = default if conformers is None else conformers
    fragment = prepare_fragment(
        smiles=smiles, attachment_atom=1, seed=seed, conformers=conformers, dielectric=78.5
    )["fragment"]
    fragment["metadata"]["label"] = key
    fragment["metadata"]["reagent"] = {
        "name": key,
        "description": description,
        "reacting_form_smiles": smiles,
    }
    if length is not None:
        fragment["metadata"]["reagent"]["length"] = length
    return fragment
