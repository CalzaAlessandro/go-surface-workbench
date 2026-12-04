"""pH-dependent protonation of grafts (the build pH of the product, not the synthesis pH).

Each ionizable site gets a single-pKa Henderson-Hasselbalch fraction, as sheet
carboxyls do; branched PEI instead follows one experimental titration curve for
the whole polymer. All values are solution values of reference compounds, about
25 C; none was measured on graphene oxide.

Sources
  M&S  Martell & Smith, Critical Stability Constants, as tabulated at
       https://chem.libretexts.org/Bookshelves/Analytical_Chemistry/Analytical_Chemistry_Volume_II_(Harvey)/07%3A_Appendix/7.11%3A__Acid_Dissociation_Constants
       (free amino acids and simple compounds; ionic strength 0, a few 0.1 M)
  T06  Thurlkill et al., Protein Sci. 2006, 15, 1214 (peptide groups, 0.1 M KCl);
       values from the abstract
  W    R. Williams, "pKa Data Compiled by R. Williams",
       https://warwick.ac.uk/fac/sci/chemistry/research/clark/clarkgroup/groupmeetings2010/pkas.pdf

  CH   Chen & Hankins, J. Water Process Eng. 2020, 34, 101170
       (10.1016/j.jwpe.2020.101170), Figure 3 of the accepted manuscript:
       fractional protonation of branched PEI, 10 mM in repeat units, HCl
       titration at room temperature, Sigma-Aldrich polymer of about 750 kDa.
       Points read from the figure (about +/- 0.01). Their 1 mM series is about
       0.05 lower near pH 7; Suh et al., Bioorg. Chem. 1994, 22, 318
       (10.1006/bioo.1994.1025), as quoted by others, give every fifth or sixth
       nitrogen at physiological pH.

The grafted nitrogen stays neutral at every pH unless it is forced
(protonate_junction) or given a pKa (junction_pka): no measured pKa was found for
an amine grafted on graphene oxide. Neutrality is a modelling choice; protonation
near neutral pH is not excluded.
"""

from __future__ import annotations

import itertools

from rdkit import Chem

# Free amino acids (M&S): alpha-COOH, alpha-ammonium.
_FREE_ALPHA = {
    "ALA": (2.35, 9.87), "ARG": (1.82, 8.99), "ASN": (2.14, 8.72), "ASP": (1.99, 10.00),
    "CYS": (1.71, 10.77), "GLU": (2.33, 9.95), "GLN": (2.17, 9.01), "GLY": (2.35, 9.78),
    "HIS": (1.7, 9.08), "ILE": (2.32, 9.75), "LEU": (2.33, 9.75), "LYS": (2.04, 9.08),
    "MET": (2.20, 9.05), "PHE": (2.20, 9.31), "PRO": (1.95, 10.65), "SER": (2.19, 9.21),
    "THR": (2.09, 9.10), "TRP": (2.35, 9.33), "TYR": (2.17, 9.19), "VAL": (2.29, 9.72),
}  # fmt: skip
_FREE_SIDE = {"ASP": 3.90, "GLU": 4.42, "HIS": 6.02, "CYS": 8.36, "TYR": 10.47, "LYS": 10.69,
              "ARG": 12.48}  # fmt: skip
# Peptide groups (T06); Arg is the free-amino-acid value (M&S).
_PEPTIDE_SIDE = {"ASP": 3.67, "GLU": 4.25, "HIS": 6.54, "CYS": 8.55, "TYR": 9.84, "LYS": 10.40,
                 "ARG": 12.48}  # fmt: skip
_PEPTIDE_C_TERM = 3.67
_PEPTIDE_N_TERM = 8.00
_GENERIC = {
    "carboxyl": (4.76, "acetic acid, M&S"),
    "sulfonate": (1.5, "taurine, W"),
    "phenol": (9.98, "phenol, M&S"),
    "catechol_first": (9.40, "catechol, M&S"),
    "catechol_second": (12.8, "catechol, M&S"),
    "thiol": (8.36, "cysteine SH, M&S"),
    "imidazole": (6.02, "histidine ring, M&S"),
    "pyridine": (5.23, "pyridine, M&S"),
    "aniline": (4.60, "aniline, M&S"),
    "guanidine": (12.48, "arginine, M&S"),
    "amine1": (10.64, "ethylamine, M&S"),
    "amine2": (10.93, "diethylamine, M&S"),
    "amine3": (9.80, "trimethylamine, M&S"),
}
# Amines two carbons apart do not protonate independently.
_VICINAL_STRONG = (9.82, "N-(2-hydroxyethyl)ethylenediamine, first, W")
_VICINAL_WEAK = (6.83, "N-(2-hydroxyethyl)ethylenediamine, second, W")
_VICINAL_BOTH = (3.58, "diethylenetriamine, central N, W")
_JUNCTION_NEUTRAL = "neutral by choice: no measured pKa for a nitrogen grafted on GO, protonation not excluded"
# (pH, fraction of amines protonated) for branched PEI, source CH.
_PEI_TITRATION = (
    (2.49, 0.93), (2.55, 0.855), (2.60, 0.81), (2.80, 0.75), (3.00, 0.71), (3.25, 0.675),
    (3.44, 0.66), (3.66, 0.633), (3.95, 0.601), (4.35, 0.556), (4.83, 0.513), (5.45, 0.464),
    (5.88, 0.415), (6.31, 0.362), (6.68, 0.31), (7.01, 0.258), (7.37, 0.206), (7.74, 0.155),
    (8.24, 0.103), (9.01, 0.052), (10.09, 0.013), (11.50, 0.0),
)  # fmt: skip
# A fraction this close to 0 or 1 is not split into separate protonation variants.
_NEGLIGIBLE = 0.01
MAX_FRACTIONAL_SITES = 3


def protonated_fraction(pka: float, ph: float) -> float:
    exponent = ph - pka
    if exponent > 300:
        return 0.0
    if exponent < -300:
        return 1.0
    return 1.0 / (1.0 + 10.0**exponent)


def pei_protonated_fraction(ph: float) -> float:
    """Average fraction of protonated amines of branched PEI (end values outside the data)."""
    points = _PEI_TITRATION
    if ph <= points[0][0]:
        return points[0][1]
    for (x0, y0), (x1, y1) in itertools.pairwise(points):
        if ph <= x1:
            return y0 + (y1 - y0) * (ph - x0) / (x1 - x0)
    return points[-1][1]


class _Graph:
    def __init__(self, fragment: dict):
        self.element = {a["id"]: a["element"] for a in fragment["atoms"]}
        self.charge = {a["id"]: a.get("formal_charge", 0) for a in fragment["atoms"]}
        self.ns: dict[int, list] = {i: [] for i in self.element}
        for bond in fragment["bonds"]:
            order = bond.get("order", 1)
            aromatic = order == 1.5 or bool(bond.get("metadata", {}).get("aromatic_in_source"))
            self.ns[bond["a"]].append((bond["b"], order, aromatic))
            self.ns[bond["b"]].append((bond["a"], order, aromatic))

    def heavy(self, i):
        return [j for j, _, _ in self.ns[i] if self.element[j] != "H"]

    def hydrogens(self, i):
        return len(self.ns[i]) - len(self.heavy(i))

    def aromatic(self, i):
        return any(a for _, _, a in self.ns[i])

    def double_to(self, i, elements):
        return any(order == 2 and self.element[j] in elements for j, order, _ in self.ns[i])

    def saturated(self, i):
        return all(order == 1 and not aromatic for _, order, aromatic in self.ns[i])


def _nitrogen_kind(g: _Graph, i: int) -> str | None:
    heavy = g.heavy(i)
    if g.aromatic(i):
        if len(heavy) != 2 or g.hydrogens(i) - g.charge[i] != 0:
            return None  # pyrrole-like, or substituted ring nitrogen
        ring_partner = any(
            g.element[k] == "N" and k != i and g.aromatic(k)
            for j in heavy
            for k in g.heavy(j)
        )
        return "imidazole" if ring_partner else "pyridine"
    for c in heavy:
        if g.element[c] != "C":
            continue
        if sum(g.element[k] == "N" for k in g.heavy(c)) == 3:
            return "guanidine" if g.double_to(i, ("C",)) else None
        if g.double_to(c, ("O", "S")):
            return None  # amide
    if any(g.element[c] == "C" and g.aromatic(c) for c in heavy):
        return "aniline"
    if not g.saturated(i) or any(g.element[c] != "C" for c in heavy):
        return None
    if len(heavy) == 4:
        return "quaternary"
    return "amine"


def _vicinal(g: _Graph, i: int) -> set[int]:
    """Nitrogens reached through two saturated carbons."""
    found = set()
    for c1 in g.heavy(i):
        if g.element[c1] != "C" or not g.saturated(c1):
            continue
        for c2 in g.heavy(c1):
            if c2 == i or g.element[c2] != "C" or not g.saturated(c2):
                continue
            found.update(n for n in g.heavy(c2) if n != c1 and g.element[n] == "N")
    return found


def _coupling(g: _Graph, donor: int | None, donor_charged: bool = True) -> dict[int, int]:
    """For each alkyl amine, how many stronger-protonating amines sit two carbons away."""
    amines = [
        i for i, e in g.element.items() if e == "N" and _nitrogen_kind(g, i) == "amine" and i != donor
    ]  # fmt: skip
    strong = {i for i, e in g.element.items() if e == "N" and _nitrogen_kind(g, i) == "quaternary"}
    if donor_charged:
        strong.add(donor)
    # Terminal and tertiary pendant amines protonate before secondary ones.
    order = sorted(amines, key=lambda i: (len(g.heavy(i)) == 2, i))
    counts = {}
    for i in order:
        counts[i] = len(_vicinal(g, i) & strong)
        if not counts[i]:
            strong.add(i)
    return counts


def _builtin_context(fragment: dict) -> tuple[str, dict[int, str], str | None]:
    """(kind, residue code per heavy-atom id, reagent name) of a library fragment."""
    meta = fragment.get("metadata", {})
    if "polymer" in meta:
        return "polymer", {}, None
    if "amino_acid" in meta:
        code = meta["amino_acid"]["code"].split("-")[0]
        return "amino_acid", {a["id"]: code for a in fragment["atoms"]}, None
    if "peptide" in meta:
        codes = {i: r["code"] for r in meta["peptide"]["residues"] for i in r["heavy_atom_ids"]}
        return "peptide", codes, None
    if "reagent" in meta:
        return "reagent", {}, meta["reagent"]["name"]
    return "supplied", {}, None


def is_library_fragment(fragment: dict) -> bool:
    return _builtin_context(fragment)[0] != "supplied"


def titratable_sites(fragment: dict, junction_charged: bool = False) -> list[dict]:
    """Ionizable groups of a library fragment other than the reacting atom.

    A protonated junction (`junction_charged`) lowers the pKa of amines two
    carbons away from it.
    """
    kind, codes, _ = _builtin_context(fragment)
    if kind in ("supplied", "polymer"):
        return []
    g = _Graph(fragment)
    donor = fragment["attachment_atom"]
    coupling = _coupling(g, donor, junction_charged)
    sites = []

    def add(i, group, pka, source, base):
        protonated = g.charge[i] == 1 if base else g.charge[i] == 0
        sites.append(
            {"atom": i, "group": group, "pka": pka, "source": source, "base": base,
             "protonated": protonated}
        )  # fmt: skip

    catechols = set()
    for i in sorted(g.element):
        element, heavy = g.element[i], g.heavy(i) if g.element[i] != "H" else []
        if i == donor or element == "H":
            continue
        code = codes.get(i)
        side = _PEPTIDE_SIDE if kind == "peptide" else _FREE_SIDE
        table = "T06" if kind == "peptide" and code != "ARG" else "M&S"
        if element == "N":
            group = _nitrogen_kind(g, i)
            if group is None or group == "quaternary":
                continue
            if group == "amine":
                alpha = any(
                    g.element[c] == "C"
                    and any(g.element[k] == "C" and g.double_to(k, ("O",)) for k in g.heavy(c))
                    for c in heavy
                )
                if alpha and kind == "amino_acid":
                    add(i, "alpha-ammonium", _FREE_ALPHA[code][1], f"free {code}, M&S", True)
                elif alpha and kind == "peptide":
                    add(i, "N-terminus", _PEPTIDE_N_TERM, "T06", True)
                elif code == "LYS":
                    add(i, "Lys epsilon-ammonium", side["LYS"], table, True)
                elif coupling[i] >= 2:
                    add(i, "amine", *_VICINAL_BOTH, True)
                elif coupling[i] == 1:
                    add(i, "amine", *_VICINAL_WEAK, True)
                elif _vicinal(g, i):
                    add(i, "amine", *_VICINAL_STRONG, True)
                else:
                    add(i, "amine", *_GENERIC[f"amine{min(len(heavy), 3)}"], True)
            elif group == "imidazole" and code == "HIS":
                add(i, "imidazole", side["HIS"], table, True)
            elif group == "guanidine" and code == "ARG":
                add(i, "guanidinium", side["ARG"], table, True)
            else:
                add(i, group, *_GENERIC[group], True)
        elif element in ("O", "S") and len(heavy) == 1:
            parent = heavy[0]
            if g.double_to(i, ("C", "S", "N", "P")):
                continue
            if element == "S":
                if g.element[parent] == "C":
                    if code == "CYS":
                        add(i, "thiol", side["CYS"], table, False)
                    else:
                        add(i, "thiol", *_GENERIC["thiol"], False)
            elif g.element[parent] == "C" and g.double_to(parent, ("O",)):
                alpha = any(
                    g.element[c] == "C" and any(g.element[n] == "N" for n in g.heavy(c))
                    for c in g.heavy(parent)
                )
                if kind == "amino_acid" and alpha:
                    add(i, "alpha-carboxyl", _FREE_ALPHA[code][0], f"free {code}, M&S", False)
                elif kind == "peptide" and alpha:
                    add(i, "C-terminus", _PEPTIDE_C_TERM, "T06", False)
                elif code in ("ASP", "GLU"):
                    add(i, "side-chain carboxyl", side[code], table, False)
                else:
                    add(i, "carboxyl", *_GENERIC["carboxyl"], False)
            elif g.element[parent] == "S":
                # One acidic oxygen per sulfonic group.
                add(i, "sulfonate", *_GENERIC["sulfonate"], False)
            elif g.element[parent] == "C" and g.aromatic(parent):
                if code == "TYR":
                    add(i, "phenol", side["TYR"], table, False)
                    continue
                partners = [
                    o for c in g.heavy(parent) if g.aromatic(c)
                    for o in g.heavy(c) if g.element[o] == "O" and len(g.heavy(o)) == 1
                ]  # fmt: skip
                if partners:
                    second = any(o in catechols for o in partners)
                    catechols.add(i)
                    key = "catechol_second" if second else "catechol_first"
                    add(i, "catechol", *_GENERIC[key], False)
                else:
                    add(i, "phenol", *_GENERIC["phenol"], False)
    return sites


def _retitrated(fragment: dict, changes: list[dict]) -> dict:
    """Rebuild a library fragment with the listed sites flipped."""
    from .fragments import prepare_fragment

    meta = fragment["metadata"]
    key = next(k for k in ("amino_acid", "peptide", "reagent") if k in meta)
    mol = Chem.MolFromSmiles(meta[key]["reacting_form_smiles"])
    for site in changes:
        # Heavy atoms of library fragments are numbered in SMILES order.
        atom = mol.GetAtomWithIdx(site["atom"] - 1)
        protonate = not site["protonated"]
        charge = (1 if protonate else 0) if site["base"] else (0 if protonate else -1)
        hydrogens = atom.GetTotalNumHs() + charge - atom.GetFormalCharge()
        atom.SetFormalCharge(charge)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(hydrogens)
    Chem.SanitizeMol(mol)
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True, rootedAtAtom=0)
    order = list(
        mol.GetPropsAsDict(includePrivate=True, includeComputed=True)["_smilesAtomOutputOrder"]
    )
    # A neutral guanidine has an imine C=N whose E/Z geometry is not given; accept
    # that only when every stereocentre is still defined.
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    guanidine = any(s["group"] == "guanidinium" and s["protonated"] for s in changes)
    new = prepare_fragment(
        smiles=smiles,
        allow_undefined_stereo=guanidine and all(label != "?" for _, label in centres),
        attachment_atom=1,
        seed=meta["geometry"]["seed"],
        conformers=1 + len(fragment.get("conformers") or []),
        dielectric=78.5,
    )["fragment"]
    new_id = {old + 1: position + 1 for position, old in enumerate(order)}
    record = {**meta[key], "reacting_form_smiles": smiles}
    if key == "peptide":
        record["residues"] = [
            {**r, "heavy_atom_ids": sorted(new_id[i] for i in r["heavy_atom_ids"])}
            for r in record["residues"]
        ]
    flips = ", ".join(
        f"{s['group']} {'protonated' if not s['protonated'] else 'deprotonated'}" for s in changes
    )
    new["metadata"][key] = record
    new["metadata"]["label"] = f"{meta.get('label', key)} [{flips}]"
    return new


def _set_protons(fragment: dict, order: list[int], wanted: set[int]) -> dict:
    """Copy of a generated polymer in which exactly `wanted` of `order` are ammoniums.

    A polymer cannot be re-embedded per state: protons are removed, or added along
    the free tetrahedral direction, in every stored shape.
    """
    import copy
    import math

    g = _Graph(fragment)
    drop = {
        next(j for j, _, _ in g.ns[n] if g.element[j] == "H")
        for n in order if g.charge[n] == 1 and n not in wanted
    }  # fmt: skip
    gain = [n for n in order if g.charge[n] != 1 and n in wanted]
    if not drop and not gain:
        return fragment
    out = copy.deepcopy(fragment)
    index = {a["id"]: k for k, a in enumerate(out["atoms"])}
    shapes = [[a["position"] for a in out["atoms"]]] + list(out.get("conformers") or [])
    template = next(a for a in out["atoms"] if a["element"] == "H")
    link = next(b for b in out["bonds"] if template["id"] in (b["a"], b["b"]))
    last = max(index)
    added = []
    for n in gain:
        last += 1
        points = []
        for shape in shapes:
            centre = shape[index[n]]
            away = [0.0, 0.0, 0.0]
            for j, _, _ in g.ns[n]:
                step = [shape[index[j]][k] - centre[k] for k in range(3)]
                length = math.hypot(*step)
                away = [away[k] - step[k] / length for k in range(3)]
            length = math.hypot(*away) or 1.0
            points.append([centre[k] + 1.02 * away[k] / length for k in range(3)])
        atom = copy.deepcopy(template)
        atom.update(id=last, name=f"H{last}", position=points[0], formal_charge=0)
        atom["metadata"] = {**atom.get("metadata", {}), "original_atom_id": None, "added_hydrogen": True,
                            "isotope": 0, "chiral_tag": "CHI_UNSPECIFIED", "cip_code": None}
        added.append((atom, n, points))
        out["bonds"].append({**copy.deepcopy(link), "a": n, "b": last})
    charges = {n: int(n in wanted) for n in order}
    for atom in out["atoms"]:
        if atom["id"] in charges:
            atom["formal_charge"] = charges[atom["id"]]
    kept = [k for k, a in enumerate(out["atoms"]) if a["id"] not in drop]
    out["atoms"] = [out["atoms"][k] for k in kept] + [atom for atom, _, _ in added]
    if out.get("conformers"):
        out["conformers"] = [
            [shape[k] for k in kept] + [points[number + 1] for _, _, points in added]
            for number, shape in enumerate(out["conformers"])
        ]
    out["bonds"] = [b for b in out["bonds"] if b["a"] not in drop and b["b"] not in drop]
    _update_mapping(out, charges, drop, added)
    return out


def _update_mapping(fragment: dict, charges: dict, drop: set, added: list) -> None:
    """Keep the per-atom provenance of a retitrated fragment in step with its graph."""
    mapping = fragment["metadata"].get("atom_mapping")
    if mapping is None:
        return
    mapping = [entry for entry in mapping if entry["id"] not in drop]
    by_id = {entry["id"]: entry for entry in mapping}
    for entry in mapping:
        for key in ("neighbor_ids", "hydrogen_ids"):
            if key in entry:
                entry[key] = [i for i in entry[key] if i not in drop]
    for atom, nitrogen, _ in added:
        entry = {"id": atom["id"], "original_atom_id": None, "added_hydrogen": True,
                 "element": "H", "name": atom["name"], "formal_charge": 0, "isotope": 0,
                 "chiral_tag": "CHI_UNSPECIFIED", "cip_code": None,
                 "neighbor_ids": [nitrogen], "hydrogen_ids": []}  # fmt: skip
        mapping.append(entry)
        for key in ("neighbor_ids", "hydrogen_ids"):
            if nitrogen in by_id and key in by_id[nitrogen]:
                by_id[nitrogen][key] = [*by_id[nitrogen][key], atom["id"]]
    for identifier, charge in charges.items():
        if identifier in by_id:
            by_id[identifier]["formal_charge"] = charge
    fragment["metadata"]["atom_mapping"] = mapping


def _titrate_polymer(fragment: dict, ph: float) -> tuple[dict, dict]:
    """Pendant amines of the cyclodextrin polymer, one Henderson-Hasselbalch pKa.

    The expected number is protonated, in an order drawn when the polymer was built.
    """
    order = fragment["metadata"]["polymer"]["protonation_order"]
    pka, source = _GENERIC["amine1"]
    fraction = protonated_fraction(pka, ph)
    site = {"group": f"{len(order)} pendant amines", "pka": pka, "source": source,
            "protonated_fraction": round(fraction, 4)}  # fmt: skip
    return _set_protons(fragment, order, set(order[: int(fraction * len(order) + 0.5)])), site


def _titrate_pei(fragment: dict, ph: float) -> tuple[dict, dict]:
    """Branched PEI follows one experimental curve for the whole polymer.

    The order in which nitrogens protonate is fixed when the polymer is built, so
    higher pH only removes protons.
    """
    order = fragment["metadata"]["polymer"]["protonation_order"]
    fraction = pei_protonated_fraction(ph)
    site = {"group": f"{len(order)} pendant amines of branched PEI", "source": "CH, whole-polymer curve",
            "protonated_fraction": round(fraction, 4)}  # fmt: skip
    if not _PEI_TITRATION[0][0] <= ph <= _PEI_TITRATION[-2][0]:
        site["source"] += ", pH outside the titrated range"
    return _set_protons(fragment, order, set(order[: int(fraction * len(order) + 0.5)])), site


def apply_ph(step: dict, ph: float, junction_pka: float | None = None) -> dict:
    """Set the protonation of one resolved single-fragment graft step for a build pH.

    Library fragments (amino acids, peptides, reagents) are re-titrated at every
    ionizable site; a supplied molecule keeps the charges it came with. The
    grafted nitrogen is neutral unless protonate_junction forces it or
    junction_pka gives it a pKa. Sites that are partly protonated are split into
    variants, returned as a mix.
    """
    fragment = step["fragment"]
    donor = next(a for a in fragment["atoms"] if a["id"] == fragment["attachment_atom"])
    report: dict = {"ph": float(ph), "sites": []}
    out = {k: v for k, v in step.items() if k != "fragment"}
    junction_charged = False
    if donor["element"] == "N":
        if "protonate_junction" in step:
            report["junction"] = {"set_by": "protonate_junction"}
            junction_charged = bool(step["protonate_junction"])
        elif step.get("junction_fraction") is not None:
            # A stated fraction stands at every pH.
            if junction_pka is not None:
                raise ValueError("Give junction_fraction or junction_pka, not both")
            report["junction"] = {"set_by": "junction_fraction", "fraction": step["junction_fraction"]}
            junction_charged = step["junction_fraction"] > 0.5
        elif junction_pka is None:
            out["junction_fraction"] = 0.0
            report["junction"] = {"basis": _JUNCTION_NEUTRAL, "fraction": 0.0}
        else:
            pka = float(junction_pka)
            fraction = protonated_fraction(pka, ph)
            out["junction_fraction"] = fraction
            junction_charged = fraction > 0.5
            report["junction"] = {"basis": "junction_pka", "fraction": round(fraction, 4), "pka": pka}
    elif junction_pka is not None:
        raise ValueError("junction_pka applies to a nitrogen donor only")
    if _builtin_context(fragment)[0] == "polymer":
        titrate = _titrate_pei if fragment["metadata"]["polymer"].get("kind") == "branched_pei" else _titrate_polymer
        fragment, site = titrate(fragment, ph)
        report["sites"].append(site)
    elif not is_library_fragment(fragment):
        report["note"] = "supplied molecule: its groups keep their charges"
    fixed, split = [], []
    for site in titratable_sites(fragment, junction_charged):
        fraction = protonated_fraction(site["pka"], ph)
        report["sites"].append(
            {"group": site["group"], "pka": site["pka"], "source": site["source"],
             "protonated_fraction": round(fraction, 4)}
        )  # fmt: skip
        if _NEGLIGIBLE < fraction < 1 - _NEGLIGIBLE:
            split.append((site, fraction))
        elif (fraction > 0.5) != site["protonated"]:
            fixed.append(site)
    if len(split) > MAX_FRACTIONAL_SITES:
        # Keep the sites closest to half protonation; round the others.
        split.sort(key=lambda pair: abs(pair[1] - 0.5))
        for site, fraction in split[MAX_FRACTIONAL_SITES:]:
            if (fraction > 0.5) != site["protonated"]:
                fixed.append(site)
        split = split[:MAX_FRACTIONAL_SITES]
        report["note"] = "some partly protonated sites were rounded to their majority state"
    out["protonation"] = report
    variants = []
    for states in itertools.product((True, False), repeat=len(split)):
        ratio, changes = 1.0, list(fixed)
        for (site, fraction), protonated in zip(split, states, strict=True):
            ratio *= fraction if protonated else 1 - fraction
            if protonated != site["protonated"]:
                changes.append(site)
        variants.append((ratio, changes))
    built = [(r, _retitrated(fragment, c) if c else fragment) for r, c in variants]
    if len(built) == 1:
        return {**out, "fragment": built[0][1]}
    outer = ("reaction", "count", "fraction", "id", "seed", "cooperativity", "cooperativity_radius")
    component = {k: v for k, v in out.items() if k not in outer}
    return {
        **{k: v for k, v in out.items() if k in outer},
        # One group: the variants are the same nucleophile, counted together.
        "mix": [{**component, "fragment": f, "ratio": r, "group": 0} for r, f in built],
    }
