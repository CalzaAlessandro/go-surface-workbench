"""Block 2 versioned AMBER GAFF2 v3 force field and RBI charges (`L0_v2` in file names, JSON values and function names).

Implements:
- Integrity-verified resource loading from ``resources/reference/gaff2_v3/``.
- Graph-only chemical perception covering Priority 1+2 GO functional groups
  (GGG, GRT, HYD, EPX, EPH, EPT, CAB, CBX, CBD), invariant to atom numbering,
  residue labels, and Kekulé bond-order representation.
- Explicit rejection of Priority 3 unsupported chemistry (phenols, planar ethers,
  lactones/esters, lactols, aldehydes) and unparameterized covalent junctions.
- Deterministic 4-color DSATUR graph coloring of epoxide units (gx, gy, gz, ge)
  eliminating the intra- vs inter-epoxide 58.5 deg / 115 deg angle ambiguity.
- RBI charge calculator (fixed role charges when N_COO == 0;
  graph-distance sp2 sheet delocalization exp(-0.30 * d_graph) when N_COO > 0)
  plus auditable per-atom custom charge injection.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict, deque
from copy import deepcopy
from decimal import Decimal
from pathlib import Path
from typing import Any

import numpy as np

from .ff import FRAGMENTS as CURRENT_FRAGMENTS
from .ff import _assign_dedicated, load_fragment_library
from .model import _parse_int_image, junction_error_message, reject_unparameterized_groups


def _resolve_reference_dir(subpath: str) -> Path:
    """Resolve packaged or repository-relative reference assets."""
    pkg_candidate = Path(__file__).resolve().parent / "_resources" / "reference" / subpath
    if pkg_candidate.exists():
        return pkg_candidate
    repo_candidate = Path(__file__).resolve().parents[2] / "resources" / "reference" / subpath
    if repo_candidate.exists():
        return repo_candidate
    return pkg_candidate


DEFAULT_V3_REFERENCE = _resolve_reference_dir("gaff2_v3")
DEFAULT_V31_REFERENCE = _resolve_reference_dir("gaff2_v3.1")
DEFAULT_V32_REFERENCE = _resolve_reference_dir("gaff2_v3.2")
DEFAULT_CURRENT_REFERENCE = _resolve_reference_dir("current")

EPX_COLOR_TYPES = ("gx", "gy", "gz", "ge")
RES_COLORS_EPX = ("EPX", "EP2", "EP3", "EP4")
RES_COLORS_EPH = ("EPH", "EH2", "EH3", "EH4")
RES_COLORS_EPT = ("EPT", "ET2", "ET3", "ET4")

V3_RESIDUE_NAMES = (
    "GGG",
    "GRT",
    "HYD",
    "CAB",
    "CBX",
    "CBD",
    *RES_COLORS_EPX,
    *RES_COLORS_EPH,
    *RES_COLORS_EPT,
)
V31_EXTRA_RESIDUE_NAMES = ("PHN", "ETH", "EF1", "EF2", "LA6", "LC6", "LA5", "LC5")
V31_RESIDUE_NAMES = (*V3_RESIDUE_NAMES, *V31_EXTRA_RESIDUE_NAMES)
V32_RESIDUE_NAMES = (*V31_RESIDUE_NAMES, "LL5")
# Presets that share the additive edge-motif perception and charge model.
EDGE_PRESETS = ("gaff2_v3.1", "gaff2_v3.2")
# Patch presets share perception, charges and atom types with their parent. Their bundles differ in
# the epoxide angle rows and declare averaged impropers.
DEFAULT_AMBER_PRESET = "gaff2_v3.0.1"
PATCH_PARENTS = {
    "gaff2_v3.0.1": "gaff2_v3",
    "gaff2_v3.1.1": "gaff2_v3.1",
    "gaff2_v3.2.1": "gaff2_v3.2",
    "gaff2_v4-candidate": "gaff2_v3.2",
}
# Presets whose r0 and K also depend on the bond graph (``BOND_RULE.json``, see ``bond_rules``).
BOND_RULE_PRESETS = ("gaff2_v4-candidate",)


# Added to r0 in covalently periodic sheets only; finite flakes keep the released value. With
# r0(ga-ga) = 1.390 A the infinite graphene lattice relaxes to C-C = 1.403 A (finite QM models never
# contained an infinite lattice); +0.0195 A moves the minimum to 1.420 A. See
# research_trials/2026-12-02_lattice_r0_tradeoff.
# Each preset declares its own shift by name: a preset that is not listed here has none.
PERIODIC_BOND_R0_SHIFT_A: dict[str, dict[tuple[str, str], float]] = {
    "gaff2_v3": {("ga", "ga"): 0.0195},
    "gaff2_v3.1": {("ga", "ga"): 0.0195},
    "gaff2_v3.2": {("ga", "ga"): 0.0195},
    "gaff2_v3.0.1": {("ga", "ga"): 0.0195},
    "gaff2_v3.1.1": {("ga", "ga"): 0.0195},
    "gaff2_v3.2.1": {("ga", "ga"): 0.0195},
}


def base_preset(preset: str) -> str:
    """Released preset whose perception, charges and atom types ``preset`` uses."""
    return PATCH_PARENTS.get(preset, preset)


def assignment_preset(model: dict[str, Any], preset: str) -> str:
    """Released preset that assigns this sheet: ``base_preset``, with one exception.

    ``gaff2_v3.2`` rounds charges to six decimals and ``gaff2_v3`` does not. A bond-rule preset uses
    ``gaff2_v3`` on a sheet without phenol, ether, lactone or lactol, so covering them changes nothing there.
    """
    if preset in BOND_RULE_PRESETS and not set(classify_go_v32_roles(model)) - set(_ROLE_TO_CURRENT_LIB_KEY):
        return "gaff2_v3"
    return base_preset(preset)


def preset_notice(preset: str | None, *, grafted: bool = False) -> dict[str, str]:
    """``{"preset_notice": sentence}`` for a superseded preset, to merge into a result; else empty."""
    if preset in BOND_RULE_PRESETS:
        return {"preset_notice": f"{preset} is a candidate under test: its values may change; do not use it for "
                                 f"production ({DEFAULT_AMBER_PRESET} is the default)"}
    for patch, parent in PATCH_PARENTS.items():
        if preset == parent:
            advice = ("the corrected presets do not cover grafted sheets yet" if grafted
                      else f"use {patch} unless you reproduce earlier work")
            return {"preset_notice": f"{parent} is superseded: its energy depends on atom order; {advice}"}
    return {}


def graft_preset_error(preset: str) -> str:
    """Why a corrected preset cannot start a grafted sheet."""
    also = " (its bond lengths and one angle class also differ)" if preset in BOND_RULE_PRESETS else ""
    return (
        f"{preset} cannot be used for grafted sheets: it averages the improper torsions of every sp2 carbon, and "
        f"LEaP, which builds grafted sheets, writes one per centre. Use {base_preset(preset)}: same atom types and "
        f"charges, but its energy depends on atom order{also}"
    )


# RBI is the charge model; L0_v2 is its identifier in file names, JSON values and function names.
RBI_NAMES = ("rbi", "RBI", "l0_v2", "L0_v2")


def charge_model_label(name: str | None) -> str | None:
    """Name of a charge model as shown to a reader: the stored identifier follows in brackets."""
    if name and name.lower().startswith(("l0_v2", "go_rbi")):
        return f"RBI ({name})"
    return name


FORCE_FIELD_PRESETS: dict[str, dict[str, Any]] = {
    "gaff2_v3": {
        "name": "gaff2_v3",
        "preset_id": "gaff2_v3",
        "version": "3.0.0",
        "tier": "historical",
        "default": False,
        "charge_model": "l0_v2",
        "frcmod_filename": "GO_gaff2_v3.frcmod",
        "bonded_model": "GAFF2 + GO_gaff2_v3.frcmod (18 lowercase GO-only types, 4-color DSATUR epoxides)",
        "status": "historical_order_dependent",
        "description": (
            "Historical AMBER GAFF2 v3 (18 GO-only types, 4-color epoxides) "
            "+ RBI charges (one per chemical role, HF/6-31G* RESP)."
        ),
    },
    "gaff2_v3.1": {
        "name": "gaff2_v3.1",
        "preset_id": "gaff2_v3.1",
        "version": "3.1.0",
        "tier": "optional_extension",
        "default": False,
        "charge_model": "l0_v2_v31",
        "frcmod_filename": "GO_gaff2_v3.1.frcmod",
        "bonded_model": (
            "GAFF2 + GO_gaff2_v3.1.frcmod (30 lowercase GO-only types: frozen v3.0 + additive PHN/ETH/LAC)"
        ),
        "status": "historical_order_dependent",
        "description": (
            "Block 4B additive Priority-3 edge extension (phenols PHN, planar furanic ethers ETH, "
            "edge lactones LAC) over frozen GAFF2-GO 1.0 + RBI charges for these groups."
        ),
    },
    "gaff2_v3.2": {
        "name": "gaff2_v3.2",
        "preset_id": "gaff2_v3.2",
        "version": "3.2.0",
        "tier": "provisional_extension",
        "default": False,
        "charge_model": "l0_v2_v32",
        "frcmod_filename": "GO_gaff2_v3.2.frcmod",
        "bonded_model": (
            "GAFF2 + GO_gaff2_v3.2.frcmod (37 lowercase GO-only types: frozen v3.1 + additive edge lactol)"
        ),
        "status": "historical_order_dependent_lactol",
        "description": (
            "gaff2_v3.1 plus the edge lactol (cyclic hemiacetal). The lactol terms are provisional: "
            "fitted on two model compounds, not tested next to other oxygen groups or in dynamics."
        ),
    },
    "gaff2_v3.0.1": {
        "name": "gaff2_v3.0.1",
        "preset_id": "gaff2_v3.0.1",
        "version": "3.0.1",
        "tier": "patch_candidate",
        "default": True,
        "charge_model": "l0_v2",
        "frcmod_filename": "GO_gaff2_v3.0.1.frcmod",
        "bonded_model": "gaff2_v3 with colour-independent epoxide angles and averaged impropers",
        "status": "provisional_bonded_invariance_patch",
        "description": (
            "gaff2_v3 without the dependence on epoxide colour and atom order. The three-epoxide "
            "angle value is provisional."
        ),
    },
    "gaff2_v3.1.1": {
        "name": "gaff2_v3.1.1",
        "preset_id": "gaff2_v3.1.1",
        "version": "3.1.1",
        "tier": "patch_candidate",
        "default": False,
        "charge_model": "l0_v2_v31",
        "frcmod_filename": "GO_gaff2_v3.1.1.frcmod",
        "bonded_model": "gaff2_v3.1 with colour-independent epoxide angles and averaged impropers",
        "status": "provisional_bonded_invariance_patch",
        "description": (
            "gaff2_v3.1 without the dependence on epoxide colour and atom order. The three-epoxide "
            "angle value is provisional."
        ),
    },
    "gaff2_v3.2.1": {
        "name": "gaff2_v3.2.1",
        "preset_id": "gaff2_v3.2.1",
        "version": "3.2.1",
        "tier": "patch_candidate",
        "default": False,
        "charge_model": "l0_v2_v32",
        "frcmod_filename": "GO_gaff2_v3.2.1.frcmod",
        "bonded_model": "gaff2_v3.2 with colour-independent epoxide angles and averaged impropers",
        "status": "provisional_bonded_invariance_patch",
        "description": (
            "gaff2_v3.2 without the dependence on epoxide colour and atom order. The three-epoxide "
            "angle value is provisional. The lactol terms stay provisional."
        ),
    },
    "gaff2_v4-candidate": {
        "name": "gaff2_v4-candidate",
        "preset_id": "gaff2_v4-candidate",
        "version": "4.0.0-candidate",
        "tier": "candidate",
        "default": False,
        "charge_model": "l0_v2",
        "frcmod_filename": "GO_gaff2_v4-candidate.frcmod",
        "bonded_model": (
            "gaff2_v3.2.1 angles, torsions, averaged impropers and LJ; r0 and K of C-C and C-O bonds "
            "from the bond graph (BOND_RULE.json), the same for finite and periodic sheets"
        ),
        "status": "candidate_values_not_final",
        "description": (
            "Under test, not for production. Bond lengths follow the pi bond order and the crowding of the "
            "epoxides, with no separate lattice correction. Phenol, ether, lactone and lactol keep the bond "
            "terms of gaff2_v3.2.1, outside the fit. Charges as gaff2_v3.2.1. Known defect: an aromatic C–C bond whose "
            "neighbours are all sp3 comes out at 1.28-1.31 A, shorter than a double bond (about 1.34 A)."
        ),
    },
    "gaff2_current": {
        "name": "gaff2_current",
        "preset_id": "gaff2_current",
        "version": "1.0.0",
        "tier": "legacy",
        "default": False,
        "charge_model": "current_lib",
        "frcmod_filename": "GO_gaff2.frcmod",
        "bonded_model": "GAFF2 + GO_gaff2.frcmod (legacy 10-type fragment libraries)",
        "status": "legacy_deprecated",
        "description": (
            "Deprecated legacy 10-type GO_gaff2.frcmod + fragment library charges "
            "(known defects on COO-/COOH; retained only for backwards compatibility)."
        ),
    },
}

_PRESET_ALIASES = {
    "gaff2_v3": "gaff2_v3",
    "gaff2-v3": "gaff2_v3",
    "v3": "gaff2_v3",
    "gaff2_go_1.0": "gaff2_v3",
    "gaff2-go-1.0": "gaff2_v3",
    "recommended": DEFAULT_AMBER_PRESET,
    "resp-l0-v2": "gaff2_v3",
    "gaff2_v3.1": "gaff2_v3.1",
    "gaff2-v3.1": "gaff2_v3.1",
    "gaff2_v3_1": "gaff2_v3.1",
    "v3.1": "gaff2_v3.1",
    "gaff2_go_1.1": "gaff2_v3.1",
    "gaff2-go-1.1": "gaff2_v3.1",
    "gaff2_v3.2": "gaff2_v3.2",
    "gaff2-v3.2": "gaff2_v3.2",
    "gaff2_v3_2": "gaff2_v3.2",
    "v3.2": "gaff2_v3.2",
    "gaff2_v3.0.1": "gaff2_v3.0.1",
    "gaff2-v3.0.1": "gaff2_v3.0.1",
    "v3.0.1": "gaff2_v3.0.1",
    "gaff2_v3.1.1": "gaff2_v3.1.1",
    "gaff2-v3.1.1": "gaff2_v3.1.1",
    "v3.1.1": "gaff2_v3.1.1",
    "gaff2_v3.2.1": "gaff2_v3.2.1",
    "gaff2-v3.2.1": "gaff2_v3.2.1",
    "v3.2.1": "gaff2_v3.2.1",
    "gaff2_v4-candidate": "gaff2_v4-candidate",
    "v4-candidate": "gaff2_v4-candidate",
    "gaff2_current": "gaff2_current",
    "gaff2-current": "gaff2_current",
    "current": "gaff2_current",
    "resp-current": "gaff2_current",
    "legacy": "gaff2_current",
}

_ROLE_TO_CURRENT_LIB_KEY = {
    "scaffold_C": ("GGG", "CX"),
    "edge_C": ("GRT", "CH"),
    "edge_H": ("GRT", "HC"),
    "hydroxyl_C": ("HYD", "CL"),
    "hydroxyl_O": ("HYD", "OL"),
    "hydroxyl_H": ("HYD", "HL"),
    "epoxide_C": ("EPX", "CY"),
    "epoxide_O": ("EPX", "OE"),
    "EPH_C": ("EPH", "CZ"),
    "EPH_CH": ("EPH", "CK"),
    "EPH_H": ("EPH", "HK"),
    "EPH_O": ("EPH", "OE"),
    "EPT_C": ("EPT", "CP"),
    "EPT_H": ("EPT", "HP"),
    "EPT_O": ("EPT", "OE"),
    "carbonyl_C": ("CAB", "CN"),
    "carbonyl_O": ("CAB", "ON"),
    "COOH_anchor": ("CBX", "CY"),
    "COOH_C": ("CBX", "C4"),
    "COOH_O": ("CBX", "OJ"),
    "COOH_OH": ("CBX", "OK"),
    "COOH_H": ("CBX", "HK"),
    "COO_anchor": ("CBD", "CY"),
    "COO_C": ("CBD", "C4"),
    "COO_O": ("CBD", "OJ"),
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _reject_duplicate_json_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON object key: {k!r}")
        out[k] = v
    return out


def resolve_force_field_preset(name: str | None) -> str:
    """Resolve a user preset name or alias into a canonical preset identifier."""
    if name is None:
        return DEFAULT_AMBER_PRESET
    key = str(name).strip().lower()
    canonical = _PRESET_ALIASES.get(key)
    if canonical is None:
        choices = ", ".join(sorted(FORCE_FIELD_PRESETS))
        raise ValueError(f"Unknown force-field preset {name!r}; choose from {choices}")
    return canonical


def list_force_field_presets() -> list[dict[str, Any]]:
    """Return metadata records for packaged AMBER GO force-field presets."""
    order = ("gaff2_v3", "gaff2_v3.1", "gaff2_v3.2", *PATCH_PARENTS, "gaff2_current")
    return [
        {
            **FORCE_FIELD_PRESETS[k],
            "periodic_bond_r0_shift_A": {"-".join(p): v for p, v in PERIODIC_BOND_R0_SHIFT_A.get(k, {}).items()},
        }
        for k in order
    ]


def _verify_bundle_common(
    ref_dir: Path,
    *,
    label: str,
    required_files: set[str],
    frcmod_name: str,
    charges_name: str,
    lib_suffix: str,
) -> dict[str, Any]:
    prov_path = ref_dir / "PROVENANCE.json"
    if not prov_path.is_file():
        raise ValueError(f"Missing {label} PROVENANCE.json in {ref_dir}")
    prov_bytes = prov_path.read_bytes()
    prov_sha256 = _sha256_bytes(prov_bytes)
    provenance = json.loads(
        prov_bytes.decode("utf-8"),
        object_pairs_hook=_reject_duplicate_json_keys,
    )
    if not isinstance(provenance, dict):
        raise ValueError("Malformed PROVENANCE.json: top-level JSON value must be an object")
    files = provenance.get("files")
    if not isinstance(files, dict):
        raise ValueError("Malformed PROVENANCE.json: missing files manifest")
    missing_required = sorted(required_files - set(files))
    if missing_required:
        raise ValueError(
            f"Incomplete {label} bundle manifest; missing required entries: {missing_required}"
        )
    expected_names = set(files) | {"PROVENANCE.json"}
    extra_files = sorted(
        p.name for p in ref_dir.iterdir() if p.name not in expected_names
    )
    if extra_files:
        raise ValueError(
            f"Unmanifested file(s) found in {label} bundle directory: {extra_files}"
        )
    payload_bytes: dict[str, bytes] = {}
    for fname, meta in files.items():
        if not isinstance(fname, str) or Path(fname).name != fname or Path(fname).is_absolute():
            raise ValueError(f"Unsafe manifest file name in PROVENANCE.json: {fname!r}")
        if not isinstance(meta, dict) or not isinstance(meta.get("sha256"), str):
            raise ValueError(f"Malformed manifest entry for {fname!r} in PROVENANCE.json")
        target = ref_dir / fname
        if not target.is_file():
            raise ValueError(f"Missing {label} bundle file: {target}")
        raw = target.read_bytes()
        if _sha256_bytes(raw) != meta["sha256"]:
            raise ValueError(f"{label} SHA-256 mismatch for {fname}")
        payload_bytes[fname] = raw
    lib_bytes = {
        fname: payload_bytes[fname]
        for fname in sorted(files)
        if fname.endswith(lib_suffix)
    }
    return {
        "reference_dir": str(ref_dir),
        "provenance": provenance,
        "provenance_sha256": prov_sha256,
        "frcmod_path": ref_dir / frcmod_name,
        "frcmod_sha256": files[frcmod_name]["sha256"],
        "frcmod_bytes": payload_bytes[frcmod_name],
        "l0_v2_path": ref_dir / charges_name,
        "l0_v2_sha256": files[charges_name]["sha256"],
        "l0_v2_bytes": payload_bytes[charges_name],
        "lib_bytes": lib_bytes,
        "bond_rule_bytes": payload_bytes.get("BOND_RULE.json"),
    }


def verify_v3_bundle(
    reference_dir: str | Path | None = None, *, preset: str = "gaff2_v3"
) -> dict[str, Any]:
    """Verify presence and SHA-256 checksums of every file of ``gaff2_v3`` or its patch preset."""
    ref_dir = Path(reference_dir or _resolve_reference_dir(preset)).resolve()
    required_files = {
        f"GO_{preset}.frcmod",
        "L0_v2_charges.json",
        f"leaprc.go_{preset}",
        f"GO_{preset}_ffnonbonded.itp",
        f"GO_{preset}_ffbonded.itp",
        f"GO_{preset}_openmm.xml",
        f"GO_{preset}_lammps.inc",
    } | {f"{res}_{preset}.lib" for res in V3_RESIDUE_NAMES}
    return _verify_bundle_common(
        ref_dir,
        label=preset,
        required_files=required_files,
        frcmod_name=f"GO_{preset}.frcmod",
        charges_name="L0_v2_charges.json",
        lib_suffix=f"_{preset}.lib",
    )


def verify_v31_bundle(
    reference_dir: str | Path | None = None, *, preset: str = "gaff2_v3.1"
) -> dict[str, Any]:
    """Verify presence and SHA-256 checksums of every file of ``gaff2_v3.1`` or its patch preset."""
    ref_dir = Path(reference_dir or _resolve_reference_dir(preset)).resolve()
    required_files = {
        f"GO_{preset}.frcmod",
        "L0_v2_v31_charges.json",
        f"leaprc.go_{preset}",
        f"GO_{preset}_ffnonbonded.itp",
        f"GO_{preset}_ffbonded.itp",
        f"GO_{preset}_openmm.xml",
        f"GO_{preset}_lammps.inc",
    } | {f"{res}_{preset}.lib" for res in V31_RESIDUE_NAMES}
    return _verify_bundle_common(
        ref_dir,
        label=preset,
        required_files=required_files,
        frcmod_name=f"GO_{preset}.frcmod",
        charges_name="L0_v2_v31_charges.json",
        lib_suffix=f"_{preset}.lib",
    )



def verify_v32_bundle(
    reference_dir: str | Path | None = None, *, preset: str = "gaff2_v3.2"
) -> dict[str, Any]:
    """Verify presence and SHA-256 checksums of every file of ``gaff2_v3.2`` or its patch preset."""
    ref_dir = Path(reference_dir or _resolve_reference_dir(preset)).resolve()
    static_files = {
        f"leaprc.go_{preset}",
        f"GO_{preset}_ffnonbonded.itp",
        f"GO_{preset}_ffbonded.itp",
        f"GO_{preset}_openmm.xml",
        f"GO_{preset}_lammps.inc",
    }
    if preset in BOND_RULE_PRESETS:  # files that look bonds up by type cannot hold the rule
        static_files = {"BOND_RULE.json"}
    required_files = {f"GO_{preset}.frcmod", "L0_v2_v32_charges.json"} | static_files | {
        f"{res}_{preset}.lib" for res in V32_RESIDUE_NAMES}
    return _verify_bundle_common(
        ref_dir,
        label=preset,
        required_files=required_files,
        frcmod_name=f"GO_{preset}.frcmod",
        charges_name="L0_v2_v32_charges.json",
        lib_suffix=f"_{preset}.lib",
    )

def _check_v3_preconditions(model: dict[str, Any], *, allow_lactol: bool = False) -> None:
    metadata = model.get("metadata", {})
    if metadata.get("requires_parameterization") or any(
        a.get("metadata", {}).get("junction") for a in model.get("atoms", [])
    ):
        raise ValueError(junction_error_message(model))
    if not allow_lactol:
        reject_unparameterized_groups(model)
    atoms = model.get("atoms", [])
    if not atoms:
        raise ValueError("Model contains no atoms")
    bad_el = sorted({a.get("element") for a in atoms if a.get("element") not in ("C", "H", "O")})
    if bad_el:
        raise ValueError(
            f"Unsupported elements in gaff2_v3 GO domain (expected C/H/O only): {bad_el}"
        )


def _classify_single_epoxy(
    c1: int, c2: int, o_idx: int, atoms: list[dict[str, Any]], adj: list[list[int]]
) -> dict[int, str]:
    el = [a["element"] for a in atoms]
    sub: dict[int, str] = {}
    hs_by_c = {}
    for c in (c1, c2):
        if len(adj[c]) != 4:
            raise ValueError(f"Epoxide carbon {atoms[c]['id']} must have coordination 4")
        c_nbs = [j for j in adj[c] if el[j] == "C"]
        o_nbs = [j for j in adj[c] if el[j] == "O"]
        h_nbs = [j for j in adj[c] if el[j] == "H"]
        if o_nbs != [o_idx] or len(h_nbs) > 1 or len(c_nbs) + len(h_nbs) != 3:
            raise ValueError(
                f"Unsupported Priority-3 substitution at epoxide carbon {atoms[c]['id']}"
            )
        hs_by_c[c] = h_nbs
    n_h1, n_h2 = len(hs_by_c[c1]), len(hs_by_c[c2])
    if n_h1 == 0 and n_h2 == 0:
        sub[o_idx] = "epoxide_O"
        sub[c1] = "epoxide_C"
        sub[c2] = "epoxide_C"
    elif n_h1 + n_h2 == 1:
        sub[o_idx] = "EPH_O"
        if n_h1 == 1:
            sub[c1], sub[c2] = "EPH_CH", "EPH_C"
            sub[hs_by_c[c1][0]] = "EPH_H"
        else:
            sub[c2], sub[c1] = "EPH_CH", "EPH_C"
            sub[hs_by_c[c2][0]] = "EPH_H"
    elif n_h1 == 1 and n_h2 == 1:
        sub[o_idx] = "EPT_O"
        sub[c1], sub[c2] = "EPT_C", "EPT_C"
        sub[hs_by_c[c1][0]] = "EPT_H"
        sub[hs_by_c[c2][0]] = "EPT_H"
    else:
        raise ValueError("Unsupported >1 H substitution on epoxide pair")
    return sub


def _classify_hydroxyl(
    c: int, o_idx: int, h_idx: int, atoms: list[dict[str, Any]], adj: list[list[int]]
) -> dict[int, str]:
    el = [a["element"] for a in atoms]
    if len(adj[c]) == 4 and all(el[j] == "C" for j in adj[c] if j != o_idx):
        return {c: "hydroxyl_C", o_idx: "hydroxyl_O", h_idx: "hydroxyl_H"}
    if len(adj[c]) == 3 and sorted(el[j] for j in adj[c]) == ["C", "O", "O"]:
        return _classify_carboxyl(c, atoms, adj)
    if len(adj[c]) == 3:
        raise ValueError(
            f"Unsupported Priority-3 phenolic sp2-OH environment at carbon {atoms[c]['id']}"
        )
    raise ValueError(
        f"Unsupported Priority-3 hydroxyl environment (lactol/gem-diol/CHOH) at atom {atoms[c]['id']}"
    )


def _classify_carboxyl(c: int, atoms: list[dict[str, Any]], adj: list[list[int]]) -> dict[int, str]:
    el = [a["element"] for a in atoms]
    if len(adj[c]) != 3:
        raise ValueError(f"Carboxyl carbon {atoms[c]['id']} must be trigonal")
    c_nbs = [j for j in adj[c] if el[j] == "C"]
    o_nbs = [j for j in adj[c] if el[j] == "O"]
    if len(c_nbs) != 1 or len(o_nbs) != 2:
        raise ValueError(f"Unsupported carboxyl connectivity at carbon {atoms[c]['id']}")
    anchor = c_nbs[0]
    if len(adj[anchor]) != 3 or any(el[j] != "C" for j in adj[anchor]):
        raise ValueError(
            f"Carboxyl anchor {atoms[anchor]['id']} must be a bare sp2 ring carbon"
        )
    oh_oxy, c_o_oxy = [], []
    for oi in o_nbs:
        if len(adj[oi]) == 1:
            c_o_oxy.append(oi)
        elif len(adj[oi]) == 2 and any(el[j] == "H" for j in adj[oi]):
            oh_oxy.append(oi)
        else:
            raise ValueError(
                f"Unsupported Priority-3 ester/lactone/peroxide O at atom {atoms[oi]['id']}"
            )
    if len(oh_oxy) == 1 and len(c_o_oxy) == 1:
        oi = oh_oxy[0]
        hi = next(j for j in adj[oi] if el[j] == "H")
        return {
            anchor: "COOH_anchor",
            c: "COOH_C",
            c_o_oxy[0]: "COOH_O",
            oi: "COOH_OH",
            hi: "COOH_H",
        }
    if len(c_o_oxy) == 2:
        return {anchor: "COO_anchor", c: "COO_C", c_o_oxy[0]: "COO_O", c_o_oxy[1]: "COO_O"}
    raise ValueError(f"Unsupported dihydroxy/ester carboxyl motif at carbon {atoms[c]['id']}")


def classify_go_v3_roles(model: dict[str, Any]) -> list[str]:
    """Perceive all 25 Priority 1+2 GO chemical roles strictly from (element, bonds) graph."""
    _check_v3_preconditions(model)
    atoms = model["atoms"]
    n = len(atoms)
    id2i = {a["id"]: i for i, a in enumerate(atoms)}
    adj: list[list[int]] = [[] for _ in range(n)]
    seen_pairs: set[tuple[int, int]] = set()
    for b in model["bonds"]:
        i, j = id2i[b["a"]], id2i[b["b"]]
        if i == j:
            raise ValueError(f"Self-loop bond at atom {atoms[i]['id']}")
        pair = (min(i, j), max(i, j))
        if pair in seen_pairs:
            raise ValueError(
                f"Duplicate bond between atoms {atoms[i]['id']} and {atoms[j]['id']}"
            )
        seen_pairs.add(pair)
        adj[i].append(j)
        adj[j].append(i)

    # Validate hydrogen valence before element loops so ordering never masks invalid H-H or dangling H bonds.
    for i, a in enumerate(atoms):
        if a["element"] == "H":
            if len(adj[i]) != 1 or atoms[adj[i][0]]["element"] not in ("C", "O"):
                raise ValueError(f"Unsupported hydrogen valence at atom {a['id']}")

    roles = [""] * n

    def assign(idx: int, role: str) -> None:
        if roles[idx] and roles[idx] != role:
            raise ValueError(
                f"Conflicting chemical environments at atom {atoms[idx]['id']}: "
                f"{roles[idx]} vs {role}"
            )
        roles[idx] = role

    for i, a in enumerate(atoms):
        if a["element"] != "O":
            continue
        c_nbs = [j for j in adj[i] if atoms[j]["element"] == "C"]
        h_nbs = [j for j in adj[i] if atoms[j]["element"] == "H"]
        if len(c_nbs) + len(h_nbs) != len(adj[i]):
            raise ValueError(f"Unsupported O-O or non-CH bond at oxygen {a['id']}")
        if len(c_nbs) == 2 and not h_nbs:
            c1, c2 = c_nbs
            if c2 not in adj[c1]:
                raise ValueError(
                    f"Unsupported Priority-3 non-epoxide ether/lactone oxygen at atom {a['id']}"
                )
            sub = _classify_single_epoxy(c1, c2, i, atoms, adj)
        elif len(c_nbs) == 1 and len(h_nbs) == 1:
            sub = _classify_hydroxyl(c_nbs[0], i, h_nbs[0], atoms, adj)
        elif len(c_nbs) == 1 and not h_nbs:
            c = c_nbs[0]
            el_nbs = sorted(atoms[j]["element"] for j in adj[c])
            if len(adj[c]) == 3 and el_nbs == ["C", "C", "O"]:
                sub = {c: "carbonyl_C", i: "carbonyl_O"}
            elif len(adj[c]) == 3 and el_nbs == ["C", "O", "O"]:
                sub = _classify_carboxyl(c, atoms, adj)
            else:
                raise ValueError(
                    f"Unsupported Priority-3 C=O environment (e.g. aldehyde) at atom {atoms[c]['id']}"
                )
        else:
            raise ValueError(f"Unsupported oxygen valence at atom {a['id']}")
        for idx, role in sub.items():
            assign(idx, role)

    for i, a in enumerate(atoms):
        if roles[i]:
            continue
        if a["element"] == "C":
            els = sorted(atoms[j]["element"] for j in adj[i])
            if els == ["C", "C", "H"]:
                hi = next(j for j in adj[i] if atoms[j]["element"] == "H")
                assign(i, "edge_C")
                assign(hi, "edge_H")
            elif els == ["C", "C", "C"]:
                assign(i, "scaffold_C")
            else:
                raise ValueError(
                    f"Unsupported carbon environment at atom {a['id']} (neighbors={els})"
                )
        elif a["element"] == "H":
            if len(adj[i]) != 1 or atoms[adj[i][0]]["element"] != "C":
                raise ValueError(f"Unsupported hydrogen valence at atom {a['id']}")

    if any(not r for r in roles):
        bad = [atoms[i]["id"] for i, r in enumerate(roles) if not r]
        raise ValueError(f"Unclassified atoms in GO v3 perception: {bad}")
    return roles


def color_epoxides_v3(
    model: dict[str, Any], roles: list[str]
) -> tuple[dict[int, int], list[dict[str, Any]]]:
    """Deterministically color epoxide units {0,1,2,3} via DSATUR so adjacent epoxides differ."""
    roles = _validate_roles_arg(model, roles)
    atoms = model["atoms"]
    id2i = {a["id"]: i for i, a in enumerate(atoms)}
    adj: list[set[int]] = [set() for _ in range(len(atoms))]
    for b in model["bonds"]:
        i, j = id2i[b["a"]], id2i[b["b"]]
        adj[i].add(j)
        adj[j].add(i)

    epx_units: list[dict[str, Any]] = []
    atom_to_epx: dict[int, int] = {}
    for o_idx, r in enumerate(roles):
        if r in ("epoxide_O", "EPH_O", "EPT_O"):
            cs = sorted(j for j in adj[o_idx] if atoms[j]["element"] == "C")
            if len(cs) != 2:
                raise ValueError(f"Expected 2 epoxide carbons at atom {atoms[o_idx]['id']}")
            uid = len(epx_units)
            epx_units.append({"uid": uid, "o_idx": o_idx, "c_idxs": cs, "role": r})
            for c_idx in cs:
                if c_idx in atom_to_epx:
                    raise ValueError(f"Atom {atoms[c_idx]['id']} belongs to multiple epoxides")
                atom_to_epx[c_idx] = uid

    if not epx_units:
        return {}, []

    eadj: dict[int, set[int]] = {u: set() for u in range(len(epx_units))}
    for u, info in enumerate(epx_units):
        for c_idx in info["c_idxs"]:
            for nb in adj[c_idx]:
                v = atom_to_epx.get(nb)
                if v is not None and v != u:
                    eadj[u].add(v)

    colors: dict[int, int] = {}
    uncolored = set(range(len(epx_units)))
    while uncolored:
        def key_fn(u: int) -> tuple[int, int, int, int]:
            sat = len({colors[v] for v in eadj[u] if v in colors})
            deg = len(eadj[u])
            return (-sat, -deg, epx_units[u]["c_idxs"][0], epx_units[u]["c_idxs"][1])

        u = min(uncolored, key=key_fn)
        used_c = {colors[v] for v in eadj[u] if v in colors}
        col = next((c for c in range(4) if c not in used_c), None)
        if col is None:
            raise ValueError("Epoxide adjacency graph requires more than 4 colors (exceeds v3 palette)")
        colors[u] = col
        uncolored.remove(u)

    for u, nbs in eadj.items():
        for v in nbs:
            if colors[u] == colors[v]:
                raise RuntimeError("Adjacent epoxides received identical DSATUR color")

    atom_color = {c_idx: colors[u] for c_idx, u in atom_to_epx.items()}
    return atom_color, epx_units


def decompose_go_v3(
    model: dict[str, Any], roles: list[str] | None = None
) -> tuple[list[str], list[tuple[int, str, list[tuple[int, str]]]], list[str], dict[int, int]]:
    """Decompose GO graph into clean 1-unit v3 residues & return (roles, res_list, v3_types, atom_color)."""
    roles = _validate_roles_arg(model, roles)
    atoms = model["atoms"]
    n = len(atoms)
    id2i = {a["id"]: idx for idx, a in enumerate(atoms)}
    adj: list[list[int]] = [[] for _ in range(n)]
    for b in model["bonds"]:
        i, j = id2i[b["a"]], id2i[b["b"]]
        adj[i].append(j)
        adj[j].append(i)

    atom_color, _ = color_epoxides_v3(model, roles)
    used: set[int] = set()
    res_list: list[tuple[int, str, list[tuple[int, str]]]] = []
    v3_types = [""] * n
    rnum = 1

    for i in range(n):
        if i in used:
            continue
        r = roles[i]
        if r == "edge_C":
            hs = [j for j in adj[i] if roles[j] == "edge_H"]
            res_list.append((rnum, "GRT", [(i, "CH"), (hs[0], "HC")]))
            v3_types[i], v3_types[hs[0]] = "gb", "gh"
            used.update((i, hs[0]))
            rnum += 1
        elif r == "hydroxyl_C":
            o = next(j for j in adj[i] if roles[j] == "hydroxyl_O")
            h = next(j for j in adj[o] if roles[j] == "hydroxyl_H")
            res_list.append((rnum, "HYD", [(i, "CL"), (o, "OL"), (h, "HL")]))
            v3_types[i], v3_types[o], v3_types[h] = "g6", "gm", "gw"
            used.update((i, o, h))
            rnum += 1
        elif r == "epoxide_O":
            cs = sorted(j for j in adj[i] if roles[j] == "epoxide_C")
            col = atom_color[cs[0]]
            ct = EPX_COLOR_TYPES[col]
            res_list.append((rnum, RES_COLORS_EPX[col], [(cs[0], "CY"), (cs[1], "CZ"), (i, "OE")]))
            v3_types[cs[0]] = v3_types[cs[1]] = ct
            v3_types[i] = "gp"
            used.update((cs[0], cs[1], i))
            rnum += 1
        elif r == "EPH_O":
            c_ch = next(j for j in adj[i] if roles[j] == "EPH_CH")
            c_c = next(j for j in adj[i] if roles[j] == "EPH_C")
            h_k = next(j for j in adj[c_ch] if roles[j] == "EPH_H")
            col = atom_color[c_c]
            ct = EPX_COLOR_TYPES[col]
            res_list.append(
                (rnum, RES_COLORS_EPH[col], [(c_c, "CZ"), (c_ch, "CK"), (h_k, "HK"), (i, "OE")])
            )
            v3_types[c_c] = v3_types[c_ch] = ct
            v3_types[h_k], v3_types[i] = "g1", "gp"
            used.update((c_c, c_ch, h_k, i))
            rnum += 1
        elif r == "EPT_O":
            cs = sorted(j for j in adj[i] if roles[j] == "EPT_C")
            h0 = next(j for j in adj[cs[0]] if roles[j] == "EPT_H")
            h1 = next(j for j in adj[cs[1]] if roles[j] == "EPT_H")
            col = atom_color[cs[0]]
            ct = EPX_COLOR_TYPES[col]
            res_list.append(
                (
                    rnum,
                    RES_COLORS_EPT[col],
                    [(cs[0], "CP"), (cs[1], "CK"), (h1, "HK"), (i, "OE"), (h0, "HP")],
                )
            )
            v3_types[cs[0]] = v3_types[cs[1]] = ct
            v3_types[h0] = v3_types[h1] = "g1"
            v3_types[i] = "gp"
            used.update((cs[0], cs[1], h0, h1, i))
            rnum += 1
        elif r == "COOH_anchor":
            c4 = next(j for j in adj[i] if roles[j] == "COOH_C")
            oj = next(j for j in adj[c4] if roles[j] == "COOH_O")
            ok = next(j for j in adj[c4] if roles[j] == "COOH_OH")
            hk = next(j for j in adj[ok] if roles[j] == "COOH_H")
            res_list.append((rnum, "CBX", [(i, "CY"), (c4, "C4"), (oj, "OJ"), (ok, "OK"), (hk, "HK")]))
            v3_types[i], v3_types[c4], v3_types[oj], v3_types[ok], v3_types[hk] = (
                "gb",
                "gc",
                "go",
                "gm",
                "gw",
            )
            used.update((i, c4, oj, ok, hk))
            rnum += 1
        elif r == "COO_anchor":
            c4 = next(j for j in adj[i] if roles[j] == "COO_C")
            os_ = sorted(j for j in adj[c4] if roles[j] == "COO_O")
            res_list.append((rnum, "CBD", [(i, "CY"), (c4, "C4"), (os_[0], "OJ"), (os_[1], "OK")]))
            v3_types[i], v3_types[c4] = "gb", "gd"
            v3_types[os_[0]] = v3_types[os_[1]] = "gu"
            used.update((i, c4, os_[0], os_[1]))
            rnum += 1
        elif r == "carbonyl_C":
            o = next(j for j in adj[i] if roles[j] == "carbonyl_O")
            res_list.append((rnum, "CAB", [(i, "CN"), (o, "ON")]))
            v3_types[i], v3_types[o] = "gk", "gq"
            used.update((i, o))
            rnum += 1

    for i in range(n):
        if i in used:
            continue
        if roles[i] == "scaffold_C":
            res_list.append((rnum, "GGG", [(i, "CX")]))
            v3_types[i] = "ga"
            used.add(i)
            rnum += 1

    if len(used) != n or any(not t for t in v3_types):
        missing = [atoms[i]["id"] for i in range(n) if i not in used]
        raise ValueError(f"Unassigned atoms in GO v3 residue decomposition: {missing}")

    return roles, res_list, v3_types, atom_color


def _strict_int_formal_charge(value: Any, label: str) -> int:
    if isinstance(value, bool):
        raise ValueError(f"{label} must be an exact integer formal charge, got bool ({value!r})")
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        fval = float(value)
        if math.isfinite(fval) and fval.is_integer():
            return int(fval)
    raise ValueError(f"{label} must be an exact integer formal charge, got {value!r}")


def _validate_roles_arg(model: dict[str, Any], roles: list[str] | None) -> list[str]:
    expected = classify_go_v3_roles(model)
    if roles is None:
        return expected
    n_atoms = len(model.get("atoms", []))
    if not isinstance(roles, (list, tuple)) or len(roles) != n_atoms:
        raise ValueError(
            f"Explicit roles sequence length ({len(roles) if isinstance(roles, (list, tuple)) else type(roles).__name__}) "
            f"does not match model atom count ({n_atoms})"
        )
    out = list(roles)
    invalid = [r for r in out if not isinstance(r, str) or r not in _ROLE_TO_CURRENT_LIB_KEY]
    if invalid:
        raise ValueError(f"Unsupported role name(s) in roles argument: {invalid[:5]}")
    for idx, (got, exp) in enumerate(zip(out, expected, strict=True)):
        if got != exp:
            atom = model["atoms"][idx]
            raise ValueError(
                f"Explicit role mismatch at atom index {idx} "
                f"(id={atom.get('id')}, element={atom.get('element')}): "
                f"got {got!r}, expected {exp!r}"
            )
    return out


def _expected_formal_charge(model: dict[str, Any], roles: list[str]) -> int:
    n_coo = sum(1 for r in roles if r == "COO_anchor")
    expected = -n_coo
    if "formal_charge" in model and model["formal_charge"] is not None:
        fc = _strict_int_formal_charge(model["formal_charge"], "Model formal_charge")
        if fc != expected:
            raise ValueError(
                f"Model formal_charge={model['formal_charge']} disagrees with deprotonated carboxylate count (-{n_coo})"
            )
    fc_vals = [
        _strict_int_formal_charge(a["formal_charge"], f"Atom {a.get('id')} formal_charge")
        if a.get("formal_charge") is not None
        else 0
        for a in model["atoms"]
    ]
    all_atom_fc = bool(model["atoms"]) and all(
        a.get("formal_charge") is not None for a in model["atoms"]
    )
    if not model.get("metadata", {}).get("formal_charges_unknown"):
        if (any(v != 0 for v in fc_vals) or all_atom_fc) and sum(fc_vals) != expected:
            raise ValueError(
                f"Per-atom formal_charge sum ({sum(fc_vals)}) disagrees with carboxylate count (-{n_coo})"
            )
    return expected


def _round_v31_charges(
    q: np.ndarray,
    expected_fc: int,
    roles: list[str],
    role_charges: dict[str, float],
    delta_sheet: float,
    anchor_targets: list[tuple[int, list[tuple[int, float]], float]],
) -> np.ndarray:
    """Close the six-decimal vector without using atom IDs or the position in an array."""
    scale = 1_000_000
    # Ignore floating-point noise far below the output resolution before ranking.
    scaled = np.round(q * scale, 8)
    units = np.rint(scaled).astype(np.int64)
    target = expected_fc * scale
    diff = target - int(units.sum())
    if diff:
        # Apply the largest remainders first. Treat equal charges as a group:
        # changing only one equivalent site would make the result depend on its label.
        groups: dict[float, list[int]] = {}
        for i, value in enumerate(scaled):
            groups.setdefault(float(value), []).append(i)
        direction = 1 if diff > 0 else -1
        for value in sorted(groups, key=lambda v: (-direction * (v - round(v)), v)):
            remainder = direction * (value - round(value))
            if remainder <= 0:
                break
            indices = groups[value]
            if len(indices) <= abs(diff):
                units[indices] += direction
                diff -= direction * len(indices)
                if not diff:
                    break
    if diff:
        # When symmetry precludes the chosen group increments, balance each
        # carboxylate's rounded contribution at its own chemically distinct anchor.
        units = np.array([round(role_charges[role] * scale) for role in roles], dtype=np.int64)
        local = round(role_charges["COO_C"] * scale) + 2 * round(role_charges["COO_O"] * scale)
        for anchor, targets, weight_sum in anchor_targets:
            added = 0
            for j, weight in targets:
                increment = round(delta_sheet * (weight / weight_sum) * scale)
                units[j] += increment
                added += increment
            units[anchor] += -scale - local - round(role_charges["COO_anchor"] * scale) - added
    if int(units.sum()) != target:
        raise ValueError("RBI six-decimal integer charge closure failed")
    return units / scale


def _compute_dual_regime_l0_charges(
    model: dict[str, Any],
    roles: list[str],
    l0_data: dict[str, Any],
    l0_sha256: str,
    *,
    role_charges: dict[str, float],
    charge_model_label: str,
    close_six_decimals: bool = False,
) -> tuple[np.ndarray, dict[str, Any]]:
    atoms = model["atoms"]
    n_atoms = len(atoms)
    acceptor_roles = set(l0_data["acceptor_roles"])
    exclude_roles = set(l0_data["exclude_bfs_roles"])
    alpha = _to_charge_float(l0_data["alpha"])
    if isinstance(l0_data["d_max"], bool) or not isinstance(l0_data["d_max"], (int, np.integer)):
        raise ValueError("RBI d_max must be an integer")
    d_max = int(l0_data["d_max"])
    delta_sheet = _to_charge_float(l0_data["delta_sheet_e"])

    q = np.array([float(role_charges[r]) for r in roles], dtype=float)
    n_coo = sum(1 for r in roles if r == "COO_anchor")
    expected_fc = _expected_formal_charge(model, roles)

    # The rule was fitted without the anchor itself (distance zero), whatever else the sheet carries.
    min_distance = 1
    anchor_targets: list[tuple[int, list[tuple[int, float]], float]] = []
    if abs(delta_sheet) > 0.0 and n_coo > 0:
        # A site can be reached in multiple cells within d_max. Count each
        # physical image once, irrespective of how the unit cell was chosen.
        id2i = {a["id"]: i for i, a in enumerate(atoms)}
        pbc = model.get("pbc", [False] * 3)
        adj: list[list[tuple[int, int, int, int]]] = [[] for _ in atoms]
        for bond in model["bonds"]:
            a, b = bond["a"], bond["b"]
            dx, dy, dz = _parse_int_image(bond.get("image"), pbc, f"bond ({a}, {b})")
            adj[id2i[a]].append((id2i[b], dx, dy, dz))
            adj[id2i[b]].append((id2i[a], -dx, -dy, -dz))
        contributions: dict[int, list[float]] = defaultdict(list)
        m_mat = np.zeros((n_atoms, 4), dtype=float)
        for i, r in enumerate(roles):
            if r == "COO_C":
                m_mat[i, 0] = 1.0
            elif r == "COO_O":
                m_mat[i, 1] = 1.0
            elif r == "COO_anchor":
                m_mat[i, 2] = 1.0
                origin = (i, 0, 0, 0)
                dist = {origin: 0}
                dq = deque([origin])
                while dq:
                    u = dq.popleft()
                    if dist[u] >= d_max:
                        continue
                    for v, dx, dy, dz in adj[u[0]]:
                        site = (v, u[1] + dx, u[2] + dy, u[3] + dz)
                        if site not in dist and roles[v] not in exclude_roles:
                            dist[site] = dist[u] + 1
                            dq.append(site)
                targets = [
                    (j, 1.0 if alpha == 0.0 else math.exp(-alpha * d))
                    for (j, _, _, _), d in dist.items()
                    if min_distance <= d <= d_max and roles[j] in acceptor_roles
                ]
                if not targets:
                    raise ValueError(
                        f"No eligible sp2 acceptor carbon within d_max={d_max} bonds of carboxylate anchor {atoms[i]['id']}"
                    )
                wsum = math.fsum(w for _, w in targets)
                if close_six_decimals:
                    anchor_targets.append((i, targets, wsum))
                for j, w in targets:
                    contributions[j].append(w / wsum)
        for j, weights in contributions.items():
            m_mat[j, 3] = math.fsum(weights)
        for i, r in enumerate(roles):
            if r in ("COO_C", "COO_O", "COO_anchor"):
                q[i] = 0.0
        x_coo = np.array(
            [role_charges["COO_C"], role_charges["COO_O"], role_charges["COO_anchor"], delta_sheet],
            dtype=float,
        )
        q = q + m_mat @ x_coo
        regime = "anionic_sp2_delocalization"
    else:
        regime = "neutral_fixed_roles"

    if not np.all(np.isfinite(q)):
        raise ValueError("RBI charge calculation produced nonfinite values")
    net_q = float(q.sum())
    residual = net_q - float(expected_fc)
    if not math.isfinite(net_q) or not math.isfinite(residual) or abs(residual) >= 1e-9:
        raise ValueError(
            f"RBI charge conservation check failed: sum={net_q}, expected={expected_fc}"
        )

    charge_meta = {
        "charge_model": charge_model_label,
        "charge_graph": "atom_and_lattice_image" if n_coo else "fixed_roles",
        "regime": regime,
        "n_coo": n_coo,
        "formal_charge_e": expected_fc,
        "net_charge_e": net_q,
        "charge_residual_e": residual,
        "alpha": alpha,
        "d_max": d_max,
        "delta_sheet_e": delta_sheet,
        "l0_v2_sha256": l0_sha256,
    }
    if not close_six_decimals:
        return q, charge_meta

    q_closed = _round_v31_charges(q, expected_fc, roles, role_charges, delta_sheet, anchor_targets)
    fmt_dec_err = float(sum(Decimal(f"{float(v):.6f}") for v in q_closed) - Decimal(expected_fc))
    if fmt_dec_err != 0.0:
        raise RuntimeError(f"6-decimal Decimal closure check failed: residual={fmt_dec_err}")
    net_q_closed = float(math.fsum(q_closed.tolist()))
    residual_closed = net_q_closed - float(expected_fc)

    charge_meta.update({
        "net_charge_e": net_q_closed,
        "charge_residual_e": residual_closed,
        "min_acceptor_distance_bonds": min_distance,
        "exact_6dec_integer_closed": True,
        "net_charge_6dec_decimal_err_e": fmt_dec_err,
        "max_quantization_shift_e": float(np.max(np.abs(q_closed - q))),
    })
    return q_closed, charge_meta


def compute_l0_v2_charges(
    model: dict[str, Any],
    roles: list[str] | None = None,
    *,
    reference_dir: str | Path | None = None,
    verified_bundle: dict[str, Any] | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Compute the RBI charges (`L0_v2c_a030`) of a sheet."""
    info = verified_bundle if verified_bundle is not None else verify_v3_bundle(reference_dir)
    l0_data = json.loads(info["l0_v2_bytes"].decode("utf-8"))
    roles = _validate_roles_arg(model, roles)
    role_q = {k: _to_charge_float(v) for k, v in l0_data["role_charges_e"].items()}
    return _compute_dual_regime_l0_charges(
        model,
        roles,
        l0_data,
        info["l0_v2_sha256"],
        role_charges=role_q,
        charge_model_label="L0_v2c_a030",
    )


def compute_current_lib_role_charges(
    model: dict[str, Any],
    roles: list[str] | None = None,
    *,
    reference_dir: str | Path | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Compute legacy fixed-library charges directly from resources/reference/current/*_gaff2.lib."""
    roles = _validate_roles_arg(model, roles)
    cur_dir = Path(reference_dir or DEFAULT_CURRENT_REFERENCE).resolve()
    libs = {
        name: load_fragment_library(cur_dir / f"{name}_gaff2.lib", name)
        for name in CURRENT_FRAGMENTS
    }
    lookup = {
        role: next(a["charge"] for a in libs[resname]["atoms"] if a["name"] == aname)
        for role, (resname, aname) in _ROLE_TO_CURRENT_LIB_KEY.items()
    }
    q = np.array([float(lookup[r]) for r in roles], dtype=float)
    if not np.all(np.isfinite(q)):
        raise ValueError("current_lib charge calculation produced nonfinite values")
    expected_fc = _expected_formal_charge(model, roles)
    net_q = float(q.sum())
    residual = net_q - float(expected_fc)
    if not math.isfinite(net_q) or not math.isfinite(residual) or abs(residual) >= 1e-6:
        raise ValueError(f"current_lib net charge {net_q} != expected {expected_fc}")
    return q, {
        "charge_model": "current_lib",
        "regime": "fixed_fragment_libraries",
        "n_coo": -expected_fc,
        "formal_charge_e": expected_fc,
        "net_charge_e": net_q,
        "charge_residual_e": residual,
        "source_dir": str(cur_dir),
    }


def _to_charge_float(value: Any) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(
        value, (int, float, np.integer, np.floating)
    ):
        raise ValueError(f"Custom charge value must be a finite real number, got {type(value).__name__}")
    val = float(value)
    if not math.isfinite(val):
        raise ValueError("Custom charge value must be finite")
    return val


def _to_atom_id(key: Any) -> int:
    if isinstance(key, bool):
        raise ValueError("Custom charge atom ID cannot be a boolean")
    if isinstance(key, (int, np.integer)):
        return int(key)
    if isinstance(key, str):
        stripped = key.strip()
        if stripped:
            try:
                return int(stripped, 10)
            except ValueError as exc:
                raise ValueError(
                    f"Custom charge atom ID must be a base-10 integer string, got {key!r}"
                ) from exc
    raise ValueError(
        f"Custom charge atom ID must be an exact integer or integer string, "
        f"got {type(key).__name__} ({key!r})"
    )


def _parse_id_charge_map(raw_map: dict[Any, Any]) -> dict[int, float]:
    by_id: dict[int, float] = {}
    for k, v in raw_map.items():
        aid = _to_atom_id(k)
        if aid in by_id:
            raise ValueError(
                f"Duplicate atom ID {aid} after normalization in custom charges map (raw key {k!r})"
            )
        by_id[aid] = _to_charge_float(v)
    return by_id


def load_custom_charges(
    charges_source: str | Path | dict[str, Any] | list[float] | np.ndarray,
    model: dict[str, Any],
    roles: list[str] | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Load and validate explicit per-atom partial charges with full provenance tracking."""
    return _load_custom_charges_for_roles(charges_source, model, _validate_roles_arg(model, roles))


def _load_custom_charges_for_roles(
    charges_source: str | Path | dict[str, Any] | list[float] | np.ndarray,
    model: dict[str, Any],
    roles: list[str],
) -> tuple[np.ndarray, dict[str, Any]]:
    atoms = model["atoms"]
    n = len(atoms)
    expected_fc = _expected_formal_charge(model, roles)
    source_sha256 = None
    source_desc = "inline_custom"
    external_prov: dict[str, Any] | None = None

    if isinstance(charges_source, (str, Path)):
        p = Path(charges_source).resolve()
        if not p.is_file():
            raise FileNotFoundError(f"Custom charges JSON not found: {p}")
        raw_bytes = p.read_bytes()
        source_sha256 = _sha256_bytes(raw_bytes)
        source_desc = str(p)
        payload = json.loads(
            raw_bytes.decode("utf-8"),
            object_pairs_hook=_reject_duplicate_json_keys,
        )
    elif isinstance(charges_source, (list, np.ndarray)):
        payload = [_to_charge_float(v) for v in charges_source]
    elif isinstance(charges_source, dict):
        payload = charges_source
    else:
        raise TypeError(f"Unsupported custom charges type: {type(charges_source).__name__}")

    if isinstance(payload, dict):
        external_prov = payload.get("provenance") if isinstance(payload.get("provenance"), dict) else None
        if "charges_e" in payload and "charges_by_id" in payload:
            raise ValueError(
                "Custom charges JSON cannot specify both 'charges_e' and 'charges_by_id'"
            )
        if "charges_e" in payload or "charges_by_id" in payload:
            for extra_k in payload:
                if extra_k in ("charges_e", "charges_by_id", "provenance"):
                    continue
                is_int_key = False
                try:
                    _to_atom_id(extra_k)
                    is_int_key = True
                except ValueError:
                    pass
                if is_int_key:
                    raise ValueError(
                        f"Custom charges object cannot mix structured field with direct atom-ID key {extra_k!r}"
                    )
        if "charges_e" in payload:
            raw_list = payload["charges_e"]
            if not isinstance(raw_list, list):
                raise ValueError("Custom 'charges_e' must be a JSON list of finite numbers")
            q = np.array([_to_charge_float(v) for v in raw_list], dtype=float)
        elif "charges_by_id" in payload:
            raw_map = payload["charges_by_id"]
            if not isinstance(raw_map, dict):
                raise ValueError(
                    "Custom 'charges_by_id' must be a JSON object mapping atom IDs to numbers"
                )
            by_id = _parse_id_charge_map(raw_map)
            if set(by_id) != {int(a["id"]) for a in atoms}:
                raise ValueError("Custom charges_by_id keys must match complete model atom IDs")
            q = np.array([by_id[int(a["id"])] for a in atoms], dtype=float)
        else:
            by_id = _parse_id_charge_map(payload)
            if set(by_id) != {int(a["id"]) for a in atoms}:
                raise ValueError("Custom charge dict keys must match model atom IDs or contain charges_e")
            q = np.array([by_id[int(a["id"])] for a in atoms], dtype=float)
    elif isinstance(payload, list):
        q = np.array([_to_charge_float(v) for v in payload], dtype=float)
    else:
        raise ValueError("Custom charges JSON must be a list or object")

    if q.shape != (n,) or not np.all(np.isfinite(q)):
        raise ValueError(f"Custom charges must have shape ({n},) with all finite floats")

    net_q = float(q.sum())
    residual = net_q - float(expected_fc)
    if not math.isfinite(net_q) or not math.isfinite(residual) or abs(residual) > 1e-4:
        raise ValueError(
            f"Custom charge sum ({net_q:.6f} e) differs from formal charge ({expected_fc} e) beyond 1e-4 e"
        )

    return q, {
        "charge_model": "custom",
        "regime": "per_atom_override",
        "n_coo": -expected_fc,
        "formal_charge_e": expected_fc,
        "net_charge_e": net_q,
        "charge_residual_e": residual,
        "source": source_desc,
        "source_sha256": source_sha256,
        "external_provenance": external_prov,
    }


def assign_gaff2_v3(
    model: dict[str, Any],
    *,
    reference_dir: str | Path | None = None,
    verified_bundle: dict[str, Any] | None = None,
    charge_model: str = "auto",
    custom_charges: str | Path | dict[str, Any] | list[float] | np.ndarray | None = None,
    current_reference_dir: str | Path | None = None,
    parameter_templates: dict[str, Any] | None = None,
    preset: str = "gaff2_v3",
) -> dict[str, Any]:
    """Return a deep copy with GAFF2 v3 18-type assignments, clean v3 residues, and auditable charges."""
    assigned = deepcopy(model)
    metadata = assigned.setdefault("metadata", {})
    metadata["parameterized"] = False
    if custom_charges is not None and charge_model != "custom":
        raise ValueError(
            f"custom_charges/charges_json requires charge_model='custom' (got {charge_model!r})"
        )
    if parameter_templates is not None:
        if charge_model != "auto" or custom_charges is not None:
            raise ValueError(
                "parameter_templates supplies dedicated charges and cannot be combined with explicit charge_model/custom_charges overrides"
            )
        out = _assign_dedicated(assigned, parameter_templates)
        for atom in out["atoms"]:
            ameta = atom.setdefault("metadata", {})
            ameta["charge_source"] = "dedicated_parameter_templates"
            ameta.pop("v3_role", None)
            ameta.pop("epoxide_color", None)
        out.setdefault("metadata", {})["force_field"] = {
            "preset": preset,
            "version": FORCE_FIELD_PRESETS[preset]["version"],
            "tier": "custom_combination",
            "custom_combination": True,
            "name": "GAFF2 + dedicated parameter_templates",
            "bonded_model": "dedicated_parameter_templates",
            "charge_model": "dedicated_parameter_templates",
            "charge_regime": "dedicated_parameter_templates",
            "charge_info": {
                "charge_model": "dedicated_parameter_templates",
                "regime": "dedicated_parameter_templates",
                "provenance": parameter_templates.get("provenance"),
            },
        }
        return out

    bundle = verified_bundle if verified_bundle is not None else verify_v3_bundle(reference_dir, preset=preset)
    roles, res_list, v3_types, atom_color = decompose_go_v3(assigned)

    if charge_model in ("auto", *RBI_NAMES):
        q_vec, charge_meta = compute_l0_v2_charges(
            assigned, roles, verified_bundle=bundle
        )
        custom_combo = False
        q_tag = "gaff2_v3:L0_v2c_a030"
    elif charge_model in ("current", "current_lib"):
        q_vec, charge_meta = compute_current_lib_role_charges(
            assigned, roles, reference_dir=current_reference_dir
        )
        custom_combo = True
        q_tag = "custom_combo:gaff2_v3+current_lib"
    elif charge_model == "custom":
        if custom_charges is None:
            raise ValueError("custom_charges is required when charge_model='custom'")
        q_vec, charge_meta = load_custom_charges(custom_charges, assigned, roles)
        custom_combo = True
        q_tag = f"custom:{charge_meta['source']}"
    else:
        raise ValueError(
            f"Unsupported charge_model {charge_model!r} for gaff2_v3; choose rbi, current_lib, or custom"
        )

    for rnum, rname, pairs in res_list:
        for idx, aname in pairs:
            atom = assigned["atoms"][idx]
            atom["resid"] = rnum
            atom["resname"] = rname
            atom["name"] = aname
            atom["atom_type"] = v3_types[idx]
            atom["charge"] = float(q_vec[idx])
            ameta = atom.setdefault("metadata", {})
            ameta["v3_role"] = roles[idx]
            ameta["charge_source"] = f"{q_tag}:{roles[idx]}"
            if idx in atom_color:
                ameta["epoxide_color"] = int(atom_color[idx])

    metadata["force_field"] = {
        "preset": preset,
        "version": bundle["provenance"]["version"],
        "tier": "custom_combination" if custom_combo else bundle["provenance"]["tier"],
        "custom_combination": custom_combo,
        "name": f"GAFF2 + GO_{preset}.frcmod",
        "bonded_model": f"GO_{preset} (18 lowercase GO-only types, 4-color DSATUR epoxides)",
        "charge_model": charge_meta["charge_model"],
        "charge_regime": charge_meta["regime"],
        "charge_info": charge_meta,
        "frcmod_sha256": bundle["frcmod_sha256"],
        "provenance_sha256": bundle["provenance_sha256"],
        "epoxide_colors_used": len(set(atom_color.values())),
    }
    return assigned


V31_NEW_ROLES = (
    "phenol_C",
    "phenol_O",
    "phenol_H",
    "ether_O",
    "ether_C",
    "ether_CH",
    "ether_H",
    "lactone_C_ipso",
    "lactone_CH_ipso",
    "lactone_C_carb",
    "lactone_O_carb",
    "lactone_O_ring",
    "lactone_C_sp2",
    "lactone_CH2",
    "lactone_H",
)
V31_ALL_ROLES = set(_ROLE_TO_CURRENT_LIB_KEY) | set(V31_NEW_ROLES)
V32_LACTOL_ROLES = (
    "lactol_C_ipso_an",
    "lactol_C_ipso_CH2",
    "lactol_C_an",
    "lactol_H_an",
    "lactol_O_H",
    "lactol_HO",
    "lactol_O_ring",
    "lactol_CH2",
    "lactol_H_CH2",
)
V32_ALL_ROLES = V31_ALL_ROLES | set(V32_LACTOL_ROLES)


def _shortest_path_excluding(
    adj: list[list[int]], src: int, dst: int, forbidden: set[int], max_dist: int = 4
) -> int | None:
    if src == dst:
        return 0
    vis = {src}
    dq = deque([(src, 0)])
    while dq:
        u, d = dq.popleft()
        if d >= max_dist:
            continue
        for v in adj[u]:
            if v in forbidden or v in vis:
                continue
            if v == dst:
                return d + 1
            vis.add(v)
            dq.append((v, d + 1))
    return None


def _perceive_v31_graph(
    model: dict[str, Any],
    *,
    lactol: bool = False,
) -> tuple[list[str], list[tuple[int, str, list[tuple[int, str]]]], list[str], dict[int, int]]:
    """Additive Priority 1+2+3 (PHN/ETH/LAC, and the edge lactol for v3.2) graph perception."""
    _check_v3_preconditions(model, allow_lactol=lactol)
    atoms = model["atoms"]
    n = len(atoms)
    id2i = {a["id"]: i for i, a in enumerate(atoms)}
    adj: list[list[int]] = [[] for _ in range(n)]
    seen_pairs: set[tuple[int, int]] = set()
    for b in model["bonds"]:
        i, j = id2i[b["a"]], id2i[b["b"]]
        if i == j:
            raise ValueError(f"Self-loop bond at atom {atoms[i]['id']}")
        pair = (min(i, j), max(i, j))
        if pair in seen_pairs:
            raise ValueError(
                f"Duplicate bond between atoms {atoms[i]['id']} and {atoms[j]['id']}"
            )
        seen_pairs.add(pair)
        adj[i].append(j)
        adj[j].append(i)

    el = [a["element"] for a in atoms]
    for i in range(n):
        if el[i] == "H" and (len(adj[i]) != 1 or el[adj[i][0]] not in ("C", "O")):
            raise ValueError(f"Unsupported hydrogen valence at atom {atoms[i]['id']}")

    roles = [""] * n
    v31_types = [""] * n
    res_list: list[tuple[int, str, list[tuple[int, str]]]] = []
    used_res: set[int] = set()
    rnum = 1
    has_p3 = False

    def assign(idx: int, role: str, atype: str) -> None:
        if roles[idx] and roles[idx] != role:
            raise ValueError(
                f"Conflicting chemical environments at atom {atoms[idx]['id']}: "
                f"{roles[idx]} vs {role}"
            )
        if v31_types[idx] and v31_types[idx] != atype:
            raise ValueError(
                f"Conflicting atom types at atom {atoms[idx]['id']}: "
                f"{v31_types[idx]} vs {atype}"
            )
        roles[idx] = role
        v31_types[idx] = atype

    claimed_o: set[int] = set()
    lac_units: list[dict[str, Any]] = []
    for c_carb in range(n):
        if el[c_carb] != "C" or len(adj[c_carb]) != 3:
            continue
        if sorted(el[j] for j in adj[c_carb]) != ["C", "O", "O"]:
            continue
        c_ipso = next(j for j in adj[c_carb] if el[j] == "C")
        o_nbs = [j for j in adj[c_carb] if el[j] == "O"]
        o_deg1 = [o for o in o_nbs if len(adj[o]) == 1]
        o_deg2_cc = [o for o in o_nbs if len(adj[o]) == 2 and sorted(el[k] for k in adj[o]) == ["C", "C"]]
        if len(o_deg1) == 1 and len(o_deg2_cc) == 1:
            o_carb = o_deg1[0]
            o_ring = o_deg2_cc[0]
            c_ring = next(k for k in adj[o_ring] if k != c_carb)
            path_length = _shortest_path_excluding(adj, c_ipso, c_ring, {c_carb, o_ring})
            if path_length not in (2, 3):
                raise ValueError(
                    f"Unsupported Priority-3 acyclic ester or lactone outside the five/six-membered "
                    f"ring domain at carbon {atoms[c_carb]['id']}"
                )
            ipso_els = sorted(el[k] for k in adj[c_ipso])
            if ipso_els == ["C", "C", "C"]:
                assign(c_ipso, "lactone_C_ipso", "gb")
                ipso_h = None
            elif ipso_els == ["C", "C", "H"]:
                ipso_h = next(k for k in adj[c_ipso] if el[k] == "H")
                assign(c_ipso, "lactone_CH_ipso", "gb")
                assign(ipso_h, "edge_H", "gh")
            else:
                raise ValueError(f"Unsupported lactone ipso carbon {atoms[c_ipso]['id']} ({ipso_els})")
            assign(c_carb, "lactone_C_carb", "gl")
            assign(o_carb, "lactone_O_carb", "gn")
            assign(o_ring, "lactone_O_ring", "gs")

            c_ring_els = sorted(el[k] for k in adj[c_ring])
            if c_ring_els == ["C", "C", "O"]:
                assign(c_ring, "lactone_C_sp2", "gv")
                ring_hs: list[int] = []
                lac_res = "LC6" if ipso_h is not None else "LA6"
            elif c_ring_els == ["C", "H", "H", "O"]:
                assign(c_ring, "lactone_CH2", "g8")
                ring_hs = sorted(k for k in adj[c_ring] if el[k] == "H")
                for h_idx in ring_hs:
                    assign(h_idx, "lactone_H", "g9")
                lac_res = "LC5" if ipso_h is not None else "LA5"
            else:
                raise ValueError(f"Unsupported lactone ring carbon {atoms[c_ring]['id']} ({c_ring_els})")

            unit_members = [c_ipso, c_carb, o_carb, o_ring, c_ring, *ring_hs] + (
                [ipso_h] if ipso_h is not None else []
            )
            if any(m in used_res for m in unit_members):
                raise ValueError("Overlapping lactone/Priority-3 motif atoms are unsupported")
            used_res.update(unit_members)
            claimed_o.update((o_carb, o_ring))
            has_p3 = True
            lac_units.append({
                "resname": lac_res,
                "c_ipso": c_ipso,
                "ipso_h": ipso_h,
                "c_carb": c_carb,
                "o_carb": o_carb,
                "o_ring": o_ring,
                "c_ring": c_ring,
                "ring_hs": ring_hs,
            })

    lactol_units: list[list[tuple[int, str]]] = []
    if lactol:
        for c_an in range(n):
            if el[c_an] != "C" or sorted(el[j] for j in adj[c_an]) != ["C", "H", "O", "O"]:
                continue
            oxygens = [j for j in adj[c_an] if el[j] == "O"]
            o_h = [o for o in oxygens if sorted(el[k] for k in adj[o]) == ["C", "H"]]
            o_ring = [o for o in oxygens if sorted(el[k] for k in adj[o]) == ["C", "C"]]
            if len(o_h) != 1 or len(o_ring) != 1:
                continue
            o_h, o_ring = o_h[0], o_ring[0]
            c_ch2 = next(k for k in adj[o_ring] if k != c_an)
            ipso_an = next(j for j in adj[c_an] if el[j] == "C")
            ipso_ch2 = [j for j in adj[c_ch2] if el[j] == "C"]
            if (
                sorted(el[k] for k in adj[c_ch2]) != ["C", "H", "H", "O"]
                or len(ipso_ch2) != 1
                or ipso_ch2[0] not in adj[ipso_an]
                or any(sorted(el[k] for k in adj[c]) != ["C", "C", "C"] for c in (ipso_an, ipso_ch2[0]))
            ):
                raise ValueError(
                    f"Only the edge lactol on a five-membered ring is parameterized "
                    f"(unsupported environment at carbon {atoms[c_an]['id']})"
                )
            ipso_ch2 = ipso_ch2[0]
            h_o = next(k for k in adj[o_h] if el[k] == "H")
            h_an = next(k for k in adj[c_an] if el[k] == "H")
            h_ch2 = sorted(k for k in adj[c_ch2] if el[k] == "H")
            unit = [
                (ipso_an, "CI", "lactol_C_ipso_an", "gb"),
                (ipso_ch2, "CJ", "lactol_C_ipso_CH2", "gb"),
                (c_an, "CL", "lactol_C_an", "k1"),
                (o_ring, "OS", "lactol_O_ring", "k5"),
                (c_ch2, "C8", "lactol_CH2", "k6"),
                (h_ch2[0], "H9", "lactol_H_CH2", "k7"),
                (h_ch2[1], "HA", "lactol_H_CH2", "k7"),
                (o_h, "OL", "lactol_O_H", "k3"),
                (h_o, "HO", "lactol_HO", "k4"),
                (h_an, "HL", "lactol_H_an", "k2"),
            ]
            if any(member[0] in used_res for member in unit):
                raise ValueError("Overlapping lactol/Priority-3 motif atoms are unsupported")
            for index, _name, role, atom_type in unit:
                assign(index, role, atom_type)
            used_res.update(member[0] for member in unit)
            claimed_o.update((o_h, o_ring))
            has_p3 = True
            lactol_units.append([(member[0], member[1]) for member in unit])

    epx_units_tmp: list[tuple[int, int, int, dict[int, str]]] = []
    for o_idx in range(n):
        if el[o_idx] != "O" or o_idx in claimed_o:
            continue
        c_nbs = [j for j in adj[o_idx] if el[j] == "C"]
        h_nbs = [j for j in adj[o_idx] if el[j] == "H"]
        if len(c_nbs) + len(h_nbs) != len(adj[o_idx]):
            raise ValueError(f"Unsupported O-O or non-CH bond at oxygen {atoms[o_idx]['id']}")
        if len(c_nbs) == 2 and not h_nbs:
            c1, c2 = sorted(c_nbs)
            if c2 in adj[c1]:
                sub = _classify_single_epoxy(c1, c2, o_idx, atoms, adj)
                epx_units_tmp.append((o_idx, c1, c2, sub))
                claimed_o.add(o_idx)

    atom_color: dict[int, int] = {}
    if epx_units_tmp:
        epx_units: list[dict[str, Any]] = []
        atom_to_epx: dict[int, int] = {}
        for o_idx, c1, c2, _ in epx_units_tmp:
            uid = len(epx_units)
            epx_units.append({"uid": uid, "o_idx": o_idx, "c_idxs": [c1, c2]})
            for c_idx in (c1, c2):
                if c_idx in atom_to_epx:
                    raise ValueError(f"Atom {atoms[c_idx]['id']} belongs to multiple epoxides")
                atom_to_epx[c_idx] = uid
        eadj: dict[int, set[int]] = {u: set() for u in range(len(epx_units))}
        for u, info in enumerate(epx_units):
            for c_idx in info["c_idxs"]:
                for nb in adj[c_idx]:
                    v = atom_to_epx.get(nb)
                    if v is not None and v != u:
                        eadj[u].add(v)
        colors: dict[int, int] = {}
        uncolored = set(range(len(epx_units)))
        while uncolored:
            u = min(
                uncolored,
                key=lambda uu: (
                    -len({colors[v] for v in eadj[uu] if v in colors}),
                    -len(eadj[uu]),
                    epx_units[uu]["c_idxs"][0],
                    epx_units[uu]["c_idxs"][1],
                ),
            )
            used_c = {colors[v] for v in eadj[u] if v in colors}
            col = next((c for c in range(4) if c not in used_c), None)
            if col is None:
                raise ValueError("Epoxide adjacency graph requires more than 4 colors (exceeds palette)")
            colors[u] = col
            uncolored.remove(u)
        atom_color = {c_idx: colors[u] for c_idx, u in atom_to_epx.items()}

    for _o_idx, c1, _c2, sub in epx_units_tmp:
        col = atom_color[c1]
        ct = EPX_COLOR_TYPES[col]
        for idx, role in sub.items():
            if role in ("epoxide_O", "EPH_O", "EPT_O"):
                assign(idx, role, "gp")
            elif role in ("EPH_H", "EPT_H"):
                assign(idx, role, "g1")
            else:
                assign(idx, role, ct)

    eth_units: list[dict[str, Any]] = []
    phn_units: list[tuple[int, int, int]] = []
    for o_idx in range(n):
        if el[o_idx] != "O" or o_idx in claimed_o:
            continue
        c_nbs = [j for j in adj[o_idx] if el[j] == "C"]
        h_nbs = [j for j in adj[o_idx] if el[j] == "H"]
        if len(c_nbs) + len(h_nbs) != len(adj[o_idx]):
            raise ValueError(f"Unsupported O-O or non-CH bond at oxygen {atoms[o_idx]['id']}")

        if len(c_nbs) == 2 and not h_nbs:
            c1, c2 = sorted(c_nbs)
            if c2 in adj[c1]:
                continue
            assign(o_idx, "ether_O", "gf")
            eth_chs: list[tuple[int, int]] = []
            eth_cs: list[int] = []
            for c_end in (c1, c2):
                c_els = sorted(el[k] for k in adj[c_end])
                if c_els == ["C", "C", "O"]:
                    assign(c_end, "ether_C", "g5")
                    eth_cs.append(c_end)
                elif c_els == ["C", "H", "O"]:
                    hi = next(k for k in adj[c_end] if el[k] == "H")
                    assign(c_end, "ether_CH", "g5")
                    assign(hi, "ether_H", "g7")
                    eth_chs.append((c_end, hi))
                else:
                    raise ValueError(
                        f"Unsupported Priority-3 sp3 ether carbon {atoms[c_end]['id']} ({c_els})"
                    )
            members = [o_idx, c1, c2, *(hi for _, hi in eth_chs)]
            if any(m in used_res for m in members):
                raise ValueError("Overlapping ether/Priority-3 motif atoms are unsupported")
            used_res.update(members)
            claimed_o.add(o_idx)
            has_p3 = True
            eth_units.append({"o": o_idx, "c_bare": eth_cs, "chs": eth_chs})
        elif len(c_nbs) == 1 and len(h_nbs) == 1:
            c = c_nbs[0]
            h = h_nbs[0]
            c_els = sorted(el[k] for k in adj[c])
            if len(adj[c]) == 4 and all(el[k] == "C" for k in adj[c] if k != o_idx):
                assign(c, "hydroxyl_C", "g6")
                assign(o_idx, "hydroxyl_O", "gm")
                assign(h, "hydroxyl_H", "gw")
                claimed_o.add(o_idx)
            elif len(adj[c]) == 3 and c_els == ["C", "O", "O"]:
                sub = _classify_carboxyl(c, atoms, adj)
                tmap = {"COOH_anchor": "gb", "COOH_C": "gc", "COOH_O": "go", "COOH_OH": "gm", "COOH_H": "gw"}
                for idx, role in sub.items():
                    assign(idx, role, tmap[role])
                    if el[idx] == "O":
                        claimed_o.add(idx)
            elif len(adj[c]) == 3 and c_els == ["C", "C", "O"]:
                assign(c, "phenol_C", "g2")
                assign(o_idx, "phenol_O", "g3")
                assign(h, "phenol_H", "g4")
                if any(m in used_res for m in (c, o_idx, h)):
                    raise ValueError("Overlapping phenol/Priority-3 motif atoms are unsupported")
                used_res.update((c, o_idx, h))
                claimed_o.add(o_idx)
                has_p3 = True
                phn_units.append((c, o_idx, h))
            else:
                raise ValueError(
                    f"Unsupported Priority-3 hydroxyl environment (lactol/gem-diol/CHOH) at atom {atoms[c]['id']}"
                )
        elif len(c_nbs) == 1 and not h_nbs:
            c = c_nbs[0]
            c_els = sorted(el[k] for k in adj[c])
            if len(adj[c]) == 3 and c_els == ["C", "C", "O"]:
                assign(c, "carbonyl_C", "gk")
                assign(o_idx, "carbonyl_O", "gq")
                claimed_o.add(o_idx)
            elif len(adj[c]) == 3 and c_els == ["C", "O", "O"]:
                sub = _classify_carboxyl(c, atoms, adj)
                tmap = (
                    {"COOH_anchor": "gb", "COOH_C": "gc", "COOH_O": "go", "COOH_OH": "gm", "COOH_H": "gw"}
                    if "COOH_C" in sub.values()
                    else {"COO_anchor": "gb", "COO_C": "gd", "COO_O": "gu"}
                )
                for idx, role in sub.items():
                    assign(idx, role, tmap[role])
                    if el[idx] == "O":
                        claimed_o.add(idx)
            else:
                raise ValueError(
                    f"Unsupported Priority-3 C=O environment (e.g. aldehyde) at atom {atoms[c]['id']}"
                )
        else:
            raise ValueError(f"Unsupported oxygen valence at atom {atoms[o_idx]['id']}")

    for i in range(n):
        if roles[i]:
            continue
        if el[i] == "C":
            els = sorted(el[k] for k in adj[i])
            if els == ["C", "C", "H"]:
                hi = next(k for k in adj[i] if el[k] == "H")
                assign(i, "edge_C", "gb")
                assign(hi, "edge_H", "gh")
            elif els == ["C", "C", "C"]:
                assign(i, "scaffold_C", "ga")
            else:
                raise ValueError(f"Unsupported carbon environment at atom {atoms[i]['id']} ({els})")
        elif el[i] == "H":
            if len(adj[i]) != 1 or el[adj[i][0]] != "C":
                raise ValueError(f"Unsupported hydrogen valence at atom {atoms[i]['id']}")

    if any(not r for r in roles) or any(not t for t in v31_types):
        missing = [atoms[i]["id"] for i in range(n) if not roles[i] or not v31_types[i]]
        raise ValueError(f"Unclassified atoms in GO v3.1 perception: {missing}")

    if not has_p3:
        return decompose_go_v3(model, roles)

    # Emit clean Priority-3 residues first, then Priority 1+2 residues over remaining atoms
    for pairs in lactol_units:
        res_list.append((rnum, "LL5", pairs))
        rnum += 1

    for lac in lac_units:
        rn = lac["resname"]
        pairs = [(lac["c_ipso"], "CI")]
        if lac["ipso_h"] is not None:
            pairs.append((lac["ipso_h"], "HI"))
        pairs.extend([(lac["c_carb"], "CL"), (lac["o_carb"], "ON"), (lac["o_ring"], "OS")])
        if lac["ring_hs"]:
            pairs.extend([(lac["c_ring"], "C8"), (lac["ring_hs"][0], "H9"), (lac["ring_hs"][1], "HA")])
        else:
            pairs.append((lac["c_ring"], "CV"))
        res_list.append((rnum, rn, pairs))
        rnum += 1

    for eth in eth_units:
        chs = eth["chs"]
        cbs = eth["c_bare"]
        o_i = eth["o"]
        if len(chs) == 0:
            res_list.append((rnum, "ETH", [(cbs[0], "C5"), (o_i, "OF"), (cbs[1], "C6")]))
        elif len(chs) == 1:
            c_ch, h_ch = chs[0]
            res_list.append((rnum, "EF1", [(cbs[0], "C5"), (o_i, "OF"), (c_ch, "C6"), (h_ch, "H7")]))
        else:
            (c0, h0), (c1, h1) = chs[0], chs[1]
            res_list.append((rnum, "EF2", [(c0, "C5"), (h0, "H7"), (o_i, "OF"), (c1, "C6"), (h1, "H8")]))
        rnum += 1

    for c_p, o_p, h_p in phn_units:
        res_list.append((rnum, "PHN", [(c_p, "C2"), (o_p, "O3"), (h_p, "H4")]))
        rnum += 1

    for i in range(n):
        if i in used_res:
            continue
        r = roles[i]
        if r == "edge_C":
            hs = [j for j in adj[i] if roles[j] == "edge_H"]
            res_list.append((rnum, "GRT", [(i, "CH"), (hs[0], "HC")]))
            used_res.update((i, hs[0]))
            rnum += 1
        elif r == "hydroxyl_C":
            o = next(j for j in adj[i] if roles[j] == "hydroxyl_O")
            h = next(j for j in adj[o] if roles[j] == "hydroxyl_H")
            res_list.append((rnum, "HYD", [(i, "CL"), (o, "OL"), (h, "HL")]))
            used_res.update((i, o, h))
            rnum += 1
        elif r == "epoxide_O":
            cs = sorted(j for j in adj[i] if roles[j] == "epoxide_C")
            col = atom_color[cs[0]]
            res_list.append((rnum, RES_COLORS_EPX[col], [(cs[0], "CY"), (cs[1], "CZ"), (i, "OE")]))
            used_res.update((cs[0], cs[1], i))
            rnum += 1
        elif r == "EPH_O":
            c_ch = next(j for j in adj[i] if roles[j] == "EPH_CH")
            c_c = next(j for j in adj[i] if roles[j] == "EPH_C")
            h_k = next(j for j in adj[c_ch] if roles[j] == "EPH_H")
            col = atom_color[c_c]
            res_list.append((rnum, RES_COLORS_EPH[col], [(c_c, "CZ"), (c_ch, "CK"), (h_k, "HK"), (i, "OE")]))
            used_res.update((c_c, c_ch, h_k, i))
            rnum += 1
        elif r == "EPT_O":
            cs = sorted(j for j in adj[i] if roles[j] == "EPT_C")
            h0 = next(j for j in adj[cs[0]] if roles[j] == "EPT_H")
            h1 = next(j for j in adj[cs[1]] if roles[j] == "EPT_H")
            col = atom_color[cs[0]]
            res_list.append((rnum, RES_COLORS_EPT[col], [(cs[0], "CP"), (cs[1], "CK"), (h1, "HK"), (i, "OE"), (h0, "HP")]))
            used_res.update((cs[0], cs[1], h0, h1, i))
            rnum += 1
        elif r == "COOH_anchor":
            c4 = next(j for j in adj[i] if roles[j] == "COOH_C")
            oj = next(j for j in adj[c4] if roles[j] == "COOH_O")
            ok = next(j for j in adj[c4] if roles[j] == "COOH_OH")
            hk = next(j for j in adj[ok] if roles[j] == "COOH_H")
            res_list.append((rnum, "CBX", [(i, "CY"), (c4, "C4"), (oj, "OJ"), (ok, "OK"), (hk, "HK")]))
            used_res.update((i, c4, oj, ok, hk))
            rnum += 1
        elif r == "COO_anchor":
            c4 = next(j for j in adj[i] if roles[j] == "COO_C")
            os_ = sorted(j for j in adj[c4] if roles[j] == "COO_O")
            res_list.append((rnum, "CBD", [(i, "CY"), (c4, "C4"), (os_[0], "OJ"), (os_[1], "OK")]))
            used_res.update((i, c4, os_[0], os_[1]))
            rnum += 1
        elif r == "carbonyl_C":
            o = next(j for j in adj[i] if roles[j] == "carbonyl_O")
            res_list.append((rnum, "CAB", [(i, "CN"), (o, "ON")]))
            used_res.update((i, o))
            rnum += 1

    for i in range(n):
        if i in used_res:
            continue
        if roles[i] == "scaffold_C":
            res_list.append((rnum, "GGG", [(i, "CX")]))
            used_res.add(i)
            rnum += 1

    if len(used_res) != n:
        missing = [atoms[i]["id"] for i in range(n) if i not in used_res]
        raise ValueError(f"Unassigned atoms in GO v3.1 residue decomposition: {missing}")

    return roles, res_list, v31_types, atom_color


def classify_go_v31_roles(model: dict[str, Any]) -> list[str]:
    """Perceive all 40 Priority 1+2+3 (PHN/ETH/LAC) GO roles strictly from graph."""
    roles, _, _, _ = _perceive_v31_graph(model)
    return roles


def decompose_go_v31(
    model: dict[str, Any], roles: list[str] | None = None
) -> tuple[list[str], list[tuple[int, str, list[tuple[int, str]]]], list[str], dict[int, int]]:
    """Decompose GO graph into clean v3.1 residues & return (roles, res_list, v31_types, atom_color)."""
    exp_roles, res_list, v31_types, atom_color = _perceive_v31_graph(model)
    if roles is not None:
        n_atoms = len(model.get("atoms", []))
        if not isinstance(roles, (list, tuple)) or len(roles) != n_atoms:
            raise ValueError(
                f"Explicit roles sequence length does not match model atom count ({n_atoms})"
            )
        out = list(roles)
        invalid = [r for r in out if not isinstance(r, str) or r not in V31_ALL_ROLES]
        if invalid:
            raise ValueError(f"Unsupported role name(s) in v3.1 roles argument: {invalid[:5]}")
        for idx, (got, exp) in enumerate(zip(out, exp_roles, strict=True)):
            if got != exp:
                atom = model["atoms"][idx]
                raise ValueError(
                    f"Explicit role mismatch at atom index {idx} "
                    f"(id={atom.get('id')}, element={atom.get('element')}): "
                    f"got {got!r}, expected {exp!r}"
                )
    return exp_roles, res_list, v31_types, atom_color


def compute_l0_v2_v31_charges(
    model: dict[str, Any],
    roles: list[str] | None = None,
    *,
    reference_dir: str | Path | None = None,
    verified_bundle: dict[str, Any] | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Compute additive GO-RBI v3.1_local dual-regime charges (exact on Priority 1+2 + PHN/ETH/LAC)."""
    info = verified_bundle if verified_bundle is not None else verify_v31_bundle(reference_dir)
    l0_data = json.loads(info["l0_v2_bytes"].decode("utf-8"))
    roles, _, _, _ = decompose_go_v31(model, roles)
    merged_roles = {
        **{k: _to_charge_float(v) for k, v in l0_data["role_charges_e"].items()},
        **{k: _to_charge_float(v) for k, v in l0_data["v31_roles_p3_e"].items()},
    }
    return _compute_dual_regime_l0_charges(
        model,
        roles,
        l0_data,
        info["l0_v2_sha256"],
        role_charges=merged_roles,
        charge_model_label="GO_RBI_v31_local",
        close_six_decimals=True,
    )


def assign_gaff2_v31(
    model: dict[str, Any],
    *,
    reference_dir: str | Path | None = None,
    verified_bundle: dict[str, Any] | None = None,
    charge_model: str = "auto",
    custom_charges: str | Path | dict[str, Any] | list[float] | np.ndarray | None = None,
    parameter_templates: dict[str, Any] | None = None,
    preset: str = "gaff2_v3.1",
) -> dict[str, Any]:
    """Return a deep copy with GAFF2-GO 1.1 (gaff2_v3.1) 30-type assignments and auditable charges."""
    assigned = deepcopy(model)
    metadata = assigned.setdefault("metadata", {})
    metadata["parameterized"] = False
    if custom_charges is not None and charge_model != "custom":
        raise ValueError(
            f"custom_charges/charges_json requires charge_model='custom' (got {charge_model!r})"
        )
    if parameter_templates is not None:
        if charge_model != "auto" or custom_charges is not None:
            raise ValueError(
                "parameter_templates supplies dedicated charges and cannot be combined with explicit charge_model/custom_charges overrides"
            )
        out = _assign_dedicated(assigned, parameter_templates)
        for atom in out["atoms"]:
            ameta = atom.setdefault("metadata", {})
            ameta["charge_source"] = "dedicated_parameter_templates"
            ameta.pop("v3_role", None)
            ameta.pop("epoxide_color", None)
        out.setdefault("metadata", {})["force_field"] = {
            "preset": preset,
            "version": FORCE_FIELD_PRESETS[preset]["version"],
            "tier": "custom_combination",
            "custom_combination": True,
            "name": "GAFF2 + dedicated parameter_templates",
            "bonded_model": "dedicated_parameter_templates",
            "charge_model": "dedicated_parameter_templates",
            "charge_regime": "dedicated_parameter_templates",
            "charge_info": {
                "charge_model": "dedicated_parameter_templates",
                "regime": "dedicated_parameter_templates",
                "provenance": parameter_templates.get("provenance"),
            },
        }
        return out

    bundle = verified_bundle if verified_bundle is not None else verify_v31_bundle(reference_dir, preset=preset)
    roles, res_list, v31_types, atom_color = decompose_go_v31(assigned)

    if charge_model in ("auto", *RBI_NAMES, "l0_v2_v31", "go_rbi_v31_local"):
        q_vec, charge_meta = compute_l0_v2_v31_charges(
            assigned, roles, verified_bundle=bundle
        )
        custom_combo = False
        q_tag = "gaff2_v3.1:GO_RBI_v31_local"
    elif charge_model == "custom":
        if custom_charges is None:
            raise ValueError("custom_charges is required when charge_model='custom'")
        q_vec, charge_meta = _load_custom_charges_for_roles(custom_charges, assigned, roles)
        custom_combo = True
        q_tag = f"custom:{charge_meta['source']}"
    else:
        raise ValueError(
            f"Unsupported charge_model {charge_model!r} for gaff2_v3.1; choose rbi or custom"
        )

    for rnum, rname, pairs in res_list:
        for idx, aname in pairs:
            atom = assigned["atoms"][idx]
            atom["resid"] = rnum
            atom["resname"] = rname
            atom["name"] = aname
            atom["atom_type"] = v31_types[idx]
            atom["charge"] = float(q_vec[idx])
            ameta = atom.setdefault("metadata", {})
            ameta["v3_role"] = roles[idx]
            ameta["charge_source"] = f"{q_tag}:{roles[idx]}"
            if idx in atom_color:
                ameta["epoxide_color"] = int(atom_color[idx])

    metadata["force_field"] = {
        "preset": preset,
        "version": bundle["provenance"]["version"],
        "tier": "custom_combination" if custom_combo else bundle["provenance"]["tier"],
        "custom_combination": custom_combo,
        "name": f"GAFF2 + GO_{preset}.frcmod",
        "bonded_model": f"GO_{preset} (30 lowercase GO-only types, additive PHN/ETH/LAC)",
        "charge_model": charge_meta["charge_model"],
        "charge_regime": charge_meta["regime"],
        "charge_info": charge_meta,
        "frcmod_sha256": bundle["frcmod_sha256"],
        "provenance_sha256": bundle["provenance_sha256"],
        "epoxide_colors_used": len(set(atom_color.values())),
    }
    return assigned


def classify_go_v32_roles(model: dict[str, Any]) -> list[str]:
    """Perceive all 40 Priority 1+2+3 (PHN/ETH/LAC and edge lactol) GO roles strictly from graph."""
    roles, _, _, _ = _perceive_v31_graph(model, lactol=True)
    return roles


def decompose_go_v32(
    model: dict[str, Any], roles: list[str] | None = None
) -> tuple[list[str], list[tuple[int, str, list[tuple[int, str]]]], list[str], dict[int, int]]:
    """Decompose GO graph into clean v3.1 residues & return (roles, res_list, v31_types, atom_color)."""
    exp_roles, res_list, v31_types, atom_color = _perceive_v31_graph(model, lactol=True)
    if roles is not None:
        n_atoms = len(model.get("atoms", []))
        if not isinstance(roles, (list, tuple)) or len(roles) != n_atoms:
            raise ValueError(
                f"Explicit roles sequence length does not match model atom count ({n_atoms})"
            )
        out = list(roles)
        invalid = [r for r in out if not isinstance(r, str) or r not in V32_ALL_ROLES]
        if invalid:
            raise ValueError(f"Unsupported role name(s) in v3.2 roles argument: {invalid[:5]}")
        for idx, (got, exp) in enumerate(zip(out, exp_roles, strict=True)):
            if got != exp:
                atom = model["atoms"][idx]
                raise ValueError(
                    f"Explicit role mismatch at atom index {idx} "
                    f"(id={atom.get('id')}, element={atom.get('element')}): "
                    f"got {got!r}, expected {exp!r}"
                )
    return exp_roles, res_list, v31_types, atom_color


def compute_l0_v2_v32_charges(
    model: dict[str, Any],
    roles: list[str] | None = None,
    *,
    reference_dir: str | Path | None = None,
    verified_bundle: dict[str, Any] | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Compute additive GO-RBI v3.2_local dual-regime charges (exact on Priority 1+2 + PHN/ETH/LAC and edge lactol)."""
    info = verified_bundle if verified_bundle is not None else verify_v32_bundle(reference_dir)
    l0_data = json.loads(info["l0_v2_bytes"].decode("utf-8"))
    roles, _, _, _ = decompose_go_v32(model, roles)
    merged_roles = {
        **{k: _to_charge_float(v) for k, v in l0_data["role_charges_e"].items()},
        **{k: _to_charge_float(v) for k, v in l0_data["v31_roles_p3_e"].items()},
        **{k: _to_charge_float(v) for k, v in l0_data["v32_roles_lactol_e"].items()},
    }
    return _compute_dual_regime_l0_charges(
        model,
        roles,
        l0_data,
        info["l0_v2_sha256"],
        role_charges=merged_roles,
        charge_model_label="GO_RBI_v32_local",
        close_six_decimals=True,
    )


def assign_gaff2_v32(
    model: dict[str, Any],
    *,
    reference_dir: str | Path | None = None,
    verified_bundle: dict[str, Any] | None = None,
    charge_model: str = "auto",
    custom_charges: str | Path | dict[str, Any] | list[float] | np.ndarray | None = None,
    parameter_templates: dict[str, Any] | None = None,
    preset: str = "gaff2_v3.2",
) -> dict[str, Any]:
    """Return a deep copy with gaff2_v3.2 37-type assignments and auditable charges."""
    assigned = deepcopy(model)
    metadata = assigned.setdefault("metadata", {})
    metadata["parameterized"] = False
    if custom_charges is not None and charge_model != "custom":
        raise ValueError(
            f"custom_charges/charges_json requires charge_model='custom' (got {charge_model!r})"
        )
    if parameter_templates is not None:
        if charge_model != "auto" or custom_charges is not None:
            raise ValueError(
                "parameter_templates supplies dedicated charges and cannot be combined with explicit charge_model/custom_charges overrides"
            )
        out = _assign_dedicated(assigned, parameter_templates)
        for atom in out["atoms"]:
            ameta = atom.setdefault("metadata", {})
            ameta["charge_source"] = "dedicated_parameter_templates"
            ameta.pop("v3_role", None)
            ameta.pop("epoxide_color", None)
        out.setdefault("metadata", {})["force_field"] = {
            "preset": preset,
            "version": FORCE_FIELD_PRESETS[preset]["version"],
            "tier": "custom_combination",
            "custom_combination": True,
            "name": "GAFF2 + dedicated parameter_templates",
            "bonded_model": "dedicated_parameter_templates",
            "charge_model": "dedicated_parameter_templates",
            "charge_regime": "dedicated_parameter_templates",
            "charge_info": {
                "charge_model": "dedicated_parameter_templates",
                "regime": "dedicated_parameter_templates",
                "provenance": parameter_templates.get("provenance"),
            },
        }
        return out

    bundle = verified_bundle if verified_bundle is not None else verify_v32_bundle(reference_dir, preset=preset)
    roles, res_list, v31_types, atom_color = decompose_go_v32(assigned)

    if charge_model in ("auto", *RBI_NAMES, "l0_v2_v32", "go_rbi_v32_local"):
        q_vec, charge_meta = compute_l0_v2_v32_charges(
            assigned, roles, verified_bundle=bundle
        )
        custom_combo = False
        q_tag = "gaff2_v3.2:GO_RBI_v32_local"
    elif charge_model == "custom":
        if custom_charges is None:
            raise ValueError("custom_charges is required when charge_model='custom'")
        q_vec, charge_meta = _load_custom_charges_for_roles(custom_charges, assigned, roles)
        custom_combo = True
        q_tag = f"custom:{charge_meta['source']}"
    else:
        raise ValueError(
            f"Unsupported charge_model {charge_model!r} for {preset}; choose rbi or custom"
        )

    for rnum, rname, pairs in res_list:
        for idx, aname in pairs:
            atom = assigned["atoms"][idx]
            atom["resid"] = rnum
            atom["resname"] = rname
            atom["name"] = aname
            atom["atom_type"] = v31_types[idx]
            atom["charge"] = float(q_vec[idx])
            ameta = atom.setdefault("metadata", {})
            ameta["v3_role"] = roles[idx]
            ameta["charge_source"] = f"{q_tag}:{roles[idx]}"
            if idx in atom_color:
                ameta["epoxide_color"] = int(atom_color[idx])

    metadata["force_field"] = {
        "preset": preset,
        "version": bundle["provenance"]["version"],
        "tier": "custom_combination" if custom_combo else bundle["provenance"]["tier"],
        "custom_combination": custom_combo,
        "name": f"GAFF2 + GO_{preset}.frcmod",
        "bonded_model": f"GO_{preset} (37 lowercase GO-only types, additive PHN/ETH/LAC and edge lactol and edge lactol)",
        "charge_model": charge_meta["charge_model"],
        "charge_regime": charge_meta["regime"],
        "charge_info": charge_meta,
        "frcmod_sha256": bundle["frcmod_sha256"],
        "provenance_sha256": bundle["provenance_sha256"],
        "epoxide_colors_used": len(set(atom_color.values())),
    }
    return assigned
