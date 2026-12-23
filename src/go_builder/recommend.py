"""Recommended force-field and simulation settings for a built sheet.

Advice only: nothing here changes a model or an export. Each statement reflects a benchmark or an
engine test run for this builder; see VALIDATION.md for scope.
"""

from __future__ import annotations

from typing import Any

from .ff_v3 import DEFAULT_AMBER_PRESET, base_preset

EDGE_EXTENSION_GROUPS = ("phenol", "ether", "lactone")
HIGH_OXIDATION_O_OVER_C = 0.25


def force_field_advice(model: dict[str, Any], chemistry: dict[str, Any]) -> list[str]:
    """Preset and charge advice from composition and group placement."""
    groups = [g.get("type") for g in model.get("metadata", {}).get("groups", [])]
    o_over_c = float(chemistry.get("o_over_c") or 0.0)
    lines = []
    edge = sorted({g for g in groups if g in EDGE_EXTENSION_GROUPS})
    if "lactol" in groups:
        preset = "gaff2_v3.2.1"
        why = "needed for lactol; its lactol terms are provisional, fitted on two model compounds"
    elif edge:
        preset = "gaff2_v3.1.1"
        why = f"needed for {', '.join(edge)}; narrower validation than {DEFAULT_AMBER_PRESET}"
    else:
        preset, why = DEFAULT_AMBER_PRESET, "default"
    if model.get("metadata", {}).get("requires_parameterization"):
        why = f"grafted sheet: {preset} does not cover grafts yet, and here the energy depends on atom order"
        preset = base_preset(preset)
    lines.append(f"Preset         : {preset} ({why})")
    lines.append("Charges        : RBI, one charge per chemical role (default; the bonded torsions were fitted with these charges)")
    if model.get("metadata", {}).get("requires_parameterization"):
        lines.append(
            "  Caution      : grafted junctions are not covered by these presets or charges; "
            "dedicated parameters are required"
        )
    placement = model.get("metadata", {}).get("placement")
    mode = placement.get("mode") if isinstance(placement, dict) else placement
    if o_over_c >= HIGH_OXIDATION_O_OVER_C:
        lines.append(
            f"  Caution      : O/C = {o_over_c:.2f}; charge errors against QM grow with oxidation for fixed local charges"
        )
    if mode in ("island", "irregular_island"):
        lines.append("  Caution      : grouped oxygen groups carry larger charge errors than dispersed ones")
    if "carbonyl" in groups:
        lines.append("  Caution      : carbonyl-bearing sheets showed poor electrostatic potentials in our QM tests")
    kekule = chemistry.get("qm_diagnostics", {}).get("sp2_sublattice_imbalance")
    if kekule:
        lines.append("  Caution      : unbalanced sp2 sublattices; check for open-shell character before relying on it")
    return lines


def dynamics_advice(periodic: bool, net_charge: float = 0.0, ribbon: bool = False) -> list[str]:
    """Engine and barostat advice for explicit-solvent dynamics."""
    lines = ["Geometry       : constructed, unrelaxed; minimize before dynamics"]
    lines.append("Water / ions   : OPC + Li/Merz (default), or TIP3P or TIP4P-Ew + Joung-Cheatham; do not mix the pairs")
    if abs(net_charge) > 0.5:
        lines.append(f"Net charge     : {net_charge:+.0f} e; add counter-ions (--solvate does this)")
    if ribbon:
        lines += [
            "Engine         : GROMACS or OpenMM (full flexibility). sander, pmemd and pmemd.cuda cannot run a",
            "                 covalently periodic ribbon as written",
            "pmemd.cuda     : --pmemd-periodic strip holds the atoms at the cell boundary, interior flexible (the",
            "                 ribbon cannot roll); the repeat must be at least 30 A (cut 9)",
            "GROMACS        : periodic-molecules=yes, pcoupl=C-rescale, pcoupltype=semiisotropic, vdw-modifier=None,",
            "                 DispCorr=EnerPres, rcoulomb=rvdw=1.2, constraints=h-bonds, dt=0.002",
            "Cell           : compressibility = 0 4.5e-5 (only z responds). The free in-plane edge is water, so z",
            "                 alone sets the density; coupling x and y together would strain the ribbon",
            "OpenMM         : periodic bonded forces on; MonteCarloAnisotropicBarostat scaling z only",
            "                 Loading the Amber files yourself: also call",
            "                 NonbondedForce.setExceptionsUsePeriodicBoundaryConditions(True), or the 1-4 pairs",
            "                 across the cell are lost",
        ]
    elif periodic:
        lines += [
            "Engine         : GROMACS or OpenMM (full flexibility). sander, pmemd and pmemd.cuda cannot run a",
            "                 covalently periodic sheet as written",
            "pmemd.cuda     : --pmemd-periodic strip holds the atoms at the cell boundary, interior flexible;",
            "                 --pmemd-periodic rigid (fallback) holds the whole sheet. Fixed in-plane cell in both;",
            "                 the cell must be at least 30 A per side (cut 9), and about 10 nm for < 15% fixed atoms",
            "GROMACS        : periodic-molecules=yes, pcoupl=C-rescale, pcoupltype=semiisotropic, vdw-modifier=None,",
            "                 DispCorr=EnerPres, rcoulomb=rvdw=1.2, constraints=h-bonds, dt=0.002",
            "In-plane cell  : your choice. compressibility = 0 4.5e-5 keeps the built cell (graphene spacing,",
            "                 C-C 1.42 A). compressibility = 4.5e-5 4.5e-5 frees it: with the periodic r0(ga-ga)",
            "                 correction, test sheets at O/C 0.045 changed by -0.05% and at O/C 0.25-0.33 expanded",
            "                 by 1.1-1.7% (1 ns, one replica each), so a fixed cell holds oxidized sheets compressed",
            "OpenMM         : periodic bonded forces on; MonteCarloAnisotropicBarostat scaling z only (fixed plane)",
            "                 Loading the Amber files yourself: also call",
            "                 NonbondedForce.setExceptionsUsePeriodicBoundaryConditions(True), or the 1-4 pairs",
            "                 across the cell are lost",
        ]
    else:
        lines += [
            "Engine         : pmemd.cuda, GROMACS or OpenMM",
            "Pressure       : isotropic (Amber ntp=1 barostat=2; GROMACS C-rescale isotropic; OpenMM MonteCarloBarostat)",
            "pmemd.cuda     : every box edge must stay above about 3.3 x cut (cut 9 -> 30 A); restart NPT",
            "                 if the box changes appreciably",
        ]
    return lines


def recommended_settings(model: dict[str, Any], chemistry: dict[str, Any]) -> list[str]:
    pbc = model.get("pbc", [False, False, False])[:2]
    periodic = any(pbc) and any(
        any(bond.get("image", [0, 0, 0])) for bond in model["bonds"]
    )
    charge = float(chemistry.get("formal_charge") or 0.0)
    return force_field_advice(model, chemistry) + dynamics_advice(
        periodic, charge, ribbon=periodic and not all(pbc)
    )
