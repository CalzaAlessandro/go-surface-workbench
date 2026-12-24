# Software and Force-Field Validation Status

## Development branch

The default for new sheets is `gaff2_v3.0.1`, also when they carry grafts. The two edge
extensions are `gaff2_v3.1.1` and `gaff2_v3.2.1`. Invariance tests cover
atom permutations, epoxide labels and repeated cells. For grafts, LEaP followed by the averaging
gives the terms of the direct writer on three ungrafted sheets, and on a grafted 10 x 10 sheet (glycine,
phenylalanine) four atom orders give the same energy and forces, where `gaff2_v3` spreads by about 4 kcal/mol. The three-epoxide
angle, the out-of-plane response of averaged impropers, and transferability
to solvated systems still require independent physical benchmarks.
The historical tests and measurements below apply to the stated releases.
The current quickstart writes a finite topology directly with ParmEd.

For all v3 variants, the shared carboxylate charge calculation now counts
each atom **and lattice image** once at its shortest eligible graph distance.
The same physical site must receive the same charge after reimaging or
replicating either in-plane lattice vector. Older small periodic cells with
COO⁻ can have different site charges even at the correct net charge.
Regenerate their charge vectors before reusing a topology. Pin the builder at
`b2c6f39` to reproduce the previous calculation. The fitted charge tables
and the user-supplied charge path are unchanged.

Sheets that carry a phenol, ether or lactone **and** a COO⁻ get corrected
charges around the carboxylate (`gaff2_v3.1`, `gaff2_v3.1.1`, `gaff2_v3.2`,
`gaff2_v3.2.1`). The rule was fitted with the ring carbon that bears the COO⁻
left out of the redistribution. The code included it as soon as one such edge
group was present anywhere on the sheet, even with the phenol 37 Å away. On 18
built sheets (2 to 4 nm) the correction raises that carbon by 0.02 to 0.04 e,
to 0.1093 e, and lowers each of the other sp² carbons nearby by at most 0.003
e. The COO⁻ atoms do not change. The edge-group charges were fitted on neutral
models only, so no fitted value depends on this. Files written before the
correction show `min_acceptor_distance_bonds: 0` in their charge metadata:
regenerate them. All other sheets keep their charges. The ESP figures below
say which mixed sheets were computed before the correction.

For the three development presets above, direct Amber export checks angles
against bonded C–O–C triangles before writing and after reading the topology.
Each angle centred on a ring atom must occur once, with a positive finite
force constant. Equilibrium angles must be acute inside the ring and obtuse
outside it. These checks detect assignment errors. They cannot establish
the accuracy of the force constants or predict chemical ring opening.

### From a constructed sheet to an MD system or docking receptor

Amber preparation, direct periodic topology construction, docking snapshot
extraction and complex assembly screen C–C, C–O, C–H, O–H and O–O bonds for
gross distortion. The accepted length is 0.65–1.30 times the sum of the
covalent radii (C 0.76 Å, O 0.66 Å, H 0.31 Å), the same diagnostic used in
the dry trajectory checks. Direct periodic construction uses explicit bond
images. Snapshot extraction first reconstructs the whole finite receptor.
This broad range allows thermal motion. The initial builder retains its
stricter chemical checks.

The Amber trajectory reader rejects masked or nonfinite values in the selected
frame and checks the units of coordinates, cell lengths, cell angles and time.
Omitted units default to ångströms, degrees and picoseconds. Convert other
units explicitly before extracting the receptor.

The regression set includes a finite anionic sheet with epoxides, hydroxyls
and a carboxylate. It checks atom identity, coordinates, types and charges
after receptor extraction and rejects a deliberately distorted epoxide.
A second case moves an epoxide oxygen into an equivalent lattice image and
checks that the periodic sheet retains its types and charges. A covalently
infinite sheet cannot be unwrapped as a finite docking receptor.

A passing geometry check leaves electronic state, local strain and force-field
accuracy unresolved. Before MD, minimise the intended system and inspect
residual forces and ring geometry. For docking, verify the receptor protonation,
hydrogens and atom types in the representation used by the docking engine.

## Validation before closing a development stage

Record the revision, input hashes, atom mapping, exclusions, reference quality,
engine, settings and seeds before running each comparison. Keep the primary
matrix, failed cases and exploratory variants separate. A missing required
case leaves the corresponding claim open.

1. For a builder change, check realized composition, valence, formal charge,
   contacts, periodic images and graph invariance. Screen the relevant sp²
   network for a perfect Kekulé matching on closed-shell benchmarks. Repeat
   after functionalization. Keep unmatched regression fixtures labelled as
   geometry checks. A perfect matching alone does not establish a singlet.
2. Re-read the exported topology. Check atom mapping, charges, bonded
   parameters, exclusions, 1–4 interactions and unaffected host parameters.
   Compare forces at matched coordinates and under periodic reimaging.
3. For each change affecting physics, compare geometry, residual forces and
   curvature with quality-checked references. Include adverse controls and
   held-out chemical families. Evaluate charge models with their intended
   parameter sets and solvent conventions, including intermolecular tests.
4. Minimize to a measured force tolerance. Run short replicated finite and
   periodic dynamics with the intended Hamiltonian. Inspect boundary sites,
   local stereochemistry, temperature and energy conservation. Check longer
   solvated trajectories before claiming stability in the target application.
5. Record what passed, what failed and which dependent results need a rerun.
   Reopen affected checks after changes to graph construction, typing, charge
   assignment, parameters, export or analysis. A technical pass only applies
   to the tested domain.

## Selective refinement of finite graphene oxide

The current parameter set remains unchanged. The working hypothesis is that
some conjugated edge bonds require different equilibrium lengths even when
their AMBER atom types coincide. In a finite bipartite carbon network with a
perfect matching, a bond is fixed if all admissible Kekulé structures
assign it the same order. Otherwise its assignment is variable. This graph
classification is independent of the chosen structure and does not measure
electronic bond order.

The exploratory fit changed only the equilibrium lengths of supported
fixed classes. It kept the force constants, atomic charges, atom types and
nonbonded parameters unchanged. Across 11 additional finite fragments, the
mean per-atom force residual fell from 31.73 to 23.54 kcal mol⁻¹ Å⁻¹ and
the mean absolute error in edge distances fell from 0.0323 to 0.0142 Å.
Both measures improved in nine cases. Two carboxylated fragments had no
eligible bonds and remained identical. We chose this restriction after
examining those cases. Relaxed epoxide C–O stiffness errors increased in
eight fragments. The new comparison therefore tests the edge and epoxide
hypotheses separately.

The charge model uses fixed chemical roles for neutral sheets and
graph-distance redistribution around carboxylate groups for anionic sheets.
We kept the same charges within each paired comparison, including the
GAFF and GAFF2 parameter substitutions. This design tests individual terms.
It cannot rank complete force fields or establish that a charge model
transfers to a solvated interface.

In a finite topology test, the same atom-type pair required up to three
different equilibrium lengths within one fragment. Assigning bond parameters
by connectivity preserved the intended lengths after AMBER serialization
and atom renumbering. This test covered 14 edge comparisons and 10
proximity comparisons. It did not evaluate forces in a production engine.
No experimental variant is enabled by default.

The prospective comparison uses two new neutral carbon skeletons, matched
near and distant hydroxyl groups on both faces, and monoepoxide controls.
A separate series pairs three carboxylated fragments with their neutral
counterparts. The comparisons require both geometric and force improvements
on active cases and exact parameter identity on inactive controls.
Independent confirmation is pending. Periodic sheets and molecular
partners will require additional tests, including longer dynamics in water.

## Placement modes

The same 220 sheets were built with three placement modes and the Kekulé filter on:
2, 3, 4, 6 and 8 nm squares, finite and periodic, at O/C 0.1, 0.2, 0.35 and 0.45, with and
without carboxyls, plus sheets with holes, a hexagon, a ribbon, a one-sided sheet and three
fixed recipes; one to five seeds each, up to 4,622 atoms. A build was stopped after 240 s.

| Mode | Built | Median time | Slowest | Isolated hydroxyls (median) | Clean area (median) |
|---|---|---|---|---|---|
| `random` | 210/220 | 0.22 s | 32 s | 21 % | 8 % |
| `irregular_island` | 220/220 | 0.24 s | 3.1 s | 3 % | 26 % |
| `dispersed` | 201/220 | 1.0 s | over 240 s | 66 % | 1 % |

All failures of `random`, and all but one of `dispersed`, are at O/C 0.45. On this evidence
`irregular_island` is the default of the command line and of two templates. The comparison
is about building sheets. It does not show which pattern a given material has. With
`faces: up` or `down` every hydroxyl is isolated in all three modes, because two on
neighbouring carbons do not fit on one face.

## Hydroxyl placement and mixed AMBER systems

The builder now considers the direct matching partner when a hydroxyl
leaves one site unmatched. In the paired basal placement step it also
tests the second hydroxyl against the displaced carbon and the proposed
first group. The same seed can therefore produce a different structure
than in earlier versions. An exhaustive check on 255 small bipartite
graphs confirmed all 4,504 ordered site-pair decisions.

One attempt per composition reproduced the exact group counts for two
of five periodic GAFF2-AIM targets with 8,540 carbons. Three more highly
oxidized targets remained incomplete. All three finite trials reached
258 carbons, 34 hydroxyls and 17 epoxides. These sheets contain 44 edge
hydrogens absent from the AmberGO tutorial example. Matching group
counts alone does not establish chemical equivalence.

Across nine dry trajectories of the three finite sheets with GO 3.0.1,
the smallest external O–C–C angle at an epoxide was 96.1°. No sampled
frame showed a face inversion or a bond outside the geometric screen.
Each trajectory covered 2 ps at 300 K followed by 0.5 ps at constant
energy. The test only addresses short-term geometric distortion.

In 144 vacuum checks with sander, the proposed edge and epoxide changes
reproduced the expected harmonic energy and force differences within
2.61 × 10⁻⁷ kcal mol⁻¹ and 2.69 × 10⁻⁶ kcal mol⁻¹ Å⁻¹ per component.
The corrections left the forces on GAFF2 benzene, an ff19SB peptide,
OL15 DNA and OL3 RNA unchanged at fixed coordinates. The test used
directly assembled finite complexes and included CMAP for the peptide.
It does not establish support for CMAP in other assembly workflows.
The default parameters remain unchanged.

## Historical automated regression suite
- Verified with `uv sync --frozen` + `uv run pytest -q` (2026-12-04, release 0.3.0): **702 passed** with AmberTools 24 on the path and OpenMM added (`uv run --with openmm`); **684 passed, 18 skipped** without them (the skips need external programs), covering molecular graph and geometry construction, placement failure handling, anti-grafting stereochemistry, covalent epoxide functionalization, external-engine preparation, `gaff2_v3` / RBI graph perception, 4-color DSATUR epoxide coloring, `PROVENANCE.json` SHA-256 verification, precision GROMACS `.top`/`.itp` export, pure-Python OpenMM XML export, `irregular_island` Lerf–Klinowski placement, `--clar` closed-shell Kekulé / Hückel $\pi$-gap screening, `gaff2_v3.1` edge motifs, periodic lattice and solvation inputs, epoxide-opening grafts, pH-dependent protonation and polymer assembly. Grafted molecules have no packaged parameters: Amber export needs a filled `--parameter-templates` file. Lactols export only with the provisional `gaff2_v3.2` preset (now `gaff2_v3.2.1`).
- End-to-end quickstart execution (`uv run python examples/quickstart/run_quickstart.py`) passes and verifies the Amber files, `PROVENANCE.json` and `preset == "gaff2_v3.0.1"`.

## Core Amber Force-Field Validation (`gaff2_v3` + RBI charges)
- **Parameterization acceptance criteria:** **11/11 internal acceptance criteria passed** (bonded parameters fitted on `37` core finite models plus 2 pyrene-carboxyl torsion scans; several of the benchmarks below overlap the fitting data and are not blind tests):
  - `0/129` Amber atom-type namespace collisions across 18 lowercase GO-only types (`ga, gb, gc, gd, ge, gh, gk, gm, go, gp, gq, gu, gw, gx, gy, gz, g1, g6`);
  - `0` imaginary harmonic modes across `52/52` in-domain finite models (`max min F_RMS = 1.88e-4 kJ/(mol·nm) < 0.01`);
  - Complete `52`-model in-domain benchmark: `F_med = 14.78`, `F_max = 25.39 kcal/(mol·Å)`, `H_med = 17.64%`, `G_med = 0.100 Å`, unscaled `Freq_med = 35.0 cm⁻¹`;
  - Out-of-fit size-transfer `C54` test panel (excluded from bonded parameter fitting): `C54_neutral_9` (`F_med = 17.32`, `F_max = 21.41`) and `C54_anionic_5` (`F_med = 12.61`, `F_max = 17.78`);
  - `pyrene_COOH` torsion MAE `0.0445 kcal/mol` (`pyrene_COO`: `0.0123 kcal/mol`);
  - `52/52` Amber `sander` vs OpenMM single-point energy/force parity (`max|ΔE| = 0.0141 kJ/mol`, `max|ΔF| = 0.0317 kJ/(mol·nm)`);
  - `4/4` synthetic dense multi-group + `ff19SB+TIP3P+Na` co-loading stress tests passing.
- **Electrostatic potential (`HF/6-31G*` MK ESP, RBI):** `40`-model training median RRMS `18.85%`; `14`-model `C54` size-transfer panel `15.35%` (`C54_neutral_9` `17.05%`, `C54_anionic_5` `8.85%`; excluded from the fits but inspected when selecting the charge variant, so not a blind test); permutation- and Kekulé-invariant (`< 1e-12 e`); exact integer formal-charge conservation.
- **Multi-suite cross-comparison:** `52/58` finite reference models supported in-domain and `6/58` unsupported edge motifs cleanly rejected; on the $\pi$–$\pi$ stacking curves used in that comparison `gaff2_v3` + RBI has `MAE = 1.231 kcal/mol` against `2.154` for the legacy preset (other scans depend on the region sampled), and dense-OH electrostatic accuracy is better than AM1-BCC/ABCG2.
- **Cross-engine topology parity:**
  - **Evaluated engines:** native Amber **`sander` 24.0 (`AmberTools 25`)** and `tleap`, **OpenMM 8.6.1** (`AmberPrmtopFile` native vs pure-Python `export_openmm` XML across `NoCutoff`, `CutoffNonPeriodic`, and boxed `PME`), and **OpenMM `GromacsTopFile`** reading exported `.top`/`.itp` on exact `.inpcrd` coordinates;
  - Energies and forces were compared on selected cases, not on all 58 models: `5` for the OpenMM XML export, `3` of them also for `sander` and the GROMACS `.top`, plus `1` boxed PME case. GROMACS files were read by OpenMM; the native `gmx` engine was not part of this comparison;
  - `OpenMM pure-Py XML` vs `OpenMM native`: `max|ΔE| < 1e-6 kJ/mol`, `max|ΔF| < 5e-5 kJ/(mol·nm)`;
  - `GROMACS .top/.itp` (exact `.inpcrd` coords) vs `OpenMM native`: `max|ΔE| = 5.43e-6 kJ/mol`, `max|ΔF| = 3.36e-5 kJ/(mol·nm)`;
  - **`sander` 24.0** vs `OpenMM native`: `max|ΔE| = 0.0267 kJ/mol`, `max|ΔF| = 0.0212 kJ/(mol·nm)`;
  - Separately, across all 58 benchmark models only acceptance, rejection and charges were checked: `52/52` in-domain accepted, `6/6` unsupported edge-motif models rejected, `0.0 e` maximum charge discrepancy.
  - These comparisons are archived campaign results; CI runs the unit tests and the quickstart. The tests include OpenMM single-point energies of the exported files, but no `sander` or GROMACS run. A LAMMPS test runs where LAMMPS is installed.
  - **LAMMPS itself** (24 December 2026, development branch), one finite sheet of 600 atoms and one periodic sheet of 582, `gaff2_v3.0.1` and `gaff2_v4-candidate`, against OpenMM: bonds, angles and torsions within `1e-5 kcal/mol`; nonbonded within `1e-5 kcal/mol` for the finite sheet without cutoff and `0.017 kcal/mol` for the periodic one (PPPM against PME).

## Optional Edge-Motif Extension (`gaff2_v3.1` / GAFF2-GO 1.1)
- Adds phenolic, ether and lactone edge motifs (`12` additional atom types); `gaff2_v3` output is unchanged by the extension; shared motifs differ between the two presets only by charge rounding (`≤ 0.5 × 10⁻⁶ e` per atom in the regression tests).
- ESP against `HF/6-31G*` with the RBI charges of this preset on single-motif extended sheets: RRMS between `18.6%` and `22.7%` (6 sheets). A first set of ternary mixed sheets ranges from `23%` to `46%` (4 sheets with low RHF singlet-stability eigenvalues, `0.016–0.041`). Its two anionic sheets (phenol, COO⁻ and epoxide on a 68-carbon skeleton) were recomputed with the corrected charges: `37.3%` and `22.6%` (RMSE `16.7` and `10.6 kcal/mol/e`), before `37.9%` and `23.0%`. Eight new mixed sheets built with a Hückel-gap filter give `18.5–23.2%` for the 6 neutral and `10.7–11.7%` (RMSE `5.1–5.5 kcal/mol/e`) for the 2 anionic ones. The anionic figures were computed before the [charge correction](#development-branch) and have not been repeated. For all eight, the internal singlet eigenvalues are higher (`0.052–0.090`), but **all eight HF references still carry an external RHF→UHF instability**, so these numbers are measured against flagged references. The `EF2` and `LC5` templates are extrapolations without dedicated QM validation. Per-sheet tables for these mixed-sheet panels are research results not yet bundled in this repository.

## Parameter coverage for neighbouring groups (2026-12-04)
- Every bond, angle and torsion centre between any two lattice carbon types is present in `gaff2_v3`, `gaff2_v3.1` and `gaff2_v3.2` (regression test).
- No missing term on about 800 built sheets (all group pairs, pore and vacancy rims, dense epoxides) and on about 2000 small molecules with two neighbouring edge groups. This checks that parameters exist, not that they are accurate for those neighbours. The sweep scripts and their structures are not part of the repository; the tests cover representative combinations.
- Grafted junctions are outside the presets.

## Provisional Edge Lactol (`gaff2_v3.2`)
- `gaff2_v3.1` verbatim plus seven lactol types; sheets without a lactol get the same types and charges as with `gaff2_v3.1` (charge rounding only).
- Fitted on two model compounds (benzo- and pyreno-fused): role charges to `HF/6-31G*` ESP (relative RMS `14-16%`), bonds and angles to `ωB97X-D/6-311++G(d,p)` forces and Hessians (regularisation chosen on the same two folds), three hydroxyl torsions to the benzo relaxed scan.
- The QM inputs and fitting scripts behind these numbers are not part of the repository (`PROVENANCE.json` records hashes of the source files).
- Relaxed hydroxyl scans (25 points each): `0.02 kcal/mol` RMS on the fitted benzo compound, `0.13` on the pyreno compound (`GAFF2` with the same charges: `1.27` and `1.32`).
- The torsion transfer to the pyreno compound is not a blind test: that compound also informed the charges and the bond/angle terms.
- Not tested: neighbouring oxygen groups against QM, mixed lactol/carboxylate charges, water interaction energies, ring pucker, dynamics. Use it as a provisional preset.
- Improper torsions on puckered `sp2` sites may differ between LEaP and the direct periodic builder (peripheral atom order), in this preset as in `gaff2_v3.1`.

## Explicit Solvent and Engines (technical checks, 2026-12-02)
- Finite solvated sheets (`OPC`, `TIP3P`; about `7–9 × 10³` atoms): single-point bonded energies of `pmemd.cuda`, OpenMM (CUDA) and GROMACS (GPU) agree within `0.1 kJ/mol`; potential-energy totals differ by up to `26 kJ/mol` (of `1.4–1.8 × 10⁵`) under PME settings that were not matched, and the residual was not attributed. Short NPT runs (`100 ps`, one replica) are stable in all three; whole-system densities for the default box are within `0.002 g/cm³`.
- TIP4P-Ew (`--water tip4pew`), one finite sheet in a neutral box with ions, no dynamics: the nonbonded energy is `−20505.1` (`sander`), `−20506.0` (OpenMM) and `−20505.8 kcal/mol` (GROMACS, coordinates at full precision). With the three decimals of the written `.gro` GROMACS gives about `−20458 kcal/mol`; the parameters are the same. The `TIP4PEWBOX` of AmberTools 26 stores the fourth site `0.150 Å` from the oxygen instead of the `0.125 Å` of `frcmod.tip4pew`; the writer moves it.
- Covalently periodic sheets run stably in OpenMM and GROMACS. With the in-plane cell fixed in both, the equilibrated z edge is `28.52` and `28.47 Å`. **`sander`, `pmemd` and `pmemd.cuda` fail**: bonded and 1-4 terms across the cell lack the minimum image.
- `--pmemd-periodic strip`: with a frozen boundary frame, `pmemd.cuda` reproduces the OpenMM energies of the modified topology (bonded terms to `0.1 kJ/mol`) and, in an OpenMM emulation of `pmemd`'s rules, the forces on mobile atoms equal those of the correctly periodic system. On one sheet and one ribbon (OPC) `sander`, `pmemd`, `pmemd.MPI` and `pmemd.cuda` give the same forces on mobile atoms and water within `0.001 kcal/mol/Å` on a common PME grid; `0.5 ns` of NPT in `pmemd.MPI` and `pmemd.cuda` ends at the same volume within `0.4%`. In one `1 ns` comparison, local geometry and mobile `-OH` rotation match a fully flexible sheet; out-of-plane fluctuations are suppressed.
- In-plane lattice: the force field's energy minimum for pristine periodic graphene is at C–C `1.403 Å` (builder: `1.42 Å`). With the plane free (GROMACS semi-isotropic) lightly oxidized test sheets contract by about `1.2%` per axis; fixing the plane keeps the built lattice under tension. Fixing the plane also damps ripples (RMS height `0.26 A` against `0.73 A` with the plane free, one `1 ns` run each). These numbers precede the periodic `r0(ga-ga)` correction (`+0.0195 A`, calibrated on pristine graphene). With it, a `68 x 34 A` sheet at O/C `0.045` changed by `-0.05%` with a free plane, while sheets at O/C `0.25-0.33` expanded by `1.1-1.7%` (one `1 ns` run each). Neither choice is validated against experiment here.
- These are engine checks on small systems, not thermodynamic validation of the force field in water.

## Known Limitations
- The two carbonyl-bearing test sheets (lowest RHF singlet-stability eigenvalues, `0.013`) show ESP RRMS of `70–77%` with RBI charges.
- Lennard-Jones parameters are those of `GAFF2` (`gaff2.dat`); the aromatic ring torsion term was refitted and ends at the lower bound imposed on the fit (`2.40 kcal/mol` per path vs `3.625` in `GAFF2`), so it should not be read as a free optimum.
- The Clar/Kekulé filter guarantees a formal closed-shell bond assignment, not a stable restricted QM wavefunction (`HF` references of controlled sheets show RHF→UHF instabilities).

## Domains Under Active Development
- Larger-sheet (`80–190` atoms) closed-shell QM electrostatic/vibrational benchmarks and charge models that respond to neighbouring groups (`L1_reg`, `SQE`) remain in progress.
- The default `gaff2_v3.0.1` preset rejects phenolic `sp2`-OH, planar ether and edge lactone motifs; use the optional `gaff2_v3.1.1` preset within the scope above.
- Periodic covalent MD benchmarks across external engines and non-Amber force fields (`OPLS-AA`, `OpenFF`, `CHARMM36m`) remain outside current production validation claims.
