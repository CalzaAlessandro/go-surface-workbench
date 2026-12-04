<h1 align="center">GO Workbench</h1>

<p align="center">
  Generate graphene oxide sheets with explicit connectivity, assign Amber parameters and export topologies for Amber, OpenMM or GROMACS.
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24119848"><img src="https://img.shields.io/badge/Archive-10.5281%2Fzenodo.24119848-2457A7?style=flat" alt="Archive DOI: 10.5281/zenodo.24119848"></a>
  <a href="https://github.com/CalzaAlessandro/go-surface-workbench/actions/workflows/tests.yml"><img src="https://img.shields.io/github/actions/workflow/status/CalzaAlessandro/go-surface-workbench/tests.yml?branch=main&amp;style=flat" alt="Tests"></a>
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-%E2%89%A53.11-58616B?style=flat" alt="Python: 3.11 or later"></a>
  <img src="https://img.shields.io/badge/Status-Active%20development-9A6700?style=flat" alt="Status: active development">
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-Apache--2.0-607D8B?style=flat" alt="License: Apache-2.0"></a>
</p>

<p align="center">
  <img src="docs/images/banner.webp" width="100%" alt="Illustration of a graphene oxide blueprint becoming an assembled molecular model on blue drafting paper, with a ruler, pencil and eraser">
</p>

## Contents

- [Features](#features)
- [Installation & quickstart](#installation--quickstart)
- [Usage](#usage)
- [Tutorial for MD, docking, restarts and QM](#tutorial-for-md-docking-restarts-and-qm)
- [Outputs](#outputs)
- [Chemistry & validation](#chemistry--validation)
- [Roadmap](#roadmap)
- [Documentation](#documentation)
- [Citation](#citation)
- [Contributing](#contributing)
- [License](#license)

> [!NOTE]
> The development default is `gaff2_v3.0.1` with [RBI charges](docs/CHARGE_PRESETS.md), one charge per chemical role. It removes the dependence of selected bonded terms on atom order and equivalent epoxide labels. Physical accuracy remains under evaluation. Pin the preset and the builder revision when reproducing older structures. See [VALIDATION.md](VALIDATION.md).

## Features

- **Controllable graphene oxide architectures:** Build rectangular, hexagonal or circular sheets (finite or periodic) with user-defined lateral size, `O/C` or `C/O` oxidation level, pH-aware protonation states and structural vacancies/pores.
- **Tunable spatial oxidation & $\pi$-system control:** Distribute oxygen groups in `dispersed`, `random`, compact `island` or branched Lerf–Klinowski `irregular_island` morphologies (the last is what the command line builds unless you say otherwise), with a Clar closed-shell Kekulé filter enabled by default in the CLI (`--clar` / `--no-clar`); a positive `--min-huckel-gap` threshold is available only for finite sheets. Periodic cells and ribbons use graph screening without a band-gap estimate.
- **Formal closed-shell Clar filter & edge-acid spacing:** By default, CLI builds (`01_build_GO.py` / `go.py build`) enforce bipartite $sp^2$ sublattice parity (`(N_A - N_B + OH + carbonyl)` even) and a perfect Kekulé matching across all four placement modes, so that every conjugated domain has a formal closed-shell Kekulé structure (this does not guarantee a stable restricted quantum-chemical wavefunction). Set `clar=True` explicitly in Python recipes to request the same filter. Edge carboxyls (`COOH`/`COO`) also prefer graph spacing $\ge 3$ C–C bonds along perimeters to avoid ortho/bay intra-edge cyclization unless site capacity requires fallback.
- **Built-in structural verification:** Every model retains its authoritative bond graph and passes automated pre-export checks for steric clashes, bond lengths, coordination/valences and net formal charge in linear $O(N)$ runtime up to tens of thousands of atoms.
- **Amber parameterization:** Assigns `gaff2_v3.0.1` bonded/Lennard-Jones parameters and RBI partial charges using dedicated graphene-oxide atom types designed not to collide with standard biomolecular, solvent or ion libraries (`ff19SB`, `GAFF2`, water, ions), or accepts custom per-atom charges (`--charge-model custom`).
- **Multi-engine & multi-format workflows:** Exports native inputs for **Amber**, **OpenMM** and **GROMACS**, alongside `JSON`, `PDB` (with `CONECT`), `MOL2`, `SDF`, `XYZ`, `EXTXYZ` and `CIF`, plus covalent epoxide functionalization (hydrolysis to trans-diols, or grafting of N/O/S donor fragments whose new junctions still need dedicated parameters) and docking receptor/box preparation.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/placement_modes_dark.svg">
  <img alt="Four graphene oxide oxidation placement modes on a 4 x 4 nm sheet" src="docs/images/placement_modes.svg" width="100%">
</picture>

*Four spatial oxidation morphologies generated on identical `4.0 × 4.0 nm` graphene scaffolds (`--oc 0.35 --priority OH epoxide carboxyl --ph 7.4 --seed 42`, `2` island nuclei; 100 hydroxyls, 49 epoxides and 25 carboxylates each): `dispersed`, `random`, compact `island` and branched Lerf–Klinowski `irregular_island` (`branching = 0.70`), showing preserved aromatic $sp^2$ six-membered domains. The builder warns that these carboxylates are crowded for a sheet of this size. Drawn by [`scripts/render_placement_modes.py`](scripts/render_placement_modes.py).*

## Installation & quickstart

Requires **Python 3.11+** (core Python dependencies: `numpy`, `scipy`, `parmed`, `rdkit`, `netcdf4`, pinned in [pyproject.toml](pyproject.toml) and `uv.lock`). From the repository root:

```bash
uv sync --frozen
uv run python examples/quickstart/run_quickstart.py --output-dir work/quickstart
```

When installed from a wheel or source distribution, all workflow stages are also exposed via `python -m go_builder --help`. External programs—such as **AmberTools** (`tleap`, `sander`), **GROMACS**, **OpenMM**, **AutoDock Vina**, **Gaussian** and **xTB**—are optional at install time and only required when running simulation or quantum-chemical steps.

See [Quickstart](docs/QUICKSTART.md), [Installation details](docs/REFERENCE.md#installation--environment-setup) and [Engine setup](docs/ENGINE_SETUP.md).

## Usage

### Build a graphene oxide sheet

Structures can be built from CLI flags, TOML/JSON configuration files ([`examples/configs/`](examples/configs/)), or built-in recipes using [01_build_GO.py](01_build_GO.py):

```bash
# 4 x 4 nm GO sheet at pH 7.4 with two compact oxidized islands and 5% pores
uv run python 01_build_GO.py \
  --size 4 4 --oc 0.35 --priority OH epoxide carboxyl --ph 7.4 \
  --place island --islands 2 --holes mixed:5 --seed 42 \
  --out work/go.json --pdb work/go.pdb --mol2 work/go.mol2 --sdf work/go.sdf --cif work/go.cif

# Branched Lerf-Klinowski island morphology with closed-shell Kekule filtering
uv run python 01_build_GO.py \
  --size 4 4 --oc 0.35 --place irregular_island --islands 2 --branching 0.70 --clar --seed 42 \
  --out work/go_irreg.json

# Generate a template config, build from TOML, list recipes, or run strict integrity checks
uv run python 01_build_GO.py --init-config work/my_go.toml
uv run python 01_build_GO.py --config examples/configs/go_island_porous.toml --out work/island.json
uv run python 01_build_GO.py --list-presets
uv run python check_model.py --model work/go.json --strict
```

`--ph` only decides how many of the carboxyls are ionised; it never adds groups, so name `carboxyl` to have any. The build report compares the groups you asked for with those built, gives the share of isolated hydroxyls and the clean area, and lists warnings that are also stored in the model (`metadata.warnings`).

### Parameterize and export for MD

Assign force-field parameters with [03_prepare_amber.py](03_prepare_amber.py) and convert to GROMACS ([07_export_gromacs.py](07_export_gromacs.py)) or OpenMM ([08_export_openmm.py](08_export_openmm.py)), with optional covalent epoxide ring opening via [02_open_epoxides.py](02_open_epoxides.py), or directly at build time with `--open-epoxides` (hydrolysis) and `--graft` (amino acids, peptides, mixtures, PEG and other linkers of chosen length, beta-cyclodextrin amines or your own structure file; see [Covalent Functionalization](docs/REFERENCE.md); grafted junctions still need dedicated parameters):

```bash
# Build from recipe, write the finite Amber topology with ParmEd
uv run python 01_build_GO.py --recipe examples/finite_GO.json --output work/finite_GO.json --pdb work/finite_GO.pdb
uv run python 03_prepare_amber.py --model work/finite_GO.json --output-dir work/amber --radii mbondi2 --run

# Convert the Amber topology to GROMACS and OpenMM
uv run python 07_export_gromacs.py --topology work/amber/go.prmtop --coordinates work/amber/go.inpcrd --output-prefix work/gmx/go
uv run python 08_export_openmm.py --topology work/amber/go.prmtop --coordinates work/amber/go.inpcrd --output work/openmm/go.xml
```

Adding `--solvate` also writes a neutralized water box (OPC, TIP3P or TIP4P-Ew, 0.15 M NaCl, 10 Å of water around the sheet; a cube for finite sheets) for Amber and GROMACS while keeping the dry system, and reports which cutoffs each engine can use with it; see [docs/REFERENCE.md](docs/REFERENCE.md#explicit-solvent---solvate). Covalently periodic sheets run in GROMACS or OpenMM; in Amber use `--pmemd-periodic` (atoms at the cell boundary held fixed) with `pmemd.cuda`, `pmemd` or `pmemd.MPI`.

Custom user charges can be supplied via `--charge-model custom --charges-json <file>`. The deprecated `--preset gaff2_current` needs its own library folder, given with `--reference-dir`: the package no longer holds it. For docking, [prepare a whole finite receptor](docs/DOCKING_BOXES.md#recover-a-finite-receptor) from the parameterized sheet and verify the engine-specific atom types and hydrogens. The receptor is written as PDBQT, MOL2 and PDB. A periodic sheet is written with copies of its cell around it, so the pose goes [straight back onto the periodic sheet](docs/DOCKING.md#periodic-sheets). Before MD, [check the starting geometry and minimise the system](VALIDATION.md#from-a-constructed-sheet-to-an-md-system-or-docking-receptor).

## Tutorial for MD, docking, restarts and QM

Use an installed package, Bash and Python. Keep one topology and atom order per
system. A frame provides positions. The matching Amber topology supplies
bonds, types and partial charges. The assigned chemical model supplies bond
orders and formal charges. Never reconstruct GO connectivity from distances.

### 1. Prepare the sheet and choose a starting state

Set `MODEL` to a finite, chemically reviewed sheet from the build step and
`AMBER_OUT` to a new destination. This example uses the development preset.
The shell helper reads fields from the machine-readable reports.

```bash
set -euo pipefail
report_value() {
  python -c 'import json,sys; print(json.load(sys.stdin)[sys.argv[1]])' "$1"
}
amber=$(python -m go_builder amber --model "$MODEL" --output-dir "$AMBER_OUT" \
  --preset gaff2_v3.0.1 --radii mbondi2 --run --json)
TOP=$(report_value topology <<< "$amber")
FRAME=$(report_value coordinates <<< "$amber")
ASSIGNED=$(report_value assigned_model <<< "$amber")
MASK=':*'
```

For direct MD, check the charge and periodic cell, add solvent and ions as
needed, minimize and equilibrate the complete system. Preserve the resulting
topology together with its trajectory and restart state. For direct docking,
use the dry starting coordinates above or a reviewed minimized geometry.
A covalently infinite sheet requires an engine with periodic bonded terms.
Docking works on it directly: the receptor is written with copies of the cell
around it, and the pose goes back onto the periodic sheet
([how](docs/DOCKING.md#periodic-sheets)).

### 2. Recover the receptor from one or several conformations

Set `SNAP` to a fresh destination. For a single extracted frame, set `FRAME`
to an Amber restart, a single-model PDB from ambpdb or OpenMM, or a GRO or PDB
from GROMACS. Keep the atom order of the matching Amber parent. If the frame
includes solvent or a previous ligand, change `TOP` to the complete system
topology and `MASK` to the dry receptor selection. The assigned model must
match that selection. Never cut a covalent graft.

```bash
recover_receptor() {
  python -m go_builder snapshot --topology "$TOP" --coordinates "$1" \
    --frame "$2" --receptor-mask "$MASK" --assigned-model "$ASSIGNED" \
    --output-dir "$3" --json
}
snapshot=$(recover_receptor "$FRAME" 1 "$SNAP")
```

For an Amber NetCDF trajectory, set `TRAJECTORY` and `SERIES` and choose
one-based indices within its length. Save a separate report for every frame.
For other formats, export one ordered frame at a time and use index 1.

```bash
frames=()
for i in 1 101 201; do
  frames[$i]=$(recover_receptor "$TRAJECTORY" "$i" "${SERIES}_${i}")
done
snapshot=${frames[101]}
```

Run the following steps separately for each chosen report. Check the source
atom selection, net charge, ring geometry and receptor coordinates. The
recovered PDB includes explicit CONECT records even if the input lacked them.

### 3. Dock and return a pose to MD

Set `LIGAND_SDF` to a prepared 3D ligand with a single conformer and
`DOCK_OUT` to a new destination. This writes the GNINA commands; the builder starts no docking program.

```bash
BOXES=$(report_value boxes_file <<< "$snapshot")
RECEPTOR=$(dirname "$BOXES")/$(report_value receptor_pdbqt <<< "$snapshot")
python -m go_builder dock --engine gnina --boxes "$BOXES" \
  --receptor "$RECEPTOR" --ligand "$LIGAND_SDF" --output-dir "$DOCK_OUT"
```

Run `$DOCK_OUT/dock_boxes.sh` yourself. For Vina use `--engine vina` and a ligand PDBQT.
[Which programs work on GO](docs/DOCKING_ENGINES.md) lists the
others, with the parameters and charges each one gives to GO. Preserve the
selected frame, pose, box and seed. Engine-specific protonation, hydrogen
handling and atom typing require independent checks.

Set `DOCKED` to the output file of the chosen run, `LIG_TOP` to the ligand
Amber topology, `LIG_REF` to its ordered pre-docking restart and `POSE` to a new
`.rst7` file. [`pose`](docs/DOCKING.md#poses-from-any-program) restores the atom
order and the hydrogens that docking programs drop. Use compatible radii and
1–4 conventions. Choose a new `COMPLEX_OUT`.

```bash
python -m go_builder pose --pose "$DOCKED" --model 1 --ligand-topology "$LIG_TOP" \
  --ligand-reference-coordinates "$LIG_REF" --boxes "$BOXES" --output "$POSE"
complex=$(python -m go_builder complex \
  --receptor-topology "$(report_value topology <<< "$snapshot")" \
  --receptor-coordinates "$(report_value coordinates <<< "$snapshot")" \
  --ligand-topology "$LIG_TOP" --ligand-coordinates "$POSE" \
  --ligand-reference-coordinates "$LIG_REF" --output-dir "$COMPLEX_OUT" --json)
COMPLEX_TOP=$(report_value complex_topology <<< "$complex")
COMPLEX_COORD=$(report_value complex_coordinates <<< "$complex")
```

Inspect the dry complex for contacts and unintended cross-bonds. Adding the
ligand changes the Hamiltonian. Start a new simulation with the complex
topology:

```bash
python -m go_builder solvate --topology "$COMPLEX_TOP" \
  --coordinates "$COMPLEX_COORD" --output-dir "$WET_OUT" --water opc
```

Minimize, initialize velocities and equilibrate. For another docking round,
return to step 2 with the solvated topology, its trajectory and the receptor
mask. The recovered receptor keeps the original charges, bonded terms and GB
radii. For MM/GBSA use the dry topologies and the inputs in
`solvent_templates/` of `COMPLEX_OUT`. For per-residue terms see
[decomposition views](docs/REFERENCE.md#decomposition-views).

The whole loop has been run once on a 394-atom flake with bisphenol A: Vina,
complex, OPC water, Amber dynamics, a new receptor from the trajectory, second
docking, then Amber and GROMACS again, with MM/GBSA on the first run. It is a
check of the files, not of binding energies.

### 4. Resume an interrupted simulation of the same system

Keep the original engine setup and checkpoint for the sheet or the complex.
A PDB or GRO snapshot alone cannot restore the complete dynamical state.

- **Amber** — retain a restart with velocities and the appropriate box. Use
  the matching topology and continuation controls for the same ensemble.
- **GROMACS** — retain the checkpoint and matching run input. Check output
  continuity and the restart step before joining trajectory segments.
- **OpenMM** — save a checkpoint during the run. Recreate a compatible
  simulation on the same platform, load the checkpoint, inspect the restored
  step and time, then continue without resetting positions or velocities.

Check for duplicate or missing steps, changes in box or temperature and
discontinuities in energy. Keep an uninterrupted control for comparison.
Restart equivalence and docking with real charged partners remain validation
targets for each engine.

### 5. Prepare a finite QM calculation

Set `CHARGE`, `MULTIPLICITY`, `METHOD`, `BASIS` and `QM_OUT` after reviewing
caps, protonation and the electronic state. Use the recovered chemical model
for a snapshot or the original capped model for the initial sheet.

```bash
python -m go_builder qm --model "$(report_value model <<< "$snapshot")" \
  --total-charge "$CHARGE" --multiplicity "$MULTIPLICITY" \
  --method "$METHOD" --basis "$BASIS" --output-dir "$QM_OUT"
```

This prepares a finite single point. Check wavefunction stability before
using an electrostatic potential. For a periodic QM calculation export
Extended XYZ with the lattice and periodic axes, then verify vacuum, cell,
spin and convergence in the target code. P1 CIF may change the vacuum and
be read with three-dimensional periodicity.

## Outputs

| Stage | Key files |
|---|---|
| Structure builder | `work/finite_GO.json`, `finite_GO.pdb` (plus optional `.mol2`, `.sdf`, `.xyz`, `.cif`) |
| Amber preparation (`--run`) | `work/amber/go.prmtop`, `go.inpcrd`, `go.pdb`, `manifest.json` |
| Reproducibility & provenance | `work/amber/assigned_model.json`, `PROVENANCE.json` (plus `library_audit.json` when the inputs go through LEaP: superseded presets, grafted sheets, or no `--run`) |
| GROMACS export | `work/gmx/go.top`, `go.itp`, `go.gro` |
| OpenMM export | `work/openmm/go.xml` |

For the complete flag and script reference, see [docs/REFERENCE.md](docs/REFERENCE.md#scripts--usage-workflow).

## Chemistry & validation

- **Supported chemistry (`gaff2_v3.0.1`):** Basal aromatic/graphitic carbons, aromatic `CH` edges, hydroxyls, basal and edge epoxides, edge carbonyls, carboxylic acids and deprotonated carboxylates. The default preset explicitly rejects other motifs (such as phenolic `sp2`-OH, planar furanic ethers or edge lactones) rather than silently mistyping them; the optional `gaff2_v3.1.1` preset covers these three, with the validation scope given in [VALIDATION.md](VALIDATION.md).
- **Verification scope:** Built geometries are checked automatically for topological and coordination validity (`geometry_status = "constructed_unrelaxed"`). The automated test suite covers export behaviour and library SHA-256 integrity; cross-engine energy/force parity and vibrational stability were measured in separate benchmark runs and are archived results; details, benchmark tables and known limitations are documented in [VALIDATION.md](VALIDATION.md) and [docs/PERFORMANCE.md](docs/PERFORMANCE.md).

## Roadmap

- **Available now:** Explicit-solvent boxes when the sheet is parameterized (`--solvate`) or later (`solvate`), for flakes, ribbons, periodic sheets and docked complexes, direct periodic topology writers, sheet construction, spatial oxidation & pore modes (including branched Lerf–Klinowski islands and `--clar` Kekulé screening), $O(N)$ structural checks, `gaff2_v3.0.1` + RBI Amber parameterization, custom charges, multi-format exports, covalent epoxide opening and docking preparation, cross-engine GROMACS and OpenMM exporters, the optional `gaff2_v3.1.1` edge-motif preset, and covalent grafting (amino acids, PEG, PEI, cyclodextrins and user structures) with pH-dependent protonation, as geometry.
- **In progress:** force-field parameters for graft junctions (a fill-in template and decomposition views are available; edge lactols have a provisional `gaff2_v3.2.1` preset), large-sheet quantum-chemical electrostatic benchmarks, charge-model comparison and adsorption benchmarks against quantum chemistry and experiment.
- **Planned:** additional force-field presets (`OPLS-AA`, `OpenFF`, `CHARMM36m`), longer periodic MD validation and automated explicit-solvent MD protocols.

## Documentation

| Topic | Guide |
|---|---|
| First example | [Quickstart](docs/QUICKSTART.md) |
| Commands and complete workflows | [Command reference](docs/REFERENCE.md) |
| Validation and limitations | [Validation status](VALIDATION.md) |
| What changed in each version | [Changelog](CHANGELOG.md) |
| Charge models and presets | [Charge presets](docs/CHARGE_PRESETS.md) |
| Force-field presets and references | [Force-field presets & references](docs/REFERENCE_AND_PRESETS.md) |
| Feature comparison vs literature | [Comparison](docs/COMPARISON.md) |
| Scaling timings | [Benchmarks](docs/PERFORMANCE.md) |
| Covalent functionalization | [Fragments](docs/FRAGMENTS.md) |
| External programs | [Engine setup](docs/ENGINE_SETUP.md) |
| Docking programs tested on GO | [Docking programs](docs/DOCKING_ENGINES.md) |
| Trajectory alignment | [Alignment](docs/ALIGNMENT.md) |
| Third-party notices and datasets | [Third-party licenses](THIRD_PARTY.md) |

## Citation

If you use this software or its parameter libraries, please cite:

Alessandro Calza (2026). *GO Workbench*, version 0.3.2.
[DOI: 10.5281/zenodo.24119848](https://doi.org/10.5281/zenodo.24119848).

Citation metadata is available in [CITATION.cff](CITATION.cff).

<details>
<summary>BibTeX</summary>

```bibtex
@software{Calza2026GOWorkbench,
  author = {Alessandro Calza},
  title = {GO Workbench},
  version = {0.3.2},
  year = {2026},
  doi = {10.5281/zenodo.24119848},
  url = {https://github.com/CalzaAlessandro/go-surface-workbench}
}
```

</details>

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and checks. Bug reports and feature requests are welcome via [GitHub Issues](https://github.com/CalzaAlessandro/go-surface-workbench/issues).

## License

Original source code, parameter libraries generated for this project and documentation are distributed under the [Apache License, Version 2.0 (Apache-2.0)](LICENSE). Third-party software and external reference datasets in `resources/reference/` retain their original terms and attribution; see [THIRD_PARTY.md](THIRD_PARTY.md).
