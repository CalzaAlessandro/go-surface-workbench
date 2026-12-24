# Command reference

[Back to README](../README.md). Run commands from the repository root.

- [Installation & Environment Setup](#installation--environment-setup)
- [Scripts & Usage Workflow](#scripts--usage-workflow)
- [Generating a Graphene Oxide Sheet](#generating-a-graphene-oxide-sheet)
- [Covalent Functionalization (Amino Acids, PEG, Peptides, Cyclodextrins)](#covalent-functionalization-amino-acids-peg-peptides-cyclodextrins)
- [Amber Topologies, Periodicity, Docking & MM/GBSA](#amber-topologies-periodicity-docking--mmgbsa)
- [Charge Derivation: Audits & Validation](#charge-derivation-audits--validation)
- [Local Execution & Slurm Integration](#local-execution--slurm-integration)
- [Validation Status & Original Baselines](#validation-status--original-baselines)

## Installation & Environment Setup

Requires Python 3.11 or later. From the project directory:

```bash
uv sync
uv run python go.py --help
uv run pytest -q
```

Dependencies (`pyproject.toml` and `uv.lock`) include NumPy, SciPy, ParmEd, RDKit and netCDF4. For
environments without `uv`, a standard `requirements.txt` can be exported and installed
in a virtual environment. Amber/AmberTools (`tleap`, `sander`, `MMPBSA.py`, `espgen`,
`resp`) and Gaussian (`g16`) must be provided by the host environment or cluster modules.

Install molecular engines separately; see [Engine setup](../docs/ENGINE_SETUP.md).
Create a new `.venv` on each machine. To import modules from source, use
`PYTHONPATH=src uv run python ...`; root scripts resolve package paths automatically.

## Scripts & Usage Workflow

| Script | Purpose |
|---|---|
| `prepare_fragment.py` | Optional: prepares a fragment from SDF/MOL/MOL2/SMILES and explicitly sets the reactive attachment site |
| `01_build_GO.py` | Generates basal sheet, vacancies/holes, functional groups, and edge H-terminations |
| `02_open_epoxides.py` | Optional: anti-opening of basal epoxides with the selected nucleophilic fragment |
| `03_prepare_amber.py` | Assigns GAFF2 v3 templates and RBI charges by default (`--preset`, `--list-presets`, `--charge-model`) and prepares the Amber inputs; `--run` writes the finite topology, with ParmEd for the current presets and with `tleap` for the superseded ones and for grafted sheets |
| `04_prepare_docking_receptor.py` | Extracts native or equilibrated GO and constructs 3D bounding boxes without flattening |
| `05_dock_boxes.py` | Writes the docking commands for AutoDock Vina, QuickVina, smina or GNINA (CNN disabled); you run them |
| `06_assemble_docked_complex.py` | Assembles the complete receptor and pre-parameterized ligands in docked pose coordinates |
| `07_export_gromacs.py` | Exports a completed Amber topology into GROMACS `.top`, `.itp`, and `.gro` |
| `08_export_openmm.py` | Exports a completed Amber topology into a standalone OpenMM `<System>` XML (`NoCutoff`, `CutoffNonPeriodic`, `PME`); the `*_openmm.xml` files of the reference bundles hold parameters only, without residue templates |
| `09_export_lammps.py` | Exports a completed Amber topology, or a model with `--model`, to LAMMPS data and input files |
| `audit_charges.py` | Descriptive audit and comparison of CURRENT, OLD, and HierGO/OPLS charge assignments |
| `prepare_QM.py` | Generates Gaussian/MK ESP single-point inputs on explicitly capped finite fragments |
| `compare_ESP.py` | Evaluates electrostatic potential RMSD across candidate charge sets on identical grids |
| `10_decomposition_view.py` | Analysis-only copies of a prmtop with finer residues for per-residue decomposition |
| `12_solvate.py` | Water and ions around an existing dry Amber system: relaxed sheet, ribbon, flake or docked complex |
| `13_periodic_gbsa.py` | Frames of a molecule on a periodic sheet as finite systems for `MMPBSA.py` |
| `14_import_pose.py` | Pose of any docking program as complete Amber coordinates of the ligand |
| `11_graft_template.py` | Fill-in parameter template (`--parameter-templates`) for a grafted sheet |
| `import_Amber.py` | Alternative entry point to 01: imports existing topologies without guessing bonds |
| `check_model.py` | Inspects molecular graphs, GBSA prerequisites, and selection masks |
| `update_alignment.py` | Audits and migrates CPPTRAJ alignment inputs with automatic backups |

Output prefixes may contain dots: `--output-prefix go_oc0.35` writes
`go_oc0.35.top`. Only a file extension such as `.top`, `.data` or `.xml` at
the end of the prefix is replaced.

All commands are accessible via the `go.py` unified CLI: `fragment`, `build`,
`functionalize`, `amber`, `gromacs`, `openmm`, `lammps`, `audit`, `qm`, `esp-import`, `esp`, `import`,
`check`, `snapshot`, `dock`, `complex`, `alignment`, `decompose`, `graft-template`, `solvate`,
`periodic-gbsa`, `pose`, `run`. Run `go.py <command> --help`
to list specific options.

## Generating a Graphene Oxide Sheet

Sheets can be generated either directly from CLI flags / TOML configs or from JSON recipe files:

```bash
# CLI construction: 4 x 4 nm GO sheet, O/C = 0.35, some carboxyls at pH 7.4, branched irregular islands + Clar check
uv run python 01_build_GO.py --size 4 4 --oc 0.35 --priority OH epoxide carboxyl --ph 7.4 \
  --place irregular_island --islands 2 --branching 0.70 --clar --seed 42 \
  --out work/GO_irreg.json --pdb work/GO_irreg.pdb

# TOML config workflow, template generation, and recipe workflow
uv run python 01_build_GO.py --init-config work/my_go.toml
uv run python 01_build_GO.py --config examples/configs/go_island_porous.toml --out work/GO_island.json
uv run python 01_build_GO.py --list-presets
uv run python 01_build_GO.py --recipe examples/finite_GO.json \
  --output work/GO.json --pdb work/GO.pdb
uv run python 03_prepare_amber.py --model work/GO.json \
  --output-dir work/amber --radii mbondi2 --run
uv run python 07_export_gromacs.py --topology work/amber/go.prmtop \
  --coordinates work/amber/go.inpcrd --output-prefix work/gromacs/GO
```

Key high-level builder flags (`01_build_GO.py` / `go.py build`):

| Option | Description |
|---|---|
| `--size W H` | Target sheet lateral dimensions in nm |
| `--oc VAL` / `--co VAL` | Target oxygen-to-carbon or carbon-to-oxygen ratio |
| `--ph VAL` | pH of the built system, 0 to 14 (default 7): how many carboxyls are ionised (`COO`) and protonation of grafts. It never adds or moves groups |
| `--place MODE` | Oxidation spatial placement: `dispersed`, `random`, `island`, or `irregular_island` (default for sheets described by flags; see [below](#construction-details)) |
| `--islands N`, `--island-style` | Number of oxidized island nuclei and island compactness style |
| `--branching F` | Branching tendency `[0, 1]` for branched Lerf–Klinowski `irregular_island` growth |
| `--holes SPEC` | Pore / vacancy specification (e.g., `mixed:5`) |
| `--clar` / `--no-clar`, `--min-huckel-gap G` | Screen the carbon π graph for sublattice balance and a perfect Kekulé matching. A positive Hückel gap threshold (units of the absolute resonance integral) is supported only for finite sheets. |
| `--config PATH`, `--init-config PATH` | Load a TOML/JSON configuration file or write an annotated starter TOML template |
| `--list-presets` | Print packaged sheet recipes |

Without `--run`, `03_prepare_amber.py` only writes input files. With `--run` it also writes
and checks the topology. The current presets need no AmberTools for this; the superseded
ones and grafted sheets need `tleap` on `$PATH`.
Existing outputs are never silently overwritten: specify a new target directory.

JSON recipe fields:

| Field | Description |
|---|---|
| `nx`, `ny` | Number of rectangular unit cells along x and y (each initially containing 4 carbons) |
| `bond_length` | Initial C–C bond length in Å (default: `1.42`) |
| `pbc` | `[false, false, false]` for finite flakes; `[true, true, false]` for periodic graphs; `[true, false, false]` or `[false, true, false]` for ribbons |
| `vacuum` | Box z-dimension in Å; does not add solvent. In a ribbon it is also the empty space along the in-plane axis that does not repeat |
| `vacancies` | Count or explicit list of carbon IDs to remove |
| `holes` | List of `{center: [x, y], radius: r}` in Å or `{size: n, seed_atom: id}`; unknown keys, and a hole that removes no carbon, are errors |
| `groups` | Counts for `OH`, `epoxide`, `carbonyl`, `COOH`, `COO`; opt-in `epoxide_eph`, `epoxide_ept`, `phenol`, `ether`, `lactone`, `lactol`; supports explicit `count` and `id` |
| `faces` | Face assignment for basal groups: `both`, `up`, or `down` |
| `seed` | Reproducible random seed |

Unit cell dimensions are $3 \times \text{bond\_length} \times nx$ and $\sqrt{3} \times \text{bond\_length} \times ny$.
Pruning dangling carbons updates the final atom count. Hydroxyls and epoxides require
basal aromatic sites; carbonyls and carboxyls require edge or vacancy boundaries.
The generator reports actual group counts; requests exceeding site capacity or
unresolvable packing collisions fail gracefully with exit code 1 without truncating counts.

A `composition` (O/C or C/O target) is solved into counts, and those can shrink when the
sheet has no room. The report then says what was requested and what was built, and warns if
they differ. A group you named that would be missing altogether is an error. The model keeps
your request (`metadata.composition.request`, `requested_group_counts`) next to
`group_counts`.

**Warnings of a build** appear in the report, in the JSON result, in `metadata.warnings` and,
from Python, as `BuildWarning`. They cover: O/C or groups off target; a pH with nothing to
titrate; a pH of 9 or more, where hydroxyls and phenols of a real sheet start to ionise but
those of the model do not; carbons that no Kekulé structure can pair (Python builds without
`clar`); and crowded carboxylates. Carboxylates count as crowded when two carboxyl carbons
are closer than 4 Å, or when they sit on more than 3.2 % of all carbons (the most oxidised
sheet of the GOX8 table, 19 of 595) and on more than one edge carbon in five. These limits
are practical ones, not measured thresholds. `metadata.surface` holds the isolated
hydroxyls (no oxygen on any neighbouring carbon) and the clean area (share of intact
six-membered rings made only of sp2 carbons).

`lactol` places the cyclic hemiacetal of the five-ring edge lactone (the C=O
carbon becomes CH(OH); `faces` picks the side of the hydroxyl). Export it with
`--preset gaff2_v3.2.1`, which adds **provisional** lactol parameters (types
`k1`-`k7`) to `gaff2_v3.1.1` (`gaff2_v4-candidate`, under test, has them too); presets without
them reject it. It is never added
by composition targets.

**Edges include hole and vacancy rims.** All edge groups are placed on rim
carbons as well as on the outer perimeter, pointing into the pore. Ring groups
(`ether`, `lactone`, `lactol`) need two adjacent rim carbons and room: in the
tests on round holes, one `ether` or `lactol` fits from a radius of about 6 A,
one `lactone` only from about 12 A.

Experimental XPS data can inform group ratios, but automatic spectral interpretation
is out of scope. Counts represent chemical groups: an epoxide spans two carbons.

### Construction Details

The lattice originates from analytical hexagonal cells of four carbons (initial C–C = 1.42 Å).
Bonds are recorded during generation. Vacancies and holes remove atoms from the graph;
dangling carbons are pruned to keep the sheet fully connected. Functional groups are
assigned hierarchically: OH and epoxides on basal planes, carbonyl/COOH/COO along
outer edges and pore boundaries. Each epoxide spans one C–C pair; other groups occupy
single carbon sites without overlapping.

**Placement depends on the seed for standard groups unless explicit IDs are supplied.**
Each attempt generates an entire candidate layout, validating COOH, COO, carbonyls,
epoxides, and hydroxyls in sequence. Edge `-COOH` and `-COO-` groups prefer perimeter
sites separated by at least 3 graph C–C bonds from already placed carboxyls to avoid
unphysical ortho/bay inter-acid cyclization unless site capacity requires fallback.
The CLI normally enables the formal Kekulé filter. A recipe can disable it, and
LayerOne presets have their own defaults. The Python API defaults to screening off.
Use `clar=True` or an enabled `clar` settings object in the recipe. Set this key explicitly when
comparing protocols. For basal OH, epoxide and edge carbonyl placement on a
bipartite scaffold, the counts must permit equal sublattice populations after
oxidation. The remaining carbon π graph must admit a perfect matching.
This graph criterion does not establish a spin state or a stable wavefunction.

For a periodic sheet or ribbon, the unphased adjacency matrix samples only Γ.
The level spacing depends on the supercell. The builder therefore leaves
`huckel_gap_beta` unset (null) and rejects positive thresholds with active
screening on any periodic axis. A zero threshold never demands a nonzero gap.

A ribbon gets `vacuum` of empty space along its free in-plane axis, and the integrity check
measures contacts across every face of a periodic cell, the free one included.

**Default placement.** Sheets described by command-line flags use `irregular_island`, which
keeps hydroxyls together and leaves clean graphene between the oxidized regions. The
templates do too, except `template-go-island`. A recipe or config file without a `placement`,
the GOX8 presets and the Python API use `random`, so that a stored recipe keeps giving the
same kind of sheet. A stated placement is always followed. [VALIDATION.md](../VALIDATION.md#placement-modes)
compares the modes.

During screened basal placement and on ribbons, the search can consider all
eligible C–C bonds before retrying with a disjoint set for dense requests.
A single maximum matching of basal sites can omit every pair compatible with
the full π graph. This changes seeded layouts relative to earlier versions.
Placement modes generate starting configurations without a claim of uniform
sampling. For explicit counts, the default search allows up to 128 attempts
to satisfy steric and graph constraints. `clar.max_attempts` changes that limit; with a
`composition` it is the limit for each group count tried. The `seed` parameter
ensures exact reproducibility; `faces: both` randomly distributes basal groups between
top and bottom faces without forcing an exact 50/50 split. Unfunctionalized edge carbons
are saturated with hydrogen atoms to yield an initial unrelaxed starting geometry.

To anchor groups at specific sites, replace group counts with an object:

```json
"groups": {
  "OH": {"count": 1, "id": [58]},
  "epoxide": 2,
  "COOH": 1
}
```

Here, one hydroxyl is pinned to carbon 58, while remaining groups are placed randomly.
For epoxides, `id` specifies pairs of adjacent carbons (e.g., `{"count": 1, "id": [[58, 59]]}`).
IDs correspond to pre-decoration JSON carbon indices. Pinned sites are reserved prior
to stochastic sampling and are not shifted upon steric clashes. See
`examples/GO_mixed_sites.json` for a complete example.

## Covalent Functionalization (Amino Acids, PEG, Peptides, Cyclodextrins)

Functionalization can be **stochastic and reproducible**, mirroring standard group decoration.
The reactive attachment atom on the fragment is explicitly designated, while surface
attachment sites can be selected automatically.

```bash
uv run python prepare_fragment.py --smiles 'NCC(=O)O' --inspect --json
uv run python prepare_fragment.py --smiles 'NCC(=O)O' \
  --attachment-atom 1 --seed 17 --output work/open_glycine.json
uv run python 02_open_epoxides.py --model work/GO.json \
  --recipe work/open_glycine.json --output work/GO_glycine.json \
  --pdb work/GO_glycine.pdb
```

For peptides, amino-PEG chains, or amino-functionalized cyclodextrins, supply
`--input molecule.sdf` and inspect the atom mapping with `--inspect --json`.
Atom indices are **1-based** and preserved prior to hydrogen addition. Reactive atoms
are never inferred purely from molecule names: in lysine, for instance, $\alpha$-N and
$\epsilon$-N are distinct attachment points. MOL2 inputs require explicit hydrogens.

The implemented ring-opening mechanism cleaves one epoxide C–O bond, forms a new
C–nucleophile bond, and transfers a donor hydrogen to the remaining oxygen atom.
Nucleophilic attack occurs from the face opposite the cleaved C–O bond; the newly
formed hydroxyl remains on the opposite side of the graft. Atoms, formal charges,
provenance, and fragment stereochemistry are tracked throughout.

Example: generating GO and grafting two copies of an amino-PEG fragment across half of
the four available epoxides:

```bash
uv run python 01_build_GO.py --recipe examples/GO_for_random_grafting.json \
  --output work/GO_for_PEG.json --pdb work/GO_for_PEG.pdb
uv run python 02_open_epoxides.py --model work/GO_for_PEG.json \
  --recipe examples/open_epoxide_PEG2_amine.json \
  --count 2 --seed 17 \
  --output work/GO_PEG.json
```

This stage writes the JSON model without the pre-export contact screen. Adding
`--pdb` applies the screen; the structure from this example passes it.

### Hydrolysis to trans-diols

Water opening needs no fragment. Each selected basal epoxide becomes a
trans-1,2-diol: the ring oxygen stays on its face as a hydroxyl and the water
oxygen is added to the other carbon from the opposite face (+1 O and +2 H per
epoxide). The two products are ordinary `OH` groups, named and recorded like the
hydroxyls placed by the builder, so `gaff2_v3` types them and RBI charges
them with no new parameters. As for any constructed sheet, the geometry is
unrelaxed and no reaction path or equilibrium is implied.

Recipe for the standalone stage (`02_open_epoxides.py --recipe hydrolysis.json`):

```json
{"reaction": "hydrolysis", "fraction": 0.2, "seed": 17}
```

Select sites with exactly one of `count`, `fraction` (of the intact basal
epoxides, rounded to the nearest integer) or `id`. Edge epoxides
(`epoxide_eph`, `epoxide_ept`) are not opened. On densely oxidized sheets not
every epoxide has room for a second hydroxyl: a request that cannot be met
exactly fails and writes nothing (`fraction: 1.0` can fail for this reason).

### Reactions at build time

`01_build_GO.py` can run both reactions after decoration:

```bash
# hydrolysis of 20% of the intact basal epoxides
uv run python 01_build_GO.py --size 3 3 --oc 0.25 --seed 4 \
  --open-epoxides 0.2 --out work/GO_diol.json --pdb work/GO_diol.pdb

# three lysines, then six grafts of a 1:2 methionine/lysine mixture (nine in all)
uv run python 01_build_GO.py --size 5 5 --oc 0.2 --seed 4 \
  --graft aa:LYS:3 --graft aa:MET=1+LYS=2:6 --out work/GO_aa.json

# a peptide, a long PEG and your own molecule
uv run python 01_build_GO.py --size 6 6 --oc 0.15 --seed 1 \
  --graft pep:Met-Lys-Ala:2 --graft lib:PEG12-NH2 \
  --graft examples/open_epoxide_PEG2_amine.json --out work/GO_mix.json \
  --write-config work/GO_mix.toml
```

If a build stops with "Epoxide local sheet normal is undefined", change the seed: one of the
epoxides tried has only aligned sp² carbons around it.

`--graft SPEC[:N|FRACTION]` is repeatable (default one graft); `--open-epoxides`
takes a count (`3`) or a fraction (`0.2`, `20%`, `1.0` = all) and runs after the
grafts, on the remaining epoxides.

An amino acid is grafted by default through its **alpha amine**, opening a basal
epoxide anti (the hydroxyl stays on the neighbouring carbon, trans). A lysine
synthesis at pH 9 is expected to react exclusively there (Mantovani et al.,
Chem. Commun. 2022, doi 10.1039/D2CC03256B), and a DFT study at higher pH finds the
alpha amine only slightly favoured over the lysine side chain (Amato et al., ACS
Omega 2026, doi 10.1021/acsomega.6c07448). Use `@side` for the other site. No
source for the site of cysteine on GO was checked; `aa:CYS@side` gives the C-S bond.

| SPEC | Nucleophile |
|---|---|
| `aa:LYS`, `aa:K`, `aa:D-LYS` | Amino acid through its alpha amine; the 20 standard residues plus `MET-OME` |
| `aa:LYS@side` | Side-chain attachment (LYS, CYS, SER, THR, TYR) |
| `pep:MKA`, `pep:Met-Lys-Ala` | Linear peptide through the N-terminus, up to 30 residues; lower case or `DLys` = D residue |
| `pep:Met-Lys-Ala@K2` | The same, attached through a side chain (K, C, S, T, Y) |
| `lib:NAME` | Built-in reagent: alkylamines, EDA, DETA, DMEN, QDMEN, ethanolamine, cysteamine, taurine, dopamine, aniline, PEG, beta-cyclodextrin amines and polymer, branched PEI |
| `lib:PEG{n}-NH2`, `-OH`, `-OME`, `lib:ALKYL{n}`, `lib:DIAMINE{n}`, `lib:BCD-C{n}` | Linker length chosen in the name (PEG up to n = 60) |
| `lib:POLY-BCD{n}`, `lib:PEI{n}` | Polymer size chosen in the name (below) |
| `aa:MET=1+LYS=2` | Mixture; the ratio is the ratio **in the product** (join `aa:`, `lib:`, `pep:` with `+`) |
| `file.xyz`, `file.pdb@7` | Your structure: SDF, MOL, MOL2, PDB, XYZ, GRO, CIF, SMILES file; `@N` = donor atom (1-based) |
| `recipe.json` | A recipe written by `prepare_fragment.py` |

`--list-reagents` prints the built-in names. In the loading suffix `:1` is one
graft and `:1.0` is every intact epoxide. A hyphen-free three-letter string that
is also a one-letter sequence (`pep:SER`) is rejected as ambiguous. The `aa:`,
`pep:`, `lib:` and structure sources work at build time (`01_build_GO.py` or the
`functionalize` config key); `02_open_epoxides.py` takes `prepare_fragment.py`
recipes.

**Your own structures.** XYZ, PDB, GRO and CIF carry no bond orders: they must
contain all hydrogens, bonds are perceived from the coordinates, and a net charge
other than zero must be stated (`charge` in the config, or `prepare_fragment.py
--charge`). CIF symmetry operations are not applied. Without `@N` the donor is
chosen only if it is unambiguous (primary amine, then secondary amine, thiol,
alcohol). The donor must be neutral with a transferable H. Elements other than
H, C, N, O, S and halogens (silanes, for example) are not supported.

**Chemistry modelled.** Only anti opening of basal epoxides by an N, O or S
donor. Amidation or esterification of carboxyl groups, silanization, diazonium
coupling and concurrent reduction of the sheet are not modelled. Composition
targets (`--oc`, `--co`, group counts) apply **before** the reactions; to match a
measured product, build at the sheet-only O/C of the product.

**Protonation.** The build pH (`--ph`, `composition.ph`, or the top-level config
key `ph`) sets the protonation of grafts as well as of sheet carboxyls. **The
default is 7.0**, also in the `template-*` presets. It is the pH of the system
you simulate, not of the synthesis: which amine reacts stays your choice
(`@side`, mixture ratios).

- **The grafted nitrogen stays neutral at every pH** (a secondary amine for a
  primary amine donor, tertiary for proline or another secondary donor; an amino
  acid grafted through its alpha amine therefore carries its carboxylate and
  side chain only). No measured pKa was found for an amine grafted on GO, so
  neutrality is a modelling choice: protonation near pH 7 is not excluded, and it
  may differ between grafts. Run the protonated state as a sensitivity check when
  results depend on the charge. To change it: `--junction protonated` or `protonate_junction = true` forces the
  ammonium, and `junction_pka = X` (config key) lets it follow the pH with your
  own value.
- Amino acids, peptides and built-in reagents are titrated at every other
  ionizable group. A partly protonated site is split over the copies by
  Henderson-Hasselbalch, so counts are integers. A protonated junction lowers the
  pKa of an amine two carbons away.
- Your own structures keep the charges they came with. Supply them in the
  protonation state of the target pH.
- Sheet carboxyls: counts written with `--groups`, and `COOH`/`COO` named in a
  priority or preference without a pH, stay as written. The generic `carboxyl`
  and random composition mode follow the default pH. With a pH, the builder first
  places all carboxyls as one kind and then ionises some of them (pKa 4.5), starting
  from those farthest apart. The same recipe and seed therefore give the same carbons,
  groups and sites at any pH, and a carboxyl ionised at one pH stays so at every higher
  one. No pH, stated or default, adds carboxyls to a composition that has none: the build
  then warns that there is nothing to titrate. Values outside 0 to 14 are refused.
- To compare pH values, keep the `composition` in the recipe and change only its `ph`.
  Explicit `COOH` and `COO` counts are placed one kind after the other, so two sheets
  with different counts also differ in where the groups sit.
- `02_open_epoxides.py --recipe` applies no pH; it grafts the recipe as prepared.
- `--junction neutral|protonated` sets the state of all grafted nitrogens and
  replaces any junction keys of the config. `neutral` leaves the amine formed by
  the reaction uncharged (secondary for a primary amine donor, as drawn in the
  Melucci/Marforio grafting papers).

pKa values are solution values of reference compounds (sources in
`src/go_builder/protonation.py`); none was measured on GO, and each site is
treated independently apart from nitrogens two carbons apart (there, successive
macroscopic constants are assigned to single nitrogens, a heuristic). The
alpha-carboxyl of a grafted amino acid takes the free amino acid value, which was
measured next to an ammonium; the difference matters only at acidic pH. The
report prints the state of the junction, the pKa and source of each site and the
number of protonated copies.

**Grafting as its own stage.** `02_open_epoxides.py` (`go.py functionalize`)
also takes `--graft`, `--open-epoxides`, `--cooperativity`, `--ph` and
`--junction`, and then runs the same engine as the build, so a graft that fails
can be repeated on the existing sheet. With `--recipe` it behaves as before.

**Pipelines with resume.** `go.py run pipeline.toml` chains any stages (see
`examples/pipeline_lysine.toml`). Each attempt writes to a new numbered
directory, a stage is skipped while its command, input files and the builder's
sources are unchanged,
a failure stops the chain and prints the command to resume, `--from STAGE`
reruns from a stage, `--to STAGE` stops early and `--dry-run` shows the plan.

**Crosslinked cyclodextrin.** `lib:POLY-BCD` (15 rings, about 24 kDa; the
source reports 25 kDa) or `lib:POLY-BCD{n}` (n = 2-20) is a representative
epichlorohydrin-crosslinked amino-beta-cyclodextrin polymer with about 70%
cyclodextrin by weight. About 1.6 kDa per ring: 4, 8, 12, 15 and 20 rings are
about 6, 13, 19, 24 and 32 kDa. The crosslink pattern is assumed (a random tree
of glyceryl bridges), one amine reacts and the others follow the pH.

**Branched PEI.** `lib:PEI` (232 nitrogens, about 10 kDa) or `lib:PEI{n}`
(n = 4-600; 35 is about 1.5 kDa, 580 about 25 kDa). The source of the GO-PEI
synthesis reports a branched polymer of Mw 25 kDa and Mn 10 kDa. The branching is
assumed: a random tree of -CH2CH2- links with primary = tertiary + 2 amines and the
rest secondary, which approaches the nominal 25:50:25 ratio only at larger sizes. One primary amine reacts. The others are not
given individual pKa values: the polymer as a whole follows a titration curve of
branched PEI (Chen & Hankins, J. Water Process Eng. 2020, 34, 101170; 10 mM in
repeat units, a 750 kDa polymer, read from their figure), about 26% protonated at
pH 7, 60% at pH 4 and 10% at pH 8.2. Other reports give 17-33% near pH 7, and
nothing was measured on grafted PEI.

Which nitrogens take the protons is a rule of the builder: primary amines first,
then secondary, tertiary last, and within a class those with fewer charged
neighbours. It is motivated by measurements on ethylene-spaced amines in water
(tris(2-aminoethyl)amine: log K 10.08, 9.55 and 8.41 on the primary and 2.16 on
the central tertiary nitrogen; Nurchi et al., J. Inorg. Biochem. 2019, 194, 26)
and agrees with the states assumed in a simulation of hyperbranched PEI based on
titration data (all primary amines charged at pH 7.8, also half of the secondary
ones at pH 5.9; Kim et al., Macromolecules 2018, 51, 2187). The gas-phase order
(tertiary most basic) does not carry over to water.

Both polymers are a single relaxation of the isolated molecule (MMFF, screened
electrostatics with dielectric 78.5, no explicit water, a wall on the sheet side
of the reacting amine), not an equilibrated conformation. They need a large
periodic sheet and a tall vacuum. Tested on a laptop:

| polymer | mass | tested sheet side, vacuum | generate and graft |
|---|---|---|---|
| POLY-BCD2 | 3.2 kDa | 7 nm, 100 A | 5 s |
| POLY-BCD4 | 6.5 kDa | 9 nm, 100 A | 8 s |
| POLY-BCD6 | 9.8 kDa | 10 nm, 120 A | 13 s |
| POLY-BCD8 | 12.9 kDa | 11 nm, 120 A | 19 s |
| POLY-BCD10 | 16.2 kDa | 12 nm, 140 A | 27 s |
| POLY-BCD12 | 19.4 kDa | 12 nm, 140 A | 36 s |
| POLY-BCD14 | 22.7 kDa | 13 nm, 160 A | 47 s |
| POLY-BCD15 | 24.3 kDa | 13 nm, 160 A | 59 s |
| POLY-BCD16 | 25.9 kDa | 14 nm, 180 A | 62 s |
| POLY-BCD18 | 29.1 kDa | 15 nm, 200 A | 84 s |
| POLY-BCD20 | 32.4 kDa | 15 nm, 200 A | about 2 min |
| PEI35 | 1.5 kDa | 6 nm, 80 A | 2 s |
| PEI116 | 5.0 kDa | 10 nm, 120 A | 6 s |
| PEI232 | 10.0 kDa | 12 nm, 150 A | 20 s |
| PEI350 | 15.1 kDa | 15 nm, 200 A | 46 s |
| PEI464 | 20.0 kDa | 16 nm, 220 A | 72 s |
| PEI580 | 25.0 kDa | 18 nm, 250 A | about 2 min |

Each sheet size held one graft without clashes with seed 0; it is not a minimum.
Times vary with the machine and with how many random assemblies are needed. On a
sheet that is too small, the search for a fragment above 1000 atoms is bounded and
ends with a "search budget exhausted" error instead of running for hours.

`--list-reagents` also prints the literature source of the grafts for which a
paper was read.

**Site choice.** Sites are drawn at random among intact basal epoxides and
rejected on steric grounds; several independent placement cycles are tried to
reach the requested number. Grafts therefore follow the spatial pattern of the
epoxides (for example `--place irregular_island`). `--cooperativity C` (config key
`cooperativity`, radius `cooperativity_radius`, default 5 A) weights each next
site by exp(C x reacted neighbours): positive values grow patches, negative
values spread the reactions. No measurement of propagation for amine grafting on
GO was found; treat C as a sensitivity parameter. Mixture ratios and loadings are
inputs, not predictions from feed ratios or reactivity.

**Sheet too small.** A request that cannot be met writes nothing and reports a
rebuild-larger estimate (`SHEET TOO SMALL ... --size X Y`). The build report also
warns when a composition target is missed.

Config form (`functionalize` is an ordered list; do not combine it with the flags):

```toml
[[functionalize]]
reaction = "hydrolysis"
fraction = 0.1

[[functionalize]]
reaction = "graft"
peptide = "Met-Lys-Ala"        # or amino_acid, reagent, structure, recipe, fragment, mix
count = 2
cooperativity = 1.0

[[functionalize]]
structure = "ligand.pdb"       # relative to this file
attachment_atom = 7
charge = 0
conformers = 4
```

`--write-config` stores fragments read from your files inline, and keeps library
sources (`amino_acid`, `peptide`, `reagent`) by name, so that they are rebuilt
and titrated at the pH of each build.

Build-time grafting differs from `02_open_epoxides.py`: both carbons are puckered
towards their own substituent, several rigid shapes, donor orientations and tilts
are searched, and the pre-export contact screen is applied, so the built sheet
passes the integrity gate. The standalone stage keeps the sheet carbons fixed,
attacks along the backside of the broken C-O bond and rejects hard overlaps only;
its structures may need minimization before coordinate exports are accepted.
Both are unrelaxed starting geometries with rigid, vacuum-generated fragment
shapes: long chains and peptides need equilibration before any conformational
conclusion.

Grafting options:

| Option | Description |
|---|---|
| `--count 2` | Number of grafts; available epoxide sites are sampled randomly by default |
| `--id 2 3` | Optional: targets specific epoxide rings identified in `metadata.groups` |
| `--seed 17` | Reproducible random seed for site selection and conformer orientation |

The grafting fraction is **computed from output data** (grafts achieved divided by
intact epoxides present prior to execution). In this phase, `--id` identifies
**epoxide group IDs**, distinct from construction recipe carbon IDs. Consecutive runs
with different fragments consume remaining intact epoxides, enabling heterogeneous
surface functionalization.

Fragment search samples torsional rotations around the newly formed bond while
preserving internal fragment geometry. Graft orientation faces away from the target
epoxide oxygen. If requested loadings cannot be accommodated without steric clashes,
the command issues a warning and exits with code 1 without saving a partial model.
With `--json`, structured diagnostic metadata is returned.

**Newly formed junctions require parameterization.** `03_prepare_amber.py` rejects
grafted models, listing each junction (sheet carbon, donor atom, retained carbon
with its new hydroxyl), until valid `--parameter-templates` are supplied, including atom types,
charges, and dedicated `frcmod` files. Epoxide partial charges are not reused on
opened products. See [FRAGMENTS.md](../docs/FRAGMENTS.md) and [CHARGES.md](../docs/CHARGES.md).

### Residue names of grafted sheets

The opened epoxide, including the hydroxyl hydrogen, is residue `OPN`. Amino acids
and peptides get one residue per amino acid with the usual codes and PDB atom names
(`HIE`/`HID`/`HIP`, `ASH`, `GLH`, `LYN`, `CYM` follow the built protonation; `NHE` is a
C-terminal amide). Built-in reagents have their own code (`PEG`, `PEI`, `PBC`, `BCD`,
`EDA`, ...); a supplied molecule uses `metadata.residue_name` of its fragment, or `MOL`.
The anchored amino acid keeps its usual name although its nitrogen is bonded to the
sheet (a secondary amine, tertiary for proline): the standard protein library does not
describe it.

PDB files of grafted models list the atoms grouped by residue (serial numbers then
differ from the JSON atom ids), with a `TER` record between grafted molecules so that
readers do not join neighbouring amino acids by a peptide bond. Sheets without grafts keep the model order, in which the
atoms of a sheet residue need not be adjacent: select residues on MOL2 or topology files.

### Parameter template for a grafted sheet

```bash
uv run python go.py graft-template --model work/GO_graft.json --output-dir work/graft_params \
  --preset gaff2_v3.0.1 --amberhome $AMBERHOME      # --amberhome is optional
```

Use `gaff2_v3.1.1` or `gaff2_v3.2.1` if the sheet has their edge groups. `gaff2_v4-candidate`
is refused: it sets bonds one by one, and LEaP cannot.
`template.json` pre-fills the sheet atoms from the chosen preset (taken from a copy of
the sheet in which each graft is a hydroxyl) and, with `--amberhome`, the ff14SB charges
of the amino-acid residues that the library describes: whole residues away from the graft
and, for a residue grafted through its alpha amine, everything but `N`, `H`, `CA` and `HA`.
A residue grafted through a side chain stays blank. Junction and grafted atoms stay blank.
Fill types and charges, write the missing terms into `junction.frcmod`
(`terms_to_cover.txt` lists bonds, angles, torsions and the three-coordinate centres to
check for impropers), set `provenance`, then pass the file to
`03_prepare_amber.py --parameter-templates` (with `--output-dir`, and `--run` to call LEaP). Protein atom types need their parameters in
`junction.frcmod`. Nothing blank is guessed. The model needs known formal charges, so an
imported Amber topology is refused, and so is a covalently periodic sheet (templates are
not accepted with `--direct-periodic`).

See [functionalization references](../docs/FUNCTIONALIZATION_LITERATURE.md).
The anti-addition mechanism represents the design choice implemented in this workbench.

## Amber Topologies, Periodicity, Docking & MM/GBSA

The development default is `gaff2_v3.0.1`. Its
edge extensions are `gaff2_v3.1.1` and `gaff2_v3.2.1`. Use `--run` for a
finite sheet and `--direct-periodic` for a covalently repeating sheet.
Both paths use ParmEd to write the weighted improper quartets explicitly.
For a sheet without grafts the dry-run LEaP files are diagnostic. LEaP alone selects a single improper
and cannot reproduce this averaging. The superseded presets `gaff2_v3`,
`gaff2_v3.1` and `gaff2_v3.2` (and the aliases `v3`, `v3.1`, `v3.2`,
`gaff2-go-1.0`, `gaff2-go-1.1`) remain available by explicit name. Their energy
depends on atom order: the command line and the export manifest
(`preset_notice`) say so.

Grafted sheets use the same presets. LEaP builds them, because the graft has GAFF2 or
protein atom types, and writes one improper per sp2 carbon. With `--run` the builder then
replaces those of the sheet with the averaged ones (`sheet_impropers` in the manifest).
Do not run the `tleap.in` of a grafted sheet by hand: the averaging would be missing.

- An `IMPROPER` row of the junction frcmod that covers a sheet carbon comes before the
  preset, and is averaged over every order of the neighbours it allows. If several rows
  cover it, the one with the fewest `X` wins, then the first in the file. Rows that repeat
  the same types add periodicities.
- Impropers centred on atoms of the grafted molecule stay as LEaP writes them. LEaP
  chooses their order, as in any Amber system, so their energy can still change if you
  reorder the atoms of the molecule.
- With `gaff2_v3` the improper energy of the same grafted sheet depends on atom order.
  On one distorted 6 x 6 sheet without grafts it was 27.0, 28.5 and 29.2 kcal/mol for
  three orders, and 28.2 kcal/mol for all of them with `gaff2_v3.0.1`. Atom types and
  charges are the same in both, so a filled template works with either.

Bond lengths of a covalently periodic sheet can carry a shift declared by the preset
(`PERIODIC_BOND_R0_SHIFT_A` in `ff_v3.py`; `periodic_lattice_correction` in the
manifest). The six `gaff2_v3*` presets add 0.0195 Å to `ga-ga`, so graphene keeps C–C
1.420 Å; finite sheets never get it. A new preset has no shift unless it declares one.

#### Bond-by-bond lengths (`gaff2_v4-candidate`, under test)

This preset is not for production: its values may change, and every export says so
(`preset_notice` in its manifest). It keeps the atom types, charges, torsions and Lennard-Jones terms of
`gaff2_v3.2.1` and changes one angle class, so it covers the same groups: phenol, planar ether, edge
lactone and edge lactol included. On a sheet without these groups it differs from the default
`gaff2_v3.0.1` only in the bonds and in that angle class. C–C and C–O bonds get their length, and the epoxide C–C
also its stiffness, from the bond graph:

| Bond | Depends on |
|---|---|
| aromatic C–C | pi bond order of the sheet (Hückel, one electron per carbon; the ring carbons of phenol, ether and lactone take part) |
| C–C outside the epoxide ring, sp³ to sp³ or aromatic carbon | sp³–sp³, epoxide–sp² or other sp³–sp² |
| epoxide C–C | oxygenated carbons bonded to the pair: none, one, two or more; if none, whether another lies within three bonds |
| epoxide C–O | which of its two carbons has more oxygenated neighbours |
| C–OH on the sheet | oxygenated neighbours of the carbon |

"Oxygenated" means an sp³ carbon with OH or an epoxide oxygen; the CH₂ of a lactone and the two sp³
carbons of a lactol count too. Three patterns are absent from the fit and keep the values of their
atom types:

- a C–C bond between an sp³ carbon and C=O (which does not count as a neighbour);
- the bonds of an edge epoxide, one with H on a ring carbon;
- every bond with an atom of a phenol, ether, lactone or lactol, the ring bonds on their carbons
  included. These have the values of `gaff2_v3.2.1`. The bond from a plain ring carbon to the CH₂ of a
  five-membered lactone is the exception: it takes the shift of the other sp³–sp² bonds.

`bond_rule_notice` says how many such bonds a sheet has, group by group (`group:phenol` and so on under
`bond_rule`; a bond between two groups is counted once). The charges of phenol, ether and lactone bind
water too weakly. The lactol terms are provisional: they come from two model compounds, and its charges
bind water too weakly in TIP3P. Grafted sheets are refused.

Known defect: an aromatic C–C bond whose neighbours are all sp³, common near edges and in dense islands,
gets an equilibrium length of 1.278 Å and relaxes to 1.28–1.31 Å. A double bond is about 1.34 Å;
`gaff2_v3.0.1` gives 1.36–1.38 Å. The bond-order slope will be revised before the preset is released.

Finite and periodic sheets use the same rule and numbers, without a lattice shift. Coordinates
and atom order do not matter. The numbers are in `BOND_RULE.json` beside the frcmod, the code in
`bond_rules.py`, and `bond_rule` in the manifest lists the classes found in the sheet.

The Amber, GROMACS, LAMMPS and OpenMM files hold one value per bond. A frcmod, and so LEaP,
has one value per pair of atom types: use `--run` or `--direct-periodic`, never the LEaP input.
Up to 1,000 connected pi carbons the bond orders come from a dense diagonalization; above that, from
the resolvent of the same Hamiltonian, which gives the same lengths (largest difference found: 6 × 10⁻¹⁵ Å).
A sheet of 15,000 atoms takes 10 to 19 s and less than 1 GB for the whole topology on one laptop, of
which the bond orders are less than 1 s ([measurements](PERFORMANCE.md#topology-of-large-sheets)).

A finite flake can be prepared without a box (`IFBOX=0`). Its graphical
bounding cell has no physical role. The GROMACS export then writes a box that
leaves 4 nm of vacuum between images and says so (`box_notice`); a box already
in the Amber files is kept. For explicit periodic solvent, solvation
creates the simulation box (`IFBOX=1`). A sheet bonded to its images already
has a cell in the dry topology. Supply its exact in-plane lengths as
`periodic_cell=periodic_cell_xy(model)` to `solvate_amber`. Solvation preserves
these lengths and sets the height. The dry topology and coordinates must agree.
The writer checks every minimum-image solute bond vector after solvation.

A periodic sheet without charges (pristine graphene) gets a LAMMPS input
without `kspace_style`, because PPPM stops on an uncharged system. If you add
charged molecules, use `lj/cut/coul/long` and `pppm` as in the other inputs
(`kspace_notice`).

PBC for nonbonded interactions alone cannot preserve a covalent seam.
Use GROMACS (`periodic-molecules = yes`) or the direct periodic OpenMM
export with periodic bonded forces for a mobile infinite sheet. The
`--pmemd-periodic` workaround below freezes boundary atoms and changes
the physical system. PDB coordinates alone do not preserve image shifts.

The OpenMM and LAMMPS exports that start from Amber files are for finite
molecules. They refuse a sheet bonded to its own images (use `--model`) and
molecules cut by the cell. The LAMMPS one also refuses systems in water. The
OpenMM XML has no constraints, so its water is flexible (`water_notice`): for
rigid water load the prmtop with `openmm.app.AmberPrmtopFile`. The GROMACS
export accepts a periodic sheet and says in its manifest when
`periodic-molecules = yes` is needed.

### Explicit Solvent (`--solvate`)

```bash
# finite sheet: needs AmberTools; the dry system is always written as well
uv run python 03_prepare_amber.py --model work/finite_GO.json --output-dir work/amber --run --solvate
# periodic sheet: the in-plane box equals the cell, the buffer acts along z
uv run python 03_prepare_amber.py --model work/periodic.json --output-dir work/periodic --direct-periodic --solvate
```

| Option | Default | Meaning |
|---|---|---|
| `--water` | `opc` | a starting value, not a recommendation: `opc` (Li/Merz ions), `tip3p` or `tip4pew` (TIP4P-Ew; both with the Joung-Cheatham ions of that water), from the installed AmberTools |
| `--buffer A` | `10` | water around the solute, measured from atom centres (see the box rule below) |
| `--box X Y Z` | — | explicit orthorhombic box (periodic: X and Y must equal the cell; ribbon: only the edge along the repeat); used as given, except that `--pmemd-periodic` may raise z |
| `--ion-conc M` | `0.15` | NaCl added after neutralization, scaled by the number of waters |
| `--pmemd-periodic` | — | periodic sheets and ribbons only: `strip` or `rigid` inputs for `pmemd` (GPU and CPU) |

Box rule:

* **finite sheet**: a cube whose edge is the sheet diameter (largest interatomic distance) plus
  twice the buffer, so the buffer holds whatever the orientation of a freely rotating flake;
* **periodic sheet**: the in-plane edges are the cell; z is the sheet thickness plus twice the
  buffer. With `--pmemd-periodic`, z is raised if `pmemd.cuda` needs it, and the output says so;
* **ribbon** (periodic along x or y only): the edge along the repeat is the cell. Both free edges
  are the diameter of the cross-section plus twice the buffer, because a ribbon can roll about its
  long axis. Let the pressure act on z only. `--pmemd-periodic strip` works as for a sheet, needs a
  repeat of at least 30 A and stops the ribbon from rolling.

When the Amber files of a periodic sheet or ribbon are loaded in OpenMM, switch on periodic boundary
conditions in the bonded forces **and** call
`NonbondedForce.setExceptionsUsePeriodicBoundaryConditions(True)`. Without the second call the 1-4
pairs that cross the cell are computed at the wrong distance. The OpenMM XML
written by the builder already has both settings.

`solvated/` holds `go_solv.prmtop/.inpcrd/.pdb`, the GROMACS `go_solv.top/.gro`,
`solvation.json` and `RECOMMENDED_SETTINGS.txt`. The box is unequilibrated (about 7% below liquid
density): minimize and equilibrate the density before production.

#### Water after the fact (`solvate`)

`--solvate` acts when the sheet is parameterized. For a system that already has its Amber files (a sheet relaxed in
vacuum, the complex written by `complex` after docking, a sheet with molecules placed by hand) use

```bash
uv run python go.py solvate --topology complex/compl.parm7 --coordinates complex/compl.rst7 \
  --output-dir complex/solvated --water opc
```

with the options of the table above (`--water`, `--buffer`, `--box`, `--ion-conc`, `--pmemd-periodic`). Types, charges
and every bonded term come from the given topology. The solute is read as finite, ribbon or sheet from its bonds, and
the periodic cell from the coordinates, so a cell relaxed at constant pressure is kept. The command refuses a system
that already has water (extract the solute with `snapshot`). Molecules cut in two by the cell are made whole, and a
molecule stored on the far side of the cell is moved next to the sheet (`notes` in `solvation.json` says so). With `--pmemd-periodic` the sheet must be the first molecule. A solute with CMAP terms (ff19SB
proteins) gets Amber files only.

**With LEaP.** LEaP cannot read a prmtop. It rebuilds the sheet from atom types and loses the averaged impropers and,
in `gaff2_v4-candidate`, the bond-by-bond lengths: on one distorted flake the energy moved by 1 kcal/mol with
`gaff2_v3.0.1` and by 6 with the candidate. Use LEaP for the water, ions or box shape (`solvateOct`), then put the exact
solute back. The atoms must be the same and in the same order; finite solutes only:

```bash
uv run python go.py solvate --topology go.prmtop --leap-topology leap.prmtop \
  --leap-coordinates leap.inpcrd --output-dir restored
```

In LEaP, call `addIonsRand` after `solvateBox` or `solvateOct`.

**With GROMACS.** `gromacs --water opc|tip3p|tip4pew` writes the water, Na⁺ and Cl⁻ definitions into the topology without
adding molecules. Finite sheets, ribbons and periodic sheets are all accepted. `gmx` then fills the box:

```bash
uv run python go.py gromacs --topology go.prmtop --coordinates go.inpcrd --output-prefix gmx/go --water opc
cd gmx
gmx solvate -cp go.gro -cs tip4p.gro -p go.top -o wet.gro     # spc216.gro for tip3p
gmx grompp -f ions.mdp -c wet.gro -p go.top -o ions.tpr -maxwarn 1   # warns: net charge, not yet neutral
gmx genion -s ions.tpr -p go.top -o ready.gro -pname NA -nname CL -neutral -conc 0.15
```

A dry sheet or ribbon has a cell that is only as thick as its vacuum layer: set the water thickness first with
`gmx editconf -box`, and change only the non-periodic edges.

**Box size and engines.** Every engine needs every box edge to stay above a multiple of the cutoff
during the whole run, and the starting box shrinks during equilibration (measured: about 3% per edge
for a finite sheet, about 13% of the water thickness along z for a periodic one). The builder
estimates the equilibrated box, writes the largest usable cutoff per engine in `solvation.json`
(`engine_limits`) and warns when it is below the recommended value:

| Engine | Rule on every edge during the run | Cutoff → smallest edge |
|---|---|---|
| GROMACS, OpenMM | > 2 × cutoff | 1.0 nm → 20 A; 1.2 nm → 24 A |
| `pmemd.cuda` | > about 3.3 × cut (refuses the box otherwise, "small box") | 8 A → 26.5 A; 9 A → 30 A; 10 A → 33 A |

A periodic sheet exported without `--cutoff-nm` gets 1.0 nm, or 0.45 × the smallest cell height if
that is shorter; the manifest records it (`cutoff_nm`). To compare the energy of cells of different
size, give all of them the same value.

The `pmemd.cuda` limit was measured on boxes built by the builder, with `--box` and by `tleap`
(`solvateBox ... 10.0` on a flat 4 nm flake gave z = 30 A, refused with cut 9 and 10). It comes from
`pmemd.cuda` itself. `-AllowSmallBox` lifts it; a single-point check matched CPU `pmemd`, but Amber
marks the option as unsafe and it has not been validated here.

**Minimum sheet size.**

* Finite: with the cubic box there is no thin-box limit. For adsorption on a finite flake, the
  adsorbate should sit at least one cutoff from every edge, so about 3 nm across or more.
* Periodic: the cell must exceed 2 × cutoff in-plane for GROMACS/OpenMM (2.4 nm at 1.2 nm), and an
  adsorbate must not reach its own image: cell edge at least cutoff + adsorbate size (about 2.5–3 nm
  for small aromatics). For `pmemd.cuda` with the fixed strip: at least 3.3 × cut (3.0 nm at cut 9);
  below about 10 nm per side the fixed strip is more than 13% of the sheet. Corrugation (ripples)
  grows with cell size and has no converged value.

### Periodic Sheets in `pmemd` (`--pmemd-periodic`)

```bash
uv run python 03_prepare_amber.py --model work/periodic.json --output-dir work/periodic \
  --direct-periodic --solvate --pmemd-periodic strip
cd work/periodic/solvated/pmemd_strip && ./run_pmemd.sh 50   # 50 blocks of 20 ps NPT (z only), pmemd.cuda
PMEMD="mpirun -np 16 pmemd.MPI" ./run_pmemd.sh 50            # the same on CPU
```

* `strip` holds the atoms within two bonds of a crossing bond, including their
  attached hydrogens, and removes the bonded terms that span the boundary. On two sheets and four ribbons the
  forces on the mobile atoms equalled those of the fully periodic system in OpenMM within 0.03 kcal/mol/Å.
* `rigid` holds the whole sheet fixed, including hydroxyl rotation.

| Engine | With these inputs |
|---|---|
| `pmemd.cuda` | runs |
| `pmemd`, `pmemd.MPI` | run (up to release 0.3.2 they gave a NaN electrostatic energy: write the inputs again) |
| `sander` | runs with default settings (`PMEMD=sander`) |

On one sheet and one ribbon the five programs gave the same forces on every mobile atom and on the water, within
0.001 kcal/mol/Å with a common PME grid (`nfft1`, `nfft2`, `nfft3`). With their default grids, which differ,
the forces on the water differ by up to 0.07 kcal/mol/Å: that is the accuracy of the default grids. NPT runs of 0.5 ns
in `pmemd.MPI` and `pmemd.cuda` gave the same temperature and the same volume within 0.4%.

The CPU codes failed because the excluded pairs that span the cell are stored about one cell edge apart, beyond their
erfc table. Both atoms of each pair are fixed, so the writer takes the pair off the exclusion list and removes its
Lennard-Jones term. This adds a constant to the energy and no force on the mobile atoms. Fixed atoms have a
mass of 10²⁰, so the density printed by Amber is `****`: read the volume.

Both modes are approximations. The [Amber 2026 manual](https://ambermd.org/doc12/Amber26.pdf#page=458)
describes the limitation under `ntb`. The writer requires matching cells in the
initial topology and restart. It also checks the sheet atom count against the
first molecule and reports `exclusions_across_cell_released`. Absolute sheet energies and boundary forces from either constrained
model are unsuitable for benchmarking a mobile periodic sheet.

The inputs use cut = 9 A; the builder refuses cells smaller than 30 A per side and raises z so that
it stays above 30 A after equilibration.

Compared with a fully flexible sheet at the same fixed plane (one 1 ns run on a 68 x 34 A test
sheet, 29% of the sheet atoms fixed), `strip` kept local geometry and the rotation rate of the
mobile `-OH` groups, but reduced out-of-plane fluctuations (by about 57% within 6 A of the cell
boundary and 15% at the centre) and made the first water layer about 10% sharper; the same frozen
frame run in OpenMM gives the same numbers. The fixed fraction falls with sheet size (about 13% at
10 x 10 nm, 7% at 20 x 20 nm). Keeping the plane fixed at C-C 1.42 A also puts the sheet under
tension, which damps ripples more than the frame does (RMS height 0.26 A against 0.73 A with the
plane free; measured before the periodic r0(ga-ga) correction). With the correction, free-plane
test sheets at O/C 0.25-0.33 still expanded by 1.1-1.7% over the built cell, so a fixed plane holds
oxidized sheets compressed. Do not use either mode to study corrugation, bending or mechanics. The in-plane cell is fixed; the frozen atoms keep the coordinates given at export, so
relax the builder geometry first if that matters. Analyze trajectories with `solvated/go_solv.prmtop`.

Receptors for docking and MM/GBSA comprise the GO sheet **plus all covalent functionalizations**.
Retain the Amber topology as the definitive reference when preparing PDBQT files:
atom ordering, partial charges, and bonding in docking inputs must remain consistent
with MD topologies.

### Receptor Preparation and 3D Bounding Boxes

```bash
uv run python 04_prepare_docking_receptor.py \
  --topology compl_solv.parm7 --coordinates md_10ns.rst \
  --receptor-mask ':1-494' --box-size 20 20 20 --overlap 5 --padding 5 \
  --output-dir work/GO_snapshot
```

For REGOX models, use `--receptor-mask ':1-628'`. Freshly generated topologies may
differ in numbering: inspect masks produced by script 03. NetCDF trajectories can be
sampled with `--frame N` (1-based). The receptor mask must encompass the entire covalent
sheet and any attached grafts. Distance masks (`<:`, `>@`) are refused when the
coordinates have a cell, because the result would depend on the stored images.

Script 04 stitches finite flake images across boundaries following explicit bonds while
preserving out-of-plane corrugations. It outputs `receptor.parm7`, `receptor.rst7`,
`receptor.pdb`, `receptor.pdbqt`, `receptor.mol2`, molecular graphs, and `boxes.json`. Grid boxes span the true 3D envelope
rather than assuming idealized planar sheets.

For a periodic sheet or ribbon, `receptor.pdb` holds one cell with its copies around it, for docking only;
the Amber files stay periodic. See [Periodic sheets](DOCKING.md#periodic-sheets), also for MM/GBSA.

### Docking Commands

The builder starts no docking program. `05_dock_boxes.py` writes the commands for Vina, QuickVina, smina and GNINA;
[other programs](DOCKING_ENGINES.md) work from the same receptor files. GNINA and smina read an SDF ligand:

```bash
uv run python 05_dock_boxes.py --boxes work/GO_snapshot/boxes.json \
  --receptor work/GO_snapshot/receptor.pdbqt --ligand ligand.sdf \
  --engine gnina --gnina /path/to/gnina --cpus 8 \
  --runs 3 --exhaustiveness 16 --num-modes 10 \
  --output-dir work/dock_gnina
bash work/dock_gnina/dock_boxes.sh
```

The GNINA commands set `--scoring vina --cnn_scoring none --no_gpu --pose_sort_order Energy`.
The other engines take the ligand as PDBQT. `--executable` gives the path of the engine.
Resource allocation (`--cpus`) and search depth (`--exhaustiveness`) are passed explicitly.
Random seeds and input hashes are recorded. Details in [DOCKING_BOXES.md](../docs/DOCKING_BOXES.md).

Standard Vina empirical scoring does not utilize supplied partial charges; Amber partial
charges remain governed by the topology. Refer to the [Official AutoDock Vina FAQ](https://autodock-vina.readthedocs.io/en/latest/faq.html).

### Complex Assembly for MD & MM/GBSA

```bash
uv run python 06_assemble_docked_complex.py \
  --receptor-topology work/amber/go.prmtop \
  --receptor-coordinates work/amber/go.inpcrd \
  --ligand-topology ligand.parm7 --ligand-coordinates docked_pose.rst7 \
  --output-dir work/complex_pose1
```

Coordinates must be complete and defined in the docked reference frame; [`pose`](DOCKING.md#poses-from-any-program)
prepares them from the output of a docking program. Multiple ligands can be specified by repeating flags;
overlapping candidate poses require separate complex assemblies. Assembly preserves
intramolecular bonds and does not introduce covalent bonds between receptor and ligand.
Masks are extracted directly from the resulting topology. Details in [DOCKING.md](../docs/DOCKING.md).

Script 03 supports `--radii bondi|mbondi|mbondi2|mbondi3`; select GB radii consistently
across receptor, ligand, and complex. Technical GBSA execution does not inherently validate
GO parameter accuracy. Covalent functionalization bonds reside within the receptor mask
and must not be severed during binding affinity evaluations.

`import_Amber.py` imports existing topologies with explicit coordinates, preserving unit
cell parameters (`null` if absent) without inferring missing bonds or formal charges.
It identifies basal `EPX` epoxides matching expected local graph patterns. Amber topologies
do not store bond orders: numerical import does not guess chemical hybridization.

A docked pose may place a ligand hydrogen close to the sheet, because Vina ignores nonpolar hydrogens. Such contacts are
listed in the manifest (`hydrogen_contacts`) with a warning to minimize first. Heavy atoms on top of each other are
refused. When the ligand charges sum to an integer only within rounding (for example −0.003 e), `--integer-ligand-charge`
spreads the remainder evenly over the ligand atoms; the default leaves the charges as given.

### Decomposition views

`idecomp` reports one row per residue. A *decomposition view* is a copy of a prmtop in
which only residue boundaries and names change, so energies, radii and trajectories are
unchanged; use it for analysis only.

```bash
uv run python go.py decompose --topology compl.prmtop --write-template groups.toml
uv run python go.py decompose --topology compl.prmtop --topology rec.prmtop \
  --topology lig.prmtop --template groups.toml --masks masks.json --output-dir work/view
```

Labels are 1-4 letters or digits starting with a letter, and the opened epoxide is split
into `OPNC` and `OPNO`. Built-in groups separate, for example, epoxide carbons from the epoxide oxygen
(`EPC`/`EPO`), hydroxyl carbon from `OH` (`HYC`/`HYO`), the carboxylate from its anchor
carbon (`COO`/`CXA`), and graft residues by functional group. Solvent and ions are never
renamed. Residue numbers in your rules refer to the first `--topology` (the complex).
Amino acids stay whole
unless `--amino-acids backbone_sidechain`. Your own `[[group]]` rules (by residue name or
number and atom names) override them. Atoms of a group that are not contiguous appear as
several residues with the same name: add the rows listed in `*_groups.csv`. A covalent
graft is part of the receptor and appears only as per-residue terms. A view is refused
when a new group label is already a residue name of the input topology, even one that
the same template renames, so that a residue mask can never select other atoms too.

A view has more residues than the simulated system. `MMPBSA.py` therefore cannot take the solvated topology (`-sp`)
together with views: it stops with "NATOM mismatch". Strip water and ions from the trajectory first:

```bash
cpptraj -p solvated/go_solv.prmtop <<'EOF'
trajin md.nc
autoimage
strip :WAT,Na+,Cl-
trajout dry.nc
EOF
MMPBSA.py -O -i solvent_templates/mmpbsa_gb2_decomp.in -cp view/compl_decomp.prmtop -rp view/rec_decomp.prmtop \
  -lp view/lig_decomp.prmtop -y dry.nc -o gb.dat -do decomp.dat
```

## Charge Derivation: Audits & Validation

```bash
uv run python audit_charges.py --output-dir work/charge_audit
uv run python 01_build_GO.py --recipe examples/QM_sheet.json --output work/QM.json
uv run python prepare_QM.py --model work/QM.json --output-dir work/QM_reference
```

`prepare_QM.py` generates single-point HF/6-31G* inputs with Merz-Kollman (MK) ESP grids
and exploratory RESP fitting scripts. Gaussian (`g16`) and RESP calculations do not run
automatically.

Following QM completion and convergence verification, the generated `prepare_resp.sh`
script invokes AmberTools. Import ESP grids and evaluate candidate charges:

```bash
uv run python go.py esp-import --esp-file reference.esp --model work/QM.json \
  --total-charge 0 --output work/reference.json
uv run python compare_ESP.py --reference work/reference.json \
  --candidates candidates.json --output-dir work/ESP_comparison
```

`candidates.json` maps model identifiers to identical geometries and atom orderings,
contrasting candidate partial charge assignments. Total charge and protonation states
must match exactly. Common fragment topologies are required before benchmarking
CURRENT, OLD, and OPLS sets; isolated ESP scores alone do not determine optimal
adsorption force fields. See [CHARGES.md](../docs/CHARGES.md).

## Local Execution & Slurm Integration

Graphene sheet generation via `01_build_GO.py` or `go.py build` runs locally:
it accepts custom recipes or presets and does not expose Slurm flags. `--dry-run`
prints execution commands without writing models or submission scripts.

Downstream pipeline stages share unified worker scripts for local and Slurm execution.
For example, preparing Amber inputs on an HPC cluster:

```bash
uv run python 03_prepare_amber.py --model work/GO.json \
  --output-dir work/amber_slurm --slurm --cpus 1 --memory 2G \
  --time 00:10:00 --partition <partition_name>
```

Common flags across downstream stages: `--slurm`, `--dry-run`, `--submission-dir`,
`--cpus`, `--memory`, `--time`, `--partition`, `--account`, `--setup`, `--python`, `--json`.
`--setup /path/to/site_setup.sh` initializes cluster modules; `--python` specifies
the worker Python interpreter. Slurm modules and partitions are never chosen automatically.
`--slurm --dry-run` generates inspectable job scripts without submitting; submission
receipts track executed commands, script hashes, and scheduler job IDs.

## Validation Status & Original Baselines

[VALIDATION.md](../VALIDATION.md) lists completed regression benchmarks and
parameterization work still in progress. [COMPARISON.md](../docs/COMPARISON.md) compares
methodologies against HierGO and GOPY. Original reference files are indexed in
`resources/reference/SOURCES.json`; HierGO/OPLS tracks commit SHAs, file hashes,
and upstream licenses in `resources/reference/opls/PROVENANCE.json`.
