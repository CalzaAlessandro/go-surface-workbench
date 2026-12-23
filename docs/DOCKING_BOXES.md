# Docking boxes for graphene oxide snapshots

`go_builder.docking.dock_boxes` prepares reproducible AutoDock Vina, QuickVina,
smina or GNINA runs against a selected receptor snapshot. The boxes JSON ties all box centers
to the exact `receptor.pdb` snapshot created by the snapshot workflow. This
supports both flat native structures and folded or undulating equilibrated
structures: centers and sizes come from the selected snapshot's analysis,
without assuming a global surface plane or fixed Z value.

The box input is JSON with `schema_version: 1`, a `receptor_pdb` path relative
to the JSON file, its `receptor_pdb_sha256`, and a nonempty `boxes` list. Each
box has a unique safe `id`, three-number `center`, three-positive-number
`size`, and a `config` path relative to the JSON file. A config contains exactly
the six Vina fields `center_x`, `center_y`, `center_z`, `size_x`, `size_y`, and
`size_z`. The function verifies that those values agree with the JSON and
writes its own configs in the docking output folder.

Before creating output files, the function checks the reference PDB hash and
matches every heavy atom in the supplied receptor to a heavy atom in that PDB
by element and coordinates within 0.02 Å. Atom order may differ and hydrogens
may be absent. Missing or changed heavy atoms are rejected. This is an identity
check only; it does not infer bonds, prepare receptor charges, or repair
coordinates.

Vina and QuickVina require receptor and ligand PDBQT files. smina and GNINA accept the
snapshot-matching receptor PDB or PDBQT and either a one-record ligand SDF or
PDBQT. SDF ligand input is checked with RDKit for a valid molecular graph and
finite 3D coordinates. PDBQT input is checked for parseable atom records; this
worker does not infer or reconstruct its bond graph.

## From construction or dynamics to a new calculation

Keep the parameterized Amber topology, the assigned chemical model and the
atom order of each simulation together. A trajectory supplies positions.
The topology supplies covalent edges, force-field types and partial charges.
The assigned model supplies formal charges and bond orders. A PDB alone
cannot reliably recover all three sources of information.

| Intended calculation | Starting point and checks |
|---|---|
| Direct MD | Use the parameterized topology with its matching coordinates. Check boundaries and minimize before equilibration. Use an engine that supports bonded images for an infinite sheet. |
| Direct docking | Run `snapshot` on a finite receptor with its initial or minimized coordinates. Inspect local strain and prepare engine-specific atom types and hydrogens. |
| Docking followed by MD | Use `complex` with that snapshot's Amber receptor, the independently parameterized ligand and its complete docked pose in the same coordinate system. Inspect contacts, set up solvent and ions as required, then minimize and equilibrate. |
| Docking on trajectory frames | Choose frames before scoring. Run `snapshot` and `dock` separately for each. Regenerate the search boxes for each conformation. |
| Frame docking followed by MD | Pair every pose with the exact receptor that supplied its boxes. Retain the frame and pose identifiers through complex assembly and simulation. |
| QM | For finite systems, check caps, formal charge and spin before using `qm`. For periodic systems, retain the lattice and check the boundary conditions, vacuum, spin and convergence in a periodic electronic-structure code. |

### Recover a finite receptor

Use the original Amber topology with an ordered restart, Amber NetCDF
trajectory, single-model PDB or single-frame GRO. For GROMACS and OpenMM,
use the matching Amber parent of the exported system. Extract a complete
ordered frame first for other trajectory formats. If solvent has already
been removed, supply the matching dry topology. Otherwise select the whole
solute by an Amber mask. A mask cannot cut a covalent graft.

```bash
python -m go_builder snapshot --topology "$TOPOLOGY" --coordinates "$FRAME" \
  --receptor-mask "$MASK" --assigned-model "$ASSIGNED" --output-dir "$OUTPUT"
```

For several frames of an Amber NetCDF trajectory, use one-based indices
and a fresh output directory per frame.

```bash
for i in 1 101 201; do
  python -m go_builder snapshot --topology "$TOPOLOGY" --coordinates "$TRAJECTORY" \
    --frame "$i" --receptor-mask "$MASK" --assigned-model "$ASSIGNED" \
    --output-dir "${OUTPUT}_${i}" || exit 1
done
```

The receptor is made whole along explicit bonds. The exported PDB includes
CONECT records even when the input from `ambpdb` lacks them. The reader
accepts missing element fields from `trjconv` only with matching atom names,
residue names and residue numbering on the retained atoms. A static mask
allows renamed atoms in discarded components. Keep the original order even
where names repeat. Coordinate-only trajectories cannot reveal arbitrary
permutations. GRO coordinates are converted from nm to Å. Amber NetCDF
coordinates and cell lengths are expected in Å, angles in degrees and time
in ps. Missing unit attributes imply these conventions.

The optional `--assigned-model` must describe the entire dry selection in
topology order. The reader verifies atom identities, force-field types,
charges and the bond graph before transferring formal charges and bond orders
to the snapshot model for QM. The supplied chemistry must refer to the same
protonation and oxidation state. Without this input those quantities remain
unknown. Check the electronic state independently even when the electron
count and multiplicity agree.

A periodic sheet or ribbon is written with its copies around the search boxes;
see [Periodic sheets](DOCKING.md#periodic-sheets). For periodic QM, Extended XYZ retains the original cell and periodic axes.
P1 CIF regenerates the nonperiodic clearance and readers may apply full
three-dimensional periodicity. Check the actual cell after import.

For complex assembly, retain every ligand atom, including hydrogens.
A heavy-atom match for docking does not suffice for MD. A pose with missing
atoms needs separate validated reconstruction before assembly. Check the
ligand stereochemistry against its ordered reference and use compatible
Amber radii and 1–4 conventions.

## Select the docking engine

The default remains Vina:

```python
manifest = dock_boxes(boxes, receptor_pdbqt, ligand_pdbqt, output_dir)
```

GNINA and smina take an SDF ligand. Prefer the PDBQT receptor: with a large PDB they are
[slow to start](DOCKING_ENGINES.md):

```python
manifest = dock_boxes(
    boxes,
    "snapshot/receptor.pdbqt",
    "ligand.sdf",
    "gnina_run",
    engine="gnina",
    gnina="gnina",
    cpus=8,
    seed=1001,
)
```

GNINA is invoked with Vina scoring, CNN scoring disabled, GPU disabled, and
energy pose sorting. It writes SDF poses, and the summary score is parsed from
the first output molecule's `minimizedAffinity` property. Vina writes PDBQT
poses and its `REMARK VINA RESULT` score. The manifest records which score
field was used. Both engines receive the requested CPU count and distinct
incrementing seeds, and runs execute sequentially. These options follow the
[GNINA command-line definitions](https://github.com/gnina/gnina/blob/master/gninasrc/main/main.cpp).

The supplied ligand must already have usable atom typing and hydrogens for the
selected engine. This function does not convert GAFF atom types to AutoDock
types, alter PDBQT charges, prepare a ligand, or replace an Amber topology or
its charges. Vina's standard scoring ignores user-supplied partial charges, so
a charge edit from one preparation workflow is not a general-purpose docking
correction. The engine's receptor graph is not asserted to match an Amber
topology; preserve the snapshot's Amber topology and coordinates for later MD
and analysis. See the [Vina FAQ on partial charges](https://autodock-vina.readthedocs.io/en/latest/faq.html).

## Prepare for review

```python
from go_builder.docking import dock_boxes

manifest = dock_boxes(
    "snapshot/boxes.json",
    "snapshot/receptor.pdbqt",
    "ligand.pdbqt",
    "docking_run",
    cpus=8,
    runs=3,
    seed=1001,
)
```

With `run=False` (the default), this writes `manifest.json`, `commands.json`,
`dock_boxes.sh`, and fresh configs under `boxes/`. The manifest says
`inputs_prepared` and `docking_completed: false`. Neither Vina nor GNINA needs
to be installed for this review step. The output directory must be new or
empty.

## Run docking

Pass `run=True` to execute. For each box, the function runs the requested
number of engine invocations sequentially. Every invocation receives the same
explicit CPU allocation and a distinct incrementing seed; boxes and runs do
not execute concurrently. It captures stdout and stderr for each run, checks
that a nonempty pose has the same heavy-atom count as the ligand input, parses
the engine-specific score, and writes `summary.csv` with the best-scoring pose
for each box plus a global best row. The manifest changes to
`docking_completed` only after all runs and summary generation succeed. An
execution or output error records `failed` and `docking_completed: false` in
the manifest.

Docking scores rank poses from the selected setup; they are not binding free
energies. The receptor and ligand inputs do not validate parameterization or
replace later coordinate reconstruction, Amber assembly, equilibration, or
free-energy analysis. This worker performs no MD, QM, GBSA, or implicit ligand
preparation.
