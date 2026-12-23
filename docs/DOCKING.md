<a id="complessi-dopo-docking-amber-e-mmgbsa"></a>
# Post-docking complexes: Amber and MM/GBSA

The receptor is the entire parameterized surface: GO, oxygen-containing groups,
and any linker or covalent functionalization. The adsorbed pollutant is a
separate component. This separation does not depend on names such as GOX or
on predefined masks.

<a id="input-e-comando"></a>
## Inputs and command

Complete Amber topologies for the receptor and ligand are required, together
with pose coordinates in the same Cartesian reference frame. All formats require every atom in the topology, including H atoms.
The command preserves Amber charges, types, masses, and parameters; any
charges in the docking file are not used.

| Coordinates | Matching to the Amber template |
|---|---|
| Amber restart (`.rst7`, `.inpcrd`, `.ncrst`, `.rst`, `.restrt`, `.crd`) | Complete topology order, explicitly provided by the user |
| PDB/ENT | Complete order; names, explicit elements, and residue boundaries checked |
| PDBQT | First MODEL; unique atom names, a single residue; Vina tree order may differ |
| SDF/MOL | First pose; explicit graph and elements matching the template, with all H atoms present |

```bash
uv run python 06_assemble_docked_complex.py \
  --receptor-topology GO/go.prmtop --receptor-coordinates GO/go.inpcrd \
  --ligand-topology contaminante.parm7 --ligand-coordinates posa.rst7 \
  --output-dir complesso_posa1
```

Alternatively, add `--slurm` and the partition/resource options: the scientific
logic is identical to local execution.

A PDBQT is accepted only if it contains **all** atoms in the template.
Names must be unique within a single molecule/residue; AutoDock types
are used to check the element. ROOT/BRANCH order does not determine Amber order.
Ring-closure pseudoatoms and hydration dummy atoms are not supported.
[Official Vina type definitions](https://github.com/ccsb-scripps/AutoDock-Vina/blob/develop/src/lib/atom_constants.h).

SDF/MOL files are read with RDKit without adding H atoms. The complete
connectivity, including the H atoms bonded to each atom, must match. Bond orders
are not inferred from Amber: the comparison uses adjacency and elements,
while the electronic/force-field model remains that of the Amber template.
This is not an independent check of aromaticity, electronic states, or E/Z stereochemistry.

Automatic mapping enumerates only heavy-atom matches
(max 4096); H atoms are assigned by parent atom. A symmetry that
exchanges atoms with different RESP charges, types, or masses is rejected. H atoms
with the same parent must have equivalent atomic parameters. To
resolve a known correspondence, add the property
`GO_BUILDER_ATOM_NAMES` to the **SDF**: a JSON array of all Amber names, in SDF
atom order. All template names must be unique. Example:

```text
> <GO_BUILDER_ATOM_NAMES>
["H2", "C1", "H1", "H3", "H4"]

```

Elements and the complete graph are checked even with an explicit map.
No SDF index is automatically assumed to be an Amber index.

For SDF files with potentially stereogenic tetrahedral C/Si centers, complete
reference coordinates from the template, obtained before docking, are required.
The pose geometry is compared with the reference geometry without
alignment: inversions and nearly planar centers are rejected. Provide
`--ligand-reference-coordinates contaminante.rst7` for each ligand.
In the Python API, the option is `ligand_reference_coordinates=[...]`, with one
file or `None` per ligand. The reference must be an Amber restart
or a PDB in the complete template order.

### Poses from any program

Docking programs drop nonpolar hydrogens, reorder atoms, and some write the receptor with the ligand or move it.
`pose` turns their output into the complete ligand in Amber order:

```bash
uv run python 14_import_pose.py --pose docked.sdf --model 1 \
  --ligand-topology ligand.parm7 --ligand-reference-coordinates ligand.rst7 \
  --boxes snapshot/boxes.json --output pose_1.rst7
```

`pose_1.rst7` is the `--ligand-coordinates` of `complex`.

- **Formats:** PDBQT (Vina, QuickVina), `.dlg` (AutoDock 4, AutoDock-GPU), SDF and `.sd` (smina, GNINA, rDock,
  WATVina), MOL2 (DOCK 6), PDB (PatchDock, FireDock and others). `--model` is the position in the file; AutoDock 4 does not sort its runs by energy.
- **Matching:** by atom names (and residue, for peptides and proteins) if the bonds drawn in the file agree with them, otherwise by the molecular graph. An equivalence that
  would exchange atoms with different charges or types is refused.
- **Hydrogens** of the pose are kept. Missing ones are placed from the reference geometry around each atom and
  around the hydrogens the pose has. Methyl and hydroxyl groups with none in the pose have the torsion of the reference (`hydrogens_placed_with_free_torsion`):
  minimize before MD.
- **Receptor in the pose file:** give `--boxes`. The receptor is recognized, and if the program moved it, the whole
  pose is brought back by superposition. A different receptor is refused.
- **Periodic sheets:** with `--boxes`, a pose at the outer edge of the copies is refused, because that edge does not exist.
- An inverted stereocentre is refused. Cis and trans double bonds are not compared: check them if the ligand has one.

Which programs work on GO, and which do not: [DOCKING_ENGINES.md](DOCKING_ENGINES.md).

With Vina the whole path is:

```bash
mk_prepare_ligand.py -i ligand.sdf -o ligand.pdbqt         # Meeko; same molecule as the Amber ligand
uv run python go.py dock --engine vina --boxes snapshot/boxes.json --receptor snapshot/receptor.pdbqt \
  --ligand ligand.pdbqt --output-dir dock                  # writes the commands
bash dock/dock_boxes.sh                                    # you run them
uv run python 14_import_pose.py --pose dock/box_001_run_001.pdbqt --ligand-topology ligand.parm7 \
  --ligand-reference-coordinates ligand.rst7 --boxes snapshot/boxes.json --output pose_1.rst7
```

`complex` itself reads only complete poses:

it does not align, assign charges, reconstruct the ligand from distances, or generate H atoms.

## Output

| File | Contents |
|---|---|
| `compl.parm7`, `compl.rst7`, `compl.pdb` | Complete dry complex |
| `rec.parm7`, `rec.rst7`, `rec.pdb` | Receptor, including covalent modifications |
| `lig.parm7`, `lig.rst7`, `lig.pdb` | Ligand, or the set of simultaneous ligands |
| `lig_001.*`, etc. | Individual ligand components |
| `masks.json` | Masks for the receptor, ligand(s), and complex |
| `manifest.json` | Sources and hashes, charge, parameter-conservation checks |

The extensions `.parm7` and `.prmtop` denote the same Amber format. PDB files
include CONECT; the topology remains the reference for all parameters.

Assembly preserves bonds, angles, torsions, exclusions, 1–4 interactions,
LJ parameters, charges, and GB radii/screening factors; it does not add receptor–ligand bonds.
Atom names and geometric proximity do not determine connectivity.

<a id="pose-alternative-o-caricamento-simultaneo"></a>
## Alternative poses or simultaneous loading

Each alternative pose belongs in a separate complex. Repeating the ligand
options instead inserts several molecules **simultaneously** into the same
system. Coordinates must be compatible; severe overlaps
are rejected.

A `lig.parm7` containing multiple molecules describes a combined ligand group. A
single binding energy for that group is not the individual affinity of
each copy. Those analyses require consistent partitions and trajectories.

<a id="compatibilità-con-la-dinamica-e-il-gbsa"></a>
## Compatibility with dynamics and GBSA

The output files are dry. Solvation, counterions, and any relaxation
are subsequent steps in the MD workflow; this command does not
start them. Add water and ions with [`solvate`](REFERENCE.md#water-after-the-fact-solvate). The coordinates must
contain whole molecules. The receptor may be a finite flake or a [periodic sheet](#periodic-sheets).

The components must use a consistent protocol for GB radii, 1–4 factors, and
LJ types with the same names. Incompatible data are rejected: a
force field is not adapted on the fly. The numerical compatibility check does not validate
surface charges, pose correctness, or the thermodynamic
interpretation of GBSA.

### Periodic sheets

A sheet or ribbon that repeats through the cell can be docked on directly. No second, finite model is needed.

1. `04_prepare_docking_receptor.py` recognizes it. `receptor.pdb` is one cell surrounded by copies of itself, at
   least 12 Å beyond the search boxes, so no box contains an edge. `receptor.parm7` and `receptor.rst7` stay the
   periodic sheet with its cell.
2. Dock on `receptor.pdbqt`, `receptor.mol2` or `receptor.pdb`. All three hold the copies.
3. Give `receptor.parm7`, `receptor.rst7` and the pose to `06_assemble_docked_complex.py`. The pose fits as it is,
   because each copy is a lattice translation. A molecule docked beside another cell is moved by whole cells
   (`periodic` in `manifest.json`). A warning appears if a molecule is less than 10 Å from its own copy.
4. Continue with [`solvate`](REFERENCE.md#water-after-the-fact-solvate), then
   [MD](REFERENCE.md#periodic-sheets-in-pmemdcuda---pmemd-periodic).

GB has no periodic form. For MM/GBSA, turn the frames into finite systems:

```bash
uv run python 13_periodic_gbsa.py --topology solvated/go_solv.prmtop --trajectory md.nc \
  --ligand-mask ':370' --stride 10 --salt-molar 0.15 --output-dir gbsa
cd gbsa && MMPBSA.py -O -i solvent_templates/mmpbsa_gb2.in -o gb.dat \
  -cp compl.parm7 -rp rec.parm7 -lp lig.parm7 -y dry.nc
```

Each frame has the molecule at the centre and at least 40 Å of sheet beyond the edge of the molecule on every
side (`--reach`), in every frame. The times of the trajectory are kept. Every frame needs an orthogonal cell, and
the GB radii must be those named in the topology. Water, ions and other molecules are removed, whatever their names. A warning
counts the frames in which the molecule has left the sheet. Only differences have meaning: the bonded terms of the sheet are zero in these
files. MM/GBSA of ribbons is not supported.

### The sheet must be large for GB

The GB desolvation of an adsorbed molecule converges slowly with the size of the sheet, and a small sheet makes
binding look too strong. Bisphenol A on a neutral 3.4 × 3.4 nm GO cell, one geometry, GB part of ΔG in kcal/mol:

| Sheet | `igb=2` | `igb=5` |
|---|---:|---:|
| 1 × 1 cell (3.4 nm) | 4.08 | −0.66 |
| 3 × 3 cells (10 nm) | 6.27 | 6.74 |

With 5 × 5 cells the values changed by at most 0.24. A finite flake of a few nanometres has the same error.
Compare flakes of different size only at the same distance from the molecule to the edge, and test two values of
`--reach` when the sheet or the molecule is charged.

`MMPBSA.py` computes Born radii with a 25 Å limit (`rgbmax`). In the same test this lowers the GB part by 0.1 to
0.3 kcal/mol; the table was computed without that limit.

The GO–PEG/amino-acid/peptide/cyclodextrin bond remains internal to the receptor.
Cutting it to treat the modification as a noncovalent ligand would change
the physical problem and is not the standard analysis of an adsorbed pollutant.
