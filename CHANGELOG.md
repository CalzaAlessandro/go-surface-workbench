# Changelog

Changes that matter to users, newest first. Every release has an entry here; the full notes, with the checks made, are on its [release page](https://github.com/CalzaAlessandro/go-surface-workbench/releases). Presets and charges are preliminary in all versions: see [VALIDATION.md](VALIDATION.md).

## Unreleased

Development branch `rebuild/go-core`.

### Added
- `solvate`: explicit water around a parameterized sheet or a docked complex, for flakes, ribbons and periodic sheets. TIP4P-Ew with its ions joins the water models.
- Periodic sheets and ribbons run in Amber `pmemd`, on CPU and on GPU.
- Docking on periodic sheets and ribbons, with the receptor also as PDBQT and MOL2 with the charges of the sheet. `pose` reads the poses of other docking programs and puts them back on the sheet. [Docking programs](docs/DOCKING_ENGINES.md) lists those tested.
- `periodic-gbsa`: MM/GBSA of a molecule on a periodic sheet.
- `gaff2_v4-candidate`: C–C and C–O bond terms from the bond graph. Under test, never the default.
- Each build reports its warnings, the groups requested and obtained, isolated hydroxyls and clean area.

### Changed
- `dock` writes the commands and no longer starts the docking program.
- pH sets only the protonation. A requested group that cannot be placed is an error.
- Irregular islands are the default placement on the command line and in the templates.
- The charge model is called RBI in every text and command. The old name `L0_v2` is still accepted.
- Large sheets are built and checked faster.
- The advice printed after a build lists the three water models with their ions as equals.

### Removed
- The first fragment libraries (`resources/reference/current`). The deprecated preset `gaff2_current` and the charge model `current_lib` still work with a library folder given by `--reference-dir`.
- The early example topologies (`resources/reference/old`). The charge audit reads compiled topologies from `--old-dir`.

### Fixed
- Charges around a carboxylate, in the two cases listed under the known limitations of 0.3.2: small periodic cells and ribbons, and sheets that also carry a phenol, ether, lactone or lactol.
- MM/GBSA frames in which a tall graft lay across the cell from its molecule.
- Poses of peptides are matched by residue, and prochiral groups are no longer exchanged.
- Version numbers, `docs/COMPARISON.md` and the README agree with what the program does. The LAMMPS files were checked in LAMMPS itself.

## 0.3.2 (2026-12-24)

### Changed
- New default preset `gaff2_v3.0.1`, with `gaff2_v3.1.1` and `gaff2_v3.2.1` for edge groups. The energy of a sheet no longer depends on the order of its atoms. **Energies differ from 0.3.1: do not mix files of the two versions.** The old presets remain, with a warning, to reproduce earlier work.
- `03_prepare_amber.py --run` writes a sheet without grafts through ParmEd and does not need AmberTools.
- The new presets work on grafted sheets with `--parameter-templates`.

### Fixed
- Ribbons had no vacuum on their free side in 0.2.0 to 0.3.1: in GROMACS, OpenMM and LAMMPS files the two edges overlapped. Build old ribbon models again.
- `dock --run` failed when Vina returned more than one pose.
- A docking receptor can be cut from a system solvated in OPC.
- Fully epoxidized sheets no longer stop with "requires more than 4 colors" when a solution exists.
- Pipelines run from an installed wheel.

### Known limitations
- CPU `pmemd` gives NaN energies on periodic sheets.
- Charges around a carboxylate are under revision for small periodic cells and ribbons, and for sheets with other edge groups.

## 0.3.1 (2026-12-23)

Corrections. Parameters and charges do not change.

### Fixed
- OpenMM and LAMMPS files made from Amber files of a periodic sheet stretched the bonds that cross the cell (0.2.0, 0.3.0). The export now refuses such files: use `--model`.
- LAMMPS files of a system in water had open boundaries and flexible water (0.2.0, 0.3.0). Now refused.
- Solvated GROMACS files of several molecules, written with the Python function `solvate_amber`, could give one molecule the parameters of another (0.2.0, 0.3.0). Prepare them again.
- GROMACS files of a periodic sheet made from Amber files now ask for `periodic-molecules = yes`.
- Amber files with excluded pairs that do not follow from the bonds, and distance masks in a periodic cell, are refused.
- Pristine graphene gets a LAMMPS input that runs, and a dot in an output name is kept.

## 0.3.0 (2026-12-04)

### Added
- Preset `gaff2_v3.2` with a provisional edge lactol.
- Residue and atom names for grafted molecules.
- `decompose`: Amber topologies with finer residues, for analysis only.
- `graft-template`: a parameter template to fill in for a grafted finite sheet.

### Changed
- PDB files of grafted models list the atoms by residue: serial numbers differ from the JSON atom ids.

## 0.2.0 (2026-12-03)

### Added
- Rectangular, hexagonal and circular sheets, finite or periodic, with vacancies and pores.
- `dispersed`, `random`, `island` and `irregular_island` placement with a Clar/Kekulé filter.
- Edge phenol, ether, lactone and lactol; preset `gaff2_v3.1` for the first three.
- Amber, OpenMM, GROMACS and LAMMPS export, explicit solvent, and the periodic graphene lattice correction.
- Epoxide opening and grafting of amino acids, PEG, PEI, cyclodextrins and user structures, as geometry.

### Changed
- Default preset `gaff2_v3` with `L0_v2` charges.

## 0.1.0 (2026-11-10)

First preliminary release: sheets with explicit connectivity, epoxide opening, export helpers, tests and a minimal example.
