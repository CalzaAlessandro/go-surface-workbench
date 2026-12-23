# External engine setup

This source snapshot does not bundle molecular engine executables or software
archives. Install each engine separately under its own license and use a
version supported by your environment. The Python package dependencies do not
install these programs.

- **Docking:** the builder starts none. `05_dock_boxes.py` writes the commands for Vina, QuickVina, smina or
  GNINA (`--executable /path/to/program` if it is not in `PATH`). [DOCKING_ENGINES.md](DOCKING_ENGINES.md) lists these and other programs
  with the result of a test on GO. The receptor files are written by the builder. For Vina and QuickVina the
  ligand must be a PDBQT, for example from Meeko.
- **Amber/AmberTools:** `tleap` is needed for topology preparation; Sander and
  `MMPBSA.py` are needed for the corresponding simulation/analysis actions.
  Gaussian (`g16`) plus AmberTools RESP utilities are needed only for the
  optional external QM/RESP workflow. These programs are not installed by
  `uv sync`.
- **HPC use:** Slurm, MPI, GPU drivers/runtime, and compatible compute-node
  installations are site-managed dependencies when those execution paths are
  used.

Confirm executable versions and local license/redistribution terms with their
respective projects or administrators before use. The snapshot records no tested
installation recipe for these external engines.
