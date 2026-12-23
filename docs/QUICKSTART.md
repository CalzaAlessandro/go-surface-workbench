# Quickstart

Build a small GO sheet, check its connectivity and prepare Amber inputs.
Run these commands from the repository root with Python 3.11 or later and [uv](https://docs.astral.sh/uv/):

```bash
uv sync --frozen
uv run python examples/quickstart/run_quickstart.py --output-dir work/quickstart
```

The example uses [`examples/finite_GO.json`](../examples/finite_GO.json).
It produces an unrelaxed sheet with 179 atoms (132 C, 33 H and 14 O),
232 bonds and formal charge −1 e. The graph has one connected component
and no undercoordinated atoms.

| Output under `work/quickstart/` | Contents |
|---|---|
| `finite_GO.json`, `finite_GO.pdb` | Sheet connectivity and coordinates |
| `amber/go.prmtop`, `amber/go.inpcrd` | Dry finite topology and coordinates with averaged impropers |
| `amber/assigned_model.json` | Dedicated GO types and `L0_v2` charges |
| `amber/PROVENANCE.json`, `amber/manifest.json` | Source hashes, parameter version, atom mapping and topology counts |

To run the same steps individually, use the commands below.

```bash
uv run python 01_build_GO.py --recipe examples/finite_GO.json --output work/finite_GO.json --pdb work/finite_GO.pdb --json
uv run python check_model.py --model work/finite_GO.json --json
uv run python 03_prepare_amber.py --model work/finite_GO.json --output-dir work/amber --radii mbondi2 --run
```

The default preset `gaff2_v3.0.1` uses ParmEd directly and needs no AmberTools. Add `--solvate`
to the preparation command for an explicit periodic solvent box. Solvation
requires AmberTools. See [engine setup](ENGINE_SETUP.md) for subsequent steps.

Graph checks establish connectivity and coordination. Electronic structure,
physical accuracy and equilibration require separate [validation](../VALIDATION.md).
