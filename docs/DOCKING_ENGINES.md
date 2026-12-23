# Docking programs for a graphene oxide receptor

Most docking programs were written for proteins. Many recognize atoms by residue name, and a GO sheet has no
residue they know. Each program below was therefore run on a sheet from this builder (394 atoms) with bisphenol A,
in December 2026. Those marked "periodic" also ran on a periodic 3.4 nm sheet with its copies (2679 atoms). The
tests cover the mechanics: atoms read, poses written, return to Amber. They do not show that a score is right for GO.

`04_prepare_docking_receptor.py` writes the receptor in three formats, all from the Amber topology:

| File | For | Contents |
|---|---|---|
| `receptor.pdbqt` | Vina, QuickVina, smina, GNINA, AutoDock 4, AutoDock-GPU | AutoDock types; Amber charges, with those of nonpolar hydrogens added to their carbon |
| `receptor.mol2` | rDock, DOCK 6 | all atoms, Tripos types, Amber charges |
| `receptor.pdb` | WATVina, MEGADOCK, viewers | all atoms, no charges |

## Programs that work

All are free and need no registration.

| Program | Run by `dock` | Receptor | Tested | Remarks |
|---|---|---|---|---|
| [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina) 1.2.7 | `--engine vina` | PDBQT | periodic, macOS | first choice |
| [QuickVina 2 / QVina-W](https://github.com/QVina/qvina) | `--engine qvina`, `qvina-w` | PDBQT | periodic, macOS | same scores as Vina within 0.1 kcal/mol |
| [smina](https://github.com/mwojcikowski/smina) 2020.12 | `--engine smina` | PDBQT, PDB | periodic, macOS | |
| [GNINA](https://github.com/gnina/gnina) 1.3.3 | `--engine gnina` | PDBQT, PDB | periodic, Linux | needs CUDA 12 and cuDNN 9 libraries even with `--no_gpu` |
| [AutoDock 4](https://github.com/ccsb-scripps/autodock4) + AutoGrid | no | PDBQT | periodic, macOS | refuses a receptor without charges, such as one from Open Babel |
| [AutoDock-GPU](https://github.com/forlilab/AutoDock-GPU) | no | PDBQT | flake, macOS | same maps as AutoDock 4 |
| [rDock](https://github.com/CBDD/rDock) | no | MOL2 | periodic, macOS | the sphere mapper finds no cavity on a flat sheet: use `RbtLigandSiteMapper` |
| [DOCK 6](https://github.com/docking-org/dock6) 6.13 | no | MOL2 | periodic, macOS | continuous score only; `grid` stopped with an error. The ligand needs Sybyl types, not GAFF |
| [WATVina](https://github.com/biocheming/watvina) 2026.11 | no | PDB | periodic, Linux | keeps all hydrogens; reports that it recognizes only part of the atoms of the sheet |
| [MEGADOCK](https://github.com/akiyamalab/MEGADOCK) 4.1 | no | PDB | flake, macOS | rigid bodies, for peptides and proteins. Shape only: it gives the sheet zero charge and carbon radii without a warning. Non-commercial licence |

**GNINA and smina: use `receptor.pdbqt`.** From a PDB, Open Babel has to guess the bond orders. On the 2679-atom
receptor GNINA took 5 min 53 s with the PDB and 5 s with the PDBQT. The CNN scores were trained on proteins;
`dock` leaves them off.

## Programs that do not work on GO

| Program | What happens |
|---|---|
| LeDock | Reads no `HETATM`, reports 0.00 kcal/mol and puts the ligand inside the sheet, without a warning. LePro writes an empty receptor. With `ATOM` records, 321 of 394 atoms have no parameters. **Do not use it.** |
| ATTRACT | Its converter writes an empty receptor, without a warning |
| LightDock | None of the scoring functions accepts the residues |
| HADDOCK 3 | Stops and lists the unknown residues; each would need CNS topology and parameters |
| SEED | Stops: needs CGenFF atom types |
| Meeko `mk_prepare_receptor.py` | Looks the residues up in the PDB online and stops. Use `receptor.pdbqt`; Meeko is right for the ligand |

## Programs not tested

- **PatchDock** (the program), **HDOCKlite**, **ZDOCK**, **pyDock**: the download asks for personal data or an
  academic address.
- **FireDock**, **ClusPro** and the servers of the programs above: web only.
- **Uni-Dock**: needs an NVIDIA GPU. **FRODOCK**: did not run on macOS. **PLANTS**: the download page did not answer.

If you have run one of them, [`pose`](DOCKING.md#poses-from-any-program) reads its PDB complexes. PatchDock and
FireDock were used for proteins on carbon nanotubes by Di Giosia et al.
([10.1016/j.carbon.2019.02.043](https://doi.org/10.1016/j.carbon.2019.02.043)), who ranked the poses with MM/GBSA
rather than with the docking score. [Bologna](https://amsdottorato.unibo.it/id/eprint/9932/) (PhD thesis, 2021)
describes what goes wrong when the model of the surface is smaller than the biomolecule: poses that cross the missing part
of the surface, and desolvation that is too small.

## rDock on one search box

`rbdock` needs a reference molecule that marks the site. Any molecule moved to the centre of a box will do:

```text
RBT_PARAMETER_FILE_V1.00
TITLE GO
RECEPTOR_FILE receptor.mol2
RECEPTOR_FLEX 3.0
SECTION MAPPER
    SITE_MAPPER RbtLigandSiteMapper
    REF_MOL ref.sd
    RADIUS 8.0
    SMALL_SPHERE 1.0
    MIN_VOLUME 100
    MAX_CAVITIES 1
    VOL_INCR 0.0
    GRIDSTEP 0.5
END_SECTION
SECTION CAVITY
    SCORING_FUNCTION RbtCavityGridSF
    WEIGHT 1.0
END_SECTION
```

```bash
rbcavity -was -d -r go.prm
rbdock -i ligand.sdf -o docked -r go.prm -p dock.prm -n 20 -s 42
```

The poses are in `docked.sd`, in the frame of the receptor.
