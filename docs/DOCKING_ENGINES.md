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
| `receptor.pdb` | PatchDock, FireDock, WATVina, MEGADOCK, viewers | all atoms, no charges |

The builder starts no docking program. It writes the receptor and the search boxes before docking, and turns the
pose into Amber coordinates [after it](DOCKING.md#poses-from-any-program). Any program can be used in between.

## Programs that work

| Program | Receptor | Tested | Remarks |
|---|---|---|---|
| [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina) 1.2.7 | PDBQT | periodic, macOS | first choice |
| [QuickVina 2 / QVina-W](https://github.com/QVina/qvina) | PDBQT | periodic, macOS | same scores as Vina within 0.1 kcal/mol |
| [smina](https://github.com/mwojcikowski/smina) 2020.12 | PDBQT, PDB | periodic, macOS | |
| [GNINA](https://github.com/gnina/gnina) 1.3.3 | PDBQT, PDB | periodic, Linux | needs CUDA 12 and cuDNN 9 libraries even with `--no_gpu` |
| [AutoDock 4](https://github.com/ccsb-scripps/autodock4) + AutoGrid | PDBQT | periodic, macOS | refuses a receptor without charges, such as one from Open Babel |
| [AutoDock-GPU](https://github.com/forlilab/AutoDock-GPU) | PDBQT | flake, macOS | same maps as AutoDock 4 |
| [rDock](https://github.com/CBDD/rDock) | MOL2 | periodic, macOS | the sphere mapper finds no cavity on a flat sheet: use `RbtLigandSiteMapper` |
| [DOCK 6](https://github.com/docking-org/dock6) 6.13 | MOL2 | periodic, macOS | continuous score only; `grid` stopped with an error. The ligand needs Sybyl types, not GAFF |
| [WATVina](https://github.com/biocheming/watvina) 2026.11 | PDB | periodic, Linux | keeps all hydrogens |
| [PatchDock](http://bioinfo3d.cs.tau.ac.il/PatchDock/) | PDB | periodic, Linux | rigid bodies: small molecules, peptides, proteins. Download on request, non-commercial. See [below](#patchdock-and-firedock) |
| [FireDock](http://bioinfo3d.cs.tau.ac.il/FireDock/) | PDB | flake, Linux | refines PatchDock poses of peptides and proteins only. Download on request, non-commercial |
| [MEGADOCK](https://github.com/akiyamalab/MEGADOCK) 4.1 | PDB | flake, macOS | rigid bodies, for peptides and proteins. Non-commercial licence |

The others are free and need no registration.

**GNINA and smina: use `receptor.pdbqt`.** From a PDB, Open Babel has to guess the bond orders. On the 2679-atom
receptor GNINA took 5 min 53 s with the PDB and 5 s with the PDBQT. smina gave the same score with both files on a
flake, after 3 min and in less than 1 s. The CNN scores of GNINA were trained on proteins; `dock` leaves them off.

## Parameters and charges that each program gives to GO

Checked on a flake with hydroxyl, epoxide, COOH, COO⁻, phenol, ether and lactone groups. "Ours" are the Amber
charges of the topology.

| Program | Atom parameters on GO | Charges on GO |
|---|---|---|
| Vina, QuickVina | right for every group: the score computed independently from the Amber topology is the same within 0.005 kcal/mol (9 poses) | not used, by design |
| smina | the same types; the affinity is Vina's times a constant, because the torsions of the ligand are counted differently | not used, by design |
| GNINA | built on smina and reads the same file; not checked separately | not used by the `vina` scoring |
| AutoDock 4, AutoDock-GPU | types A, C, OA, HD, right for every group | **ours**; nonpolar H merged into its carbon |
| DOCK 6 | its own Lennard-Jones values, by Sybyl type | **ours**: electrostatic energy recomputed to 0.0001 kcal/mol |
| rDock | by Sybyl type | partial charges not used: the score is the same with all charges zero. It treats as ionic only groups in residues it knows, so probably not the COO⁻ of GO (read in its source, not tested) |
| WATVina | recognizes only part of the atoms, and says so | not checked |
| PatchDock, FireDock | generic values unless the GO entries below are added: wrong radii, one type for all carbons | not used. The electrostatic and hydrogen-bond terms of FireDock are zero for GO even at +2 e |
| MEGADOCK | carbon radius for every atom, without a warning | set to zero, without a warning |

So the charges of the force field reach the score only in AutoDock 4, AutoDock-GPU and DOCK 6. With the other
programs they act after docking, in MD and MM/GBSA.

## PatchDock and FireDock

Both read radii and types from the file `chem.lib`, by residue and atom name. Append the entries for GO:

```bash
cat chem.lib patchdock_go.lib > chem_go.lib        # then: protLib chem_go.lib   in params.txt
```

[`patchdock_go.lib`](patchdock_go.lib) covers all groups of the builder; grafted residues are not in it. No GO
values were ever fitted for these programs. Each atom takes the values that the library gives to the same chemistry:
Phe for the sheet, Tyr for phenols, Ser for hydroxyls, Asn for carbonyls, neutral and charged Asp for COOH and COO⁻,
the ribose ring for ethers and epoxides. The radii change the ranking of the poses; the charges do not.

- **PatchDock** took 4 s on a flake and 16 s on a periodic sheet with its copies. It ignores the hydrogens of the
  receptor and allows some overlap: minimize the complex before MD.
- **FireDock**: mark the sheet as bound (`B`) and the peptide or protein as unbound (`U`). Do not run
  `preparePDBs.pl` on GO. With a rigid small molecule the refinement stops with "invalid number of rows".
- `pose` reads the complexes of both, with or without `chem.lib` entries. FireDock drops hydrogens: they are placed again.

They were used for proteins on carbon nanotubes by Di Giosia et al.
([10.1016/j.carbon.2019.02.043](https://doi.org/10.1016/j.carbon.2019.02.043)), who ranked the poses with MM/GBSA
rather than with the docking score. [Bologna](https://amsdottorato.unibo.it/id/eprint/9932/) (PhD thesis, 2021)
describes what goes wrong when the model of the surface is smaller than the biomolecule: poses that cross the missing part
of the surface, and desolvation that is too small.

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

- **pyDock**: its [GitHub page](https://github.com/pyDock/pyDock) holds only a description. The program is given
  on request by its authors.
- **HDOCKlite**, **ZDOCK**: the download asks for personal data or an academic address.
- **ClusPro** and the servers of the programs above: web only.
- **Uni-Dock**: needs an NVIDIA GPU. **FRODOCK**: did not run on macOS. **PLANTS**: the download page did not answer.

If you have run one of them, [`pose`](DOCKING.md#poses-from-any-program) reads its PDB complexes.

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
