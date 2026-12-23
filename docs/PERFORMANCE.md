# Performance

## Topology of large sheets

Measured in December 2026 on a laptop with a 12-core Arm processor and 18 GB of memory, CPython 3.13,
numpy with its default threads. `scripts/benchmark_topology.py` runs each stage in its own process;
"peak" is the largest resident memory of that process. One run per row, and the
runs scatter: the topology of the 15,824-atom sheet took 11 s in one run and 19 s in another. The stage reads the model, assigns `gaff2_v4-candidate`, and writes and
checks the Amber files.

| Sheet | Atoms | Pi carbons | Build (s) | Peak (GB) | Topology, before (s) | of which bond orders | Peak (GB) | Topology, now (s) | of which bond orders | Peak (GB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| finite, O/C 0.35 | 2,050 | 826 | 0.5 | 0.09 | 1.5 | 0.0 | 0.23 | 1.5 | 0.0 | 0.22 |
| finite, O/C 0.35 | 5,002 | 1,925 | 1.1 | 0.11 | 4.4 | 0.0 | 0.33 | 3.3 | 0.0 | 0.33 |
| finite, O/C 0.35 | 15,411 | 5,710 | 3.6 | 0.16 | 18.6 | 0.1 | 0.73 | 12.5 | 0.1 | 0.75 |
| finite, O/C 0.05 | 1,985 | 1,605 | 0.3 | 0.09 | 1.8 | 0.3 | 0.39 | 1.4 | 0.1 | 0.23 |
| finite, O/C 0.05 | 5,134 | 4,250 | 0.6 | 0.11 | 10.2 | 5.9 | 1.49 | 3.5 | 0.1 | 0.38 |
| finite, O/C 0.05 | 15,824 | 13,326 | 2.3 (before: see below) | 0.18 | 220.1 | 200.5 | 7.01 | 11.2 | 0.4 | 0.91 |
| periodic, O/C 0.30 | 1,944 | 777 | 0.5 | 0.09 | 1.7 | 0.0 | 0.21 | 1.4 | 0.0 | 0.20 |
| periodic, O/C 0.30 | 5,046 | 2,019 | 1.1 | 0.11 | 3.9 | 0.0 | 0.30 | 3.7 | 0.0 | 0.30 |
| periodic, O/C 0.30 | 15,000 | 6,000 | 3.3 | 0.16 | 12.6 | 0.1 | 0.58 | 12.5 | 0.1 | 0.58 |
| periodic graphene | 1,936 | 1,936 | 0.1 | 0.07 | 2.2 | 0.8 | 0.47 | 1.5 | 0.1 | 0.23 |
| periodic graphene | 4,900 | 4,900 | 0.3 | 0.09 | 11.8 | 8.4 | 1.57 | 3.3 | 0.2 | 0.37 |
| periodic graphene | 14,884 | 14,884 | 0.8 | 0.14 | 260.9 | 250.7 | 6.13 | 10.2 | 0.8 | 0.72 |

The old cost was the diagonalization of each connected pi network. Heavily oxidised sheets never paid it,
because their pi network is broken into small pieces.

**Bond orders.** Above `DENSE_LIMIT` = 1,000 connected carbons, `bond_rules._LayeredBlock` replaces the
eigenvectors. The Fermi function becomes a sum over 15 poles (Ozaki, Phys. Rev. B 75, 035123, 2007;
error below 10⁻¹⁰), and each pole needs the resolvent only on atoms and bonds. Sorted by graph
distance from one end, the network is block tridiagonal, so the blocks are eliminated shell by shell.
Nothing is cut off with distance, so the result does not rely on a gap: graphene and zigzag edges are not
special cases. Local methods suit this problem less: at kT = 0.05 |β| the density matrix of graphene
decays by a factor e only every 14 Å or so (ħv/πkT).

- An alternant network (no odd ring) has its chemical potential at zero by symmetry, and the matrices
  can be made real. This covers every sheet the builder makes, a honeycomb with atoms removed.
- With an odd ring the matrices are complex and the chemical potential is searched for the whole molecule:
  16 s and 0.14 GB for a periodic network of 14,884 carbons with one extra bond.
- Largest difference from the diagonalization in r0: 6 × 10⁻¹⁵ Å on eight sheets of 1,900 to 15,800 atoms
  (flakes, ribbons, holes, islands, narrow and wide periodic cells), and 8 × 10⁻¹³ Å on two networks of
  1,024 carbons with odd rings. `tests/test_bond_rules.py` repeats the
  comparison on smaller ones, with odd rings, odd numbers of carbons and tiny fragments.

Bond orders alone, fastest of three runs, dense against layered:

| Carbons | Open flake (s) | Periodic (s) |
|---:|---:|---:|
| 480 | 0.016 / 0.006 | 0.26 / 0.05 |
| 1,012 | 0.09 / 0.01 | 0.31 / 0.07 |
| 1,984 | 0.51 / 0.03 | 1.8 / 0.17 |
| 3,960 | 4.5 / 0.08 | 4.8 / 0.12 |
| 8,060 | 45 / 0.18 | 37 / 0.30 |

The layered solver is already faster at 480 carbons. The limit is higher so that the small sheets in use and
the pinned numbers keep the simpler path, whose cost there is a fraction of a second and 8 to 16 MB for each
point of the k mesh.

**Building.** A finite sheet of 15,824 atoms at O/C 0.05 did not finish: the count of Kekulé pairs, made
only for a warning, was still running in `scipy.sparse.csgraph.maximum_bipartite_matching` after eight
minutes. The package's own Hopcroft-Karp matching gives the same count in 0.1 s. In the table, the old
topology time of this sheet was measured with that one change.

**GBSA readiness check.** It read all atoms once per residue: 8.6 s of 31 s under the profiler for the same
sheet. It now reads them once. What remains at 15,000 atoms is mostly ParmEd: building the parameter
file, listing the excluded pairs and reading the files back.

**Other writers** at 15,000 atoms, one run each, whole process below 1.1 GB: GROMACS from Amber files
12.8 s, OpenMM 4.8 s, LAMMPS 2.1 s (finite, O/C 0.05); direct periodic GROMACS 21.5 s, OpenMM 14.6 s,
LAMMPS 11.8 s (periodic, O/C 0.30).

## Graph construction

`build_sheet` now vectorizes the per-atom collision screen and reuses adjacency,
coordinate, atom-ID, and cell views while capping finite-sheet edges. The
collision screen still checks each new atom against the current model in the
original order. Edge hydrogens are placed and tilted sequentially; their checks
are not batched.

### Measured local result (historical pre-Blocco-1 vectorization baseline)

The initial vectorization benchmark used Python 3.14.10 from the existing GO_BUILDER environment,
finite sheets, seed 17, both faces, and fixed group counts OH 4, epoxide 3,
carbonyl 2, COOH 2, and COO 2. It took five wall-time measurements per size
after warm-up, plus separate tracemalloc and cProfile runs. Each size had a
90-second timeout.

| Cells | Output atoms | Before median | After median | Speedup | Python-tracked peak before | After |
|---:|---:|---:|---:|---:|---:|---:|
| 8 × 8 | 303 | 0.0492 s | 0.0242 s | 2.04× | 1.02 MiB | 1.06 MiB |
| 12 × 12 | 639 | 0.1812 s | 0.0628 s | 2.88× | 2.84 MiB | 2.92 MiB |
| 16 × 16 | 1103 | 0.4667 s | 0.1352 s | 3.45× | 4.40 MiB | 4.56 MiB |

During that historical refactor, pre- and post-change timed, traced, and profiled
calls produced identical model SHA-256 values for each benchmark recipe. Dedicated
tests in `tests/test_build_performance_equivalence.py` pin regression hashes for
finite, holed, periodic, and mixed fixed/random-group recipes and compare the
vector collision outcomes with the scalar reference around both cutoffs. (Three of
the four pinned hashes were intentionally updated during Blocco 1 for improved
constructed edge-cap/functional-group geometry and orthonormal post-puckering
frames, as documented inline in `tests/test_build_performance_equivalence.py`;
`tests/test_passo1e_audit.py` separately checks that the dense `24×24` `O/C=0.35`,
`pH=7.4` build takes less than ten times the CPU time of the `12×12` one, which holds
for linear and fails for quadratic growth on any machine.)

The vectorized screen retains O(N) temporary arrays per new atom. The memory
increase above is about 3–4% in Python-tracked peak allocation for these sizes;
tracemalloc does not include every native NumPy allocation. This is a local
microbenchmark of unrelaxed finite-sheet construction, not a guarantee for all
recipes or larger workloads.

### Reproducing the benchmark

The original benchmark and raw before/after results are kept in the local
`Desktop/GO_PARAMETERIZATION/reports/` directory:

- `build_sheet_benchmark.py` — benchmark driver
- `build_sheet_benchmark_before_report.md` and
  `build_sheet_benchmark_before_results.json` — fresh pre-refactor baseline
- `build_sheet_benchmark_report.md` and
  `build_sheet_benchmark_results.json` — post-refactor report and raw results
- `build_sheet_benchmark_baseline_report.md` and
  `build_sheet_benchmark_baseline_results.json` — earlier baseline retained
  from the initial snapshot

Run the driver with the existing project Python environment. The script points
to the local `go-surface-workbench` checkout and writes its report/results next
to itself. The full project test suite passed before and after this refactor;
the new compatibility suite passed 14 tests.

### Blocco 1 $O(N)$ scalability (2026-11-20)

In Blocco 1, both `build_sheet` and `check_geometry_integrity` were upgraded with:
- an incremental **PBC-aware 3D spatial voxel grid** (`_SpatialGrid` in `build.py` and `_build_spatial_cells` in `model.py`) replacing $O(N^2)$ distance screening;
- **zero-recursion iterative bipartite matching** (`_iterative_kuhn_matching` for `<= 1000` left nodes preserving exact RNG equivalence, and `_hopcroft_karp_matching` above `1000` nodes);
- **fast structural cloning** (`_clone_model_fast`) inside the decoration loop and steric edge capacity estimation in `composition.py`.

- **translation-stable convex-hull scaffold-diameter calculation** (`_compute_scaffold_diameter_nm` in `model.py`): exact $O(N \log N)$ via 2D convex hull + rotating calipers for planar sheets, and 3D convex-hull vertex reduction with centered pairwise differences for puckered sheets.

Measured on Apple Silicon (`CPython 3.13.15`, single thread, uninstrumented wall time; `0` clashes / `Gate: PASS` on all cases; reproducible via `uv run python scripts/benchmark_build.py --blocco1`):

| Benchmark case | Output atoms | Groups | Build (s) | Geometry gate (s) | Chemistry summary (s) | Memory | Realized O/C |
|---|---:|---:|---:|---:|---:|---:|---:|
| Finite `3×3` (`O/C=0.35`, pH 7.4) | 58 | 9 | 0.017 | 0.001 | 0.000 | 0.2 MiB Python peak | 0.367 |
| Finite `6×6` (`O/C=0.35`, pH 7.4) | 231 | 40 | 0.059 | 0.011 | 0.001 | 0.9 MiB Python peak | 0.348 |
| Hexagonal zigzag (`d=4.0 nm`, pH 7.4) | 638 | 119 | 0.112 | 0.020 | 0.002 | 3.2 MiB Python peak | 0.350 |
| Finite `12×12` + 5% mixed holes + 2 islands | 899 | 161 | 0.246 | 0.027 | 0.002 | 4.1 MiB Python peak | 0.348 |
| Finite `12×12` (`O/C=0.35`, pH 7.4) | 913 | 170 | 0.159 | 0.030 | 0.005 | 4.3 MiB Python peak | 0.349 |
| Periodic `24×24` (`O/C=0.30`) | 3,456 | 691 | 0.764 | 0.172 | 0.021 | 17.3 MiB Python peak | 0.300 |
| Finite `24×24` (`O/C=0.35`, pH 7.4) | 3,666 | 729 | 0.671 | 0.116 | 0.025 | 17.5 MiB Python peak | 0.350 |
| Finite `36×36` (`O/C=0.35`, pH 7.4) | 8,294 | 1,697 | 1.595 | 0.258 | 0.068 | 39.3 MiB Python peak | 0.350 |
| Periodic `48×48` (`O/C=0.30`) | 13,824 | 2,765 | 3.293 | 0.748 | 0.215 | 69.3 MiB Python peak | 0.300 |
| Periodic `64×64` (`O/C=0.30`) | 24,576 | 4,915 | 6.304 | 1.331 | 0.394 | ~203.4 MiB total RSS | 0.300 |

Pinned Blocco 1 regression hashes in `tests/test_build_performance_equivalence.py` pass with zero mismatches.

A portable benchmark driver is versioned as `scripts/benchmark_build.py`:
- `uv run python scripts/benchmark_build.py` reproduces the 3-size fixed-count microbenchmark (`8×8`, `12×12`, `16×16`).
- `uv run python scripts/benchmark_build.py --blocco1` reproduces the 10-case Blocco 1 scaling table above (`58` to `24,576` atoms).

Outputs go to ignored `results/benchmarks/`. Copy-time numerical before/after evidence is versioned under `docs/benchmarks/`; timings are machine-specific.
