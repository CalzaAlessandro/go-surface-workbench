#!/usr/bin/env python3
"""Time and peak memory of building a large sheet and of writing its Amber topology.

Each stage runs in its own process, so the peak resident memory belongs to that stage alone.
Usage: python scripts/benchmark_topology.py [--preset NAME] [--sizes 2000 5000 15000] [--cases ...]
"""
from __future__ import annotations

import argparse
import json
import resource
import subprocess
import sys
import tempfile
import time
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCE / "src"))

# Unit cells per side for about 2,000, 5,000 and 15,000 atoms.
CASES = {
    "finite": ({"o_over_c": 0.35, "priority": ["OH", "epoxide", "COOH", "COO"], "ph": 7.4},
               {2000: 18, 5000: 28, 15000: 49}),
    "finite-light": ({"o_over_c": 0.05, "priority": ["OH", "epoxide"]}, {2000: 21, 5000: 34, 15000: 60}),
    "periodic": ({"o_over_c": 0.30, "priority": ["OH", "epoxide"]}, {2000: 18, 5000: 29, 15000: 50}),
    "periodic-graphene": (None, {2000: 22, 5000: 35, 15000: 61}),
}  # fmt: skip


def _build(case: str, size: int, folder: Path) -> dict:
    from go_builder.build import build_sheet

    composition, cells = CASES[case]
    periodic = case.startswith("periodic")
    recipe = {"nx": cells[size], "ny": cells[size], "pbc": [periodic, periodic, False], "seed": 0}
    if composition:
        recipe["composition"] = composition
    start = time.perf_counter()
    model = build_sheet(recipe)
    seconds = time.perf_counter() - start
    (folder / "model.json").write_text(json.dumps(model))
    return {"atoms": len(model["atoms"]), "build_s": seconds}


def _topology(case: str, folder: Path, preset: str) -> dict:
    from go_builder import bond_rules
    from go_builder.periodic_topology import export_periodic_amber
    from go_builder.topology import prepare_amber

    model = json.loads((folder / "model.json").read_text())
    spent = {"s": 0.0, "carbons": 0}
    solve = bond_rules.huckel_bond_orders

    def timed(n, *args, **kwargs):
        start = time.perf_counter()
        try:
            return solve(n, *args, **kwargs)
        finally:
            spent["s"] += time.perf_counter() - start
            spent["carbons"] += n

    bond_rules.huckel_bond_orders = timed
    start = time.perf_counter()
    if case.startswith("finite"):
        prepare_amber(model, folder / "out", run=True, preset=preset)
    else:
        export_periodic_amber(model, folder / "out", preset=preset)
    return {"topology_s": time.perf_counter() - start, "bond_orders_s": spent["s"], "pi_carbons": spent["carbons"]}


def _child(stage: str, case: str, size: int, folder: Path, preset: str) -> None:
    row = _build(case, size, folder) if stage == "build" else _topology(case, folder, preset)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    row[f"{stage}_peak_GB"] = peak / (1e9 if sys.platform == "darwin" else 1e6)
    print("RESULT " + json.dumps(row))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--preset", default="gaff2_v4-candidate")
    parser.add_argument("--sizes", type=int, nargs="+", default=[2000, 5000, 15000], choices=[2000, 5000, 15000])
    parser.add_argument("--cases", nargs="+", default=list(CASES), choices=list(CASES))
    parser.add_argument("--child", nargs=4, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.child:
        stage, case, size, folder = args.child
        _child(stage, case, int(size), Path(folder), args.preset)
        return
    print("| Sheet | Atoms | Pi carbons | Build (s) | Peak (GB) | Topology (s) | of which bond orders (s) | Peak (GB) |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for case in args.cases:
        for size in args.sizes:
            row = {}
            with tempfile.TemporaryDirectory() as folder:
                for stage in ("build", "topology"):
                    done = subprocess.run(
                        [sys.executable, __file__, "--preset", args.preset, "--child", stage, case, str(size), folder],
                        check=True, stdout=subprocess.PIPE, text=True,
                    )  # fmt: skip
                    row |= json.loads(next(x for x in done.stdout.splitlines() if x.startswith("RESULT "))[7:])
            print("| {} | {atoms:,} | {pi_carbons:,} | {build_s:.1f} | {build_peak_GB:.2f} | {topology_s:.1f} | "
                  "{bond_orders_s:.1f} | {topology_peak_GB:.2f} |".format(case, **row), flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
