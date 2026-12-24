"""A small GO flake with Amber files, made by the builder once per test session."""

import tempfile
from functools import lru_cache
from pathlib import Path


@lru_cache(maxsize=1)
def _files():
    from parmed.tools.changeradii import ChRad

    from go_builder.build import build_sheet
    from go_builder.periodic_topology import build_v3_parmed_structure

    model = build_sheet({"nx": 8, "ny": 8, "seed": 17, "groups": {"OH": 6, "epoxide": 5, "COOH": 2, "COO": 2}})
    parm, _, _ = build_v3_parmed_structure(model, allow_finite=True)
    ChRad(parm, "mbondi")
    folder = tempfile.TemporaryDirectory(prefix="go_example_")
    top, crd = Path(folder.name) / "flake.parm7", Path(folder.name) / "flake.rst7"
    parm.save(str(top))
    parm.save(str(crd))
    return top, crd, folder


def example_prmtop():
    return _files()[0]


def example_inpcrd():
    return _files()[1]
