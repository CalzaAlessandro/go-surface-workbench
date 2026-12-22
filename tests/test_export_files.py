"""File names, boxes and engine inputs written by the exporters."""

import json
import re
from pathlib import Path

import numpy as np
import parmed as pmd
import pytest

from go_builder.build import build_sheet
from go_builder.lammps_export import export_lammps, export_periodic_lammps
from go_builder.periodic_topology import (
    build_v3_parmed_structure,
    export_periodic_gromacs,
    export_periodic_openmm,
)
from go_builder.topology import export_gromacs, export_openmm, prepare_amber


@pytest.fixture(scope="module")
def finite(tmp_path_factory):
    folder = tmp_path_factory.mktemp("finite")
    model = build_sheet({"nx": 4, "ny": 4, "seed": 1, "groups": {"OH": 2, "COO": 2}})
    parm, _, _ = build_v3_parmed_structure(model, allow_finite=True)
    parm.save(str(folder / "go.prmtop"))
    parm.save(str(folder / "go.inpcrd"), format="rst7")
    return folder / "go.prmtop", folder / "go.inpcrd"


@pytest.fixture(scope="module")
def periodic():
    return build_sheet({"nx": 5, "ny": 8, "pbc": [True, True, False], "seed": 1, "groups": {"OH": 2}})


@pytest.mark.parametrize("given, stem", [("go_oc0.35", "go_oc0.35"), ("go", "go"), ("go.top", "go"), ("go_v1.2.data", "go_v1.2")])
def test_a_dot_in_the_output_prefix_is_kept(tmp_path, finite, periodic, given, stem):
    """go_oc0.35 used to become go_oc0.top; a known file extension is still replaced."""
    metadata = {f"{stem}.manifest.json", f"{stem}.provenance.json"}
    gromacs = {f"{stem}.top", f"{stem}.itp", f"{stem}.gro"} | metadata
    lammps = {f"{stem}.data", f"{stem}.in"} | metadata

    def names(folder):
        return {p.name for p in (tmp_path / folder).iterdir()}

    export_gromacs(*finite, tmp_path / "gmx" / given)
    assert names("gmx") == gromacs
    export_periodic_gromacs(periodic, tmp_path / "gmxp" / given)
    assert names("gmxp") == gromacs | {f"{given}_periodic.mdp"}
    export_lammps(*finite, tmp_path / "lmp" / given)
    assert names("lmp") == lammps
    export_periodic_lammps(periodic, tmp_path / "lmpp" / given)
    assert names("lmpp") == lammps
    # the files name each other
    assert f'#include "{stem}.itp"' in (tmp_path / "gmx" / f"{stem}.top").read_text()
    assert f"{stem}.data" in (tmp_path / "lmp" / f"{stem}.in").read_text()


@pytest.mark.parametrize("given, stem", [("go_oc0.35", "go_oc0.35"), ("go_oc0.35.xml", "go_oc0.35"), ("go.xml", "go")])
def test_openmm_side_files_keep_a_dot_in_the_name(tmp_path, finite, periodic, given, stem):
    metadata = {f"{stem}.manifest.json", f"{stem}.provenance.json"}
    export_openmm(*finite, tmp_path / "omm" / given)
    assert {p.name for p in (tmp_path / "omm").iterdir()} == {given} | metadata
    export_periodic_openmm(periodic, tmp_path / "ommp" / given)
    assert {p.name for p in (tmp_path / "ommp").iterdir()} == {given, f"{stem}.pdb", f"{stem}.inpcrd"} | metadata


def test_two_prefixes_that_differ_after_the_dot_do_not_collide(tmp_path, finite):
    export_gromacs(*finite, tmp_path / "go_oc0.35")
    export_gromacs(*finite, tmp_path / "go_oc0.40")
    assert (tmp_path / "go_oc0.35.top").exists() and (tmp_path / "go_oc0.40.top").exists()


def test_finite_gromacs_box_leaves_room_to_the_next_image(tmp_path, finite):
    """The .gro box was the bounding box of the atoms plus 0.5 nm."""
    result = export_gromacs(*finite, tmp_path / "go")
    lines = (tmp_path / "go.gro").read_text().splitlines()
    box = np.array([float(v) for v in lines[-1].split()])
    xyz = np.array([[float(line[20 + 8 * k : 28 + 8 * k]) for k in range(3)] for line in lines[2:-1]])
    np.testing.assert_allclose(box - np.ptp(xyz, axis=0), 4.0, atol=2e-3)
    np.testing.assert_allclose(xyz, pmd.load_file(*map(str, finite)).coordinates / 10, atol=6e-4)
    manifest = json.loads(Path(result["manifest"]).read_text())
    assert manifest["gro_box_nm"] == pytest.approx(box.tolist(), abs=1e-4)
    assert "--solvate" in manifest["box_notice"]


def test_a_box_stored_in_the_amber_files_is_kept(tmp_path, finite):
    boxed = pmd.load_file(*map(str, finite))
    boxed.box = [50.0, 51.0, 52.0, 90.0, 90.0, 90.0]
    boxed.save(str(tmp_path / "b.prmtop"))
    boxed.save(str(tmp_path / "b.inpcrd"), format="rst7")
    result = export_gromacs(tmp_path / "b.prmtop", tmp_path / "b.inpcrd", tmp_path / "go")
    assert [float(v) for v in (tmp_path / "go.gro").read_text().splitlines()[-1].split()] == [5.0, 5.1, 5.2]
    assert "box_notice" not in result


def test_lammps_input_of_an_uncharged_periodic_sheet_has_no_kspace(tmp_path, periodic):
    """LAMMPS stops on PPPM without charges ("Must use kspace_modify gewald for uncharged system")."""
    bare = export_periodic_lammps(build_sheet({"nx": 5, "ny": 8, "pbc": [True, True, False]}), tmp_path / "bare")
    text = (tmp_path / "bare.in").read_text()
    commands = [line.split()[0] for line in text.splitlines() if line and not line.startswith("#")]
    assert "kspace_style" not in commands
    assert "lj/cut/coul/cut" in text and "p p p" in text and "tail yes" in text
    assert "kspace_style" in bare["kspace_notice"]

    charged = export_periodic_lammps(periodic, tmp_path / "charged")
    text = (tmp_path / "charged.in").read_text()
    assert "lj/cut/coul/long" in text and "\nkspace_style    pppm 1.0e-5\n" in text
    assert "kspace_notice" not in charged


def test_readme_names_the_files_the_default_preset_writes(tmp_path):
    """The table promised library_audit.json, which only the LEaP route writes."""
    model = build_sheet({"nx": 4, "ny": 4, "seed": 1, "groups": {"OH": 2}})
    prepare_amber(model, tmp_path / "amber", run=True)
    written = {p.name for p in (tmp_path / "amber").iterdir()}
    readme = (Path(__file__).resolve().parents[1] / "README.md").read_text()
    rows = [line for line in readme.splitlines() if line.startswith("| ") and "`work/amber/" in line]
    assert len(rows) == 2
    promised = {Path(name).name for row in rows for name in re.findall(r"`([^`]+\.\w+)`", row.split("(plus")[0])}
    assert promised and promised <= written
    assert "library_audit.json" not in written
