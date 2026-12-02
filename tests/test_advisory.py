"""Opt-in implicit-solvent advisory and AMBER input templates."""

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from go_builder.advisory import (
    RADII_COMPATIBLE_TEMPLATES,
    _same_face_neighbours,
    compute_crowding_descriptors,
    write_implicit_solvent_templates,
)
from go_builder.build import build_sheet
from go_builder.cli import parser_for
from go_builder.topology import prepare_amber

ROOT = Path(__file__).resolve().parents[1]
RECIPE = {"nx": 6, "ny": 6, "seed": 17, "groups": {"OH": 5, "epoxide": 3}}
CHARGED_RECIPE = {"nx": 6, "ny": 6, "seed": 17, "groups": {"OH": 5, "epoxide": 3, "COO": 2}}


def _templates(tmp_path, **kwargs):
    report = write_implicit_solvent_templates(tmp_path, **kwargs)
    return {name: Path(path).read_text() for name, path in report["templates"].items()}


def _code(text):
    """Input lines without MMPBSA '#' and namelist '!' comments."""
    return "\n".join(line for line in text.splitlines() if not line.lstrip().startswith(("#", "!")))


def test_descriptors_count_basal_groups_without_changing_the_model():
    model = build_sheet(RECIPE)
    before = json.dumps(model, sort_keys=True, default=str)
    descriptors = compute_crowding_descriptors(model)
    assert descriptors["n_oh_up"] + descriptors["n_oh_down"] == 5
    assert descriptors["n_epoxide_up"] + descriptors["n_epoxide_down"] == 3
    assert descriptors["n_basal_o"] == 8
    assert json.dumps(model, sort_keys=True, default=str) == before
    assert "crowding" not in model["metadata"]


@pytest.mark.parametrize("radii", sorted(RADII_COMPATIBLE_TEMPLATES))
def test_templates_match_radii_and_run_mmpbsa_through_sander(tmp_path, radii):
    files = _templates(tmp_path, radii=radii, salt_molar=0.15)
    assert set(files) == set(RADII_COMPATIBLE_TEMPLATES[radii])
    for name, text in files.items():
        if name.startswith("mmpbsa_"):
            assert "use_sander=1" in _code(text), name
        if name.startswith("mmpbsa_gb"):
            assert "saltcon=0.1500" in _code(text)


def test_pb_templates_use_each_programs_keywords_and_salt_units(tmp_path):
    files = _templates(tmp_path, radii="mbondi2", salt_molar=0.15)
    mmpbsa = _code(files["mmpbsa_pb.in"])
    assert "istrng=0.1500" in mmpbsa  # mol/L in MMPBSA.py
    assert "indi=1.0" in mmpbsa and "exdi=80.0" in mmpbsa
    assert "epsin" not in mmpbsa and "epsout" not in mmpbsa
    assert "eneopt=1" in mmpbsa and "cutnb=12.0" in mmpbsa
    sander = _code(files["sander_sp_pb.mdin"])
    assert "istrng=150.0" in sander  # mmol/L in sander
    assert "epsin=1.0" in sander and "epsout=80.0" in sander
    assert "EPB = 0.0000" in files["sander_sp_pb.mdin"]


@pytest.mark.parametrize("radii", sorted(RADII_COMPATIBLE_TEMPLATES))
def test_decomposition_is_written_separately_and_never_changes_main_templates(tmp_path, radii):
    plain = _templates(tmp_path / "plain", radii=radii, salt_molar=0.15)
    both = _templates(tmp_path / "decomp", radii=radii, salt_molar=0.15, include_decomp=True)
    assert {name: both[name] for name in plain} == plain
    extra = set(both) - set(plain)
    assert extra == {name.replace(".in", "_decomp.in") for name in plain if name.endswith(".in")}
    for name in extra:
        assert "&decomp" in _code(both[name])
    assert all("&decomp" not in _code(text) for text in plain.values())
    if "mmpbsa_pb.in" in plain:
        assert "eneopt" not in _code(both["mmpbsa_pb_decomp.in"])


def test_pb_energy_protocol_is_identical_with_and_without_salt(tmp_path):
    dry = _code(_templates(tmp_path / "dry", radii="mbondi2")["mmpbsa_pb.in"])
    salty = _code(_templates(tmp_path / "salt", radii="mbondi2", salt_molar=0.15)["mmpbsa_pb.in"])
    assert dry.replace("istrng=0.0000", "istrng=0.1500") == salty


def test_small_salt_concentrations_are_not_rounded_to_zero(tmp_path):
    files = _templates(tmp_path, radii="mbondi2", salt_molar=1e-5)
    assert "saltcon=0.00001" in _code(files["mmpbsa_gb2.in"])
    assert "saltcon=0.00001" in _code(files["sander_sp_gb2_icosa.mdin"])
    assert "istrng=0.00001" in _code(files["mmpbsa_pb.in"])
    assert "istrng=0.01," in _code(files["sander_sp_pb.mdin"])


@pytest.mark.parametrize("group", ["epoxide_ept", "epoxide_eph"])
def test_edge_epoxides_are_not_basal_with_or_without_group_metadata(group):
    model = build_sheet({"nx": 6, "ny": 6, "seed": 17, "groups": {"OH": 3, "epoxide": 2, group: 1}})
    annotated = compute_crowding_descriptors(model)
    model["metadata"]["groups"] = []
    graph_only = compute_crowding_descriptors(model)
    assert annotated["n_basal_o"] == graph_only["n_basal_o"] == 5
    assert annotated["n_epoxide_up"] + annotated["n_epoxide_down"] == 2
    assert graph_only["n_epoxide_up"] + graph_only["n_epoxide_down"] == 2


def test_neighbour_statistics_match_brute_force_across_blocks():
    rng = np.random.default_rng(3)
    positions = rng.uniform(0.0, 40.0, size=(700, 3))
    faces = rng.choice([-1, 1], size=700)
    cell = np.diag([40.0, 40.0, 40.0])
    nearest, within = _same_face_neighbours(positions, faces, cell, [True, True, False], chunk=64)
    diffs = positions[:, None, :] - positions[None, :, :]
    diffs[..., :2] -= 40.0 * np.round(diffs[..., :2] / 40.0)
    dists = np.linalg.norm(diffs, axis=-1)
    dists[faces[:, None] != faces[None, :]] = np.inf
    np.fill_diagonal(dists, np.inf)
    np.testing.assert_allclose(nearest, dists.min(axis=1))
    np.testing.assert_array_equal(within, (dists <= 4.5).sum(axis=1))


@pytest.mark.parametrize("salt", [-1.0, float("nan")])
def test_invalid_salt_leaves_no_output_directory(tmp_path, salt):
    out = tmp_path / "amber"
    with pytest.raises(ValueError):
        prepare_amber(build_sheet(RECIPE), out, write_solvent_templates=True, salt_molar=salt)
    assert not out.exists()


@pytest.mark.parametrize("flags", [["--include-decomp"], ["--salt-molar", "0.15"]])
def test_command_line_rejects_modifiers_without_templates(tmp_path, flags):
    model_path = tmp_path / "model.json"
    model_path.write_text(json.dumps(build_sheet(RECIPE), default=str))
    result = subprocess.run(
        [sys.executable, str(ROOT / "03_prepare_amber.py"), "--model", str(model_path),
         "--output-dir", str(tmp_path / "amber"), *flags],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert "--write-solvent-templates" in result.stdout + result.stderr
    assert not (tmp_path / "amber").exists()


def test_gb8_template_warns_about_fluorine(tmp_path):
    assert "fluorinated" in _templates(tmp_path, radii="mbondi3")["mmpbsa_gb8.in"]


@pytest.mark.parametrize("kwargs", [{"radii": "pbradii"}, {"radii": "mbondi2", "salt_molar": -0.1}])
def test_invalid_template_requests_are_rejected(tmp_path, kwargs):
    with pytest.raises(ValueError):
        write_implicit_solvent_templates(tmp_path, **kwargs)


@pytest.mark.parametrize("stage", ["amber", "complex"])
def test_command_line_exposes_template_options(stage):
    parser = parser_for(stage)
    options = {option for action in parser._actions for option in action.option_strings}
    assert {"--write-solvent-templates", "--include-decomp", "--salt-molar"} <= options


def test_amber_command_writes_templates_and_prints_advisory(tmp_path):
    model_path = tmp_path / "model.json"
    model_path.write_text(json.dumps(build_sheet(RECIPE), default=str))
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "03_prepare_amber.py"),
            "--model", str(model_path),
            "--output-dir", str(tmp_path / "amber"),
            "--radii", "mbondi",
            "--write-solvent-templates",
            "--salt-molar", "0.15",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "amber" / "solvent_templates" / "mmpbsa_gb1.in").is_file()
    assert "Solvent choice" in result.stdout
    manifest = json.loads((tmp_path / "amber" / "manifest.json").read_text())
    assert manifest["solvent_templates"]["crowding"]["n_basal_o"] == 8


def _run_template(work, name, path, top, crd):
    """Run one written template and return its electrostatic + polar solvation energy (kcal/mol)."""
    work.mkdir(parents=True)
    if name.startswith("mmpbsa_"):
        command = ["MMPBSA.py", "-O", "-i", path, "-cp", str(top), "-y", str(crd), "-o", "result.dat"]
    else:
        command = ["sander", "-O", "-i", path, "-p", str(top), "-c", str(crd), "-o", "result.dat"]
    done = subprocess.run(command, cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, (name, done.stdout[-2000:], done.stderr[-2000:])
    text = (work / "result.dat").read_text()
    if name.startswith("mmpbsa_"):
        rows = {line.split()[0]: line.split()[-3] for line in text.splitlines() if len(line.split()) == 4}
        return float(rows["TOTAL"])
    final = text[text.index("FINAL RESULTS"):]
    values = {key: float(value) for key, value in re.findall(r"(?<!1-4 )\b(EEL|EGB|EPB)\s*=\s*(-?\d+\.\d+)", final)}
    return sum(values.values())


@pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("tleap", "sander", "MMPBSA.py")),
    reason="AmberTools unavailable",
)
@pytest.mark.parametrize("radii", sorted(RADII_COMPATIBLE_TEMPLATES))
def test_written_templates_run_in_amber_and_apply_salt(tmp_path, radii):
    energies = {}
    for salt in (0.0, 0.15):
        out = tmp_path / f"amber_{salt}"
        report = prepare_amber(
            build_sheet(CHARGED_RECIPE), out, run=True, radii=radii, write_solvent_templates=True, salt_molar=salt
        )
        top, crd = Path(report["topology"]).resolve(), Path(report["coordinates"]).resolve()
        for name, path in report["solvent_templates"]["templates"].items():
            energies[name, salt] = _run_template(tmp_path / f"run_{salt}" / name, name, path, top, crd)
    for name in RADII_COMPATIBLE_TEMPLATES[radii]:
        shift = energies[name, 0.15] - energies[name, 0.0]
        print(f"{name}: salt shift {shift:+.4f} kcal/mol")
        # screening must lower the energy of a charged solute; a silently ignored salt term gives ~0
        assert -5.0 < shift < -0.02, (name, shift)


@pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("tleap", "sander", "MMPBSA.py")),
    reason="AmberTools unavailable",
)
def test_decomposition_templates_run_in_amber(tmp_path):
    out = tmp_path / "amber"
    report = prepare_amber(
        build_sheet(CHARGED_RECIPE), out, run=True, write_solvent_templates=True, include_decomp=True
    )
    top, crd = Path(report["topology"]).resolve(), Path(report["coordinates"]).resolve()
    for name, path in report["solvent_templates"]["templates"].items():
        if not name.endswith("_decomp.in"):
            continue
        work = tmp_path / name
        work.mkdir()
        done = subprocess.run(
            ["MMPBSA.py", "-O", "-i", path, "-cp", str(top), "-y", str(crd), "-o", "result.dat", "-do", "decomp.dat"],
            cwd=work, capture_output=True, text=True,
        )
        assert done.returncode == 0, (name, done.stdout[-2000:], done.stderr[-2000:])
        assert (work / "decomp.dat").stat().st_size > 0
