"""Run a chain of builder stages from one TOML file, and resume it from any stage.

Every stage is an ordinary `go.py <command>` call. Each attempt gets its own
numbered directory, nothing is overwritten, and a stage is skipped while its
command, arguments, input files and the builder's own sources are unchanged
since its last success.

    directory = "runs/lys"            # relative to the pipeline file

    [[stage]]
    name = "sheet"
    command = "build"
    args = ["--size", "5", "5", "--oc", "0.2", "--seed", "4", "--out", "{out}/sheet.json"]

    [[stage]]
    name = "graft"
    command = "functionalize"
    args = ["--model", "{sheet}/sheet.json", "--graft", "aa:LYS:3", "--output", "{out}/go.json"]

Placeholders: {out} is this attempt's directory, {NAME} the directory of the
last successful attempt of an earlier stage, {here} the pipeline file's folder.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import shlex
import subprocess
import sys
import tomllib
from datetime import UTC, datetime
from pathlib import Path

GO_SCRIPT = Path(__file__).resolve().parents[2] / "go.py"
# An installed wheel has no go.py; `python -m go_builder` is the same program.
RUNNER = [str(GO_SCRIPT)] if GO_SCRIPT.is_file() else ["-m", "go_builder"]
_PLACEHOLDER = re.compile(r"\{([A-Za-z_][A-Za-z0-9_-]*)\}")


def load_pipeline(path: Path, commands) -> tuple[Path, list[dict]]:
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    unknown = set(data) - {"directory", "stage"}
    if unknown:
        raise ValueError(f"Unknown pipeline keys: {sorted(unknown)}")
    stages = data.get("stage")
    if not isinstance(stages, list) or not stages:
        raise ValueError("A pipeline needs at least one [[stage]]")
    seen: list[str] = []
    for stage in stages:
        if set(stage) - {"name", "command", "args"} or not {"name", "command"} <= set(stage):
            raise ValueError("Each stage takes name, command and args")
        name, command = stage["name"], stage["command"]
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_-]*", name) or name in ("out", "here") or name in seen:
            raise ValueError(f"Stage names must be unique identifiers, got {name!r}")
        if command not in commands or command == "run":
            raise ValueError(f"Stage {name}: unknown command {command!r}")
        arguments = stage.setdefault("args", [])
        if not isinstance(arguments, list) or not all(isinstance(a, str) for a in arguments):
            raise ValueError(f"Stage {name}: args must be a list of strings")
        for argument in arguments:
            for key in _PLACEHOLDER.findall(argument):
                if key not in ("out", "here", *seen):
                    raise ValueError(f"Stage {name}: {{{key}}} is not an earlier stage")
        seen.append(name)
    directory = Path(data.get("directory", path.stem + "_run"))
    return (directory if directory.is_absolute() else path.parent / directory).resolve(), stages


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _substitute(argument: str, places: dict[str, str]) -> str:
    return _PLACEHOLDER.sub(lambda m: places[m.group(1)], argument)


def _existing(candidate: str, here: Path) -> Path | None:
    if not candidate or "\n" in candidate or len(candidate) >= 1024:
        return None
    path = Path(candidate)
    path = path if path.is_absolute() else here / path
    try:
        return path.resolve() if path.is_file() else None
    except (OSError, ValueError):  # an argument that is not a file name at all
        return None


def _input_files(text: str, here: Path) -> list[Path]:
    """Existing files that an argument or a config value may name.

    A --graft value can be a file name as written, carry a loading or attachment
    suffix (FILE:1, FILE@7:2, FILE=2) or join sources with "+", and file names may
    contain any of those characters. Every reading that names a file counts: an
    extra file only makes a stage run again when it changes.
    """
    files: dict[Path, None] = {}
    parts = text.split("+")
    # Every run of "+"-separated pieces, so that a name containing "+" is found too.
    runs = ["+".join(parts[i:j]) for i in range(len(parts)) for j in range(i + 1, len(parts) + 1)]
    for reading in runs if len(parts) <= 40 else (text, *parts):
        while True:
            found = _existing(reading, here)
            if found:
                files[found] = None
            shorter = re.sub(r"[@:=][^/\\@:=]*$", "", reading)
            if shorter == reading:
                break
            reading = shorter
    return list(files)


def _named_inside(path: Path) -> list[Path]:
    """Files named by the content of a TOML or JSON file."""
    suffix = path.suffix.lower()
    if suffix not in (".toml", ".json"):
        return []
    try:
        text = path.read_text(encoding="utf-8")
        pending = [tomllib.loads(text) if suffix == ".toml" else json.loads(text)]
    except (UnicodeDecodeError, ValueError, RecursionError):
        return []
    files = []
    while pending:
        value = pending.pop()
        if isinstance(value, dict):
            pending += list(value.values())
        elif isinstance(value, list):
            pending += value
        elif isinstance(value, str):
            files += _input_files(value, path.parent)
    return files


def _referenced(files: list[Path]) -> dict[str, str]:
    """Digest of every file reached from `files`, keyed by its path."""
    pending, digests = list(files), {}
    while pending:
        path = pending.pop()
        if str(path) in digests:
            continue
        digests[str(path)] = _digest(path)
        pending += _named_inside(path)
    return digests


def _signature(stage: dict, places: dict[str, str], here: Path) -> str:
    """Command, arguments as written, and the current content of every input file they name."""
    inputs = {}
    for argument in stage["args"]:
        if "{out}" in argument:
            continue
        text = _substitute(argument, {**places, "out": ""})
        if text.startswith("--") and "=" in text:
            text = text.split("=", 1)[1]
        files = _input_files(text, here)
        if files:
            inputs[argument] = _referenced(files)
    package = hashlib.sha256(
        b"".join(f.read_bytes() for f in sorted(Path(__file__).resolve().parent.glob("*.py")))
    ).hexdigest()
    payload = [stage["command"], stage["args"], inputs, package]
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def run_pipeline(
    path: Path, commands, *, start: str | None = None, stop: str | None = None, dry_run=False
) -> dict:
    path = path.resolve()
    directory, stages = load_pipeline(path, commands)
    names = [s["name"] for s in stages]
    for label in (start, stop):
        if label is not None and label not in names:
            raise ValueError(f"Unknown stage {label!r}; stages: {', '.join(names)}")
    state_path = directory / "state.json"
    state = json.loads(state_path.read_text()) if state_path.is_file() else {"stages": {}}
    places = {"here": str(path.parent)}
    summary = []
    for index, stage in enumerate(stages):
        name = stage["name"]
        record = state["stages"].get(name, {})
        forced = start is not None and index >= names.index(start)
        pending = [
            key for a in stage["args"] for key in _PLACEHOLDER.findall(a)
            if key not in ("out", "here") and key not in places
        ]  # fmt: skip
        signature = None if pending else _signature(stage, places, path.parent)
        current = (
            record.get("status") == "ok"
            and record.get("signature") == signature
            and all((Path(record["directory"]) / f).is_file() for f in record.get("outputs", []))
        )
        if current and not forced:
            places[name] = record["directory"]
            summary.append({"stage": name, "status": "up to date", "directory": record["directory"]})
        elif start is not None and index < names.index(start):
            raise ValueError(
                f"Cannot start from {start!r}: earlier stage {name!r} has no up-to-date result"
            )
        elif dry_run:
            summary.append({"stage": name, "status": "would run", "command": stage["command"]})
        else:
            attempt = 1
            while (directory / name / f"attempt_{attempt:03d}").exists():
                attempt += 1
            folder = directory / name / f"attempt_{attempt:03d}"
            folder.mkdir(parents=True)
            arguments = [_substitute(a, {**places, "out": str(folder)}) for a in stage["args"]]
            command = [sys.executable, *RUNNER, stage["command"], *arguments]
            log = folder / "stage.log"
            with log.open("w", encoding="utf-8") as handle:
                code = subprocess.run(
                    command, cwd=path.parent, stdout=handle, stderr=subprocess.STDOUT, check=False
                ).returncode
            record = {
                "status": "ok" if code == 0 else "failed",
                "attempt": attempt,
                "directory": str(folder),
                "signature": signature,
                "command": shlex.join(command),
                "log": str(log),
                "finished": datetime.now(UTC).isoformat(timespec="seconds"),
                "outputs": sorted(
                    str(f.relative_to(folder)) for f in folder.rglob("*") if f.is_file() and f != log
                ),
            }
            if code != 0:
                record["error"] = "\n".join(log.read_text(encoding="utf-8").splitlines()[-15:])
            state["stages"][name] = record
            state_path.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
            if code != 0:
                resume = shlex.join(["python", *(RUNNER if RUNNER[0] == "-m" else ["go.py"]), "run", str(path), "--from", name])
                summary.append(
                    {"stage": name, "status": "failed", "log": str(log), "error": record["error"],
                     "resume": resume}
                )  # fmt: skip
                return {"status": "FAILED", "directory": str(directory), "stages": summary}
            places[name] = str(folder)
            summary.append({"stage": name, "status": "ran", "directory": str(folder)})
        if stop == name:
            break
    return {"status": "PLANNED" if dry_run else "DONE", "directory": str(directory), "stages": summary}


def main(argv: list[str], commands) -> int:
    parser = argparse.ArgumentParser(prog="go.py run", description=__doc__.split("\n\n")[0])
    parser.add_argument("pipeline", type=Path, help="Pipeline TOML file")
    parser.add_argument("--from", dest="start", help="Run this stage and all later ones again")
    parser.add_argument("--to", dest="stop", help="Stop after this stage")
    parser.add_argument("--dry-run", action="store_true", help="Show what would run")
    parser.add_argument("--json", action="store_true", help="Machine-readable result")
    args = parser.parse_args(argv)
    try:
        result = run_pipeline(
            args.pipeline, commands, start=args.start, stop=args.stop, dry_run=args.dry_run
        )
    except (OSError, ValueError, tomllib.TOMLDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        for entry in result["stages"]:
            print(f"{entry['stage']:<16s} {entry['status']:<11s} {entry.get('directory', entry.get('command', ''))}")
            if entry["status"] == "failed":
                print(entry["error"])
                print(f"Log   : {entry['log']}\nResume: {entry['resume']}")
        print(f"{result['status']}: {result['directory']}")
    return 1 if result["status"] == "FAILED" else 0
