# Copyright (C) 2026 Xiaoyi Zhai <zhaixiaoyi001@outlook.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Command-line entry points for the Gaussian batch scripts."""

import argparse
from dataclasses import dataclass, replace
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from ._external import ExternalToolError, executable, required_output, run_tool
from ._files import move_new, write_text
from .formats import DEFAULT_CONVERSION_ROUTE, GaussianInput, _gjf_text, _xyz_text, read_gjf, read_xyz
from .gaussian import read_gaussian_log

_CONVERSIONS = {
    "gjf2gjf": ((".gjf", ".com"), ".gjf"),
    "gjf2xyz": ((".gjf", ".com"), ".xyz"),
    "xyz2gjf": ((".xyz",), ".gjf"),
    "log2gjf": ((".log", ".out"), ".gjf"),
    "log2xyz": ((".log", ".out"), ".xyz"),
}
_METHODS = {
    "replaceMethod": "wB97XD/def2TZVP scrf=(solvent=DiPhenylEther)",
    "replaceMethod2": "wB97XD/def2SVP opt freq",
    "replaceMethod_toluene": "wB97XD/def2TZVP scrf=(solvent=toluene)",
}
_PREVIEW = {"gjf2gjf", "group_gjf", "Img_Gaussian", "TS_clean", "mv_finish", "mv_mem_error", *_METHODS}
_COMMANDS = sorted({*_CONVERSIONS, *_METHODS, *_PREVIEW, "extract_freq", "TS_conv", "formchk"})
_ROPT = re.compile(r"(.+)-ropt(?:-\d+)?$", re.I)


@dataclass(frozen=True, slots=True)
class _Action:
    source: Path
    target: Path
    kind: str
    content: str = ""


def _files(directory, suffixes):
    return tuple(path for path in sorted(directory.iterdir())
                 if path.is_file() and path.suffix.lower() in suffixes)


def _exist(path):
    return path.exists() or path.is_symlink()


def _state(log):
    if log.charge is None or log.multiplicity is None:
        raise ValueError(f"{log.path}: Gaussian charge and multiplicity are required")
    return log.charge, log.multiplicity


def _conversion_actions(paths, command, route, charge, multiplicity):
    _, suffix = _CONVERSIONS[command]
    for path in paths:
        target = path.with_suffix(suffix)
        if path.suffix.lower() in (".gjf", ".com"):
            data = read_gjf(path)
        elif path.suffix.lower() == ".xyz":
            data = GaussianInput(read_xyz(path), charge, multiplicity, route, path.stem, (f"%chk={path.stem}.chk",))
        else:
            log = read_gaussian_log(path)
            molecule = log.require_molecule()
            if suffix == ".xyz":
                yield _Action(path, target, "write", _xyz_text(molecule, path.stem))
                continue
            data = GaussianInput(molecule, *_state(log), route, path.stem, (f"%chk={path.stem}.chk",))
        content = _gjf_text(data) if suffix == ".gjf" else _xyz_text(data.molecule, path.stem)
        yield _Action(path, target, "edit" if path == target else "write", content)


def _directives(link0, *, processors, memory, checkpoint=None, old_checkpoint=None):
    stripped_keys = {"nproc", "nprocshared", "mem"}
    if checkpoint is not None:
        stripped_keys.update(("chk", "oldchk"))
    remaining = tuple(line for line in link0 if line.partition("=")[0].strip().lower().lstrip("%") not in stripped_keys)
    header = (f"%nproc={processors}", f"%mem={memory}", *remaining)
    if checkpoint is not None:
        return (f"%chk={checkpoint}", f"%oldchk={old_checkpoint}", *header)
    return header


def _method_actions(paths, method, processors, memory):
    for path in paths:
        data = read_gjf(path)
        route = re.sub(r"(?<![\w/])B3LYP/6-31G\*(?![\w*+])", method, data.route, flags=re.I)
        directives = _directives(data.link0, processors=processors, memory=memory)
        updated = replace(data, link0=directives, route=route)
        if updated != data:
            yield _Action(path, path, "edit", _gjf_text(updated))


def _ts_actions(paths, processors, memory):
    for path in paths:
        match = _ROPT.fullmatch(path.stem)
        if match is None:
            continue
        stem = match[1]
        if path.suffix.lower() in {".log", ".out"}:
            log = read_gaussian_log(path)
            data = GaussianInput(log.require_molecule(), *_state(log), DEFAULT_CONVERSION_ROUTE, stem)
        else:
            data = read_gjf(path)
        for version, extra in ((1, ""), (2, ",gdiis")):
            target = path.with_name(f"{stem}-{version}.gjf")
            route = f"#p wB97XD/def2SVP opt=(rcfc,TS,noeigen{extra},recalc=5) freq guess=read"
            link0 = _directives(data.link0, processors=processors, memory=memory,
                                checkpoint=f"{target.stem}.chk", old_checkpoint=f"{stem}.chk")
            updated = replace(data, route=route, title=target.stem, link0=link0, additional="")
            yield _Action(path, target, "write", _gjf_text(updated))


def _archive_actions(paths, directory, command):
    moved = set()
    for path in paths:
        log = read_gaussian_log(path)
        if command == "mv_finish" and log.status == "normal":
            folder = directory / "finish"
        elif command == "mv_mem_error" and log.memory_error and log.status != "normal":
            folder = directory / "mem_err"
        elif command == "Img_Gaussian" and log.status == "normal" and log.imaginary_count is not None:
            is_ts = path.name.startswith("TS")
            if is_ts == bool(log.imaginary_count):
                continue
            folder = directory / ("trash" if is_ts else "Img")
            yield _Action(path, folder / path.name, "move")
            continue
        else:
            continue
        related = [path.with_suffix(".gjf"), path.with_suffix(".chk")]
        match = _ROPT.fullmatch(path.stem)
        if match:
            related.append(path.with_name(f"{match[1]}.chk"))
        related.append(path)
        for item in related:
            if item not in moved and item.is_file():
                moved.add(item)
                yield _Action(item, folder / item.name, "move")


def _clean_actions(paths, directory):
    available = set(paths)
    for first in paths:
        if not first.name.startswith("TS") or not first.stem.endswith("-1"):
            continue
        second = first.with_name(f"{first.stem[:-2]}-2{first.suffix}")
        if second not in available:
            continue
        left, right = read_gaussian_log(first), read_gaussian_log(second)
        a, b = left.most_negative_frequency, right.most_negative_frequency
        if left.status == right.status == "normal" and a is not None and b is not None:
            other = second if a <= b else first
            yield _Action(other, directory / "trash" / other.name, "move")


def _group_actions(paths, directory, folders, size):
    slots = []
    for number in range(1, folders + 1):
        group = directory / str(number)
        used = len(_files(group, (".gjf", ".com"))) if group.is_dir() else 0
        slots.extend([group] * max(0, size - used))
    if len(paths) > len(slots):
        raise ValueError(f"{len(paths)} Gaussian inputs exceed the {len(slots)} available group slots")
    for path, group in zip(paths, slots):
        yield _Action(path, group / path.name, "move")


def _execute(actions, *, apply, formchk):
    targets = {}
    for action in actions:
        target = action.target
        if target in targets:
            raise ValueError(f"{target}: conflicting sources {targets[target]} and {action.source}")
        targets[target] = action.source
        if action.kind != "edit" and _exist(target):
            raise FileExistsError(f"Destination already exists: {target}")
        if _exist(target.parent) and not target.parent.is_dir():
            raise NotADirectoryError(target.parent)
        if target.parent.is_symlink():
            raise ValueError(f"Refusing to write through symbolic link {target.parent}")
        if action.kind in {"edit", "move"} and action.source.is_symlink():
            raise ValueError(f"Refusing to modify symbolic link {action.source}")

    program = executable(formchk) if apply and any(action.kind == "formchk" for action in actions) else None
    for action in actions:
        print(f"{'' if apply else '[dry-run] '}{action.kind}: {action.source} -> {action.target}")
        if not apply:
            continue
        action.target.parent.mkdir(parents=True, exist_ok=True)
        if action.kind == "move":
            move_new(action.source, action.target)
        elif action.kind == "formchk":
            with TemporaryDirectory(prefix="qmtools-formchk-", dir=action.target.parent) as directory:
                staged = Path(directory) / action.target.name
                run_tool([program, str(action.source), str(staged)], cwd=directory)
                move_new(required_output(staged), action.target)
        else:
            write_text(action.target, action.content, overwrite=action.kind == "edit")


def _paths(options, suffixes):
    if not options.input:
        return _files(options.directory, suffixes)
    paths = tuple(path if path.is_absolute() else options.directory / path for path in options.input)
    for path in paths:
        if not path.is_file() or path.suffix.lower() not in suffixes:
            raise ValueError(f"Expected an existing input file with suffix {' or '.join(suffixes)}: {path}")
    return paths


def _run(options):
    command, folder = options.command, options.directory
    if not folder.is_dir():
        raise NotADirectoryError(folder)
    inputs = (".gjf", ".com")
    logs = (".log", ".out")
    if command in _CONVERSIONS:
        actions = _conversion_actions(_paths(options, _CONVERSIONS[command][0]), command,
                                      options.route, options.charge, options.multiplicity)
    elif command in _METHODS:
        actions = _method_actions(_paths(options, inputs), _METHODS[command], options.processors, options.memory)
    elif command == "TS_conv":
        actions = _ts_actions(_paths(options, inputs + logs), options.processors, options.memory)
    elif command == "formchk":
        actions = (_Action(path, path.with_suffix(".fchk"), "formchk") for path in _paths(options, (".chk",)))
    elif command == "group_gjf":
        actions = _group_actions(_paths(options, inputs), folder, options.folders, options.group_size)
    elif command == "TS_clean":
        actions = _clean_actions(_paths(options, logs), folder)
    elif command == "extract_freq":
        for path in _paths(options, logs):
            for frequency in read_gaussian_log(path).frequencies:
                if frequency < 0:
                    print(f"{path.name}\t{frequency:g}")
        return
    else:
        actions = _archive_actions(_paths(options, logs), folder, command)
    apply = options.apply or (command not in _PREVIEW and not options.dry_run)
    _execute(tuple(actions), apply=apply, formchk=options.formchk)


def _positive(text):
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("Expected a positive integer")
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=_COMMANDS)
    parser.add_argument("--directory", type=Path, default=Path.cwd())
    parser.add_argument("--input", type=Path, action="append", help="Select an input file. May be repeated.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--apply", action="store_true", help="Apply moves and in-place edits")
    mode.add_argument("--dry-run", action="store_true", help="Print the planned actions")
    parser.add_argument("--route", default=DEFAULT_CONVERSION_ROUTE)
    parser.add_argument("--charge", type=int, default=0)
    parser.add_argument("--multiplicity", type=_positive, default=1)
    parser.add_argument("--processors", type=_positive, default=48)
    parser.add_argument("--memory", default="192GB")
    parser.add_argument("--folders", type=_positive, default=12)
    parser.add_argument("--group-size", type=_positive, default=50)
    parser.add_argument("--formchk", default="formchk")
    options = parser.parse_args(argv)
    options.directory = options.directory.resolve()
    try:
        _run(options)
    except (OSError, ValueError, ExternalToolError) as error:
        print(f"qmtools: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
