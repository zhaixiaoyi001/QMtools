"""
conformer.py - xTB optimization and xTB/Molclus conformer search.

Copyright (C) 2026 Xiaoyi Zhai <zhaixiaoyi001@outlook.com>

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
"""

from dataclasses import dataclass
from math import dist, isfinite
from operator import index
import os
from pathlib import Path
import re
import shutil
from tempfile import mkdtemp

from ._external import ExternalToolError, executable, required_output, run_tool
from .formats import read_xyz, write_xyz
from .model import Atom, Molecule


@dataclass(frozen=True, slots=True)
class DistanceConstraint:
    first: int
    second: int
    angstrom: float | None = None


@dataclass(frozen=True, slots=True)
class ConformerResult:
    molecule: Molecule
    workdir: Path


def _control(molecule, constraints, force_constant, *, md=False):
    lines = []
    if md:
        lines.extend(("$md", "  temp=400", "  time=5", "  dump=100", "  step=1", "  hmass=1", "  shake=1"))
    if constraints:
        if not isfinite(force_constant) or force_constant <= 0:
            raise ValueError("Constraint force constant must be positive and finite")
        lines.extend(("$constrain", f"  force constant={force_constant:g}"))
        pairs = set()
        for constraint in constraints:
            first, second = molecule._index(constraint.first), molecule._index(constraint.second)
            pair = tuple(sorted((first, second)))
            if first == second or pair in pairs:
                raise ValueError("Distance constraints must specify distinct, unique atom pairs")
            pairs.add(pair)
            length = constraint.angstrom
            if length is None:
                length = dist(molecule.atoms[first].xyz, molecule.atoms[second].xyz)
            if not isfinite(length) or length <= 0:
                raise ValueError("Constraint distance must be positive and finite")
            lines.append(f"  distance: {first + 1}, {second + 1}, {length:.12g}")
    if not md:
        fixed = [str(i + 1) for i, atom in enumerate(molecule.atoms) if atom.fixed]
        if fixed:
            lines.extend(("$fix", "  atoms: " + ",".join(fixed)))
    return "\n".join((*lines, "$end", ""))


def _xtb_args(charge, unpaired_electrons):
    spin = index(unpaired_electrons)
    if spin < 0:
        raise ValueError("Unpaired electron count must be nonnegative")
    return ["--gfn", "2", "--chrg", str(index(charge)), "--uhf", str(spin)]


def _workdir(root):
    if root is not None:
        root = Path(root).resolve()
        root.mkdir(parents=True, exist_ok=True)
    return Path(mkdtemp(prefix="qmtools-", dir=root)).resolve()


def _result(path, original):
    optimized = read_xyz(required_output(path))
    if tuple(atom.element for atom in optimized.atoms) != tuple(atom.element for atom in original.atoms):
        raise ExternalToolError(f"{path}: atom count or element order differs from the input")
    atoms = tuple(Atom(out.element, out.xyz, old.fixed) for out, old in zip(optimized.atoms, original.atoms))
    return ConformerResult(Molecule(atoms, optimized.bonds), path.parent)


def optimize_xtb(molecule, *, charge=0, unpaired_electrons=0, constraints=(), force_constant=5.0,
                 xtb="xtb", work_root=None) -> ConformerResult:
    program = executable(xtb)
    arguments = _xtb_args(charge, unpaired_electrons)
    control = _control(molecule, tuple(constraints), force_constant)
    work = _workdir(work_root)
    write_xyz(work / "input.xyz", molecule)
    (work / "opt.inp").write_text(control, encoding="utf-8")
    run_tool([program, "input.xyz", *arguments, "--input", "opt.inp", "--opt", "--norestart"],
             cwd=work, log=work / "xtb-opt.log")
    if (work / "NOT_CONVERGED").exists():
        raise ExternalToolError(f"xTB optimization did not converge in {work}")
    return _result(work / "xtbopt.xyz", molecule)


def _molclus_settings(template, xtb, arguments):
    if any(character in xtb for character in ('"', "\r", "\n")):
        raise ValueError("xTB path cannot contain quotes or line breaks in a Molclus configuration")
    directive = r'(^[ \t]*{name}[ \t]*=[ \t]*)(?:"[^"\n]*"|[^\n]*?)([ \t]*(?://[^\n]*)?$)'
    pattern = re.compile(directive.format(name="xtb_arg"), re.M | re.I)
    content, count = pattern.subn(lambda match: f'{match[1]}"{" ".join(arguments)}"{match[2]}', template)
    if count != 1:
        raise ValueError("Molclus settings template must have exactly one xtb_arg directive")
    xtb_path = re.compile(directive.format(name="xtb_path"), re.M | re.I)
    content, count = xtb_path.subn(lambda match: f'{match[1]}"{Path(xtb).as_posix()}"{match[2]}', content)
    if count > 1:
        raise ValueError("Molclus settings template has duplicate xtb_path directives")
    engine = re.search(r"^[ \t]*i(?:g)?prog[ \t]*=[ \t]*(\d+)", content, re.M | re.I)
    if engine is not None and int(engine[1]) != 4:
        raise ValueError("Molclus settings template must select xTB (iprog=4)")
    return content


def search_conformers(molecule, *, settings, charge=0, unpaired_electrons=0, constraints=(),
                      force_constant=5.0, xtb="xtb", molclus="molclus", isostat="isostat",
                      work_root=None) -> ConformerResult:
    programs = [executable(program) for program in (xtb, molclus, isostat)]
    arguments = _xtb_args(charge, unpaired_electrons)
    constraints = tuple(constraints)
    md_control = _control(molecule, constraints, force_constant, md=True)
    opt_control = _control(molecule, constraints, force_constant)
    opt_arguments = arguments + (["--input", "opt.inp"] if constraints or any(a.fixed for a in molecule.atoms) else [])
    template = Path(settings).read_text(encoding="utf-8-sig")
    configured = _molclus_settings(template, programs[0], opt_arguments)

    work = _workdir(work_root)
    write_xyz(work / "input.xyz", molecule)
    (work / "md.inp").write_text(md_control, encoding="utf-8")
    (work / "opt.inp").write_text(opt_control, encoding="utf-8")
    (work / "settings.ini").write_text(configured, encoding="utf-8")
    run_tool([programs[0], "input.xyz", *arguments, "--input", "md.inp", "--omd", "--norestart"],
             cwd=work, log=work / "xtb-md.log")
    shutil.copyfile(required_output(work / "xtb.trj"), work / "traj.xyz")
    env = os.environ.copy()
    env["PATH"] = str(Path(programs[0]).parent) + os.pathsep + env.get("PATH", "")
    run_tool([programs[1]], cwd=work, log=work / "molclus.log", env=env)
    required_output(work / "isomers.xyz")
    run_tool([programs[2]], cwd=work, input_text="\n0.5\n0.5\n\n\n", log=work / "isostat.log")
    result = _result(work / "cluster.xyz", molecule)
    write_xyz(work / "final.xyz", result.molecule)
    return result
