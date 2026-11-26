"""
gaussian.py - Streaming Gaussian log analysis and Gaussian optimization inputs.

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
from pathlib import Path
import math
import re

from ._files import write_text
from .formats import DEFAULT_OPT_ROUTE, GaussianInput, NUMBER, StructureFormatError, _gjf_text, parse_number
from .model import Atom, Molecule, element_symbol

SCF = re.compile(rf"\bSCF Done:\s+E\([^)]+\)\s*=\s*({NUMBER})(?=\s|$)")
CHARGE_SPIN = re.compile(r"\bCharge\s*=\s*([+-]?\d+)\s+Multiplicity\s*=\s*(\d+)")
ORIENTATION = re.compile(r"\s*(?:Standard|Input|Z-Matrix) orientation:\s*$", re.I)
FREQUENCIES = re.compile(r"^\s*(?:Frequencies|虚频)\s*-{2,}\s*(.*)$", re.I)
MEMORY_FAILURE = re.compile(r"PrsmSu:\s*requested number of processors reduced to|vectors produced by pass", re.I)
_NORMAL = re.compile(r"^\s*Normal termination of Gaussian", re.I)
_ERROR = re.compile(r"^\s*Error termination (?:via|request processed|of Gaussian)", re.I)
_NEW_JOB = re.compile(r"Link1:\s*Proceeding to internal job step number|^\s*Entering Gaussian System", re.I)
_NATOMS = re.compile(r"^\s*NAtoms=\s*(\d+)")
_ROW = re.compile(rf"\s*(\d+)\s+(-?\d+)\s+-?\d+\s+({NUMBER})\s+({NUMBER})\s+({NUMBER})\s*$")
_DASHES = re.compile(r"\s*-{5,}\s*$")


@dataclass(frozen=True, slots=True)
class Displacement:
    atom_index: int
    atomic_number: int
    xyz: tuple[float, float, float]

    @property
    def magnitude(self):
        return math.hypot(*self.xyz)


@dataclass(frozen=True, slots=True)
class GaussianLog:
    path: Path
    status: str
    charge: int | None
    multiplicity: int | None
    molecule: Molecule | None
    scf_energy: float | None
    frequencies: tuple[float, ...]
    imaginary_count: int | None
    imaginary_displacements: tuple[Displacement, ...]
    memory_error: bool = False

    def require_molecule(self) -> Molecule:
        if self.molecule is None:
            raise StructureFormatError(f"{self.path}: no complete Cartesian orientation in the final Gaussian job")
        return self.molecule

    @property
    def most_negative_frequency(self) -> float | None:
        return min((freq for freq in self.frequencies if freq < 0), default=None)

    def transition_atoms(self, count=2) -> tuple[Displacement, ...]:
        if count < 1:
            raise ValueError("Displacement count must be positive")
        if self.most_negative_frequency is None:
            raise StructureFormatError(f"{self.path}: no negative frequency in the final frequency analysis")
        if len(self.imaginary_displacements) < count:
            raise StructureFormatError(f"{self.path}: insufficient displacement data for the most negative mode")
        molecule = self.require_molecule()
        if len(self.imaginary_displacements) != len(molecule) or any(
            molecule.atoms[row.atom_index].element != element_symbol(row.atomic_number)
            for row in self.imaginary_displacements
        ):
            raise StructureFormatError(f"{self.path}: vibration atoms do not match the final geometry")
        return tuple(sorted(self.imaginary_displacements, key=lambda row: (-row.magnitude, row.atom_index))[:count])


class _Orientation:
    def __init__(self):
        self.separators = 0
        self.rows = []
        self.valid = True

    def feed(self, line):
        if _DASHES.fullmatch(line):
            self.separators += 1
            return self.separators == 3
        if self.separators == 2 and self.valid:
            row = _ROW.fullmatch(line)
            if row is None or int(row[1]) != len(self.rows) + 1 or not 1 <= int(row[2]) <= 118:
                self.valid = False
            else:
                self.rows.append(Atom(element_symbol(int(row[2])), tuple(map(parse_number, row.groups()[2:]))))
        return False


class _FrequencyBlock:
    def __init__(self, frequencies):
        self.frequencies = frequencies
        self.lowest = min(frequencies)
        self.column = frequencies.index(self.lowest)
        self.rows = []
        self.reading = False
        self.closed = False

    def feed(self, line):
        if self.closed or self.lowest >= 0:
            return
        if re.match(r"^\s*Atom\s+AN\s+X\s+Y\s+Z", line):
            self.reading = True
            return
        if self.reading:
            columns = line.split()
            if (len(columns) == 2 + 3 * len(self.frequencies)
                and columns[0].isdigit() and int(columns[0]) == len(self.rows) + 1
                and columns[1].isdigit() and 1 <= int(columns[1]) <= 118
                and all(re.fullmatch(NUMBER, value) for value in columns[2:])):
                start = 2 + 3 * self.column
                self.rows.append(Displacement(len(self.rows), int(columns[1]),
                                              tuple(map(parse_number, columns[start:start + 3]))))
            else:
                self.closed = True


class _Job:
    def __init__(self):
        self.status = "unfinished"
        self.charge = self.multiplicity = self.atom_count = self.energy = self.archive_count = None
        self.geometry = None
        self.memory_error = False
        self.orientation = None
        self.reset_frequencies()

    def reset_frequencies(self):
        self.frequencies = []
        self.lowest = None
        self.mode = ()
        self.block = None
        self.archive_count = None

    def finish_frequency_block(self):
        if self.block is None or self.block.lowest >= 0:
            return
        if self.lowest is None or self.block.lowest < self.lowest:
            self.lowest = self.block.lowest
            self.mode = tuple(self.block.rows)
        elif self.block.lowest == self.lowest and not self.mode:
            self.mode = tuple(self.block.rows)

    def feed(self, line):
        if _NORMAL.search(line):
            self.status = "normal"
        elif _ERROR.search(line):
            self.status = "error"
        if MEMORY_FAILURE.search(line):
            self.memory_error = True
        if match := CHARGE_SPIN.search(line):
            self.charge, self.multiplicity = map(int, match.groups())
        if match := _NATOMS.search(line):
            self.atom_count = int(match[1])
        if match := SCF.search(line):
            self.energy = parse_number(match[1])
        if match := re.search(r"\bNImag\s*=\s*(\d+)", line):
            self.archive_count = int(match[1])

        if ORIENTATION.fullmatch(line):
            self.orientation = _Orientation()
        elif self.orientation is not None and self.orientation.feed(line):
            table = self.orientation
            if table.valid and table.rows and (self.atom_count is None or len(table.rows) == self.atom_count):
                self.geometry = tuple(table.rows)
            self.orientation = None

        if "harmonic frequencies" in line.lower() and not line.lstrip().lower().startswith("anharmonic"):
            self.reset_frequencies()
        elif match := FREQUENCIES.match(line):
            self.finish_frequency_block()
            columns = match[1].split()
            if columns and all(re.fullmatch(NUMBER, value) for value in columns):
                values = tuple(map(parse_number, columns))
                self.frequencies.extend(values)
                self.block = _FrequencyBlock(values)
            else:
                self.block = None
        elif self.block is not None:
            self.block.feed(line)


def read_gaussian_log(path) -> GaussianLog:
    """Read the final job and its last complete orientation in a single pass."""
    path = Path(path)
    job = _Job()
    with path.open(encoding="utf-8-sig", errors="replace") as stream:
        for line in stream:
            if _NEW_JOB.search(line):
                job = _Job()
            else:
                job.feed(line)
    job.finish_frequency_block()
    molecule = Molecule(job.geometry) if job.geometry else None
    count = sum(value < 0 for value in job.frequencies) if job.frequencies else job.archive_count
    return GaussianLog(path, job.status, job.charge, job.multiplicity, molecule, job.energy,
                       tuple(job.frequencies), count, job.mode, job.memory_error)


def read_scf_energy(path) -> float:
    """Read the last explicitly reported SCF energy in Hartree."""
    energy = None
    with Path(path).open(encoding="utf-8-sig", errors="replace") as stream:
        for line in stream:
            if match := SCF.search(line):
                energy = parse_number(match[1])
    if energy is None:
        raise StructureFormatError(f"{path}: no SCF Done energy")
    return energy


def _resource_directives(checkpoint, processors, memory):
    if processors < 1:
        raise ValueError("Gaussian processor count must be positive")
    return (f"%chk={checkpoint}", f"%nproc={processors}", f"%mem={memory}")


def write_optimization(path, molecule, charge, multiplicity, *, distance=None, processors=48, memory="192GB"):
    """Write optimization input and optionally a checkpoint-based constrained restart."""
    path = Path(path)
    checkpoint = f"{path.stem}.chk"
    directives = _resource_directives(checkpoint, processors, memory)
    if distance is None:
        data = GaussianInput(molecule, charge, multiplicity, DEFAULT_OPT_ROUTE, path.stem, directives)
        write_text(path, _gjf_text(data))
        return (path,)

    first, second = map(molecule._index, distance)
    if first == second:
        raise ValueError("A distance constraint requires two distinct atoms")
    constraint = f"B {first + 1} {second + 1} F"
    route = "#p wB97XD/def2SVP opt=(modredundant,maxcyc=120) freq int=superfine"
    data = GaussianInput(molecule, charge, multiplicity, route, path.stem, directives, constraint)
    primary = path.with_name(f"{path.stem}-ropt.gjf")
    restart = path.parent / "Conv" / f"{path.stem}-ropt-2.gjf"
    restart_route = "#p wB97XD/def2SVP opt=(modredundant,maxstep=3,notrust) freq guess=read geom=allcheck int=superfine"
    for target in (primary, restart):
        if target.exists() or target.is_symlink():
            raise FileExistsError(target)
    restart.parent.mkdir(exist_ok=True)
    write_text(primary, _gjf_text(data))
    header = "\n".join((*directives, restart_route))
    write_text(restart, f"{header}\n\n{constraint}\n\n")
    return primary, restart
