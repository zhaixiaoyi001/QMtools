"""
thermochemistry.py - Shermo thermal corrections and Gaussian single-point energies.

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

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from enum import Enum
import math
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

from ._external import ExternalToolError, executable, run_tool
from .formats import NUMBER, parse_number
from .gaussian import read_scf_energy

HARTREE_TO_KCAL_MOL = 627.51

_FIELDS = {
    "zpe": (r"Zero[\s-]+point energy\s*\(ZPE\)", r"a\.\s*u\.|hartrees?|E[hH]\b"),
    "u": (r"Thermal correction to U", r"a\.\s*u\.|hartrees?|E[hH]\b"),
    "h": (r"Thermal correction to H", r"a\.\s*u\.|hartrees?|E[hH]\b"),
    "g": (r"Thermal correction to G", r"a\.\s*u\.|hartrees?|E[hH]\b"),
    "entropy": (r"Total S", r"J\s*/\s*mol\s*/\s*K\b"),
}
_FIELD_PATTERNS = {
    name: re.compile(rf"^\s*{label}\s*:[^\n]*?(?<!\S)({NUMBER})\s*(?:{unit})", re.I | re.M)
    for name, (label, unit) in _FIELDS.items()
}


class PressurePolicy(str, Enum):
    UNIFORM = "uniform"
    LEGACY_SOLUTION = "legacy-solution"


@dataclass(frozen=True, slots=True)
class ThermalOptions:
    policy: PressurePolicy
    scale_zpe: float = 0.983
    temperature_k: float = 298.15
    pressure_atm: float = 1.0

    def __post_init__(self):
        object.__setattr__(self, "policy", PressurePolicy(self.policy))
        for name in ("scale_zpe", "temperature_k", "pressure_atm"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be positive and finite")
            object.__setattr__(self, name, value)

    def for_species(self, species):
        if self.policy is PressurePolicy.LEGACY_SOLUTION and species != "CO":
            return 1.0, 1.89 / HARTREE_TO_KCAL_MOL
        return self.pressure_atm, 0.0


@dataclass(frozen=True, slots=True)
class ThermalCorrections:
    zpe: float
    u: float
    h: float
    g: float
    entropy: float


@dataclass(frozen=True, slots=True)
class ThermalResult:
    species: str
    zpe: float
    u: float
    h: float
    g: float
    entropy: float
    electronic_energy: float


def parse_shermo_output(output, *, source="Shermo output") -> ThermalCorrections:
    values = {}
    for name, pattern in _FIELD_PATTERNS.items():
        matches = pattern.findall(output)
        if len(matches) != 1:
            problem = "missing" if not matches else "ambiguous"
            raise ValueError(f"{source}: {problem} Shermo field {_FIELDS[name][0]}")
        values[name] = parse_number(matches[0])
    return ThermalCorrections(**values)


def shermo_corrections(path, options, *, pressure_atm=None, shermo="Shermo"):
    path = Path(path).resolve(strict=True)
    program = executable(shermo)
    pressure = options.pressure_atm if pressure_atm is None else pressure_atm
    with TemporaryDirectory(prefix="qmtools-shermo-") as work:
        local = Path(work) / path.name
        shutil.copyfile(path, local)
        output = run_tool(
            [program, local.name, "-sclZPE", str(options.scale_zpe), "-T", str(options.temperature_k),
             "-P", str(pressure), "-ilowfreq", "2"],
            cwd=work,
        )
    return parse_shermo_output(output, source=str(path))


def calculate_thermal(species, frequency_log, single_point_log, options, *, shermo="Shermo") -> ThermalResult:
    pressure, offset = options.for_species(species)
    try:
        energy = read_scf_energy(single_point_log)
        data = shermo_corrections(frequency_log, options, pressure_atm=pressure, shermo=shermo)
    except (OSError, ValueError, ExternalToolError) as error:
        raise ExternalToolError(f"{species} (frequency {frequency_log}, single-point {single_point_log}): {error}") from error
    return ThermalResult(species, energy + data.zpe, energy + data.u, energy + data.h,
                         energy + data.g + offset, data.entropy, energy)


def match_logs(folder, species, *, prefix="") -> dict[str, Path]:
    folder = Path(folder)
    names = sorted(set(species), key=lambda name: (-len(name), name))
    if not names:
        return {}
    plain = re.compile(r"^(" + "|".join(map(re.escape, names)) + r")(?=$|[._\s-])")
    matches = {name: [] for name in names}
    for file in sorted(folder.iterdir()):
        if file.is_file() and file.suffix.lower() in {".log", ".out"}:
            match = plain.match(file.stem)
            if match is None and prefix and file.stem.startswith(prefix):
                match = plain.match(file.stem[len(prefix):])
            if match:
                matches[match[1]].append(file)
    for name, files in matches.items():
        if len(files) != 1:
            problem = "missing" if not files else "ambiguous"
            candidates = ", ".join(path.name for path in files)
            raise ValueError(f"{folder}: {problem} Gaussian log for {name}" + (f" ({candidates})" if candidates else ""))
    return {name: paths[0] for name, paths in matches.items()}


def calculate_thermochemistry(frequency_logs, single_point_logs, options, *, shermo="Shermo", workers=1):
    if set(frequency_logs) != set(single_point_logs):
        raise ValueError("Frequency and single-point log mappings must contain the same species")
    if workers < 1:
        raise ValueError("Worker count must be positive")
    species = sorted(frequency_logs)

    def calculate(name):
        return calculate_thermal(name, frequency_logs[name], single_point_logs[name], options, shermo=shermo)

    if workers == 1:
        return {name: calculate(name) for name in species}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return dict(zip(species, pool.map(calculate, species)))
