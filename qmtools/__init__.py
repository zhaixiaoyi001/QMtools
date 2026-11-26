"""
__init__.py - Cartesian molecular structure and quantum chemistry workflows.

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

from .formats import GaussianInput, StructureFormatError, XYZFrame, iter_xyz, read_gjf, read_xyz, write_gjf, write_xyz
from .gaussian import GaussianLog, read_gaussian_log, read_scf_energy, write_optimization
from .model import Atom, Molecule, ReplacementResult, replace_bidentate, replace_group, replace_two_with_one

__all__ = [
    "Atom", "Molecule", "ReplacementResult", "GaussianInput", "GaussianLog",
    "StructureFormatError", "XYZFrame", "read_gjf", "write_gjf", "read_xyz",
    "iter_xyz", "write_xyz", "read_gaussian_log", "read_scf_energy", "write_optimization",
    "replace_group", "replace_two_with_one", "replace_bidentate",
]
