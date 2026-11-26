"""
_external.py - Checked subprocess execution for optional chemistry tools.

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

import os
from pathlib import Path
import shutil
import subprocess


class ExternalToolError(RuntimeError):
    """A required chemistry tool failed or did not produce its output."""


def executable(program):
    program = os.fspath(program)
    found = shutil.which(program)
    if found is None:
        raise ExternalToolError(f"Executable not found: {program}")
    return str(Path(found).resolve())


def run_tool(command, *, cwd, input_text=None, log=None, env=None):
    options = dict(cwd=cwd, input=input_text, text=True, encoding="utf-8", errors="replace", env=env)
    if log is None:
        result = subprocess.run(command, capture_output=True, **options)
        detail = (result.stderr or result.stdout).strip()[-2000:]
    else:
        with Path(log).open("w", encoding="utf-8") as stream:
            result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, **options)
        detail = f"see {log}"
    if result.returncode:
        raise ExternalToolError(f"{command[0]} failed in {cwd} (exit {result.returncode}): {detail}")
    return result.stdout


def required_output(path):
    if not path.is_file() or not path.stat().st_size:
        raise ExternalToolError(f"Expected nonempty output: {path}")
    return path
