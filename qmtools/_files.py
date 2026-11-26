"""
_files.py - File output helpers shared by library writers and batch commands.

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
from tempfile import TemporaryDirectory


def move_new(source, target):
    """Publish a completed file without replacing an existing destination."""
    if os.name == "nt":
        source.rename(target)
    else:
        os.link(source, target)
        source.unlink()


def write_text(path, content, *, overwrite=False):
    path = Path(path)
    with TemporaryDirectory(prefix=".qmtools-", dir=path.parent) as directory:
        temporary = Path(directory) / path.name
        temporary.write_text(content, encoding="utf-8", newline="\n")
        if overwrite:
            temporary.replace(path)
        else:
            move_new(temporary, path)
