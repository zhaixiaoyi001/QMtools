"""
replaceNi.py - example for dealing with Shermo results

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

import argparse
import csv
from pathlib import Path

from qmtools.formats import parse_number


def read_shermo_table(path):
    with path.open(encoding="utf-8-sig") as stream:
        for line_number, line in enumerate(stream, 1):
            if not line.strip():
                continue
            fields = line.rsplit(maxsplit=2)
            if len(fields) != 3 or fields[2].lower() not in {"a.u.", "hartree", "eh"}:
                raise ValueError(f"{path}:{line_number}: expected filename, free energy and Hartree unit")
            yield Path(fields[0]).stem, parse_number(fields[1])


def read_csv_table(path):
    energies = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream)
        if not {"file_name", "free_energy"}.issubset(rows.fieldnames or ()):
            raise ValueError(f"{path}: expected file_name and free_energy columns")
        for row in rows:
            name = row["file_name"]
            if name in energies:
                raise ValueError(f"{path}: duplicate row for {name}")
            energies[name] = parse_number(row["free_energy"])
    return energies


def main():
    parser = argparse.ArgumentParser(description="Convert or join Shermo free energy tables")
    subparsers = parser.add_subparsers(dest="command", required=True)
    convert = subparsers.add_parser("convert")
    convert.add_argument("input", type=Path)
    convert.add_argument("output", type=Path)
    merge = subparsers.add_parser("merge")
    merge.add_argument("left", type=Path)
    merge.add_argument("right", type=Path)
    merge.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "convert":
        header = ("file_name", "free_energy")
        rows = list(read_shermo_table(args.input))
    else:
        left, right = read_csv_table(args.left), read_csv_table(args.right)
        header = ("file_name", "free_energy_left", "free_energy_right")
        rows = [(name, value, right[name]) for name, value in left.items() if name in right]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


if __name__ == "__main__":
    main()
