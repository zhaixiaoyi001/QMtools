"""
_workflows.py - Shared argument parsing for the structural examples.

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
from dataclasses import replace
from pathlib import Path

from qmtools import (
    Molecule, read_gaussian_log, read_gjf, read_xyz, replace_bidentate, replace_group,
    replace_two_with_one, write_optimization,
)
from qmtools.conformer import DistanceConstraint, optimize_xtb, search_conformers


def input_files(path, suffixes):
    if path.is_file() and path.suffix.lower() in suffixes:
        return (path,)
    if path.is_dir():
        files = tuple(file for file in sorted(path.iterdir()) if file.is_file() and file.suffix.lower() in suffixes)
        if files:
            return files
    raise ValueError(f"{path}: expected an input file or a directory containing {', '.join(suffixes)}")


def settings(parser, *, molclus=False):
    parser.add_argument("--xtb", default="xtb")
    parser.add_argument("--work-root", type=Path)
    if molclus:
        parser.add_argument("--settings", type=Path, required=True, help="Molclus settings.ini template")
        parser.add_argument("--molclus", default="molclus")
        parser.add_argument("--isostat", default="isostat")


def optimize(molecule, charge, multiplicity, options, *, constraints=(), search=False):
    params = dict(charge=charge, unpaired_electrons=multiplicity - 1,
                  constraints=constraints, xtb=options.xtb, work_root=options.work_root)
    if search:
        return search_conformers(molecule, settings=options.settings, molclus=options.molclus,
                                 isostat=options.isostat, **params).molecule
    return optimize_xtb(molecule, **params).molecule


def conformer_example(mode):
    parser = argparse.ArgumentParser(description="Optimize an xTB structure or search its conformers")
    parser.add_argument("input", type=Path, help="GJF file or directory")
    parser.add_argument("output", type=Path, help="Output directory")
    settings(parser, molclus=mode != "optimization")
    if mode != "search":
        parser.add_argument("--atoms", nargs=2, type=int, default=(1, 2), help="One-based distance indices")
        parser.add_argument("--length", type=float, default=3.26, help="Target distance in angstroms")
    options = parser.parse_args()
    constraints = ()
    if mode != "search":
        first, second = options.atoms
        constraints = (DistanceConstraint(first - 1, second - 1, options.length),)
    sources = input_files(options.input, (".gjf", ".com"))
    options.output.mkdir(parents=True, exist_ok=True)
    for path in sources:
        data = read_gjf(path)
        molecule = optimize(data.molecule, data.charge, data.multiplicity, options,
                            constraints=constraints, search=mode != "optimization")
        write_optimization(options.output / f"{path.stem}.gjf", molecule, data.charge, data.multiplicity)


def one_index(molecule, element):
    matches = molecule.indices(element)
    if len(matches) != 1:
        raise ValueError(f"Expected one {element} atom, found {len(matches)}")
    return matches[0]


def bonded(molecule, anchor, element, *, count):
    indices = tuple(i for i in molecule.neighbors(anchor) if molecule.atoms[i].element == element)
    if len(indices) != count:
        raise ValueError(f"Expected {count} {element} neighbors of atom {anchor + 1}, found {len(indices)}")
    return indices


def read_ligand(path):
    return read_xyz(path) if path.suffix.lower() == ".xyz" else read_gjf(path).molecule


def _replace_boron(molecule, group, pair, length):
    active = {i: i for i in range(len(molecule))}
    pairs = [(bonded(molecule, boron, "O", count=1)[0], boron) for boron in molecule.indices("B")]
    if not pairs:
        raise ValueError("Expected at least one B-O group")
    for anchor, leaving in pairs:
        result = replace_group(molecule, active[anchor], active[leaving], group, one_index(group, "B"), length)
        active = {old: result.index_map[current] for old, current in active.items()
                  if result.index_map[current] is not None}
        molecule = result.molecule
    return molecule, tuple(active[i] for i in pair)


def _log_workflow(mode, options):
    sources = input_files(options.input, (".log", ".out"))
    ligand = read_ligand(options.ligand) if mode in {"phosphines", "boron"} else None
    options.output.mkdir(parents=True, exist_ok=True)
    for path in sources:
        log = read_gaussian_log(path)
        molecule = log.require_molecule()
        charge, multiplicity = log.charge, log.multiplicity
        if charge is None or multiplicity is None:
            raise ValueError(f"{path}: missing charge or multiplicity")
        pair = ()
        if mode != "reorder" and path.name.startswith("TS"):
            pair = tuple(row.atom_index for row in log.transition_atoms())
        if mode == "phosphines":
            pd = one_index(molecule, "Pd")
            result = replace_bidentate(molecule, pd, bonded(molecule, pd, "P", count=2),
                                       ligand, ligand.indices("P"), options.lengths)
            mapped = tuple(result.index_map[i] for i in pair)
            if None in mapped:
                raise ValueError(f"{path}: replacement removed an atom required for the transition-state constraint")
            print(f"{path.name} Pd-P distances {result.actual_lengths}, RMSD {result.rmsd:.4f} angstroms")
            molecule, pair = result.molecule, mapped
        elif mode == "boron":
            molecule, pair = _replace_boron(molecule, ligand, pair, options.length)
        elif mode == "nickel":
            atoms = list(molecule.atoms)
            pd = one_index(molecule, "Pd")
            atoms[pd] = replace(atoms[pd], element="Ni")
            molecule = Molecule(atoms)
            constraints = (DistanceConstraint(*pair),) if pair else ()
            molecule = optimize(molecule, charge, multiplicity, options, constraints=constraints, search=True)
        else:
            ordering = list(range(len(molecule)))
            for element, position in (("P", 0), ("Pd", 1), ("Cl", 3)):
                selected = molecule.indices(element)
                for i in selected:
                    ordering.remove(i)
                ordering[position:position] = selected
            molecule = molecule.subset(ordering)
        write_optimization(options.output / f"{path.stem}.gjf", molecule, charge, multiplicity,
                           distance=pair or None)


def log_example(mode):
    parser = argparse.ArgumentParser(description=f"Gaussian log structural workflow: {mode}")
    parser.add_argument("input", type=Path, help="Gaussian log or directory")
    parser.add_argument("output", type=Path, help="Output directory")
    if mode in {"phosphines", "boron"}:
        parser.add_argument("--ligand", type=Path, required=True, help="GJF or XYZ ligand structure")
    if mode == "phosphines":
        parser.add_argument("--lengths", type=float, nargs=2, default=(2.4, 2.4))
    elif mode == "boron":
        parser.add_argument("--length", type=float, default=1.45)
    elif mode == "nickel":
        settings(parser, molclus=True)
    _log_workflow(mode, parser.parse_args())


def complex_example(mode):
    parser = argparse.ArgumentParser(description=f"Gaussian input structural workflow: {mode}")
    parser.add_argument("input", type=Path, help="GJF file or directory")
    parser.add_argument("output", type=Path, help="Output directory")
    parser.add_argument("--charge", type=int, default=1 if mode == "hydride" else 0)
    parser.add_argument("--multiplicity", type=int, default=1)
    if mode in {"carbonyl", "hydride"}:
        parser.add_argument("--co", type=Path, required=True)
    if mode == "hydride":
        parser.add_argument("--hydrogen", type=Path, required=True)
    options = parser.parse_args()
    co = read_ligand(options.co) if mode in {"carbonyl", "hydride"} else None
    hydrogen = read_ligand(options.hydrogen) if mode == "hydride" else None
    sources = input_files(options.input, (".com", ".gjf"))
    options.output.mkdir(parents=True, exist_ok=True)
    for path in sources:
        molecule = read_gjf(path).molecule
        pd = one_index(molecule, "Pd")
        if mode == "ligand":
            donors = bonded(molecule, pd, "P", count=2)
            output = molecule.without_bonds((pd, donor) for donor in donors).fragment(donors[0])
        elif mode == "carbonyl":
            leaving = bonded(molecule, pd, "Cl", count=2)
            output = replace_two_with_one(molecule, pd, leaving, co, one_index(co, "C"), 1.98).molecule
        else:
            chlorides = bonded(molecule, pd, "Cl", count=2)
            co_added = replace_group(molecule, pd, chlorides[0], co, one_index(co, "C"), 1.98)
            output = replace_group(co_added.molecule, co_added.index_map[pd], co_added.index_map[chlorides[1]],
                                   hydrogen, one_index(hydrogen, "H"), 1.59).molecule
        write_optimization(options.output / f"{path.stem}.gjf", output, options.charge, options.multiplicity)
