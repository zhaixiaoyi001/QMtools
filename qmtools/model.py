"""
model.py - Immutable Cartesian molecules and distance-based molecular graphs.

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

from dataclasses import dataclass, field
from operator import index

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from .radii import RADDI

ELEMENTS = tuple(
    ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
     "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te "
     "I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os "
     "Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm "
     "Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
)


def element_symbol(atomic_number: int) -> str:
    if not 1 <= atomic_number <= len(ELEMENTS):
        raise ValueError(f"Unsupported atomic number {atomic_number}")
    return ELEMENTS[atomic_number - 1]


@dataclass(frozen=True, slots=True)
class Atom:
    element: str
    xyz: tuple[float, float, float]
    fixed: bool = False

    def __post_init__(self):
        symbol = self.element.strip().capitalize()
        if symbol not in ELEMENTS:
            raise ValueError(f"Unknown element {self.element!r}")
        xyz = np.asarray(self.xyz, dtype=float)
        if xyz.shape != (3,) or not np.isfinite(xyz).all():
            raise ValueError("An atom needs three finite Cartesian coordinates")
        object.__setattr__(self, "element", symbol)
        object.__setattr__(self, "xyz", tuple(map(float, xyz)))
        object.__setattr__(self, "fixed", bool(self.fixed))


def _infer_bonds(atoms):
    if len(atoms) < 2:
        return ()
    missing = sorted({atom.element for atom in atoms if atom.element not in RADDI})
    if missing:
        raise ValueError(f"No covalent radius for {', '.join(missing)}. Supply explicit bonds.")
    xyz = np.asarray([atom.xyz for atom in atoms])
    radii = np.asarray([RADDI[atom.element] for atom in atoms])
    search_radius = np.nextafter(2 * radii.max() * 1.15, np.inf)
    pairs = cKDTree(xyz).query_pairs(search_radius, output_type="ndarray")
    first, second = pairs.T
    distances = np.linalg.norm(xyz[first] - xyz[second], axis=1)
    return pairs[distances < (radii[first] + radii[second]) * 1.15]


@dataclass(frozen=True, slots=True, init=False)
class Molecule:
    atoms: tuple[Atom, ...]
    bonds: tuple[tuple[int, int], ...]
    _adjacency: tuple[tuple[int, ...], ...] = field(repr=False, compare=False)

    def __init__(self, atoms, bonds=None):
        atoms = tuple(atoms)
        if any(not isinstance(atom, Atom) for atom in atoms):
            raise TypeError("Molecule atoms must be Atom instances")
        object.__setattr__(self, "atoms", atoms)
        edges = set()
        for i, j in _infer_bonds(atoms) if bonds is None else bonds:
            i, j = self._index(i), self._index(j)
            if i == j:
                raise ValueError(f"Self bond at atom {i}")
            edges.add((min(i, j), max(i, j)))
        bonds = tuple(sorted(edges))
        adjacency = [[] for _ in atoms]
        for i, j in bonds:
            adjacency[i].append(j)
            adjacency[j].append(i)
        object.__setattr__(self, "bonds", bonds)
        object.__setattr__(self, "_adjacency", tuple(tuple(row) for row in adjacency))

    def __len__(self):
        return len(self.atoms)

    def _index(self, atom_index):
        if isinstance(atom_index, (bool, np.bool_)):
            raise TypeError("Atom indices must be integers")
        atom_index = index(atom_index)
        if not 0 <= atom_index < len(self):
            raise IndexError(f"Atom index {atom_index} outside molecule of size {len(self)}")
        return atom_index

    def indices(self, element: str) -> tuple[int, ...]:
        return tuple(i for i, atom in enumerate(self.atoms) if atom.element == element.capitalize())

    def neighbors(self, atom_index: int) -> tuple[int, ...]:
        return self._adjacency[self._index(atom_index)]

    def component(self, start: int) -> tuple[int, ...]:
        start = self._index(start)
        reached = {start}
        pending = [start]
        while pending:
            for neighbor in self._adjacency[pending.pop()]:
                if neighbor not in reached:
                    reached.add(neighbor)
                    pending.append(neighbor)
        return tuple(sorted(reached))

    def subset(self, indices) -> "Molecule":
        order = tuple(map(self._index, indices))
        new_index = {old: new for new, old in enumerate(order)}
        if len(new_index) != len(order):
            raise ValueError("Atom indices in a subset must be unique")
        return Molecule(
            (self.atoms[i] for i in order),
            ((new_index[i], new_index[j]) for i, j in self.bonds if i in new_index and j in new_index),
        )

    def fragment(self, start: int) -> "Molecule":
        return self.subset(self.component(start))

    def without_bonds(self, bonds) -> "Molecule":
        unwanted = {tuple(sorted((self._index(i), self._index(j)))) for i, j in bonds}
        missing = unwanted.difference(self.bonds)
        if missing:
            raise ValueError(f"No bond between atom pairs {sorted(missing)}")
        return Molecule(self.atoms, (pair for pair in self.bonds if pair not in unwanted))

    def visualize(self, figsize=(12, 10), show_bonds=True, bond_color="gray", bond_width=2.0, *, show=True):
        import matplotlib.pyplot as plt

        figure, ax = plt.subplots(figsize=figsize, subplot_kw={"projection": "3d"})
        colors = {"C": "gray", "N": "blue", "O": "red", "S": "gold", "P": "purple",
                  "H": "white", "Pd": "orange", "Cl": "green", "Ni": "lime"}
        coords = np.asarray([atom.xyz for atom in self.atoms]).reshape((-1, 3))
        for element in sorted({atom.element for atom in self.atoms}):
            ax.scatter(*coords[list(self.indices(element))].T, label=element,
                       color=colors.get(element), edgecolor="black")
        if show_bonds:
            for i, j in self.bonds:
                ax.plot(*coords[[i, j]].T, color=bond_color, linewidth=bond_width)
        ax.set(xlabel="X (Å)", ylabel="Y (Å)", zlabel="Z (Å)")
        if len(self):
            ax.legend()
            ax.set_box_aspect(np.maximum(np.ptp(coords, axis=0), 1.0))
        if show:
            plt.show()
        return figure, ax


@dataclass(frozen=True, slots=True)
class ReplacementResult:
    molecule: Molecule
    index_map: tuple[int | None, ...]
    donor_indices: tuple[int, ...]
    target_lengths: tuple[float, ...]
    actual_lengths: tuple[float, ...]
    rmsd: float


def _unit(vector, description):
    norm = np.linalg.norm(vector)
    if norm <= 1e-10:
        raise ValueError(f"Cannot determine {description} from a zero-length direction")
    return vector / norm


def _donor_direction(group, donor):
    origin = np.asarray(group.atoms[donor].xyz)
    directions = [
        _unit(np.asarray(group.atoms[i].xyz) - origin, "donor bond direction")
        for i in group.neighbors(donor)
    ]
    return _unit(np.sum(directions, axis=0), "donor direction") if directions else np.array([1., 0., 0.])


def _replace(molecule, anchor, leaving, group, donors, lengths):
    anchor = molecule._index(anchor)
    leaving = tuple(map(molecule._index, leaving))
    donors = tuple(map(group._index, donors))
    lengths = tuple(map(float, lengths))
    if len(set(leaving)) != len(leaving) or len(set(donors)) != len(donors):
        raise ValueError("Leaving atoms and donor atoms must each be distinct")
    if anchor in leaving or any(not np.isfinite(length) or length <= 0 for length in lengths):
        raise ValueError("Use a distinct anchor and positive, finite bond lengths")

    cut = molecule.without_bonds((anchor, atom) for atom in leaving)
    removed = set().union(*(cut.component(atom) for atom in leaving))
    if anchor in removed:
        raise ValueError("Leaving fragment remains connected to the anchor after cutting")
    if len(donors) == 2 and donors[1] not in group.component(donors[0]):
        raise ValueError("Bidentate donor atoms must belong to the same fragment")
    keep = tuple(i for i in range(len(molecule)) if i not in removed)
    retained = cut.subset(keep)
    mapping = dict(zip(keep, range(len(keep))))
    new_donors = tuple(len(keep) + donor for donor in donors)

    origin = np.asarray(molecule.atoms[anchor].xyz)
    directions = [_unit(np.asarray(molecule.atoms[i].xyz) - origin, "anchor bond direction") for i in leaving]
    group_xyz = np.asarray([atom.xyz for atom in group.atoms])
    donor_xyz = group_xyz[list(donors)]
    donor_dirs = np.asarray([_donor_direction(group, donor) for donor in donors])
    if len(donors) == 1:
        direction = _unit(np.sum(directions, axis=0), "direction between leaving bonds")
        rotation, _ = Rotation.align_vectors(direction, donor_dirs[0])
        transformed = rotation.apply(group_xyz - donor_xyz[0]) + origin + direction * lengths[0]
        rmsd = 0.0
    else:
        target_xyz = origin + np.asarray(directions) * np.asarray(lengths)[:, None]
        target = np.stack((target_xyz, target_xyz + directions), axis=1).reshape(4, 3)
        source = np.stack((donor_xyz, donor_xyz + donor_dirs), axis=1).reshape(4, 3)
        source_center, target_center = source.mean(axis=0), target.mean(axis=0)
        source -= source_center
        target -= target_center
        if np.linalg.matrix_rank(source.T @ target) < 2:
            raise ValueError("Bidentate alignment requires two independent reference directions")
        rotation, residual = Rotation.align_vectors(target, source)
        transformed = rotation.apply(group_xyz - source_center) + target_center
        rmsd = float(residual) / 2

    new_atoms = retained.atoms + tuple(Atom(a.element, xyz, a.fixed) for a, xyz in zip(group.atoms, transformed))
    group_edges = tuple((len(keep) + i, len(keep) + j) for i, j in group.bonds)
    new_edges = tuple((mapping[anchor], donor) for donor in new_donors)
    actual = np.linalg.norm(transformed[list(donors)] - origin, axis=1)
    return ReplacementResult(
        Molecule(new_atoms, retained.bonds + group_edges + new_edges),
        tuple(mapping.get(i) for i in range(len(molecule))),
        new_donors, lengths, tuple(map(float, actual)), rmsd,
    )


def replace_group(molecule, anchor, leaving, group, donor, bond_length) -> ReplacementResult:
    """Replace one group with a monodentate ligand."""
    return _replace(molecule, anchor, (leaving,), group, (donor,), (bond_length,))


def replace_two_with_one(molecule, anchor, leaving, group, donor, bond_length) -> ReplacementResult:
    """Attach one donor in the direction between two removed bonds."""
    first, second = leaving
    return _replace(molecule, anchor, (first, second), group, (donor,), (bond_length,))


def replace_bidentate(molecule, anchor, leaving, group, donors, bond_lengths) -> ReplacementResult:
    """Fit a bidentate ligand as a rigid body to two attachment sites."""
    first, second = leaving
    donor_a, donor_b = donors
    length_a, length_b = bond_lengths
    return _replace(molecule, anchor, (first, second), group, (donor_a, donor_b), (length_a, length_b))
