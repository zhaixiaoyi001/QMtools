"""
change_atom_num.py - example for adjusting atom numbering in molecules
using constructor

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


from constructor import *
import os

input = './PdII'
output = './output'

files = os.listdir(input)

for file in files:
    mol, chrg, multi, _ = readlog(os.path.join(input, file))
    for atom in mol.atomlist:
        if atom.element == 'P':
            mol.atomlist.pop(mol.atomlist.index(atom))
            mol.atomlist.insert(0, atom)
    for atom in mol.atomlist:
        if atom.element == 'Pd':
            mol.atomlist.pop(mol.atomlist.index(atom))
            mol.atomlist.insert(1, atom)
    for atom in mol.atomlist:
        if atom.element == 'Cl':
            mol.atomlist.pop(mol.atomlist.index(atom))
            mol.atomlist.insert(3, atom)
    outgjf_opt(output, file[:-4], 0, 1, mol)