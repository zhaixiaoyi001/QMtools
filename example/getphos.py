"""
getphos.py - example for getting phosphorus ligands from Pd complexes (Gaussian gjf file)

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


input_path = './gjf/'
output_path = './output/'
files = os.listdir(input_path)

for file in files:
    mol = readgjf(input_path+file)
    Pd_index = mol.get_atom_index('Pd')
    if len(Pd_index) == 0:
        break
    else:
        P_index = mol.get_atom_index('P')
        mol.del_bonds_by_index(P_index[0], Pd_index[0])
        mol.del_bonds_by_index(P_index[1], Pd_index[0])
        new_mol = mol.get_mol_fragment(P_index[0])
        outgjf_opt(output_path, file[:-4], 0, 1, new_mol)






