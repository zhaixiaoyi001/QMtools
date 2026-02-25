"""
replace2ClCO.py - example for replace two Cl ligands to one CO ligand 
of Pd complexes (Gaussian gjf file)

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


input_path = './stable'
output_path = './output'
files = os.listdir(input_path)

CO,_,_ = readgjf('CO.gjf')
C_index = CO.get_atom_index('C')


for file in files:
    mol,_,_ = readgjf(os.path.join(input_path, file))
    Pd_index = mol.get_atom_index('Pd')
    if len(Pd_index) == 0:
        break
    else:
        Cl_1_index = mol.get_atom_index('Cl')[0]
        Cl_2_index = mol.get_atom_index('Cl')[1]
        mol_CO = mol.replace_group_2_1(Pd_index[0], Cl_1_index, Cl_2_index, 1.98, CO, C_index[0])
        outgjf_opt(output_path, file[:-4], 0, 1, mol_CO)



