"""
replaceNi.py - example for replace Pd to Ni of Pd complexes (Gaussian gjf file)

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
import conformer
import os


input_path = './model_Ni/'
output_path = './output/'
conf_path = './conf/'
files = os.listdir(input_path)


for file in files:
    full_path = os.path.join(input_path, file)
    if not os.path.isfile(full_path):
        continue
    if file[0:2] != 'TS':
        mol, charge, multi, _ = readlog(input_path+file)
        mol_Pd_index = mol.get_atom_index('Pd')
        if len(mol_Pd_index) == 0:
            continue
        mol.atomlist[mol_Pd_index[0]].element = 'Ni'
        new_mol = conformer.conf_search(conf_path, file[:-4], mol, charge)
        outgjf_opt(output_path, file[:-4], charge, multi, new_mol)
    else:
        mol, charge, multi, img = readlog(input_path + file, True)
        mol_Pd_index = mol.get_atom_index('Pd')
        if len(mol_Pd_index) == 0:
            continue
        mol.atomlist[mol_Pd_index[0]].element = 'Ni'
        new_mol = conformer.conf_search(conf_path, file[:-4], mol, charge)
        outgjf_ropt(output_path, file[:-4], charge, multi, new_mol)

