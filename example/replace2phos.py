"""
replace2phos.py - example for replace one bidentate phosphine ligand to another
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


input_path = './model_cyclo2/'
output_path = './output/'
files = os.listdir(input_path)

phos, _, _ = readgjf('dppx.gjf')
phos_index = phos.get_atom_index('P')


for file in files:
    full_path = os.path.join(input_path, file)
    if not os.path.isfile(full_path):
        continue
    if file[0:2] != 'TS':
        mol, charge, multi, _ = readlog(input_path+file)
        mol_Pd_index = mol.get_atom_index('Pd')
        mol_phos_index = mol.get_atom_index('P')
        if len(mol_Pd_index) == 0:
            continue
        if len(mol_phos_index) != 2:
            continue
        mol, _ = mol.replace_group_2_2(mol_Pd_index[0], mol_phos_index[0], mol_phos_index[1],
                                            2.4, 2.4, phos, phos_index[0], phos_index[1])
        outgjf_opt(output_path, file[:-4], charge, multi, mol)
    else:
        mol, charge, multi, img = readlog(input_path + file, True)
        mol_Pd_index = mol.get_atom_index('Pd')
        mol_phos_index = mol.get_atom_index('P')
        if len(mol_Pd_index) == 0:
            continue
        if len(mol_phos_index) != 2:
            continue
        mol, _ = mol.replace_group_2_2(mol_Pd_index[0], mol_phos_index[0], mol_phos_index[1],
                                            2.4, 2.4, phos, phos_index[0], phos_index[1])
        outgjf_ropt(output_path, file[:-4], charge, multi, mol)

