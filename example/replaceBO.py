"""
replaceBO.py - example for replace one boron lewis acid to another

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


input_path = './wwts/'
output_path = './output/'
files = os.listdir(input_path)

Boron, _, _ = readgjf('BF3.gjf')
Boron_index = Boron.get_atom_index('B')


for file in files:
    full_path = os.path.join(input_path, file)
    if not os.path.isfile(full_path):
        continue
    BO_pairs = []
    if file[0:2] != 'TS':
        mol, charge, multi, _ = readlog(input_path+file)
        mol_Boron_index = mol.get_atom_index('B')
        for Boron_atom_index in mol_Boron_index:
            indices = np.where(mol.molgraph[Boron_atom_index] == 1)[0]
            for atom_index in indices:
                if mol.atomlist[atom_index].element == 'O':
                    BO_pairs.append([Boron_atom_index, atom_index])
        if len(BO_pairs) == 0:
            continue
        for BO_pair in BO_pairs:
            mol = mol.replace_group(atom_index_a=BO_pair[1], atom_index_b=BO_pair[0], bond_length=1.45, 
                                       group=Boron, donor_index=Boron_index[0])
        outgjf_opt(output_path, file[:-4], charge, multi, mol)
    else:
        mol, charge, multi, img = readlog(input_path + file, True)
        mol_Boron_index = mol.get_atom_index('B')
        for Boron_atom_index in mol_Boron_index:
            indices = np.where(mol.molgraph[Boron_atom_index] == 1)[0]
            for atom_index in indices:
                if mol.atomlist[atom_index].element == 'O':
                    BO_pairs.append([Boron_atom_index, int(atom_index)])
        if len(BO_pairs) == 0:
            continue
        for BO_pair in BO_pairs:
            mol = mol.replace_group(atom_index_a=BO_pair[1], atom_index_b=BO_pair[0], bond_length=1.45, 
                                       group=Boron, donor_index=Boron_index[0])
        outgjf_ropt(output_path, file[:-4], charge, multi, mol)

