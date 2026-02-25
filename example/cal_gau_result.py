"""
cal_gau_result.py - example for thermodynamic results calculation using 
reaction model (reaction.config) and Gaussian16 output files (containing 
single point and frequency data) 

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


from gau_result import *
import os


config = './reaction.config'
rootpath = './Gau_output'
result_path = os.listdir(rootpath)


for path in result_path:
    if os.path.exists(os.path.join(rootpath, path, 'pcm.csv')):
        continue
    mol_data = cal_mol_result(os.path.join(rootpath, path), config, sclZPE='0.9830', temperature='373', pressure='39.5')
    reac_data = cal_reaction_result(config, mol_data)
    pathway = cal_pathway_result(config, reac_data)
    pathway = cal_barrier(pathway)
    export_data(pathway, os.path.join(rootpath, path, 'pcm.csv'))
