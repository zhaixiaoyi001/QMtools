"""
conf_search_with_constrain.py - example for conformer searching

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


from conformer import *
import os

input_path = './gjf_structures'
filepath = './tmp'
output_path = './output'

files = [f for f in os.listdir(input_path) if os.path.isfile(os.path.join(input_path, f))]

for file in files:
    mol, charge, multi = readgjf(os.path.join(input_path, file))
    mol = conf_search_with_constrain(filepath, file[:-4], mol, charge, 1, 2, 3.26)
    outgjf_opt(output_path, file[:-4], charge, multi, mol)
    