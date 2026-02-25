"""
replaceNi.py - example for dealing with Shermo results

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

import pandas as pd
import os
import shutil


class Shermo:
    def __init__(self, file_name=None, free_energy=None):
        self.data = None
        self.file_name = file_name
        self.free_energy = free_energy

    def to_data(self):
        self.data = {'file_name': [self.file_name], 'free_energy': [self.free_energy]}
        return pd.DataFrame(self.data)


def read_shermo(filepath, output_path, output_name):
    with open(filepath + 'getGall.txt', 'r') as file:
        data_frame = pd.DataFrame()
        lines = file.readlines()
        results = ''.join(lines).replace('\n', ' ').split(' ')
        results = [string for string in results if string]
        file_name = None
        free_energy = None
        for i, result in enumerate(results):
            if (i + 1) % 3 == 1:
                file_name = result[:-4]
            if (i + 1) % 3 == 2:
                free_energy = float(result)
            if (i + 1) % 3 == 0:
                shermo_result = Shermo(file_name, free_energy)
                data_frame = pd.concat([data_frame, shermo_result.to_data()], ignore_index=True)
        data_frame.to_csv(output_path + output_name, index=False)
        file.close()


def merge_result(work_path, csv1_name, csv2_name, output_name):
    df1 = pd.read_csv(work_path + csv1_name)
    df2 = pd.read_csv(work_path + csv2_name)
    df3 = pd.merge(df1, df2, on='file_name', how='left')
    df3 = df3.dropna()
    df3.to_csv(work_path + output_name, index=False)


# work_path = './log/phos/'
# output_path = './output/'
# read_shermo(work_path, output_path, 'phos.csv')
# work_path = './log/complex_0/'
output_path = './output/'
# read_shermo(work_path, output_path, 'complex_0.csv')
merge_result(output_path, 'phos.csv', 'complex_0.csv', 'Pd_0.csv')

