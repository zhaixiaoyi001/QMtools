"""
constructor.py - Core module for processing 3D molecular structures.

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

from radii import *
import numpy as np
import scipy
import os
import re
import math
from typing import cast
import matplotlib.pyplot as plt
from matplotlib.colors import TABLEAU_COLORS


class Atom:
    def __init__(self, element, xyz):
        self.element = element  # 初始化元素
        self.xyz = xyz
        self.r = RADDI[element]
        self.rvdW=vdWRADDI[element]
        self.fix=False
    
    def setfix(self, fix):
        if fix:
            self.fix=True
        else:
            self.fix=False


class Molecule:
    def __init__(self, atomlist):
        self.atomlist = atomlist
        self.molgraph = np.zeros((len(atomlist), len(atomlist)))
        for x in range(0, self.molgraph.shape[0]):
            for y in range(0, self.molgraph.shape[1]):
                if x != y:
                    length = np.linalg.norm(self.atomlist[x].xyz - self.atomlist[y].xyz)
                    if length < (self.atomlist[x].r + self.atomlist[y].r) * 1.15:
                        self.molgraph[x][y] = 1

    def dfs_util(self, atom_num, visited, dfs_list):
        visited[atom_num] = True
        dfs_list.append(atom_num)
        # print(atom_num, end=' ')
        for i in range(len(self.atomlist)):
            if self.molgraph[atom_num][i] == 1 and not visited[i]:
                self.dfs_util(i, visited, dfs_list)

    def dfs(self, start_atom_num):
        dfs_list = []
        visited = [False] * len(self.atomlist)
        self.dfs_util(start_atom_num, visited, dfs_list)
        return dfs_list

    def get_atom_index(self, atom_type):
        atom_num_list = []
        i = 0
        for atom in self.atomlist:
            if atom.element == atom_type:
                atom_num_list.append(i)
            i += 1
        return atom_num_list

    def del_bonds_by_index(self, atom_num_a, atom_num_b):
        self.molgraph[atom_num_a][atom_num_b] = 0
        self.molgraph[atom_num_b][atom_num_a] = 0
        atoms_pair = (self.atomlist[atom_num_a].xyz, self.atomlist[atom_num_b].xyz)
        return atoms_pair

    def del_bonds_by_element(self, element_a, element_b):
        atomlista = self.get_atom_index(element_a)
        atomlistb = self.get_atom_index(element_b)
        atoms_pairs = []
        for atoma in atomlista:
            for atomb in atomlistb:
                atoms_pairs.append(self.del_bonds_by_index(atoma, atomb))
        return atoms_pairs

    def get_mol_fragment(self, atom_index_a):
        new_atom_list = [self.atomlist[i] for i in sorted(self.dfs(atom_index_a))]
        new_mol = Molecule(new_atom_list)
        return new_mol

    # 将sublist中使用序号标记的原子从分子上剪掉
    def sub_mol(self, sublist, sublist2=None):
        if sublist2:
            sublist = list(set(sublist) | set(sublist2))
        sublist = sorted(sublist, reverse=True)
        for i in sublist:
            self.atomlist.pop(i)
        new_mol = Molecule(self.atomlist)
        return new_mol

    # 将b片段从分子上剪掉
    def cut_mol(self, atom_index_a, atom_index_b):
        atom_xyz_a, atom_xyz_b = self.del_bonds_by_index(atom_index_a, atom_index_b)
        new_mol = self.sub_mol(self.dfs(atom_index_b))
        cut_vec = (atom_xyz_b - atom_xyz_a) / np.linalg.norm(atom_xyz_b - atom_xyz_a)
        return new_mol, cut_vec, atom_xyz_a

    # 剪掉两个基团，返回两个基团中间的方向
    def cut_mol_2(self, atom_index_a, atom_index_b1, atom_index_b2):
        atom_xyz_a, atom_xyz_b1 = self.del_bonds_by_index(atom_index_a, atom_index_b1)
        _, atom_xyz_b2 = self.del_bonds_by_index(atom_index_a, atom_index_b2)
        new_mol = self.sub_mol(self.dfs(atom_index_b1), self.dfs(atom_index_b2))
        cut_vec = ((atom_xyz_b1 - atom_xyz_a) / np.linalg.norm(atom_xyz_b1 - atom_xyz_a) +
                   (atom_xyz_b2 - atom_xyz_a) / np.linalg.norm(atom_xyz_b2 - atom_xyz_a))
        cut_vec = cut_vec / np.linalg.norm(cut_vec)
        return new_mol, cut_vec, atom_xyz_a

    # 剪掉两个基团，返回两个方向
    def cut_mol_2_2(self, atom_index_a, atom_index_b1, atom_index_b2):
        atom_xyz_a, atom_xyz_b1 = self.del_bonds_by_index(atom_index_a, atom_index_b1)
        _, atom_xyz_b2 = self.del_bonds_by_index(atom_index_a, atom_index_b2)
        new_mol = self.sub_mol(self.dfs(atom_index_b1), self.dfs(atom_index_b2))
        cut_vec1 = (atom_xyz_b1 - atom_xyz_a) / np.linalg.norm(atom_xyz_b1 - atom_xyz_a)
        cut_vec2 = (atom_xyz_b2 - atom_xyz_a) / np.linalg.norm(atom_xyz_b2 - atom_xyz_a)
        return new_mol, cut_vec1, cut_vec2, atom_xyz_a

    # 根据电子对互斥计算配位矢
    def cal_donor_vec(self, atom_index):
        indexes = [index for index, value in enumerate(self.molgraph[atom_index]) if value == 1]
        if len(indexes) == 0:
            vec = np.array([1.0, 0.0, 0.0])
        else:
            vec = np.array([0.0, 0.0, 0.0])
            for index in indexes:
                vec += ((self.atomlist[index].xyz - self.atomlist[atom_index].xyz) /
                        np.linalg.norm(self.atomlist[index].xyz - self.atomlist[atom_index].xyz))
            vec = vec / np.linalg.norm(vec)
        return self.atomlist[atom_index].xyz, vec

    # 根据电子对互斥计算双齿配体配位矢
    def cal_donor_vec_2(self, atom_index1, atom_index2):
        indexes1 = [index for index, value in enumerate(self.molgraph[atom_index1]) if value == 1]
        indexes2 = [index for index, value in enumerate(self.molgraph[atom_index2]) if value == 1]
        if len(indexes1) == 0:
            vec1 = np.array([1.0, 0.0, 0.0])
        else:
            vec1 = np.array([0.0, 0.0, 0.0])
            for index in indexes1:
                vec1 += ((self.atomlist[index].xyz - self.atomlist[atom_index1].xyz) /
                         np.linalg.norm(self.atomlist[index].xyz - self.atomlist[atom_index1].xyz))
            vec1 = vec1 / np.linalg.norm(vec1)
        if len(indexes1) == 0:
            vec2 = np.array([1.0, 0.0, 0.0])
        else:
            vec2 = np.array([0.0, 0.0, 0.0])
            for index in indexes2:
                vec2 += ((self.atomlist[index].xyz - self.atomlist[atom_index2].xyz) /
                         np.linalg.norm(self.atomlist[index].xyz - self.atomlist[atom_index2].xyz))
            vec2 = vec2 / np.linalg.norm(vec2)
        return self.atomlist[atom_index1].xyz, vec1, self.atomlist[atom_index2].xyz, vec2

    def cat_mol(self, group):
        new_atomlist = self.atomlist + group.atomlist
        new_mol = Molecule(new_atomlist)
        return new_mol

    # 将某原子上连接的基团替换为另一个
    # atom_index_a: 中心原子
    # atom_index_b: 待替换基团的配位原子
    # bond_length: 键长
    # group: 待替换基团
    # donor_index: 待替换基团上的配位原子
    def replace_group(self, atom_index_a, atom_index_b, bond_length, group, donor_index):
        new_mol, cut_vec, atom_xyz_a = self.cut_mol(atom_index_a, atom_index_b)
        group_donor_A = [np.array([0.0, 0.0, 0.0]), cut_vec]
        donor_xyz, donor_vec = group.cal_donor_vec(donor_index)
        group_donor_B = [np.array([0.0, 0.0, 0.0]), donor_vec]
        rot, rssd = scipy.spatial.transform.Rotation.align_vectors(group_donor_A, group_donor_B)
        for atom in group.atomlist:
            atom.xyz = rot.apply(atom.xyz - donor_xyz) + atom_xyz_a + cut_vec * bond_length
        return new_mol.cat_mol(group)

    # 将某原子上连接的两个基团替换为另一个基团，方向为两基团之间
    def replace_group_2_1(self, atom_index_a, atom_index_b1, atom_index_b2, bond_length, group, donor_index):
        new_mol, cut_vec, atom_xyz_a = self.cut_mol_2(atom_index_a, atom_index_b1, atom_index_b2)
        group_donor_A = [np.array([0.0, 0.0, 0.0]), cut_vec]
        donor_xyz, donor_vec = group.cal_donor_vec(donor_index)
        group_donor_B = [np.array([0.0, 0.0, 0.0]), donor_vec]
        rot, rssd = scipy.spatial.transform.Rotation.align_vectors(group_donor_A, group_donor_B)
        for atom in group.atomlist:
            atom.xyz = rot.apply(atom.xyz - donor_xyz) + atom_xyz_a + cut_vec * bond_length
        return new_mol.cat_mol(group)

    # 将某原子上连接的双齿配体替换为另外一个双齿配体
    def replace_group_2_2(self, atom_index_a, atom_index_b1, atom_index_b2,
                          bond_length1, bond_length2, group, donor_index1, donor_index2):
        new_mol, cut_vec1, cut_vec2, atom_xyz_a = self.cut_mol_2_2(atom_index_a, atom_index_b1, atom_index_b2)
        group_donor_A = [atom_xyz_a + cut_vec1 * bond_length1, atom_xyz_a + cut_vec1 * (bond_length1 + 1),
                         atom_xyz_a + cut_vec2 * bond_length2, atom_xyz_a + cut_vec2 * (bond_length2 + 1)]
        group_donor_A = np.array(group_donor_A)
        donor_xyz1, donor_vec1, donor_xyz2, donor_vec2 = group.cal_donor_vec_2(donor_index1, donor_index2)
        group_donor_B = [donor_xyz1, donor_xyz1 + donor_vec1, donor_xyz2, donor_xyz2 + donor_vec2]
        group_donor_B = np.array(group_donor_B)
        centroid_A = np.mean(group_donor_A, axis=0)
        centroid_B = np.mean(group_donor_B, axis=0)
        group_donor_A = group_donor_A - centroid_A
        group_donor_B = group_donor_B - centroid_B
        rot, rssd = scipy.spatial.transform.Rotation.align_vectors(group_donor_A, group_donor_B)
        for atom in group.atomlist:
            atom.xyz = atom.xyz - centroid_B
            atom.xyz = rot.apply(atom.xyz) + centroid_A
        return new_mol.cat_mol(group), len(new_mol.atomlist)

    def get_fix_atom(self):
        flag = False
        fix_number=[]
        for i, atom in enumerate(self.atomlist):
            if atom.fix == True:
                flag = True
                fix_number.append(i + 1)
        return flag, fix_number

    def visualize(self, figsize = (12, 10), show_bonds = True, bond_color = 'gray', bond_width = 2.0):
        """
        3D可视化分子结构和检测到的口袋

        Args:
            pockets: 口袋列表
            max_spheres_per_pocket: 每个口袋最大显示探针球数
            figsize: 图形尺寸
            show_bonds: 是否绘制化学键
            bond_color: 化学键颜色
            bond_width: 化学键线宽
        """
        fig = plt.figure(figsize=figsize)
        ax = fig.add_subplot(111, projection='3d')
        ax_3d = cast('Axes3D', ax)

        # 1. 绘制原子
        coords = np.array([atom.xyz for atom in self.atomlist])
        elements = [atom.element for atom in self.atomlist]
        unique_elements = list(set(elements))

        element_colors = {
            'C': 'gray', 'N': 'blue', 'O': 'red', 'S': 'yellow',
            'P': 'purple', 'F': 'green', 'Cl': 'darkgreen', 'Br': 'brown',
            'I': 'darkviolet', 'H': 'white', 'Fe': 'cyan', 'Pd': 'orange', 'Co': 'navy',
            'Cu': 'darkorange', 'Ni': 'lime'
        }

        default_colors = list(TABLEAU_COLORS.values())

        for i, elem in enumerate(unique_elements):
            color = element_colors.get(elem.upper(), default_colors[i % len(default_colors)])
            elem_coords = coords[[e == elem for e in elements]]

            ax_3d.scatter(
                elem_coords[:, 0], elem_coords[:, 1], elem_coords[:, 2],
                s=60, c=color, label=elem, alpha=0.8,
                edgecolors='black', linewidths=0.5
            )

        # 2. 绘制化学键（根据molgraph）
        if show_bonds:
            # 遍历上三角矩阵避免重复绘制
            n_atoms = len(self.atomlist)
            for i in range(n_atoms):
                for j in range(i + 1, n_atoms):
                    if self.molgraph[i][j] == 1:
                        atom1_xyz = self.atomlist[i].xyz
                        atom2_xyz = self.atomlist[j].xyz

                        # 绘制键线段
                        ax_3d.plot(
                            [atom1_xyz[0], atom2_xyz[0]],
                            [atom1_xyz[1], atom2_xyz[1]],
                            [atom1_xyz[2], atom2_xyz[2]],
                            color=bond_color,
                            linewidth=bond_width,
                            alpha=0.6,
                            solid_capstyle='round'
                        )

        # 4. 设置图形属性
        ax_3d.set_xlabel('X (Å)', fontsize=12)
        ax_3d.set_ylabel('Y (Å)', fontsize=12)
        ax_3d.set_zlabel('Z (Å)', fontsize=12)
        ax_3d.set_title('Molecule Structure', fontsize=14, weight='bold')
        ax_3d.legend(
            loc='upper left', bbox_to_anchor=(0.0, 0.95),
            fontsize=10, frameon=True, fancybox=True, shadow=True
        )

        # 等比例坐标轴
        max_range = np.ptp(coords) * 0.6
        if max_range > 0:
            center = np.mean(coords, axis=0)
            ax_3d.set_xlim(center[0] - max_range, center[0] + max_range)
            ax_3d.set_ylim(center[1] - max_range, center[1] + max_range)
            ax_3d.set_zlim(center[2] - max_range, center[2] + max_range)

        plt.tight_layout()
        plt.show()


def readgjf(filepath):
    atomlist = []
    charge = 0
    multi = 1
    with open(filepath, 'r') as file:
        lines = file.readlines()
        line_data = lines[5].split(' ')
        line_data = [data.strip() for data in line_data if data.strip()]
        charge = line_data[0]
        multi = line_data[1]
        for line in lines[6:-1]:
            line_data = line.split(' ')
            if (line_data[0] == ' \n') or (line_data[0] == '\n'):
                break
            line_data = [data.strip() for data in line_data if data.strip()]
            atom = Atom(line_data[0], np.float64(line_data[1:4]))
            atomlist.append(atom)
        file.close()
    molecule = Molecule(atomlist)
    return molecule, charge, multi

def extract_TS_atoms(log_file, number=2):
    """提取虚频振动模式中位移最大的原子在log文件中的位置顺序"""

    with open(log_file, 'r', encoding='utf-8') as f:
        content = f.read()
        content = content.split('                     1                      2                      3')
        content = content[1].split('                      4                      5                      6')
        data = content[0].split('  Atom  AN      X      Y      Z        X      Y      Z        X      Y      Z')
        freq_data = data[0].strip().split('\n')
        for line in freq_data:
            if "Frequencies --" in line:
                # 提取所有数字（包括负号）
                numbers = re.findall(r"-?\d+\.\d+", line)
        img = numbers[0]
        atom_dip_data = [data for data in data[1].split('\n') if data]
        atom_dip_data = [data[:35] for data in atom_dip_data]
        atom_data = []
        for line in atom_dip_data:
            line_data = line.split()
            line_data = [data for data in line_data if data]
            x = float(line_data[2])
            y = float(line_data[3])
            z = float(line_data[4])
            element = int(line_data[1])
            atom_data.append({
                'number': int(line_data[0]),
                'element': element,
                'x': x,
                'y': y,
                'z': z,
                'total_dip_corr': math.sqrt(x ** 2 + y ** 2 + z ** 2) * math.sqrt(element)
            })
        atom_data = sorted(atom_data, key=lambda x: x['total_dip_corr'],reverse=True)
        fix_atom_data = atom_data[:number]
        return img, fix_atom_data


def readlog(log_filepath, img=False, constrian_num=2):
    with open(log_filepath, 'r', encoding='utf-8', errors='ignore') as file:
        lines = file.readlines()

    # 提取电荷和多重度
    charge = "0"
    multi = "1"

    # 查找电荷和多重度信息
    for line in lines:
        if "Charge = " in line and "Multiplicity = " in line:
            try:
                # 格式: " Charge =  0 Multiplicity = 1"
                parts = line.strip().split()
                charge = parts[2]
                multi = parts[5]
                break
            except (IndexError, ValueError):
                # 备用解析方法
                try:
                    charge = line.split("Charge =")[1].split("Multiplicity")[0].strip()
                    multi = line.split("Multiplicity =")[1].strip()
                    break
                except:
                    continue

    # 查找所有坐标块
    coord_blocks = []
    i = 0
    while i < len(lines):
        line = lines[i]
        # 检查是否是坐标块的开始
        if any(orientation in line for orientation in
               ["Standard orientation:", "Input orientation:", "Z-Matrix orientation:"]):
            # 跳过表头行（通常为4行）
            i += 5
            if i >= len(lines):
                break

            start_i = i
            # 查找坐标块结束标记
            while i < len(lines) and "----------" not in lines[i]:
                i += 1
            end_i = i

            coord_blocks.append((start_i, end_i))
        else:
            i += 1

    if not coord_blocks:
        raise ValueError(f"在文件 {log_filepath} 中未找到任何坐标块（Standard/Input/Z-Matrix orientation）")

    # 使用最后一个坐标块作为最终结构
    final_coords_start, final_coords_end = coord_blocks[-1]

    # 解析坐标并创建Atom对象列表
    atomlist = []
    for i in range(final_coords_start, final_coords_end):
        line = lines[i].strip()
        if not line or line.startswith("----"):
            continue

        parts = line.split()
        if len(parts) < 6:
            continue

        try:
            # 格式: [编号, 原子序数, 原子类型, X, Y, Z]
            atomic_num = int(parts[1])
            element = get_element_symbol(atomic_num)

            # 将D/D替换为E以处理科学计数法 (如: 1.23D+02 -> 1.23E+02)
            x_str = parts[3].replace('D', 'E').replace('d', 'E')
            y_str = parts[4].replace('D', 'E').replace('d', 'E')
            z_str = parts[5].replace('D', 'E').replace('d', 'E')

            # 使用np.float64确保与constructor.py中的类型一致
            x, y, z = np.float64(x_str), np.float64(y_str), np.float64(z_str)
            xyz = np.array([x, y, z], dtype=np.float64)

            atom = Atom(element, xyz)
            atomlist.append(atom)
        except (ValueError, IndexError, TypeError) as e:
            # 跳过无法解析的行
            continue

    if not atomlist:
        raise ValueError(f"未能从文件 {log_filepath} 中解析任何有效的原子坐标")

    # 创建并返回Molecule实例
    molecule = Molecule(atomlist)

    if img:
        img, fix_atom_data = extract_TS_atoms(log_filepath, constrian_num)
        for fix_atom in fix_atom_data:
            fix_number = fix_atom['number']
            molecule.atomlist[fix_number - 1].setfix(True)
        return molecule, charge, multi, img
    else:
        img = None
        fix_atom_data = None
        return molecule, charge, multi, img

def get_element_symbol(atomic_num):
    """
    根据原子序数获取元素符号

    参数:
        atomic_num (int): 原子序数

    返回:
        str: 元素符号（如果原子序数超出范围，返回"X{atomic_num}"）
    """
    # 完整的元素周期表（1-118号元素）
    periodic_table = {
        1: 'H', 2: 'He', 3: 'Li', 4: 'Be', 5: 'B', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 10: 'Ne',
        11: 'Na', 12: 'Mg', 13: 'Al', 14: 'Si', 15: 'P', 16: 'S', 17: 'Cl', 18: 'Ar',
        19: 'K', 20: 'Ca', 21: 'Sc', 22: 'Ti', 23: 'V', 24: 'Cr', 25: 'Mn', 26: 'Fe', 27: 'Co',
        28: 'Ni', 29: 'Cu', 30: 'Zn', 31: 'Ga', 32: 'Ge', 33: 'As', 34: 'Se', 35: 'Br', 36: 'Kr',
        37: 'Rb', 38: 'Sr', 39: 'Y', 40: 'Zr', 41: 'Nb', 42: 'Mo', 43: 'Tc', 44: 'Ru', 45: 'Rh',
        46: 'Pd', 47: 'Ag', 48: 'Cd', 49: 'In', 50: 'Sn', 51: 'Sb', 52: 'Te', 53: 'I', 54: 'Xe',
        55: 'Cs', 56: 'Ba', 57: 'La', 58: 'Ce', 59: 'Pr', 60: 'Nd', 61: 'Pm', 62: 'Sm', 63: 'Eu',
        64: 'Gd', 65: 'Tb', 66: 'Dy', 67: 'Ho', 68: 'Er', 69: 'Tm', 70: 'Yb', 71: 'Lu',
        72: 'Hf', 73: 'Ta', 74: 'W', 75: 'Re', 76: 'Os', 77: 'Ir', 78: 'Pt', 79: 'Au', 80: 'Hg',
        81: 'Tl', 82: 'Pb', 83: 'Bi', 84: 'Po', 85: 'At', 86: 'Rn',
        87: 'Fr', 88: 'Ra', 89: 'Ac', 90: 'Th', 91: 'Pa', 92: 'U', 93: 'Np', 94: 'Pu', 95: 'Am',
        96: 'Cm', 97: 'Bk', 98: 'Cf', 99: 'Es', 100: 'Fm', 101: 'Md', 102: 'No', 103: 'Lr',
        104: 'Rf', 105: 'Db', 106: 'Sg', 107: 'Bh', 108: 'Hs', 109: 'Mt', 110: 'Ds', 111: 'Rg',
        112: 'Cn', 113: 'Nh', 114: 'Fl', 115: 'Mc', 116: 'Lv', 117: 'Ts', 118: 'Og'
    }

    return periodic_table.get(atomic_num, f'X{atomic_num}')


def outgjf_opt(filepath, filename, charge, multi, mol):
    with open(os.path.join(filepath, filename + '.gjf'), 'w') as file:
        file.write(f'%chk={filename}.chk\n')
        file.write('%nproc=48\n')
        file.write('%mem=192GB\n')
        file.write('#p wB97XD/def2SVP opt freq int=superfine\n')
        file.write('\n')
        file.write(f'{filename}\n')
        file.write('\n')
        file.write(f'{charge} {multi}\n')
        for atom in mol.atomlist:
            #file.write(f'{atom.element}      {atom.xyz[0]}    {atom.xyz[1]}    {atom.xyz[2]}\n')
            file.write(f'{atom.element}\t{atom.xyz[0]:.6f}\t{atom.xyz[1]:.6f}\t{atom.xyz[2]:.6f}\n')
        file.write('\n')
        file.write('\n')
        file.close()


def outgjf_ropt(filepath, filename, charge, multi, mol):
    if not os.path.exists(os.path.join(filepath, 'Conv')):
        os.mkdir(os.path.join(filepath, 'Conv'))
    with open(os.path.join(filepath, filename + '-ropt' + '.gjf'), 'w') as file:
        file.write(f'%chk={filename}.chk\n')
        file.write('%nproc=48\n')
        file.write('%mem=192GB\n')
        file.write('#p wB97XD/def2SVP opt=(modredundant,maxcyc=120) freq int=superfine\n')
        file.write('\n')
        file.write(f'{filename}\n')
        file.write('\n')
        file.write(f'{charge} {multi}\n')
        for atom in mol.atomlist:
            file.write(f'{atom.element}\t{atom.xyz[0]:.6f}\t{atom.xyz[1]:.6f}\t{atom.xyz[2]:.6f}\n')
        file.write('\n')
        is_fix, fix_number = mol.get_fix_atom()
        if is_fix:
            file.write('B ')
            for i in fix_number:
                file.write(f'{i} ')
            file.write('F')
        file.write('\n')
        file.write('\n')
        file.close()
    with open(os.path.join(filepath, 'Conv', filename + '-ropt-2' + '.gjf'), 'w') as file:
        file.write(f'%chk={filename}.chk\n')
        file.write('%nproc=48\n')
        file.write('%mem=192GB\n')
        file.write('#p wB97XD/def2SVP opt=(modredundant,maxstep=3,notrust) freq guess=read geom=allcheck int=superfine\n')
        file.write('\n')
        is_fix, fix_number = mol.get_fix_atom()
        if is_fix:
            file.write('B ')
            for i in fix_number:
                file.write(f'{i} ')
            file.write('F')
        file.write('\n')
        file.write('\n')
        file.close()


def outxyz(filepath, filename, mol):
    with open(os.path.join(filepath, filename + '.xyz'), 'w') as file:
        file.write(f"{len(mol.atomlist)}\n")
        file.write(" generated by constructor\n")
        for atom in mol.atomlist:
            file.write(f'{atom.element:<2} {atom.xyz[0]:15.6f} {atom.xyz[1]:15.6f} {atom.xyz[2]:15.6f}\n')
        file.close()


def readxyz(filepath):
    atomlist = []
    with open(filepath, 'r') as file:
        lines = file.readlines()
        for line in lines[2:]:
            line_data = line.split(' ')
            if (line_data[0] == ' \n') or (line_data[0] == '\n'):
                break
            line_data = [data.strip() for data in line_data if data.strip()]
            atom = Atom(line_data[0], np.float64(line_data[1:4]))
            atomlist.append(atom)
        file.close()
    molecule = Molecule(atomlist)
    return molecule