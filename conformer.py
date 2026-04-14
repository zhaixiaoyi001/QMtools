"""
conformer.py - Module for conformational search using xtb and Molclus.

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
import subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys
import os
import shutil
import re


molclus_dir = '~/software/molclus_1.12_Linux'
molclus_dir = os.path.expanduser(molclus_dir)

def extract_cluster(input_file, output_file):
    try:
        with open(input_file, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        # XYZ文件格式：第一行是原子数
        if not lines:
            print(f"ERROR: {input_file} is empty!")
            return
        
        # 获取第一帧的原子数
        num_atoms = int(lines[0].strip())
        
        # 计算第一帧的总行数（原子数 + 2行头部信息）
        frame_lines = num_atoms + 2
        
        # 提取第一帧的所有行
        first_frame = lines[:frame_lines]
        
        # 写入输出文件
        with open(output_file, 'w', encoding='utf-8') as f:
            f.writelines(first_frame)
        
    except FileNotFoundError:
        print(f"Error: {input_file} NOT FOUND!")
    except ValueError:
        print("FORMAT ERROR")
    except Exception as e:
        print(f"Error: {e}")

def conf_search(filepath, filename, mol, chrg):
    os.makedirs(os.path.join(filepath, filename), exist_ok=True)
    is_fix, fix_number = mol.get_fix_atom()
    
    outxyz(os.path.join(filepath, filename), filename, mol)

    if os.path.exists(os.path.join(filepath, filename ,filename + '.xyz')) and (os.path.exists(os.path.join(filepath, filename ,'xtb.trj')) == False):
        with open(os.path.join(filepath, filename, "md.inp"), 'w') as file:
            file.write("$md\n   temp= 400\n   time= 5\n   dump= 100.0\n   step=  1.0\n   hmass=1\n   shake=1\n")
            if is_fix:
                file.write('$constrain\n')
                file.write('   distance: ')
                for i in fix_number:
                    file.write(f'{i},')
                file.write('auto\n')
                file.write('   force constant=1.0\n')
            file.write('$end')
        cmd = ["xtb",
            filename + '.xyz',
            "--chrg", chrg,
            "--input", "md.inp",
            "--omd",
            "--gfn", "2"
           ]
        try:
            # 执行命令
            result = subprocess.run(cmd,capture_output=False,cwd=os.path.join(filepath, filename),check=True)
        except subprocess.CalledProcessError as e:
            print(f"xtb 执行失败")
            print(f"   返回码: {e.returncode}")
            if e.stderr:
                print(f"   错误信息:\n{e.stderr}")
            exit(1)

    if os.path.exists(os.path.join(filepath, filename ,'xtb.trj')):
        shutil.copy2(os.path.join(filepath, filename ,'xtb.trj'), os.path.join(molclus_dir, 'traj.xyz'))
    
    with open(os.path.join(molclus_dir, 'settings.ini'), 'r') as f:
        lines = f.readlines()

    with open(os.path.join(molclus_dir, 'settings.ini'), 'w') as f:
        pre_line = f'  xtb_arg= "--gfn 2 --chrg {chrg} --uhf 0"\n'
        pre_line_fix = f'  xtb_arg= "--gfn 2 --chrg {chrg} --uhf 0 --input opt.inp"\n'
        if is_fix:
            for line in lines:
                if 'xtb_arg=' in line.strip():
                    line = pre_line_fix
                f.write(line)
        else:
            for line in lines:
                if 'xtb_arg=' in line.strip():
                    line = pre_line
                f.write(line)
    
    if is_fix:
        with open(os.path.join(molclus_dir, 'opt.inp'), 'w') as file:
            file.write('$constrain\n')
            file.write('   distance: ')
            for i in fix_number:
                file.write(f'{i},')
            file.write('auto\n')
            file.write('   force constant=1.0\n')
            file.write('$end')
    
    if os.path.exists(os.path.join(molclus_dir, 'traj.xyz')):
        cmd = [os.path.join(molclus_dir, 'molclus')]
        try:
            # 执行命令
            result = subprocess.run(cmd,capture_output=False,cwd=molclus_dir,check=True)
        except subprocess.CalledProcessError as e:
            print(f"molclus 执行失败")
            print(f"   返回码: {e.returncode}")
            if e.stderr:
                print(f"   错误信息:\n{e.stderr}")
            exit(1)
    else:
        print('traj.xyz NOT FOUND')
        exit(1)
    
    if os.path.exists(os.path.join(molclus_dir, 'isomers.xyz')):
        run = [os.path.join(molclus_dir, 'isostat')]
        commands = [
        "",
        "0.5",
        "0.5",
        "\n",
        ]
        input_text = "\n".join(commands)
        try:
            result = subprocess.run(run,input=input_text.encode(),cwd=molclus_dir,capture_output=False,check=True)
        except subprocess.CalledProcessError as e:
            print(f"isostat 执行失败")
            print(f"   返回码: {e.returncode}")
            if e.stderr:
                print(f"   错误信息:\n{e.stderr}")
            exit(1)
    else:
        print('isomers.xyz NOT FOUND')
        exit(1)
    
    if os.path.exists(os.path.join(molclus_dir, 'cluster.xyz')):
        shutil.copy2(os.path.join(molclus_dir, 'cluster.xyz'), os.path.join(filepath, filename ,'cluster.xyz'))
    else:
        print('cluster.xyz NOT FOUND')
        exit(1)
    extract_cluster(os.path.join(filepath, filename ,'cluster.xyz'), os.path.join(filepath, filename ,'final.xyz'))
    new_mol = readxyz(os.path.join(filepath, filename ,'final.xyz'))
    if is_fix:
        for i in fix_number:
            new_mol.atomlist[i].setfix(True)
    return new_mol


def conf_search_with_constrain(filepath, filename, mol, chrg, atom_num1, atom_num2, bondlength):
    os.makedirs(os.path.join(filepath, filename), exist_ok=True)
    
    outxyz(os.path.join(filepath, filename), filename, mol)

    if os.path.exists(os.path.join(filepath, filename ,filename + '.xyz')) and (os.path.exists(os.path.join(filepath, filename ,'xtb.trj')) == False):
        with open(os.path.join(filepath, filename, "md.inp"), 'w') as file:
            file.write("$md\n   temp= 400\n   time= 5\n   dump= 100.0\n   step=  1.0\n   hmass=1\n   shake=1\n")
            file.write('$constrain\n')
            file.write('   distance: ')
            file.write(f'{atom_num1},{atom_num2},')
            file.write(f'{bondlength}\n')
            file.write('   force constant=5.0\n')
            file.write('$end')
        cmd = ["xtb",
            filename + '.xyz',
            "--chrg", chrg,
            "--input", "md.inp",
            "--omd",
            "--gfn", "2"
           ]
        try:
            # 执行命令
            result = subprocess.run(cmd,capture_output=False,cwd=os.path.join(filepath, filename),check=True)
        except subprocess.CalledProcessError as e:
            print(f"xtb 执行失败")
            print(f"   返回码: {e.returncode}")
            if e.stderr:
                print(f"   错误信息:\n{e.stderr}")
            exit(1)

    if os.path.exists(os.path.join(filepath, filename ,'xtb.trj')):
        shutil.copy2(os.path.join(filepath, filename ,'xtb.trj'), os.path.join(molclus_dir, 'traj.xyz'))
    
    with open(os.path.join(molclus_dir, 'settings.ini'), 'r') as f:
        lines = f.readlines()

    with open(os.path.join(molclus_dir, 'settings.ini'), 'w') as f:
        pre_line_fix = f'  xtb_arg= "--gfn 2 --chrg {chrg} --uhf 0 --input opt.inp"\n'
        for line in lines:
            if 'xtb_arg=' in line.strip():
                line = pre_line_fix
            f.write(line)
    
    with open(os.path.join(molclus_dir, 'opt.inp'), 'w') as file:
        file.write('$constrain\n')
        file.write('   distance: ')
        file.write(f'{atom_num1},{atom_num2},')
        file.write(f'{bondlength}\n')
        file.write('   force constant=5.0\n')
        file.write('$end')
    
    if os.path.exists(os.path.join(molclus_dir, 'traj.xyz')):
        cmd = [os.path.join(molclus_dir, 'molclus')]
        try:
            # 执行命令
            result = subprocess.run(cmd,capture_output=False,cwd=molclus_dir,check=True)
        except subprocess.CalledProcessError as e:
            print(f"molclus 执行失败")
            print(f"   返回码: {e.returncode}")
            if e.stderr:
                print(f"   错误信息:\n{e.stderr}")
            exit(1)
    else:
        print('traj.xyz NOT FOUND')
        exit(1)
    
    if os.path.exists(os.path.join(molclus_dir, 'isomers.xyz')):
        run = [os.path.join(molclus_dir, 'isostat')]
        commands = [
        "",
        "0.5",
        "0.5",
        "\n",
        ]
        input_text = "\n".join(commands)
        try:
            result = subprocess.run(run,input=input_text.encode(),cwd=molclus_dir,capture_output=False,check=True)
        except subprocess.CalledProcessError as e:
            print(f"isostat 执行失败")
            print(f"   返回码: {e.returncode}")
            if e.stderr:
                print(f"   错误信息:\n{e.stderr}")
            exit(1)
    else:
        print('isomers.xyz NOT FOUND')
        exit(1)
    
    if os.path.exists(os.path.join(molclus_dir, 'cluster.xyz')):
        shutil.copy2(os.path.join(molclus_dir, 'cluster.xyz'), os.path.join(filepath, filename ,'cluster.xyz'))
    else:
        print('cluster.xyz NOT FOUND')
        exit(1)
    extract_cluster(os.path.join(filepath, filename ,'cluster.xyz'), os.path.join(filepath, filename ,'final.xyz'))
    new_mol = readxyz(os.path.join(filepath, filename ,'final.xyz'))
    return new_mol


def xtb_constrain_opt(filepath, filename, mol, chrg, atom_num1, atom_num2, bondlength):
    os.makedirs(os.path.join(filepath, filename), exist_ok=True)
    
    outxyz(os.path.join(filepath, filename), filename, mol)

    if os.path.exists(os.path.join(filepath, filename ,filename + '.xyz')) and (os.path.exists(os.path.join(filepath, filename ,'xtb.trj')) == False):
        with open(os.path.join(filepath, filename, "md.inp"), 'w') as file:
            file.write('$constrain\n')
            file.write('   distance: ')
            file.write(f'{atom_num1},{atom_num2},')
            file.write(f'{bondlength}\n')
            file.write('   force constant=5.0\n')
            file.write('$end')
        cmd = ["xtb",
            filename + '.xyz',
            "--chrg", chrg,
            "--input", "md.inp",
            "--opt",
            "--gfn", "2"
           ]
        try:
            # 执行命令
            result = subprocess.run(cmd,capture_output=False,cwd=os.path.join(filepath, filename),check=True)
        except subprocess.CalledProcessError as e:
            print(f"xtb 执行失败")
            print(f"   返回码: {e.returncode}")
            if e.stderr:
                print(f"   错误信息:\n{e.stderr}")
            exit(1)
    new_mol = readxyz(os.path.join(filepath, filename ,'xtbopt.xyz'))
    return new_mol