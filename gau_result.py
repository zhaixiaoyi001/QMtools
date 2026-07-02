"""
gau_result.py - Module for computing thermodynamic data using Shermo and Gaussian 16.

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


from dataclasses import dataclass
import pandas as pd
import subprocess
import os
import shutil
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys
import re


MAX_WORKERS = 12


@dataclass
class Result:
    def __init__(self, name, ZPE=None, U=None, H=None, G=None, S=None, electron_energy=None):
        self.name = name
        self.ZPE = ZPE
        self.U = U
        self.H = H
        self.G = G
        self.S = S
        self.electron_energy = electron_energy


def result_clean(filepath, job_type):
    if not os.path.exists(filepath + '/unfinished'):
        os.mkdir(filepath + '/unfinished')
    if not os.path.exists(filepath + '/error'):
        os.mkdir(filepath + '/error')
    if not os.path.exists(filepath + '/NImag'):
        os.mkdir(filepath + '/NImag')
    with open(filepath, 'r') as file:
        lines = file.readlines()
        # 寻找正常结束标志
        if 'Normal t' in lines[-1]:
            if job_type == 'opt':
                result_content = \
                ''.join(lines).split(' ----------------------------------------------------------------------')[
                    -1].replace('\n', '').replace(' ', '')
                result_content = result_content.split('\\')
                for result in result_content:
                    if "NImag" in result:
                        if int(result.split('=')[1]) > 0:
                            file.close()
                            print(filepath +' NImag')
                            shutil.move(filepath, filepath + '/NImag')
                            return
        # 寻找错误结束标志
        elif 'Error t' in lines[-1]:
            file.close()
            print(filepath + ' Error')
            shutil.move(filepath, filepath + '/error')
            return
        # 任务未完成
        else:
            file.close()
            print(filepath + ' Not finish')
            shutil.move(filepath, filepath + '/unfinished')
            return

def read_reaction_model(filepath):
    chemical_species = set()
    reaction_list = []
    with open(filepath, 'r') as file:
        config = file.read()
        reaction_paths = config.split('----------------------------------Reaction----------------------------------\n')
        for reaction_path in reaction_paths:
            if reaction_path != '':
                reactions = reaction_path.split('\n')
                for reaction in reactions:
                    if reaction != '':
                        reaction = reaction.replace(' ', '')
                        reaction = reaction.replace('\n', '')
                        reaction_list.append(reaction)
                        reactants = reaction.split('=')[0]
                        reactant_list = reactants.split('+')
                        chemical_species = chemical_species.union(set(reactant_list))
                        products = reaction.split('=')[1]
                        product_list = products.split('+')
                        chemical_species = chemical_species.union(set(product_list))
            reaction_list.append('----Reaction----')
        file.close()
    return chemical_species, reaction_list

def cal_thermal_corr(filename,sclZPE='0.9830',temperature='298.15',pressure='1'):
    # 单位 a.u.
    ZPE_corr = 0.0
    U_corr = 0.0
    H_corr = 0.0
    G_corr = 0.0
    # 单位 J/mol/K
    S = 0.0
    # temperature: K, pressure: atm
    cmd = ["Shermo",
            filename,
            "-sclZPE", sclZPE,
            "-T", temperature,
            "-P", pressure,
            "-ilowfreq", "2"
           ]
    try:
        # 执行命令
        result = subprocess.run(cmd,capture_output=True,text=True,check=True)
        # 记录标准输出
        if result.stdout:
            # print(result.stdout)
            results = result.stdout.split('\n')
            for data in results:
                if data != '':
                    if 'Total S:' in data:
                        data = data.split(' ')
                        data = [value for value in data if value]
                        S = data[-7]
                    if 'Zero point energy (ZPE):' in data:
                        data = data.split(' ')
                        data = [value for value in data if value]
                        ZPE_corr = data[-2]
                    if 'Thermal correction to U:' in data:
                        data = data.split(' ')
                        data = [value for value in data if value]
                        U_corr = data[-2]
                    if 'Thermal correction to G:' in data:
                        data = data.split(' ')
                        data = [value for value in data if value]
                        G_corr = data[-2]
                    if 'Thermal correction to H:' in data:
                        data = data.split(' ')
                        data = [value for value in data if value]
                        H_corr = data[-2]
        return ZPE_corr, U_corr, H_corr, G_corr, S
    except subprocess.CalledProcessError as e:
        print(f"Shermo 执行失败")
        print(f"   返回码: {e.returncode}")
        if e.stderr:
            print(f"   错误信息:\n{e.stderr}")

def cal_sp_energy(filename):
    # 单位 a.u.
    electron_energy = 0.0
    cmd = ["grep",
           "SCF Done",
            filename,
           ]
    try:
        # 执行命令
        result = subprocess.run(cmd,capture_output=True,text=True,check=True)
        # 记录标准输出
        if result.stdout:
            # print(result.stdout)
            results = result.stdout.split('\n')
            for data in results:
                if data != '':
                    data = data.split(' ')
                    data = [value for value in data if value]
                    electron_energy = data[-5]
        return electron_energy
    except subprocess.CalledProcessError as e:
        print(f"Shermo 执行失败")
        print(f"   返回码: {e.returncode}")
        if e.stderr:
            print(f"   错误信息:\n{e.stderr}")

def cal_thermal(filepath_corr, filepath_sp, molname, sclZPE='0.9830', temperature='298.15', pressure='1'):
    if (molname != 'CO'):
        ZPE_corr, U_corr, H_corr, G_corr, S = cal_thermal_corr(filepath_corr, sclZPE, temperature, '1')
    else:
        ZPE_corr, U_corr, H_corr, G_corr, S = cal_thermal_corr(filepath_corr, sclZPE, temperature, pressure)
    electron_energy = cal_sp_energy(filepath_sp)
    ZPE = float(electron_energy) + float(ZPE_corr)
    U = float(electron_energy) + float(U_corr)
    H = float(electron_energy) + float(H_corr)
    G = float(electron_energy) + float(G_corr)
    S = float(S)
    electron_energy = float(electron_energy)
    if (molname != 'CO'):
        G = G + 1.89/627.51
    result=Result(molname, ZPE, U, H, G, S, electron_energy)
    return result

def cal_thermal_wrapper(args):
    """包装函数，用于进程池调用"""
    opt_path, sp_path, mol, sclZPE, temperature, pressure = args
    return cal_thermal(opt_path, sp_path, mol, sclZPE, temperature, pressure)

def cal_mol_result(resultpath, config, sclZPE='0.9830', temperature='298.15', pressure='1'):
    opt_path = resultpath + '/opt'
    sp_path = resultpath + '/sp'
    opt_file = os.listdir(opt_path)
    sp_file = os.listdir(sp_path)
    chemical_species, _ = read_reaction_model(config)
    
    # 准备并行任务列表
    tasks = []
    for mol in chemical_species:
        # 文件名匹配正则表达式mol开头+字符
        pattern = re.compile(rf"^{re.escape(mol)}(\W|$)")
        opt_cal_paths = [os.path.join(opt_path, f) for f in opt_file if pattern.match(f)]
        sp_cal_paths = [os.path.join(sp_path, f) for f in sp_file if pattern.match(f)]
        
        if opt_cal_paths and sp_cal_paths:
            tasks.append((opt_cal_paths[0], sp_cal_paths[0], mol, sclZPE, temperature, pressure))
        else:
            print(f"{mol} in {opt_path} or {sp_path} NOT FOUND")
            sys.exit(1)
    
    # 12进程并行计算
    mol_thermal_data = {}
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as executor:
        # 提交所有任务
        future_to_mol = {executor.submit(cal_thermal_wrapper, task): task[2] for task in tasks}
        
        # 收集结果
        for future in as_completed(future_to_mol):
            mol = future_to_mol[future]
            try:
                result = future.result()
                mol_thermal_data[mol] = result
            except Exception as e:
                print(f"计算 {mol} 时出错: {e}")
    
    return mol_thermal_data

def cal_reaction_result(config, mol_thermal_data):
    _, reaction_list = read_reaction_model(config)
    reaction_thermal_data = {}
    for reaction in reaction_list:
        if reaction != '----Reaction----':
            reactants = reaction.split('=')[0].split('+')
            products = reaction.split('=')[1].split('+')
            deltaG = 0.0
            for reactant in reactants:
                deltaG = deltaG - mol_thermal_data[reactant].G
            for product in products:
                deltaG = deltaG + mol_thermal_data[product].G
            # 单位转换为kcal/mol
            reaction_thermal_data[reaction] = deltaG * 627.51
    return reaction_thermal_data

def cal_pathway_result(config, reaction_data):
    _, reaction_list = read_reaction_model(config)
    pathway = []
    df = pd.DataFrame({'Reaction':[], 'deltaG':[]})
    deltaG_sum = 0.0
    for i, reaction in enumerate(reaction_list):
        if (reaction == '----Reaction----') and (i != 0):
            pathway.append(df)
            df = df.iloc[0:0]
            deltaG_sum = 0.0
        if reaction != '----Reaction----':
            deltaG_sum = deltaG_sum + reaction_data[reaction]
            new_row = pd.DataFrame({'Reaction': [reaction], 'deltaG': [deltaG_sum]})
            df = pd.concat([df, new_row], ignore_index=True)
    return pathway

def cal_barrier(pathway):
    for path in pathway:
        delta_list = []
        cyclo = list(path['deltaG'])
        pointer = -1 
        buffer = cyclo[pointer]
        for i in range(2, len(cyclo)+1):
            if cyclo[-i] < buffer:
                pointer = -i
                buffer = cyclo[-i]
            else:
                break
        if pointer == -1:
            for i in range(0, len(cyclo)-1):
                delta_list.append(max(cyclo[i+1:]) - cyclo[i])
            barrier = max(delta_list)
            path.loc[len(path)] = ['barrier', barrier]
        if pointer < -1:
            for i in range(pointer, 0):
                cyclo[i] += 0.0 - cyclo[-1]
            newcyclo = cyclo[pointer:] + cyclo[1:pointer]
            for i in range(0, len(newcyclo)-1):
                delta_list.append(max(newcyclo[i+1:]) - newcyclo[i])
            barrier = max(delta_list)
            path.loc[len(path)] = ['barrier', barrier]
    return pathway       
    
def export_data(pathway, path_name):
    merged_df = pd.concat(pathway, axis=1)
    merged_df.round(4).to_csv(path_name, index=False)

