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

import argparse
from pathlib import Path

from qmtools.reactions import analyze_path, export_profiles, read_reaction_model
from qmtools.thermochemistry import PressurePolicy, ThermalOptions, calculate_thermochemistry, match_logs


def main():
    parser = argparse.ArgumentParser(description="Calculate reaction profiles with Gaussian and Shermo")
    parser.add_argument("config", type=Path)
    parser.add_argument("results", type=Path, help="Directory containing opt/ and sp/")
    parser.add_argument("output", type=Path)
    parser.add_argument("--shermo", default="Shermo")
    parser.add_argument("--temperature", type=float, default=373.0)
    parser.add_argument("--pressure", type=float, default=39.5)
    parser.add_argument("--scale-zpe", type=float, default=0.983)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--policy", choices=[policy.value for policy in PressurePolicy],
                        default=PressurePolicy.LEGACY_SOLUTION.value)
    args = parser.parse_args()

    paths = read_reaction_model(args.config)
    species = set().union(*(path.species for path in paths))
    frequency_logs = match_logs(args.results / "opt", species, prefix="opt")
    single_point_logs = match_logs(args.results / "sp", species, prefix="sp")
    options = ThermalOptions(args.policy, args.scale_zpe, args.temperature, args.pressure)
    results = calculate_thermochemistry(frequency_logs, single_point_logs, options,
                                       shermo=args.shermo, workers=args.workers)
    energies = {name: thermal.g for name, thermal in results.items()}
    export_profiles((analyze_path(path, energies) for path in paths), args.output)


if __name__ == "__main__":
    main()
