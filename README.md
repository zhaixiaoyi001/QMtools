# QMtools

QMtools is a Python library for building and modifying three-dimensional structures of molecules and coordination complexes in homogeneous chemistry. It supports Gaussian input (GJF), Gaussian log, and XYZ files.

## Features

- Read and convert molecular structures, including multiple frames in XYZ files.
- Build molecular graphs, extract connected fragments, and replace monodentate or bidentate groups.
- Extract final geometries, SCF energies, and vibrational data from Gaussian logs.
- Calculate reaction free-energy profiles with Shermo and search for conformers with xTB and Molclus.
- Batch-convert, organize, and archive Gaussian files from the command line.

## Installation

QMtools requires Python 3.11 or later. From the repository root, run:

```sh
python -m pip install .
```

Install with `python -m pip install ".[plot]"` to enable 3D plotting. Workflows that call Shermo, xTB, Molclus, isostat, or Gaussian's `formchk` require those executables to be installed separately.

## Quick start

Convert an existing Gaussian input file to XYZ:

```sh
qmtools gjf2xyz --input complex.gjf
```

Run `qmtools --help` to see the available commands and options.

### Read and modify structures in Python

This example replaces a bidentate ligand in a palladium complex. Use a host with one Pd atom and two P donor atoms, and a replacement ligand with two P donor atoms.

```python
from qmtools import read_gjf, read_xyz, replace_bidentate, write_xyz

host = read_gjf("complex.gjf").molecule
ligand = read_xyz("free-ligand.xyz")
result = replace_bidentate(
    host, host.indices("Pd")[0], host.indices("P"),
    ligand, ligand.indices("P"), (2.35, 2.40),
)
write_xyz("new-complex.xyz", result.molecule)
print(result.actual_lengths, result.rmsd)
```

- A `Molecule` has immutable `atoms` and `bonds`. Use `neighbors()` to inspect connectivity, `fragment()` to extract a connected component, and `without_bonds()` or `subset()` to create a new molecule. By default, bonds are inferred from distances and covalent radii. Pass `bonds=...` to `Molecule` to specify connectivity directly.
- Use `replace_group()` to replace one group, `replace_two_with_one()` to replace two groups with one, and `replace_bidentate()` for bidentate replacement. The result includes an atom index mapping and the new donor indices. The bidentate fit preserves intraligand distances and reports the fitted bond lengths and RMSD in ångströms.
- `read_gjf()` supports single-job Gaussian inputs with Cartesian coordinates in ångströms and preserves additional input sections as text. Update any atom numbers in those sections if you reorder the atoms. Python atom indices are zero-based. Gaussian and xTB input files use one-based atom numbers.
- `read_xyz(path, frame=0)` reads one frame and `iter_xyz()` yields successive frames. `read_gaussian_log()` selects the final job and its last complete geometry. `transition_atoms()` ranks atoms by Cartesian displacement in the most negative mode from the final frequency analysis.

### Calculate reaction profiles

```sh
python example/cal_gau_result.py reaction.config calc-logs report --workers 4
```

Place optimization or frequency logs in `calc-logs/opt` and single-point logs in `calc-logs/sp`. The example accepts both `.log` and `.out` files. If filenames are ambiguous, pass a species-to-file mapping directly to the Python API.

Use `[cycle pathway_name catalyst=species]` for a closed cycle or `[open pathway_name]` for an open pathway. Write each step as an equation using `=` between reactants and products and `+` between species. Repeat a species to indicate its stoichiometric coefficient. Append `| ts` to a step whose product is a transition state. See the [reaction configuration](reaction.config).

The example writes `profile.csv` and `summary.csv` with energies in kcal/mol. The summary reports energetic spans for closed cycles and forward barriers for open pathways. The example's `legacy-solution` policy uses the supplied pressure for CO and applies 1 atm and a fixed Gibbs free-energy correction of +1.89 kcal/mol to every other species. Use `--policy uniform` to apply the supplied pressure to every species and omit the correction. The Python API reports thermochemical energies in hartrees and entropy in J/(mol·K).

### Search for conformers

```sh
python example/conf_search_with_constrain.py complex.gjf output --settings /path/to/settings.ini --atoms 1 2 --length 3.26
```

Use a `settings.ini` template for your Molclus version configured for xTB, with one `xtb_arg` directive. QMtools finds the executables on `PATH` or accepts explicit paths. Each run keeps its configuration, logs, and structures in a separate directory. Use `--work-root` to set the parent directory.

## Batch scripts

The [Bash scripts](bash_scripts/) call the Python CLI and default to `python3`. Set `QMTOOLS_PYTHON` to use a different interpreter with QMtools installed.

```sh
bash bash_scripts/mv_finish.sh --directory "calculation inputs" --dry-run
bash bash_scripts/mv_finish.sh --directory "calculation inputs" --apply
```

Moves and in-place edits are previewed by default and require `--apply` to proceed. Conversions that create new files report conflicts when a destination exists. Archiving keeps associated GJF and checkpoint files. If multiple inputs would produce the same restart file, use `--input` to select the source for `TS_conv`.

## Getting help

Run any [example script](example/) with `--help` to see its arguments. For bug reports, include the command or Python call, the error message, and a minimal input that reproduces the problem.

## License

Copyright (C) 2026 Xiaoyi Zhai. QMtools is licensed under the [GNU General Public License v3.0 or later](LICENSE).
