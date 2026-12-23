# DFT Analysis

A workflow for DFT studies of molecules with **Avogadro, ORCA, Multiwfn and Chimera/ChimeraX**, plus a script that automates the analysis that follows an ORCA run.

`run_multiwfn.py` produces:

- HOMO and LUMO energies, the gap and global reactivity descriptors
- HOMO, LUMO, electron density and electrostatic potential cube files
- Molecular electrostatic potential (MESP) surface values from Multiwfn
- An energy-level diagram and ChimeraX scripts for the figures

> **Scope:** closed-shell molecules only. The script stops on open-shell (unrestricted) output. The workflow guide assumes a neutral organic molecule in the gas phase.

## Repository contents

| File | Description |
|---|---|
| `run_multiwfn.py` | Automated post-processing of an ORCA job |
| `DFT workflow ORCA, Avogadro, Multiwfn, Chimera.pdf` | Step-by-step guide, from building the structure to reporting |
| `orca_analysis.txt` | Short working notes on `orca_plot`, `orca_vpot` and the script |

## Requirements

- Python 3.8 or later
- [ORCA](https://orcaforum.kofo.mpg.de/), including `orca_2mkl`
- [Multiwfn](http://sobereva.com/multiwfn/)
- [Avogadro](https://avogadro.cc/) to build structures
- [UCSF ChimeraX](https://www.cgl.ucsf.edu/chimerax/) to render the figures
- `matplotlib` (optional, for the energy-level diagram): `pip install matplotlib`

## Usage

### 1. Run ORCA

Build and pre-optimise the structure in Avogadro, and save it as `mol.xyz`. Create `job.inp` beside it:

```
! B3LYP D4 def2-TZVP Opt Freq TightSCF
%pal nprocs 4 end
%maxcore 2000
* xyzfile 0 1 mol.xyz
```

`0 1` is the charge and multiplicity. `%maxcore` is memory in MB per core, so this job needs about 8 GB or more. Use the full path to ORCA for parallel runs:

```bash
/opt/orca/orca job.inp > job.out      # Linux
C:\orca\orca.exe job.inp > job.out    # Windows
```

Check that `job.out` reports `ORCA TERMINATED NORMALLY`, the optimisation converged and there are no imaginary frequencies.

### 2. Convert the wavefunction

```bash
orca_2mkl job -molden
```

### 3. Run the analysis

```bash
python run_multiwfn.py job.out --multiwfn "C:/Multiwfn/Multiwfn.exe"
```

`job.out`, `job.xyz` and `job.molden.input` must be in the same folder. Avoid spaces in the folder path.

| Option | Default | Description |
|---|---|---|
| `--multiwfn` | `Multiwfn` | Path to the Multiwfn executable |
| `--points` | `100` | Cube grid points along each axis |

The electrostatic potential cube is the slowest step.

### 4. Make the figures

Open `homo.cxc`, `lumo.cxc` and `mesp.cxc` from the results folder in ChimeraX. Each saves a PNG.

| Setting | Value |
|---|---|
| Orbital isovalue | ±0.02 |
| Density isosurface for MESP | 0.001 a.u. |
| MESP colour range | ±0.03 a.u. |

Red marks electron-rich regions and blue marks electron-poor regions. Edit `ISO_MO`, `ISO_RHO` and `ESP_RANGE` at the top of the script to change the values.

## Output

Results go to `job_results/`:

| File | Content |
|---|---|
| `final_report.txt` | Orbitals, descriptors and MESP surface values |
| `descriptors.csv` | Descriptor table |
| `homo.cub`, `lumo.cub` | Frontier orbitals |
| `density.cub`, `totesp.cub` | Electron density and total electrostatic potential |
| `levels.png` | Energy-level diagram (needs `matplotlib`) |
| `homo.cxc`, `lumo.cxc`, `mesp.cxc` | ChimeraX scripts |
| `molecule.xyz` | Copy of the optimised geometry |
| `esp_surface_analysis.txt`, `log_*.txt` | Multiwfn logs |

## Descriptors

With I = −E(HOMO) and A = −E(LUMO) (Koopmans-type estimates):

| Descriptor | Formula |
|---|---|
| Energy gap | E(LUMO) − E(HOMO) |
| Electronegativity χ | (I + A) / 2 |
| Chemical potential μ | −χ |
| Hardness η | (I − A) / 2 |
| Softness S | 1 / η |
| Electrophilicity ω | χ² / (2η) |
| ΔN max | χ / η |
| Electrodonating power ω⁻ | (3I + A)² / [16(I − A)] |
| Electroaccepting power ω⁺ | (I + 3A)² / [16(I − A)] |

**Softness convention:** the script uses S = 1/η, while the PDF guide uses S = 1/(2η). State which one you report.

## Notes

- ORCA numbers orbitals from 0 and Multiwfn from 1. The script adds the offset itself, and the report uses ORCA numbering.
- B3LYP orbital gaps usually underestimate the true fundamental gap, so use them mainly to compare similar molecules.
- Cite ORCA, Multiwfn and the visualisation software as their authors request.

## Troubleshooting

| Problem | Fix |
|---|---|
| `File not found` | Check that the three input files share a name and folder, and check the Multiwfn path |
| Multiwfn did not create a cube | Read the matching `log_*.txt` in the results folder |
| SCF does not converge | Check charge and multiplicity, then add `SlowConv` |
| Optimisation hits the cycle limit | Restart from the latest `job.xyz` |
| Memory error | Lower `nprocs` or set `%maxcore` to fit your RAM |
