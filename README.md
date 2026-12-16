# pySSE (Simple Start End)

A Start-to-End (S2E) simulation pipeline for beam dynamics. It connects conventional
accelerator tracking codes with other codes, for example a plasma wakefield simulation.
The pipeline is modular, so the code or model used at each stage can easily be swapped.

```text
Elegant  ->  FBPIC (plasma stage)  ->  Elegant
```

## Tools used

- Elegant — beam tracking through linac and beamline
- FBPIC — plasma wakefield simulation
- BDSIM — Geant4-based beam tracking, including losses and secondaries
- Python — data processing and analysis
- Simframe — ASTeC base model description

## Repository structure

```text
pySSE/
├── Machines/      # Files associated with particle accelerators
├── Notebooks/     # Example Jupyter notebooks
├── docs/          # User manual (Sphinx)
└── src/pySSE/     # Source code: Converters, Simulation, Plotting
```

## Installation

```bash
git clone https://github.com/stewartboogert/pySSE.git
cd pySSE
pip install -e .
```

Elegant/Pelegant, FBPIC and BDSIM are installed separately, see
[Installation](docs/source/manual/installation.rst).

## Quick example

Split the lattice and create the input files first, see
[Quickstart](docs/source/manual/quickstart.rst). Then:

```python
import pySSE

inputdir = '/path/to/elegant'
run_dir  = '/path/to/output'

elegant1 = pySSE.Simulation.TrackerElegant.Elegant_runner(inputdir, 'FEBE1', run_dir)
fbpic    = pySSE.Simulation.TrackerFBPIC.Fbpic_runner(run_dir, inject="driver")
elegant2 = pySSE.Simulation.TrackerElegant.Elegant_runner(inputdir, 'FEBE2', run_dir)

s = pySSE.Simulation.TrackerBeamline.TrackerBeamline()
s.set_input_particles(f'{inputdir}/FEBE_input.sdds')
s.add_tracker(elegant1)
s.add_tracker(fbpic)
s.add_tracker(elegant2)

final_particles = s.track(save_step=True)
```

## Documentation

| Page | Content |
|---|---|
| [Installation](docs/source/manual/installation.rst) | requirements, installing from source, Docker |
| [Quickstart](docs/source/manual/quickstart.rst) | a complete run, from lattice files to output |
| [Configuring the runners](docs/source/manual/configuring-runners.rst) | Elegant and FBPIC settings, laser driver, betatron radiation |
| [Converters](docs/source/manual/converters.rst) | file conversions and coordinate conventions |

## Examples

| Notebook | Content |
|---|---|
| [ElegantFBPIC](Notebooks/ElegantFBPIC.ipynb) | Elegant -> FBPIC -> Elegant |
| [BDSIMFBPIC](Notebooks/BDSIMFBPIC.ipynb) | Elegant -> BDSIM -> FBPIC -> BDSIM |
| [BDSIM_vs_Elegant](Notebooks/BDSIM_vs_Elegant.ipynb) | comparison of BDSIM and Elegant results |

Other examples are in [Notebooks](Notebooks).

## Authors

- Prof. Stewart Boogert — Director, Cockcroft Institute
- Shuyan Wen — University of Manchester / Cockcroft Institute
