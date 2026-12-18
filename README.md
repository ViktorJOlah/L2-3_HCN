# L2/3 HCN

This code accompanies the eLife paper by Oláh and Rowan (Oláh VJ, Wu J, Kaczmarek LK, Rowan MJM):

> *Input-specific gating of NMDA amplification via HCN channels in mouse L2/3 pyramidal neurons.* eLife. Preprint: bioRxiv, doi: [10.1101/2023.09.25.559198](https://doi.org/10.1101/2023.09.25.559198)

It contains the NEURON model and analysis code for the simulations in **Figure 4e,f** and **Figure 6b,c** of the paper.

The cell is the fully reconstructed mouse L2/3 pyramidal cell model from the Allen Institute Cell Types Database ([specimen 487661754](http://celltypes.brain-map.org/experiment/electrophysiology/487661754)). We changed its passive properties and added a fitted HCN (Ih) conductance and an AMPA/NMDA spine synapse.

| Script | Figure | What it does |
|---|---|---|
| `NMDA_distribution.py` | Fig 4e, 4f | Grid search over NMDA receptor distributions with no HCN. Plots the proximal/distal EPSP half-width map and the half-width vs distance curve for the best fit. |
| `fit_IH_distribution.py` | Fig 6b, 6c | Adds HCN channels to the best NMDA fit and runs a grid search over HCN distributions. Plots the half-width ratio map and the effect of HCN block at each dendritic location. |

## Repository contents

```
NMDA_distribution.py      Fig 4e,f simulation + plotting
fit_IH_distribution.py    Fig 6b,c simulation + plotting
init.hoc                  loads the cell, sets nseg, steady-state initialisation
morph.hoc                 morphology (Allen reconstruction 487661754)
biophys.hoc               membrane properties (Allen fit, modified, see below)
fix_nseg.hoc              d_lambda rule for nseg
modfiles/                 NMODL mechanisms
    Ih_OV.mod             HCN conductance fitted to our L2/3 voltage-clamp data
    syn_g_duo.mod         AMPA + NMDA synapse (Honnuraiah & Stuart)
    *.mod                 Allen Institute channel models used by biophys.hoc
results/                  CSV tables and figures written by the scripts
requirements.txt          Python packages
```

## Installation

1. Install **Python 3.9 or newer**.
2. Install NEURON and the Python packages:
   ```bash
   pip install -r requirements.txt
   ```
   On Windows, install NEURON with the installer from https://nrn.readthedocs.io/en/latest/install/install_instructions.html and then run `pip install numpy matplotlib`.
   We ran the paper's simulations with NEURON 7.5/7.6. The code was re-checked with NEURON 9.0.2 and Python 3.13.
3. Compile the mechanisms **from inside this folder**:
   - Linux / macOS:
     ```bash
     nrnivmodl modfiles
     ```
     This creates an `x86_64/` (or `arm64/`) folder.
   - Windows: run **mknrndll** from the NEURON start menu, select the `modfiles` folder and move the resulting `nrnmech.dll` into this folder (next to `init.hoc`).

   NEURON loads the compiled mechanisms automatically when Python is started from this folder.

## Running the simulations

Always run the scripts from this folder, because the `.hoc` files and the compiled mechanisms are found through relative paths.

```bash
python NMDA_distribution.py
```

```bash
python fit_IH_distribution.py
```

The scripts are split into `#%%` cells, so they can also be run cell by cell in VS Code, Spyder or Jupyter.

Each script:
1. runs the parameter grid search and saves it as a CSV in `results/` (skipped when the CSV already exists; set `RERUN_SWEEP = True` to recompute),
2. simulates the best-fit configuration,
3. saves the figure as `results/Fig4ef.png/.pdf` or `results/Fig6bc.png/.pdf`.

Each parameter set runs 37 simulations (one per apical section). That takes about 20–30 s on a laptop, so the default grids take roughly:

| Script | Grid | Time |
|---|---|---|
| `NMDA_distribution.py` | 6 centres × 5 widths (vshift 20 mV) | ~15 min |
| `fit_IH_distribution.py` | 21 densities × 6 widths (centred at soma) | ~1 h |

The CSV files in `results/` already hold the output of a full run. With them in place, the scripts only rerun the best-fit simulations and redraw the figures (a few minutes).

### Output files

| File | Columns |
|---|---|
| `fig4e_NMDA_parameter_space.csv` | NMDA Gaussian centre, width, vshift, mean proximal / distal half-width, ratio |
| `fig4f_best_fit_hwdt_vs_distance.csv` | distance from soma, EPSP half-width, EPSP amplitude |
| `fig6b_HCN_parameter_space.csv` | HCN peak density, width, centre, mean proximal / distal half-width, ratio |
| `fig6c_HCN_block_effect.csv` | distance, half-width with HCN, half-width with HCN blocked, ratio (block / control) |

## Simulation protocol

- **Spine and synapse.** A spine (head 0.6 × 0.6 µm, Ra 150 Ωcm; neck 2 × 0.1 µm, Ra 100 Ωcm) carries a `syn_g_duo` AMPA/NMDA synapse (gmax 0.3 nS, onset 50 ms). The spine is moved onto each of the 37 apical sections in turn: the neck attaches at the start (`x = 0`) of the section, and the distance from the soma is measured at the section midpoint (`x = 0.5`).
- **Readout.** The read-out is the half-width of the somatic EPSP, with the baseline taken at 40 ms. Inputs < 100 µm from the soma count as proximal and inputs > 100 µm as distal.
- **NMDA distribution (Fig 4).** The NMDA:AMPA ratio is `ntar = 3·exp(-0.5·((d − pos)/width)²)`. `vshift` shifts the voltage dependence of the Mg²⁺ block. The best fit is `pos = 0 µm`, `width = 150 µm`, `vshift = 20 mV`.
- **HCN distribution (Fig 6).** `gbar_Ih_OV = gmax·exp(-0.5·((d − pos)/width)²)` is applied to apical and basal dendrites. The value at the soma (d = 0) is also given to the spine. HCN block is simulated as `gmax = 1e-12 S/cm²`.
- **Passive properties.** The Allen leak conductance is multiplied by 5.289 everywhere (input resistance ≈ 100 MΩ without Ih). Cm is halved (membrane τ ≈ 12 ms); in the dendrites, Cm is first doubled, so the dendrites keep the Allen value of 1.71 µF/cm² and the soma and axon have 0.5 µF/cm². The somatic NaTs and Nap conductances are set to 0, so the model stays subthreshold. Potentials include the Allen model's 14 mV liquid junction potential (`v_init = −95.97 mV`).
- **Ih_OV.** The steady-state activation and time constant of Ih_OV were fitted to our whole-cell voltage-clamp recordings (see the paper's Methods). The channel has a single activation gate.

### Notes for reproducing the published panels

- `fit_IH_distribution.py` writes the somatic value of the HCN Gaussian into `soma.g_pas`, not into `soma.gbar_Ih_OV`. The published figure was made this way. Set `SOMA_VALUE_TO_G_PAS = False` to put it into the somatic HCN conductance instead; this changes the results.
- `BEST_HCN_6B` is the red asterisk in Fig 6b (1.4·10⁻³ S/cm², width 50 µm). `HCN_6C` holds the HCN parameters used for the Fig 6c curve (4·10⁻⁴ S/cm², width 50 µm). Both are set at the top of the Fig 6b cell.
- The heat maps are bilinear interpolations of the grid. The published versions were drawn in Origin, so colours and smoothing differ slightly.

## Citation

If you use this code, please cite the paper above and the Allen Institute Cell Types Database.
