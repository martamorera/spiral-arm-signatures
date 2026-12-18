# Kinematic and stellar population signatures of spiral arms

Code accompanying the paper **"Kinematic and stellar population signatures of spiral arms: periodic and ordered patterns in a simulated galaxy"** (Morera, Antoja, Debattista & Altamirano, in preparation).

> The paper has not been published yet; it is planned to be submitted to *Astronomy & Astrophysics* in January 2027. A link and the final citation will be added here once it is available.

## Overview

This work uses a high-resolution N-body+SPH simulation of a spiral galaxy to characterise the kinematic, age and metallicity signatures associated with spiral arms, in order to help interpret Gaia data of the Milky Way. This repository contains the code used to map these properties in the R–φ plane of the simulated disc and follow their evolution in time.

`compute_values.py` divides the disc into a polar grid (R, φ) for every snapshot of the simulation and computes, in each bin, a set of stellar properties **normalised by their radial average**. The output is a single array that can be used to build maps of the perturbations over time.

## Repository contents

| File | Description |
|------|-------------|
| `compute_values.py` | Computes the binned, radially normalised variables for each snapshot and saves them as a `.npy` file. |
| `requirements.txt` | Python dependencies. |

## Method

For each snapshot the script:

1. Loads the snapshot with [`pynbody`](https://github.com/pynbody/pynbody) and rotates the galaxy face-on using its angular momentum.
2. Converts to physical units (and star formation time / age to Gyr).
3. Converts Cartesian to cylindrical coordinates (R, φ, Z, V_R, V_φ, V_Z). φ is defined positive in the direction of rotation.
4. Keeps stars with R < R_max and builds a polar grid of bins of width ΔR × Δφ.
5. For each ring in R (only if it contains more than 720 stars, i.e. 10 stars per angular bin on average), computes the ring's reference values: the median over the φ bins of the standard deviations, and the median of V_φ, age and metallicity.
6. For each (R, φ) bin, computes the median or standard deviation of each variable and normalises it by the ring's reference value (see below).

### Output variables

The output array has shape `(variables, n_snapshots, n_R, n_phi)`. The first index is:

| Index | Variable | Definition |
|:-----:|----------|------------|
| 0 | Overdensity | N_bin / (N_ring / n_φ) − 1 |
| 1 | Z | median Z (not normalised) |
| 2 | V_Z | median V_Z (not normalised) |
| 3 | σ_Z | σ_Z / median σ_Z of the ring − 1 |
| 4 | σ_VZ | σ_VZ / median σ_VZ of the ring − 1 |
| 5 | V_R | median V_R (not normalised) |
| 6 | V_φ | median V_φ / median V_φ of the ring − 1 |
| 7 | σ_VR | σ_VR / median σ_VR of the ring − 1 |
| 8 | σ_Vφ | σ_Vφ / median σ_Vφ of the ring − 1 |
| 9 | Age | median age / median age of the ring − 1 |
| 10 | Metallicity | median [metals] / median [metals] of the ring − 1 |
| 11 | σ_age | σ_age / median σ_age of the ring − 1 |
| 12 | σ_metallicity | σ_metals / median σ_metals of the ring − 1 |

Bins with no stars are set to 0. Rings that do not pass the star-count threshold are left unfilled.

## Installation

```bash
git clone https://github.com/[username]/[repository].git
cd [repository]
pip install -r requirements.txt
```

Required packages: `numpy`, `astropy`, `pynbody`.

## Usage

1. Open `compute_values.py` and edit the input section at the top:

   | Parameter | Meaning | Default |
   |-----------|---------|---------|
   | `snaps` | Snapshot numbers to process | `1000`–`2600` |
   | `path_sim` | Directory with the simulation files (end with `/`) | — |
   | `path_values` | Directory where the output is saved (end with `/`) | — |
   | `Rmin`, `Rmax` | Radial limits of the grid (kpc) | 0, 20 |
   | `dr` | Radial bin width (kpc) | 0.25 |
   | `dphi` | Angular bin width (rad) | 5° |

2. Run:

   ```bash
   python compute_values.py
   ```

3. The result is saved as `data_variables_R_phi_DV_5_13_N.npy` in `path_values`. Load it with:

   ```python
   import numpy as np
   values = np.load("data_variables_R_phi_DV_5_13_N.npy")
   overdensity = values[0]   # shape: (n_snapshots, n_R, n_phi)
   ```

## Data

The simulation analysed (`run739HF`) is not included in this repository and cannot be shared by the authors of this code. It is described in [Debattista et al. (2025, MNRAS, 537, 1620)](https://scixplorer.org/abs/2025MNRAS.537.1620D/abstract). The script expects snapshot files named `run739HF.0XXXX.gz`, where `XXXX` is the snapshot number; a snapshot corresponds to `0.005 × snapshot` Gyr.

## Citation

If you use this code, please cite:

```
Morera, M., Antoja, T., Debattista, V., & Altamirano, D. (in preparation).
Kinematic and stellar population signatures of spiral arms:
periodic and ordered patterns in a simulated galaxy.
```

If you use the simulation, please also cite Debattista et al. (2025, MNRAS, 537, 1620).

## License

This code is released under the [MIT License](LICENSE). The license applies to the code only, not to the simulation data.

## Contact

Morera, M. — [email]
