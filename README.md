# spiral-arm-signatures

Code accompanying the paper **"Kinematic and stellar population signatures of spiral arms: periodic and ordered patterns in a simulated galaxy"** (M. Morera, T. Antoja, V. Debattista & D. Altamirano, in preparation).

> The paper has not been published yet; it is planned to be submitted to *Astronomy & Astrophysics* in January 2027. A link and the final citation will be added here once it is available.

## Overview

This work uses a high-resolution N-body+SPH simulation of a spiral galaxy to characterise the kinematic, age and metallicity signatures associated with spiral arms, in order to help interpret Gaia data of the Milky Way. This repository contains the code used to map these properties in the R–φ plane of the simulated disc and follow their evolution in time.

`scripts/compute_values.py` divides the disc into a polar grid (R, φ) for every snapshot of the simulation and computes, in each bin, a set of stellar properties **normalised by their radial average**. The output is a single array that can be used to build maps of the perturbations over time.

## Repository contents

| File | Description |
|------|-------------|
| `scripts/compute_values.py` | Computes the binned, radially normalised variables for each snapshot and saves them as a `.npy` file. |
| `requirements.txt` | Python dependencies. |

## Installation

```bash
git clone https://github.com/[username]/[repository].git
cd [repository]
pip install -r requirements.txt
```

Required packages: `numpy`, `astropy`, `pynbody`.

## Data

The simulation analysed (`run739HF`) is not included in this repository and cannot be shared by the authors of this code. It is described in [Debattista et al. (2025, MNRAS, 537, 1620)](https://scixplorer.org/abs/2025MNRAS.537.1620D/abstract). The script expects snapshot files named `run739HF.0XXXX.gz`, where `XXXX` is the snapshot number; a snapshot corresponds to `0.005 × snapshot` Gyr.

## Citation

If you use this code, please cite:

```
Morera, M., Antoja, T., Debattista, V., & Altamirano, D. (in preparation).
Kinematic and stellar population signatures of spiral arms:
periodic and ordered patterns in a simulated galaxy.
```

If you use the simulation, please also cite [Debattista et al. (2025, MNRAS, 537, 1620)](https://scixplorer.org/abs/2025MNRAS.537.1620D/abstract).

## License

This code is released under the [MIT License](LICENSE). The license applies to the code only, not to the simulation data.
