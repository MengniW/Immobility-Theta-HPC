# Third-party notices

This repository is released under the MIT License (`LICENSE`). It also includes the third-party
MATLAB code listed below, which keeps its own license and copyright. Two further packages are
needed but not included (see _Required but not included_).

---

## CircStat (circular statistics)

**Files** (`helper_function/`): `circ_confmean.m`, `circ_hktest.m`, `circ_kappa.m`, `circ_mean.m`,
`circ_r.m`, `circ_rtest.m`, `circ_std.m`, `circ_wwtest.m` (unmodified)

**Authors** Philipp Berens & Marc J. Velasco, 2009

**Source** <https://github.com/circstat/circstat-matlab> (also MATLAB File Exchange, submission
10676)

**Cite** Berens P (2009). CircStat: A MATLAB Toolbox for Circular Statistics.
_Journal of Statistical Software_ 31(10), 1–21.

**License** BSD, as stated in the toolbox's `readme.txt`:

> By Philipp Berens and Marc J. Velasco, 2009
> berens@tuebingen.mpg.de , velasco@ccs.fau.edu - www.kyb.mpg.de/~berens/circStat.html
> Distributed under Open Source BSD License

`helper_function/circ_meand.m` is not part of CircStat. It is a degrees-in, degrees-out wrapper
around `circ_mean` and `circ_std`, written for this project (MIT License).

---

## slanCM (colormaps)

**Files** (`helper_function/`): `slanCM.m`, `slanCM_Data.mat`

**Author** Zhaoxu Liu / slandarer

**Source** MATLAB File Exchange, _200 colormaps_, submission 120088,
<https://www.mathworks.com/matlabcentral/fileexchange/120088-200-colormaps>

**Cite** Zhaoxu Liu / slandarer (2026). _200 colormaps_
(<https://www.mathworks.com/matlabcentral/fileexchange/120088-200-colormaps>), MATLAB Central
File Exchange. Retrieved August 20, 2026.

The colormaps in `slanCM_Data.mat` come from matplotlib (<https://matplotlib.org/>), scicomap
(<https://github.com/ThomasBury/scicomap>) and cmasher (<https://cmasher.readthedocs.io/>). This
repository mainly uses `PuOr` (reversed) for the CSD panels.

---

## Code adapted from Brad E. Pfeiffer

**Files**

- `spike_decoding_analysis/`: `BAYESIAN_DECODING_8ARM1D_Continuous.m`,
  `BAYESIAN_DECODING_8ARM1D_Continuous_noPositionTransition.m`, `CALCULATE_PLACE_FIELDS_8ARMS_NPX.m`
- `generate_ExtendedDataFig_5/`: `BAYESIAN_DECODING_8ARM1D_Continuous_byWindows_fast.m`
- `generate_SupplementaryFig_4/`: `CALCULATE_PLACE_FIELDS_8ARMS_NPX_move_immobile_theta.m`
- `helper_function/`: `CALCULATE_VELOCITY.m`, `LFPfilt.m`, `thetafilt_npx.m`, `deltafilt_npx.m`,
  `ripple_filter.m`, `SharpWave_filter.m`
- `preprocess_dataset/Neuralynx_position_pixel_to_cm.m`: its local copy of `CALCULATE_VELOCITY`

**Author** Brad E. Pfeiffer. Adapted from his MATLAB analysis code and modified by Mengni Wang
for this project.

---

## Required but not included

Install each and add it to the MATLAB path.

### FMAToolbox

Used by `generate_ExtendedDataFig_6` for `CircularRegression` (the Kempter et al. 2012
circular-linear regression) and the functions it calls (`isastring`, `isdmatrix`, `isdvector`,
`isdscalar`, `isradians`, `CircularMean`).

**Author** Michaël Zugaro · **License** GNU General Public License v3, so it is not included in
this MIT-licensed repository.

**Source** <https://github.com/michael-zugaro/FMAToolbox>

**Cite** Kempter R, Leibold C, Buzsáki G, Diba K, Schmidt R (2012). Quantifying circular-linear
associations: hippocampal phase precession. _Journal of Neuroscience Methods_ 207(1), 113–124.

### Chronux

Used by `figure_1_spectrum_HPC_layer_trial_sleep` for multitaper spectra.

**Source** <http://chronux.org/>

**Cite** Bokil H, Andrews P, Kulkarni JE, Mehta S, Mitra PP (2010). Chronux: A platform for
analyzing neural signals. _Journal of Neuroscience Methods_ 192(1), 146–151.

---

## Python

`generate_ExtendedDataFig_10/ExtendedDataFig_10_SWR_Classification.ipynb` uses
`replay_trajectory_classification` (installed separately with pip; see the notebook's first
cell).

**Cite** Denovellis EL, Gillespie AK, Coulter ME, Sosa M, Chung JE, Eden UT, Frank LM (2021).
Hippocampal replay of experience at real-world speeds. _eLife_ 10:e64505.
