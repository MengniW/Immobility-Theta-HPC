# Immobility-Theta-HPC

MATLAB code for

> Wang, M., Yuan, L., Leutgeb, S. & Leutgeb, J. K. Mental exploration of future choices during
> immobility theta oscillations. _Nature Neuroscience_ (2026).
> https://doi.org/10.1038/s41593-026-02563-y

The code reproduces the paper's figures and their Source Data from per-session basic datasets,
and includes the scripts that build those datasets. Scripts and outputs are named by the
published figure numbers: Figures 1–4, Extended Data Figs. 1–10 and Supplementary Figs. 1–8
(see _Figure map_).

Apart from Chronux and FMAToolbox (each needed by one script; see _Requirements_), all functions
the scripts call are in `helper_function/`, and all file paths are set in `setup_paths.m`. The
session datasets are not included (see _Data availability_).

## Quick start

1. **Edit `setup_paths.m`**: set the paths in the _User configuration_ sections.
2. **Run `save_paths.m` once** to add the repository to the MATLAB path.
3. **Run a figure script** by name.

**Output.** Everything is written under `processed_data_dir`: `.mat` caches at its root, figures
(`.fig`) in `Figures\`, and tables, including the Source Data `.csv` and `.xlsx` files, in
`Data_Excels\`. Set `paths.write_source_data` in `setup_paths.m` to false to skip writing Source
Data.

## Basic datasets (one set per session)

The analyses start from these preprocessed `.mat` files. All times are in seconds, on a common
clock across files.

**Provided** (no rebuild script):

| #   | Dataset                 | What it holds                                                                    |
| --- | ----------------------- | -------------------------------------------------------------------------------- |
| 1   | `Data_Info`             | session metadata (rat id, date, raw path)                                        |
| 2   | `Position_Data_Raw`     | tracker position in pixels (pre-cm)                                              |
| 3   | `Arm_Visit_Confirmed`   | hand-verified arm-visit sequence (curated upstream)                              |
| 4   | `Spike_Data`            | spike times + unit identity, quality, region                                     |
| 5   | `LFP_CSD`               | wideband LFP from evenly spaced channels (40 μm apart; used for CSD calculation) |
| 6   | `HPC_Layer_Channel_LFP` | per-layer LFP + channel table, 7 dorsal + 4 ventral HPC layers                   |

**Generated** (provided with the above, and rebuildable here; in dependency order):

| #   | Dataset                        | What it holds                                                      | Built by                            |
| --- | ------------------------------ | ------------------------------------------------------------------ | ----------------------------------- |
| 7   | `Position_Data_Maze`           | position in cm: time, x, y, trial id, velocity                     | `Neuralynx_position_pixel_to_cm`    |
| 8   | `InOutBound_Behavior_Analysis` | trajectory cut into per-visit outbound/reward/inbound runs         | `InOutBound_Behavior_Analysis`      |
| 9   | `new_reward_center_in_out`     | per-frame labels by distance to center (reward/center/in/out)      | `generate_new_reward_center_in_out` |
| 10  | `CSD_LFP_Visualization`        | dorsal-HPC CSD + its reference LFP: CSDall, channels, lfp, lfptime | `generate_CSD_LFP_Visualization`    |
| 11  | `Ripple_Events_PAPER5`         | detected sharp-wave-ripple events, tagged by state                 | `detect_ripples_paper`              |

One file covers all 16 sessions: `SessionSummary_behavior_states_efficient` (video-based
behavior states, built by `Behavior_classification_video/`).

**Session index.** Scripts find the session data through `SessionSet16.mat` (in
`setup_paths().session_index_dir`), a 1×16 cell array of paths to the session folders. The
session index `in` (1–16) used in the scripts is the position in this array. The 16 sessions are
2 recording days from each of 8 rats, four female (marked `_F`) and four male:

| `in`   | Animal   | Days       |
| ------ | -------- | ---------- |
| 1, 2   | `1149_F` | day4, day5 |
| 3, 4   | `1151_F` | day3, day6 |
| 5, 6   | `1153_F` | day5, day7 |
| 7, 8   | `1155_F` | day3, day4 |
| 9, 10  | `1150_`  | day3, day6 |
| 11, 12 | `1143_`  | day4, day6 |
| 13, 14 | `1141_`  | day2, day5 |
| 15, 16 | `1142_`  | day3, day6 |

Each entry is that session's analysis folder, e.g. `<your-data-root>/1141_/day2/Analysis`.

## Repository structure

**Basic dataset builders** (optional; the basic datasets are provided):

- `preprocess_dataset/`: position in cm (`Neuralynx_position_pixel_to_cm`), run segmentation,
  zone labels and CSD (`InOutBound_Behavior_Analysis`, `generate_new_reward_center_in_out`,
  `generate_CSD_LFP_Visualization`). The maze center for the position conversion is picked by
  eye, so a rebuild matches `Position_Data_Maze` only if the same center is picked.
- `Behavior_classification_video/`: maze video → SLEAP keypoints → behavior states.
- `theta_sequence_ripple_analysis/detect_ripples_paper`: ripple detection (needs
  `Analyze_Theta_Cycle_Broad` from `analyze_thetacycle` in the same folder).

**Session dataset builders** (per-session datasets used by the figure scripts):

- `spike_decoding_analysis/`: place fields and Bayesian decoding (history-dependent and
  memoryless).
- `theta_sequence_ripple_analysis/`: theta cycles and theta-sequence datasets.

**Figures:** `generate_Figure_1/` … `generate_Figure_4/`, `generate_ExtendedDataFig_*` and
`generate_SupplementaryFig_*` (single files or folders). Each folder has a `*_pipeline.txt` with
its scripts, run order and inputs.

**Shared functions and configuration:** `helper_function/` (plotting, statistics, signal
processing, label names and Source Data writers; see its `README.md`), `setup_paths.m` and
`save_paths.m`.

## Figure map

The script for each published figure. For scripts in a folder, the folder's `*_pipeline.txt`
lists any scripts that must run first.

| Published                 | Script                                                                  | Notes                                                                             |
| ------------------------- | ----------------------------------------------------------------------- | --------------------------------------------------------------------------------- |
| Fig. 1a, b                | –                                                                       | schematic and histology                                                           |
| Fig. 1c, e                | `generate_Figure_1/generate_Figure_1ce`                                 |                                                                                   |
| Fig. 1d                   | `generate_Figure_1/generate_Figure_1d`                                  |                                                                                   |
| Fig. 1f                   | `generate_Figure_1/generate_Figure_1f`                                  |                                                                                   |
| Fig. 2a–g                 | `generate_Figure_2/generate_Figure_2_cycle`                             |                                                                                   |
| Fig. 2h–l                 | `generate_Figure_2/generate_Figure_2_neuron`                            |                                                                                   |
| Fig. 3a, c                | `generate_Figure_3/generate_Figure_3ac`                                 | reads two caches built by `generate_SupplementaryFig_6`                           |
| Fig. 3b, d, e, g, h       | `generate_Figure_3/generate_Figure_3`                                   |                                                                                   |
| Fig. 3f                   | `generate_Figure_3/generate_Figure_3f_behave_time`                      |                                                                                   |
| Fig. 4a, b                | `generate_Figure_4/generate_Figure4_ab_SupplementaryFig8`               |                                                                                   |
| Fig. 4c, d                | `generate_Figure_4/generate_Figure4_cd_ripple`                          | the example SWR trace in 4c has no script                                         |
| Fig. 4e, f                | `generate_Figure_4/generate_Figure4_ef_duration`                        |                                                                                   |
| Extended Data Fig. 1      | –                                                                       | histology                                                                         |
| Extended Data Fig. 2      | `generate_ExtendedDataFig_2`                                            |                                                                                   |
| Extended Data Fig. 3      | `generate_ExtendedDataFig_3`                                            |                                                                                   |
| Extended Data Fig. 4      | `generate_ExtendedDataFig_4`                                            |                                                                                   |
| Extended Data Fig. 5      | `generate_ExtendedDataFig_5/generate_ExtendedDataFig_5`                 |                                                                                   |
| Extended Data Fig. 6      | `generate_ExtendedDataFig_6`                                            | needs FMAToolbox                                                                  |
| Extended Data Fig. 7      | –                                                                       | methods schematic                                                                 |
| Extended Data Fig. 8      | `generate_ExtendedDataFig_8`                                            |                                                                                   |
| Extended Data Fig. 9      | `generate_ExtendedDataFig_9/generate_ExtendedDataFig_9`                 |                                                                                   |
| Extended Data Fig. 10a, b | `generate_ExtendedDataFig_10/generate_ExtendedDataFig_10_ab_SWR_type`   | needs the Python replay classification; 10b's occurrence rate is in c             |
| Extended Data Fig. 10c    | `generate_ExtendedDataFig_10/generate_ExtendedDataFig_10_c_distance`    |                                                                                   |
| Extended Data Fig. 10d    | `generate_ExtendedDataFig_10/generate_ExtendedDataFig_10_d_nextshuffle` |                                                                                   |
| Supplementary Fig. 1      | `generate_SupplementaryFig_1`                                           | one figure per session                                                            |
| Supplementary Fig. 2      | `generate_SupplementaryFig_2`                                           |                                                                                   |
| Supplementary Fig. 3      | `generate_SupplementaryFig_3`                                           |                                                                                   |
| Supplementary Fig. 4      | `generate_SupplementaryFig_4/generate_SupplementaryFig_4`               |                                                                                   |
| Supplementary Fig. 5      | `generate_SupplementaryFig_5`                                           |                                                                                   |
| Supplementary Fig. 6      | `generate_SupplementaryFig_6(in)`                                       | one figure per session; printed for `in` = 1, 3, 5, 8, 10, 12, 13, 16             |
| Supplementary Fig. 7      | `generate_SupplementaryFig_7`                                           |                                                                                   |
| Supplementary Fig. 8      | `generate_Figure_4/generate_Figure4_ab_SupplementaryFig8`               | drawn with Fig. 4a, b                                                             |
| Supplementary Table 1     | –                                                                       | SWS and REM epochs from `figure_1_sleep_analysis`                                 |
| Supplementary Table 2     | –                                                                       | decoding error from the 250 ms decodes of `spike_decoding_two_methods`            |
| Supplementary Table 3     | `generate_SupplementaryFig_7`                                           | 7f and 7g statistics in its `*_stats_hd<hd>.txt` reports; 7e's in the panel title |
| Supplementary Videos 1–3  | –                                                                       |                                                                                   |

## Run order

**From the basic datasets to the figures:**

1. `spike_decoding_analysis/` → place fields and Bayesian decoding.
2. `figure_1_spectrum_HPC_layer_trial_sleep` → `theta_delta_LFP_HPC`.
3. `theta_sequence_ripple_analysis/theta_sequence_analysis` → theta-cycle and theta-sequence
   datasets.
4. `generate_Figure_*`, `generate_ExtendedDataFig_*` and `generate_SupplementaryFig_*`. A few
   need another script first; each folder's `*_pipeline.txt` says which.

**Regenerating the basic datasets (optional)**, in this order (`Arm_Visit_Confirmed` and
`HPC_Layer_Channel_LFP` have no rebuild script):

1. `preprocess_dataset/` → `Position_Data_Maze_reproduce`,
   `InOutBound_Behavior_Analysis_reproduce`, `new_reward_center_in_out_reproduce`,
   `CSD_LFP_Visualization_reproduce`.
2. `Behavior_classification_video/` → `SessionSummary_behavior_states_efficient`.
3. `figure_1_spectrum_HPC_layer_trial_sleep` → `theta_delta_LFP_HPC`, read by step 4.
4. `theta_sequence_ripple_analysis/analyze_thetacycle` → `Analyze_Theta_Cycle_Broad`.
5. `theta_sequence_ripple_analysis/detect_ripples_paper` → `Ripple_Events_PAPER5_reproduce`
   (needs steps 3 and 4).

## Requirements

Developed and tested on **MATLAB R2021b**, with the **Signal Processing**, **Image Processing**
and **Statistics and Machine Learning** toolboxes. The **Curve Fitting** toolbox is needed by one
script only (`generate_ExtendedDataFig_6`, for `smooth(...,'rloess')`).

Two external MATLAB packages are needed, each by one script (not included; install them and
add them to the MATLAB path):

- **Chronux** (multitaper spectra): `figure_1_spectrum_HPC_layer_trial_sleep`.
- **FMAToolbox** (`CircularRegression` and the functions it calls): `generate_ExtendedDataFig_6`.

Third-party code included here is listed in `THIRD_PARTY_NOTICES.md`.

**Outside MATLAB.** Two steps use external tools:

- **Extended Data Fig. 10 replay classification**: **Python 3.10** (run with 3.10.19) with
  `numpy`, `pandas`, `h5py`, `matplotlib` and **`replay_trajectory_classification`**
  (Denovellis et al. 2021), via the notebook
  `generate_ExtendedDataFig_10/ExtendedDataFig_10_SWR_Classification.ipynb`.
- **Behavior classification**: **SLEAP** keypoint tracking of the maze video;
  `Behavior_classification_video/` prepares its input and reads its `.csv` output.

**Starting point.** `preprocess_dataset/` starts from the extracted `Position_Data_Raw` and
`LFP_CSD` datasets. Reading raw Neuralynx (`.ncs`, `.nev`, `.nvt`) or SpikeGLX (`.bin`) files and
spike sorting (Kilosort/Phy) are not part of this repository.

## Statistics and reproducibility

Shuffle and permutation statistics are computed **without a fixed random seed**, so each run
draws new surrogates. Reported p-values come from one run; re-running reproduces them within
Monte Carlo error rather than exactly. The reported trends do not change, although a value near
a significance threshold can fall on either side of it.

The exception is Extended Data Fig. 8b, whose shuffle uses a fixed seed (`rng('default')`), so it
reproduces exactly.

The unseeded draws that affect a reported value are in six places:

| Where                                                                                  | What comes from the draw                                                                                            |
| -------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------- |
| `generate_Figure_2_cycle`                                                              | Figure 2f, the CSD-vs-immobility surrogate correlations                                                             |
| `Figure4_future_prediction_data_final`                                                 | the next-arm shuffle behind Figure 4a, and the reward-zone null Extended Data Fig. 8 reads from its cache           |
| `generate_ExtendedDataFig_10_d_nextshuffle`                                            | Extended Data Fig. 10d                                                                                              |
| `theta_sequence_analysis` (100 draws per session × zone × behavior × window)           | `SESSION_LINESWEEP_P` and `SESSION_QUAD_IDX_P` in `Figure_3_2026_review_data_ThetaSeq_Quant_hd<hd>_meanseqtype1_v2` |
| `spike_subsample_decoding` (5 draws per session × location × behavior)                 | every `subsampled_*` column of Extended Data Fig. 5b–5e, and the subsampled series of 5a                            |
| `generate_ExtendedDataFig_9` (one matched control per CA1 ripple)                      | the `Matched` blocks of Extended Data Fig. 9                                                                        |

## Data availability

The raw electrophysiology recordings and the processed per-session `.mat` datasets
(~165 files and 400–650 GB per session) are not in standardized formats and are not part of this
repository. They can be made available without restrictions upon request to the corresponding
authors. Source data for the figures are provided with the paper.

## Code authorship

Custom MATLAB code, figures, and datasets in this repository were created by the author.
Several functions are adapted from code by Brad E. Pfeiffer (see `THIRD_PARTY_NOTICES.md`).
AI was used for code organization, annotation, review, and edit.

## Citation & license

If you use this code, please cite the paper above; `CITATION.cff` holds the same reference in
machine-readable form. The code is released under the MIT license (`LICENSE`); included third-party
code keeps its own terms (`THIRD_PARTY_NOTICES.md`).
