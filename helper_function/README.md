# helper_function

Shared functions used by the scripts. `setup_paths.m` adds the repository, including this
folder, to the MATLAB path.

- Analysis: `match`, `angle_to_right`, `linearize_8arm`, `linearize_8arm_placefield`,
  `linearize_placefield`, `calculate_location_movement`, `find_low_theta_segments`,
  `gaussian_smooth`, `get_segment`, `compute_behavior_SWS_*`.
- Signal processing: `LFPfilt`, `thetafilt_npx` and `deltafilt_npx` (band-pass, then Hilbert
  power and phase), `ripple_filter` and `SharpWave_filter` (SWR detection),
  `CALCULATE_VELOCITY`.
- Plotting: `slanCM` (with `slanCM_Data.mat`), `shaded_errbar`, `density_scatter`,
  `violin_mean_sd`, `save_figure`.
- Names: `behavior_labels`, `hpc_layer_labels`, `session_labels`.
- Source Data: `source_data_panels`, `source_data_write`, `source_data_bundle`.
- CircStat circular statistics (`circ_*`) and the local wrapper `circ_meand`.

`CircularRegression` (FMAToolbox) is not included; only `generate_ExtendedDataFig_6` needs it.
See `THIRD_PARTY_NOTICES.md`.

**Figures.** `save_figure(title)` saves the current figure as `<title>.fig` in
`setup_paths().figures_dir`. `save_figure(title, fontsize)` also adds the title as an
annotation and sets line widths, marker sizes and font sizes. An optional third argument sets
the folder.

**Violins.** `violin_mean_sd(x, y, half_width, color)` draws the distribution of `y` as a narrow
violin at `x`, with its mean and SD. Figure 4a and Extended Data Figs. 8 and 10d use it for the
500 shuffle draws of each condition.

**Names.**

- `behavior_labels()`: `immobility, rearing, micromovements, head scanning, turning, running`.
  `behavior_labels('tags')` gives names for table columns, and `behavior_labels('fields')` the
  struct field names in the `.mat` files (`rear_like`, `mini_movement`, `head_scan`,
  `in_place_turn`), which must not be changed.
- `hpc_layer_labels()`: `CA1 sp, CA1 sr, CA1 slm, DG oml, DG mml, DG gcl, CA3`, superficial to
  deep (column `i` of `LFP_HPC`). Also `'tags'` and `'probe11'` (with the four ventral sites).
- `session_labels()`: `Rat #1149 session 1` … `Rat #1142 session 2`, from the session folders
  in `SessionSet16`. Also `'rat'` and `'tags'`.

**Source Data.**

- `source_data_panels()` lists the panels and their file names; `source_data_panels('1c')`
  returns one row.
- `source_data_write('1c', T)` writes `Figure_1c.csv` to `setup_paths().data_excel_dir`.
  `source_data_write('1d', T, 'position')` writes a part, `Figure_1d_position.csv`, for panels
  whose sub-panels have different sampling.
- `source_data_bundle(2)` combines the CSVs into `Source_Data_Figure_2.xlsx`, one sheet per
  panel. `source_data_bundle('ED8')` builds `Source_Data_Extended_Data_Figure_8.xlsx` and
  `source_data_bundle('Supp')` builds `Supplementary_Data_1.xlsx` (all Supplementary figures).
  With no argument, it reports which panels have been written.
- Nothing is written when `write_source_data` is false in `setup_paths.m`.
