function paths = setup_paths()
%SETUP_PATHS File paths used by all scripts in this repository.
% Edit the paths in the "User configuration" sections below.
%
% Output goes under processed_data_dir: .mat caches at its root, figures in
% Figures\ and tables (including Source Data) in Data_Excels\.

repo_root = fileparts(mfilename('fullpath'));

% Add the repository and all its subfolders to the MATLAB path.
addpath(genpath(repo_root));

% ---- User configuration: required ----
% Folder holding SessionSet16.mat, the list of the 16 session folders.
paths.session_index_dir = 'C:\path\to\session_index';
% Output folder (caches, figures, tables).
paths.processed_data_dir = 'C:\path\to\processed_data';

% ---- User configuration: optional (Extended Data Fig. 10 and behavior video only) ----
% Folder shared with the Extended Data Fig. 10 Python notebook.
paths.replay_dir = 'C:\path\to\replay_analysis';
% Raw Neuralynx video (Behavior_classification_video only).
paths.neuralynx_raw_dir = 'C:\path\to\Neuralynx_Data';
% Set to false to skip writing Source Data files.
paths.write_source_data = true;

% ---- Derived: do not edit ----
paths.figures_dir = fullfile(paths.processed_data_dir, 'Figures');
paths.data_excel_dir = fullfile(paths.processed_data_dir, 'Data_Excels');
paths.neuralynx_video_dir = fullfile(paths.processed_data_dir, 'Neuralynx_video', 'Videos');
paths.replay_types_csv_path = fullfile(paths.replay_dir, 'all_sessions_replay_types.csv');
