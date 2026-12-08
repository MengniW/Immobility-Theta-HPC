% save_paths.m
% Run once per computer: adds this repository and its subfolders to the saved
% MATLAB path. Re-run if you move the folder.
here = fileparts(mfilename('fullpath'));   % this file lives at the repo root
addpath(genpath(here));
savepath;
fprintf('Saved to MATLAB path: %s (and all subfolders).\n', here);
