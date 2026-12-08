% generate_SupplementaryFig_2.m
% -----------------------------------------------------------------------------
% Supplementary Fig. 2: mean LFP across the theta cycle for each behavior, in the
% 7 dorsal layers.
%
% Input: Figure2_theta_quantification_review_v3 (from generate_Figure_2_cycle).
% Output: one figure.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
datadir=paths.processed_data_dir;

% Behavior names - 6 categories
beh_names_6 = behavior_labels();

% Load behavior-grouped data (6 behavior categories)
cd(datadir);load('Figure2_theta_quantification_review_v3','thetacycle_lfp');
HPC_layer_name = hpc_layer_labels('probe11');

defaultcolor6 = [1.00 0.00 0.00;   % 1 immobility - red
                 0.71 0.06 1.00;   % 2 rearing - purple
                 0.84 0.61 1.00;   % 3 micromovements - light purple
                 0.69 0.74 1.00;   % 4 head scanning - light blue
                 0.68 1.00 0.96;   % 5 turning - cyan
                 0.17 0.30 1.00];  % 6 running - blue

for h=1:7
    figure(4);subplot(4,2,h);
    for b=1:6
        a=squeeze(thetacycle_lfp(b,:,h,:));
        hold on;shaded_errbar([5:10:715],[a;a],defaultcolor6(b,:));
    end
    xticks([0:360:720]);
    xlabel('Theta Phase');ylabel('Mean LFP Voltage (zscore)');title(HPC_layer_name(h));xlim([0 720]);
end
legend(beh_names_6{1},'',beh_names_6{2},'',beh_names_6{3},'',beh_names_6{4},'',beh_names_6{5},'',beh_names_6{6},'');
figure(4);figure_title='SupplementaryFig_2_thetacycle';save_figure(figure_title,12);
