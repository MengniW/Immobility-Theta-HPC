% generate_SupplementaryFig_3.m
% -----------------------------------------------------------------------------
% Supplementary Fig. 3: theta-cycle CSD for each behavior, per session (4 x 4 grid),
% with the mean LFP of the 7 dorsal layers overlaid.
%
% Inputs: Figure2_theta_quantification_review_v3 (from generate_Figure_2_cycle),
%   Analyze_Theta_Cycle_Broad (from analyze_thetacycle), SessionSet16.
% Output: one figure.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
homedir=paths.session_index_dir;cd(homedir);load('SessionSet16');
datadir=paths.processed_data_dir;
puor=slanCM('PuOr');puor=puor(256:-1:1,:);
plotcolors=slanCM('dense',16);

% Behavior names - 6 categories
beh_names_6 = behavior_labels();

% Load behavior-grouped CSD data (6 behavior categories)
cd(datadir);load('Figure2_theta_quantification_review_v3','thetacycle_csdset','thetacycle_lfp');
HPC_layer_name = hpc_layer_labels('probe11');

figure(1);clf;set(gcf,'Color','w');
for in=1:16
    savedir=SessionSet16{in};
    cd(savedir);
    load('Analyze_Theta_Cycle_Broad','dHPC_layer7channel3');
    thetacycle_csd=thetacycle_csdset{in};
    
    subplot(4,4,in);
    % Concatenate CSD across the 6 behaviors
    a=[];b_lfp=[];
    for b=1:6
        a=[a,squeeze(thetacycle_csd(b,:,:))'];
        b_lfp=[b_lfp,squeeze(thetacycle_lfp(b,:,1:7,in))'];
    end
    
    imagesc([0 6*36],[ ],a);set(gca,'YDir','normal');
    for bline=1:6
        xline(bline*36,'k');
    end
    colormap(puor);
    
    for i=1:7
        hold on;plot([1:36*6],b_lfp(i,:)*2+dHPC_layer7channel3(i,4),'k');
    end
    hold on;plot([0 0],[0 3]*2+dHPC_layer7channel3(2,4),'r');
    yticks(dHPC_layer7channel3(end:-1:1,4));yticklabels(HPC_layer_name(7:-1:1));ylabel('Channel on Probe');
    xticks([0.5:1:5.5]*36);xticklabels(beh_names_6);xlabel('Theta cycles grouped by behavior type');
    caxis(0.8*max(abs(a(:)))*[-1 1]);colorbar;
    title(['Session ',num2str(in)]);
    
end
figure(1);figure_title='SupplementaryFig_3_CSD';save_figure(figure_title,12);
