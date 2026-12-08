% generate_Figure_3ac.m
% -----------------------------------------------------------------------------
% Figure 3a, c: decoding examples: dorsal-layer LFP, CSD, and decoded position on the
% linearized 8-arm maze with the rat's position and velocity.
%   figure(1): 3a, rat 1150 (in = 10), 3703.5-3706.5 s
%   figure(2): 3c, rat 1143 (in = 12), 8332.65-8335.65 s
%
% Inputs: decode_example_local_10 and decode_example_12 (from generate_SupplementaryFig_6).
% Output: two figures and Source Data (lfp_csd, decode and position files per panel).
% Requires: Image Processing toolbox.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();
cachedir = paths.processed_data_dir;

% panel | session | cache | published window | LFP trace scaling (display only)
panelset = {'3a', 10, 'decode_example_local_10', [3703.5  3706.5 ], 60; ...
            '3c', 12, 'decode_example_12',       [8332.65 8335.65], 60};

puor=slanCM('PuOr');puor=puor(256:-1:1,:);

for p = 1:size(panelset,1)
    panel     = panelset{p,1};
    in        = panelset{p,2};
    cachename = panelset{p,3};
    win       = panelset{p,4};
    factor    = panelset{p,5};

    cd(cachedir);
    if exist([cachename,'.mat'],'file')~=2
        error('generate_Figure_3ac:missingCache', ...
            ['Missing cached dataset %s. Run generate_SupplementaryFig_6(%d) to build it.'], ...
            cachename, in);
    end
    S = load(cachename);

    if win(1) < S.timeset(1)-1e-6 || win(2) > S.timeset(end)+1e-6
        error('generate_Figure_3ac:windowOutsideCache', ...
            'Panel %s window [%g %g] is not inside the cached window [%g %g] of %s.', ...
            panel, win(1), win(2), S.timeset(1), S.timeset(end), cachename);
    end

    % Three clocks: LFP/CSD at 625 Hz, decoding every 5 ms, video at ~30 Hz.
    ind_lfp = S.lfpexample(:,1) >= win(1) & S.lfpexample(:,1) <= win(2);
    ind_dec = S.deseqfull(:,1)  >= win(1) & S.deseqfull(:,1)  <= win(2);
    ind_pos = S.posexample(:,1) >= win(1) & S.posexample(:,1) <= win(2);

    t_lfp  = S.lfpexample(ind_lfp,1);
    lfp7   = S.lfpexample(ind_lfp,2:8);          % z-scored per layer over the session
    csd_all = imgaussfilt(S.csdexample,1);
    csd     = csd_all(:,ind_lfp);
    t_dec  = S.deseqfull(ind_dec,1);
    post   = S.linear_maze_full(:,ind_dec);      % NaN where a decode bin has no data
    ratpos = S.ratpos_full(ind_dec);
    t_pos  = S.posexample(ind_pos,1);
    vel    = S.posexample(ind_pos,5);

    %% ---- the panel: LFP, CSD, decode ----
    figure(p);
    subplot(6,1,[1 2]);
    for j=1:7
        if j==4
            hold on;plot(t_lfp,lfp7(:,j)*factor+S.dHPC_layer7channel3(j,2),'r');
        else
            hold on;plot(t_lfp,lfp7(:,j)*factor+S.dHPC_layer7channel3(j,2),'Color',[1 1 1]*0);
        end
    end
    hold on;plot(win(1)*[1 1],factor*[0 3]+S.dHPC_layer7channel3(3,2),'r');
    yticks(S.dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
    ylabel('Depth on Probe');xlim(win);xticks([]);
    title(sprintf('Figure %s - session %d, %.2f-%.2f s', panel, in, win(1), win(2)));

    a1=subplot(6,1,[3 4]);
    imagesc(t_lfp,[S.channels(1,3) S.channels(end,3)],csd);set(gca,'YDir','normal');
    colormap(a1,puor);
    yticks(S.dHPC_layer7channel3(end:-1:1,2));yticklabels(flip(hpc_layer_labels()));
    ylabel('Depth on Probe');xlim(win);xticks([]);
    % Color scale from the full, unsmoothed array (0.157 for 3a, 0.0796 for 3c).
    caxis(0.8*max(abs(S.csdexample(:)))*[-1 1]);co=colorbar;co.Label.String='CSD value';

    gap=3;
    post_disp=zeros(315+9*gap,size(post,2));
    post_disp(1:35,:)=post(1:35,:);
    for i=1:8
        post_disp(36+gap+(i-1)*(gap+35):70+gap+(i-1)*(gap+35),:)=post(1+i*35:35+i*35,:);
    end
    a1=subplot(6,1,[5 6]);
    imagesc([t_dec(1) t_dec(end)],[-0.5 8.5],post_disp);set(gca,'YDir','normal');
    colormap(a1,"hot");
    hold on;plot(t_dec,ratpos,'c.');
    hold on;plot(t_pos,vel*9/100-0.5,'m');      % velocity rescaled onto the arm axis
    ylabel('Arm #');yline(0.5:7.5,'w','LineWidth',3);
    xlim(win);xlabel('Time (s)');
    caxis([0 max(S.linear_maze_full(:))]);co=colorbar;co.Label.String='Decoded probability';

    figure_title=['Figure_',panel,'_decode_example'];save_figure(figure_title,12);

    %% ---- Source Data ----------------------------------------------------
    % One file per clock. LFP is z-scored per layer; CSD is the smoothed array
    % that is plotted.
    csd_names = arrayfun(@(c) sprintf('CSD_ch%d', c), S.channels(:,3), 'UniformOutput', false)';
    T = array2table([t_lfp, lfp7, csd'], ...
        'VariableNames', [{'time_s'}, strcat(hpc_layer_labels('tags'),'_LFPz'), csd_names]);
    source_data_write(panel, T, 'lfp_csd');

    % 315 linearized bins: 35 center bins, then 8 arms of 35 bins.
    post_names = arrayfun(@(k) sprintf('post_center_b%02d',k), 1:35, 'UniformOutput', false);
    for i = 1:8
        post_names = [post_names, ...
            arrayfun(@(k) sprintf('post_arm%d_b%02d',i,k), 1:35, 'UniformOutput', false)]; %#ok<AGROW>
    end
    Tdec = array2table([t_dec, ratpos, post'], ...
        'VariableNames', [{'time_s','rat_linear_position_arm'}, post_names]);
    source_data_write(panel, Tdec, 'decode');

    % Velocity (video clock), exported in cm/s.
    Tpos = table(t_pos, vel, 'VariableNames', {'time_s','velocity_cm_s'});
    source_data_write(panel, Tpos, 'position');

    clear S
end
