% generate_Figure_2_neuron.m
% -----------------------------------------------------------------------------
% Figure 2h-l: theta-phase firing of single units by behavior (6 behaviors), for
% dCA1 and dCA3/DG principal cells and interneurons, 16 sessions. Per unit: phase
% tuning (modulation index, peak phase and rate, mean rate, resultant length,
% Rayleigh p); for CA1 principal cells, the major and minor firing peaks.
%
% Inputs (per session): theta_trough_trough_2_v4 and Analyze_Theta_Cycle_Broad (from
%   theta_sequence_ripple_analysis), Spike_Data_decode_trial_sleepbox,
%   SessionSummary_behavior_states_efficient, SessionSet16.
% Output: caches Decode_Spike_review_v4 (per session) and Figure2_neuron_review_v4
%   (built on first run), one figure, a statistics file, and Source Data for
%   Figure 2h-l.
% Requires: Statistics and Signal Processing toolboxes.
% -----------------------------------------------------------------------------
clear all; close all;
paths = setup_paths();

%% Section 1: Setup
homedir = paths.session_index_dir;
cd(homedir); load('SessionSet16');
datadir = paths.processed_data_dir;

% Behavior names (6 categories)
beh_names = behavior_labels();
beh_names_raw = behavior_labels('tags');

neuron_colname={'1.Neuron ID','2.Depth on Probe','3. Quality Class','4.Unit Type'};
spike_colname={'1.Spike Time','2.Neuron ID','3.Theta phase','4.Thetacycle id 13','5.Behavior label'};

if ~exist(fullfile(datadir,'Figure2_neuron_review_v4.mat'),'file')  % recompute only if the cached dataset is missing
    % Load behavior data
    cd(datadir); load('SessionSummary_behavior_states_efficient.mat');

    thetacycle_N=[];neuronall=[];neuron_firerateall=[];timedur=[];LFP_Frequency=625;spike_N_cutoff=15;
    
    for in=1:16
        savedir=SessionSet16{in};
        cd(savedir);
        load('theta_trough_trough_2_v4','thetacycle');
        load('Analyze_Theta_Cycle_Broad','reftheta','lfptime_trial');
        load('Spike_Data_decode_trial_sleepbox.mat','unit_decode','spike_trial');
        
        % Filter neurons by quality
        ind=unit_decode(:,10)<=3;
        neuron=unit_decode(ind,[1,5,10,16,17]);
        neuron(:,1)=[1:size(neuron,1)];
        ind=spike_trial(:,4)<=3;
        spike=spike_trial(ind,1:2);spike(:,3)=0;
        for i=1:size(neuron,1)
            ind=spike(:,2)==neuron(i,5);
            spike(ind,3)=neuron(i,1);
        end
        spike=spike(:,[1,3]);
        neuron=neuron(:,1:4);
        
        % Match spike times to theta phase
        ruler=lfptime_trial(:,1);template=spike(:,1);
        [outputindex,~]=match(template,ruler,0);
        spike(:,3:4)=[reftheta(outputindex,4),lfptime_trial(outputindex,5)];
        
        % Assign behavior states to theta cycles using time matching
        S=S_set{in}; P=P_set{in};
        states = double(S.immobility) + 2*double(S.rear_like) + 3*double(S.mini_movement) + ...
            4*double(S.head_scan) + 5*double(S.in_place_turn) + 6*double(S.running);
        ruler_beh=P.time_sec;
        template_beh=thetacycle(:,6);
        [outputindex_beh,~] = match(template_beh, ruler_beh, 0);
        thetacycle(:,86) = states(outputindex_beh);
        
        % Count theta cycles per behavior
        for b=1:6
            indb = thetacycle(:,86)==b & thetacycle(:,79)==0;
            thetacycle_N(in,b) = sum(indb);
        end
        
        % Calculate time duration in each behavior (for rate normalization)
        for b=1:6
            indb = thetacycle(:,86)==b & thetacycle(:,79)==0;
            lia = ismember(lfptime_trial(:,5), thetacycle(indb,13));
            timedur(in,b,:) = histcounts(reftheta(lia,4), [0:10:360]) / LFP_Frequency;
        end
        
        % Compute firing rates for each neuron and behavior
        neuron(:,5)=0;spike(:,5)=0;
        neuron_firerate=nan*ones(size(neuron,1),6,36,4);  % neuron x behavior x phase x metric
        neuron_fireindex=nan*ones(size(neuron,1),6,8);    % neuron x behavior x stats
        
        for n=1:size(neuron,1)
            indn=spike(:,2)==neuron(n,1);
            neuron(n,5)=sum(indn);
            
            if sum(indn)>=spike_N_cutoff
                for b=1:6
                    indb = thetacycle(:,86)==b & thetacycle(:,79)==0;
                    lia = ismember(spike(:,4), thetacycle(indb,13));
                    ind_spike = lia & indn;
                    
                    if sum(ind_spike)>=spike_N_cutoff
                        spike(ind_spike,5) = b;
                        
                        neuron_firerate(n,b,:,1) = histcounts(spike(ind_spike,3), [0:10:360]); % raw spike count
                        neuron_firerate(n,b,:,2) = squeeze(neuron_firerate(n,b,:,1)) ./ squeeze(timedur(in,b,:)); % firing rate
                        
                        a = gaussian_smooth(squeeze(neuron_firerate(n,b,:,2)));
                        neuron_firerate(n,b,:,3) = a; % smoothed firing rate
                        neuron_firerate(n,b,:,4) = (a-min(a))/(max(a)-min(a)); % normalized
                        
                        [M,I] = max(a);
                        [mu,r] = circ_meand(spike(ind_spike,3));
                        spi = spike(ind_spike,3)*pi/180;
                        [pval] = circ_rtest(spi);
                        
                        % 1.spike n | 2.mod index | 3.peak phase | 4.peak rate | 5.mean rate | 6.mean phase | 7.resultant length | 8. pval phase lock
                        neuron_fireindex(n,b,:) = [sum(ind_spike), (max(a)-min(a))/max(a), I*10-5, max(a), mean(a), mu, r, pval];
                    end
                end
            end
        end
        
        neuron(:,6)=in;
        neuronall=[neuronall;neuron];
        neuron_firerateall=cat(1,neuron_firerateall,neuron_firerate);
        
        cd(savedir);save('Decode_Spike_review_v4',"neuron","spike",'spike_colname','neuron_colname','neuron_firerate','neuron_fireindex','timedur','thetacycle','-v7.3');
        fprintf('Session %d/16 completed and saved\n', in);
    end
    
    % Collect data from all sessions
    types=[1,2,5,6];neuronall=[];neuron_firerateall=[];neuron_fireindexall=[];
    for in=1:16
        savedir=SessionSet16{in};
        cd(savedir);
        load('Decode_Spike_review_v4');
        lia=ismember(neuron(:,4),types);
        neuronall=[neuronall;neuron(lia,:)];
        neuron_firerateall=cat(1,neuron_firerateall,neuron_firerate(lia,:,:,:));
        neuron_fireindexall=cat(1,neuron_fireindexall,neuron_fireindex(lia,:,:));
    end
    
    % CA1 principal cells bimodality analysis
    ca1ind=neuronall(:,4)==1;
    ca1_fire=neuron_firerateall(ca1ind,:,:,:);
    ca1_index=neuron_fireindexall(ca1ind,:,:);
    ca1=neuronall(ca1ind,:);
    pkall=[];ca1_bimodality=nan(size(ca1_index,1),6,2,9);
    
    for i=1:size(ca1_index,1)
        for b=1:6
            if ca1_index(i,b,1)>=spike_N_cutoff
                a=squeeze(ca1_fire(i,b,:,3))';
                a=[a,a];
                [M,I]=min(a);
                a1=a(I:I+35);
                [pks,locs]=findpeaks(a1(:),'MinPeakDistance',1);
                pk1=[locs+I-1,pks,locs];
                lc=pk1(:,1)-36*(pk1(:,1)>36);
                pk1(:,5)=lc;
                pk1(:,6)=0;
                pk1(:,7)=b;
                pk1(:,8)=ca1(i,3);
                
                % Major peak window: 70-280 deg (bins 8:28).
                ind= lc>=8 & lc<=28; pk1(ind,6)=1; % major peak
                pk1(~ind,6)=2; % minor peak
                ind=pk1(:,6)>0;pk1=pk1(ind,:);
                
                for k=1:2
                    ind=pk1(:,6)==k;
                    if sum(ind)==1
                        ca1_bimodality(i,b,k,1:5)=pk1(ind,1:5);
                    elseif sum(ind)==0
                        ca1_bimodality(i,b,k,1:5)=nan;
                    elseif sum(ind)>1
                        pk2=pk1(ind,:);
                        [M,I]=max(pk2(:,2));
                        ca1_bimodality(i,b,k,1:5)=pk2(I,1:5);
                    end
                end
                % Mean rate in the major (bins 8:28) and minor (bins 29:43 of the
                % doubled curve) windows.
                ca1_bimodality(i,b,:,6)=[nanmean(a(8:28)),nanmean(a(29:43))];
                ca1_bimodality(i,b,:,7:8)=ca1_bimodality(i,b,:,[2,6])./ca1_bimodality(i,b,1,[2,6]);
                pkall=[pkall;pk1];
            end
        end
    end
    ca1_bimodality(:,:,:,9)=ca1_bimodality(:,:,:,5)*10-5;
    
    cd(datadir);save('Figure2_neuron_review_v4','ca1_bimodality','ca1',"ca1_fire",'ca1_index','neuronall','neuron_firerateall', ...
        'neuron_fireindexall','pkall','spike_N_cutoff','beh_names','beh_names_raw','thetacycle_N','-v7.3');
else
    cd(datadir);load('Figure2_neuron_review_v4');
    beh_names = behavior_labels();
    beh_names_raw = behavior_labels('tags');
end

%---------------------------------------------------------------------------------
% Plotting
unittype4 = {'dCA1 Principal','dCA3DG Principal','dCA1 Interneuron','dCA3DG Interneuron'};
unittype4_padded = {'dCA1 Principal','','dCA3DG Principal','','dCA1 Interneuron','','dCA3DG Interneuron',''};
bgroup = beh_names;
types=[1,2,5,6];ylimset=[6,7,28,28];
defaultcolor6 = [ ...
    0.000, 0.447, 0.741;  % blue
    0.850, 0.325, 0.098;  % orange
    0.929, 0.694, 0.125;  % yellow/gold
    0.494, 0.184, 0.556;  % purple
    0.466, 0.674, 0.188;  % green
    0.301, 0.745, 0.933]; % light blue/cyan

fign=2;pn1=2;pn2=4;spike_N_cutoff=15;

% Source Data columns shared by all panels: cell type, session and neuron id.
cell_type4 = {'CA1 PN','CA3/DG PN','CA1 INTN','CA3/DG INTN'};
nPhase     = size(neuron_firerateall,3);
phase_deg  = (5:10:(nPhase*10-5))';
beh_tag    = beh_names_raw;
sd_ids = @(N, i, n_i) table(N(:,6), N(:,1), repmat(cell_type4(i), n_i, 1), ...
    'VariableNames', {'session','neuron_id','cell_type'});
T2h = table(); T2i = table(); T2j = table(); T2k = table(); T2l = table();

% 1. below generate Figure 2j - mean firing rate by theta phase, immobility and running
% Neurons with at least spike_N_cutoff spikes in at least one behavior (the same
% selection is used for 2h, 2i, 2k and 2l).
pub_beh = [1 6];
for i=1:4
    figure(fign);subplot(pn1,pn2,i);
    ind=min(neuron_fireindexall(:,:,1),[],2)>=spike_N_cutoff & neuronall(:,4)==types(i);
    for b=pub_beh
        y=squeeze(neuron_firerateall(ind,b,:,2))';y=[y;y];
        hold on;shaded_errbar([5:10:715],y,defaultcolor6(b,:));
    end
    xlim([0 720]);xlabel('Theta Phase');title([unittype4{i},': N = ',num2str(sum(ind))]);
    ylabel('Mean Firing Rate');ylim([0 ylimset(i)]);xticks([0:360:720]);
    if i==1
        legend(reshape([beh_names(pub_beh); repmat({''},1,numel(pub_beh))],1,[]));
    end

    % Source Data 2j: per-neuron curves, 36 phase bins each.
    n_i = sum(ind);
    rate_imm = reshape(neuron_firerateall(ind,pub_beh(1),:,2), n_i, nPhase);
    rate_run = reshape(neuron_firerateall(ind,pub_beh(2),:,2), n_i, nPhase);
    T2j = [T2j; [table(repelem(neuronall(ind,6), nPhase, 1), ...
                       repelem(neuronall(ind,1), nPhase, 1), ...
                       repmat(cell_type4(i), n_i*nPhase, 1), ...
                       repmat(phase_deg, n_i, 1), ...
                       'VariableNames', {'session','neuron_id','cell_type','phase_deg'}), ...
                 array2table([reshape(rate_imm', [], 1), reshape(rate_run', [], 1)], ...
                       'VariableNames', strcat('rate_hz_', beh_tag(pub_beh)))]];
end
source_data_write('2j', T2j);

% 2. below generate Figure 2i - proportion of significantly phase-locked neurons per behavior
figure(fign);subplot(pn1,pn2,5);figdata=[];comp=[];nss=[];
for i=1:4
    ind=min(neuron_fireindexall(:,:,1),[],2)>=spike_N_cutoff & neuronall(:,4)==types(i);
    plock=squeeze(neuron_fireindexall(ind,:,8));
    y=sum(plock<=0.05,1)./sum(isfinite(plock),1);
    hold on;plot([1:6],y,'Color',defaultcolor6(mod(i-1,6)+1,:),'LineWidth',2);
    figdata(i,:)=y;
    n1=sum(isfinite(plock),1);n2=sum(plock<=0.05,1);
    nss(i,:)=n1;
    for b=1:6
        comp(i,b)=binocdf(n2(b)-1,n1(b),0.05,'upper'); % right-tail: P(X >= n2(b)) under Binomial(n1,0.05)
    end

    % Source Data 2i: per-neuron Rayleigh p values.
    n_i = sum(ind);
    T2i = [T2i; [sd_ids(neuronall(ind,:), i, n_i), ...
                 array2table(reshape(neuron_fireindexall(ind,:,8), n_i, 6), ...
                       'VariableNames', strcat('rayleigh_p_', beh_tag))]];
end
source_data_write('2i', T2i);
xticks([1:6]);xticklabels(bgroup);xlim([.5 6.5]);xlabel('Behavior Type');
ylabel('Neuron Sig Percent');
title_lines = cell(4,1);
for ti=1:4
    title_lines{ti} = [unittype4{ti}, ' p: ', num2str(comp(ti,:),2)];
end
title(title_lines);
ylim([0 1]);%legend(unittype4);
stats5 = struct('bin_p',comp,'ns',nss);

% 3. below generate Figure 2k - theta modulation index by behavior, two-way ANOVA (behavior x cell type)
ns=[];comp_sr=[];stats_sr=[];ns_sr=[];
y_all=[];beh_all=[];type_all=[];
for i=1:4
    figure(fign);subplot(pn1,pn2,6);
    ind=min(neuron_fireindexall(:,:,1),[],2)>=spike_N_cutoff & neuronall(:,4)==types(i);
    y=squeeze(neuron_fireindexall(ind,:,2));
    hold on;shaded_errbar([1:6],y',defaultcolor6(mod(i-1,6)+1,:));
    ns(i)=size(y,1);
    % flatten for two-way ANOVA
    n_i=size(y,1);
    y_all=[y_all; y(:)];
    beh_all=[beh_all; reshape(repmat(1:6,n_i,1),[],1)];
    type_all=[type_all; i*ones(n_i*6,1)];
    % Paired signed-rank: right-tail H0: run > immobility (col 6 > col 1)
    [pv_sr,~,stat_sr] = signrank(y(:,6), y(:,1), 'tail','right', 'method','approximate');
    comp_sr(i) = pv_sr;
    if isfield(stat_sr,'zval'), stats_sr(i) = stat_sr.zval; else, stats_sr(i) = NaN; end
    ns_sr(i) = size(y,1);

    % Source Data 2k: per-neuron modulation indices.
    T2k = [T2k; [sd_ids(neuronall(ind,:), i, n_i), ...
                 array2table(reshape(y, n_i, 6), 'VariableNames', strcat('mod_index_', beh_tag))]];
end
source_data_write('2k', T2k);
% Two-way ANOVA with interaction
[anova2_p, anova2_tbl] = anovan(y_all, {beh_all, type_all}, ...
    'model','interaction', 'varnames',{'Behavior','CellType'}, 'display','off');
% Pull F-statistics from the table (col 6 = F, col 7 = p, rows 2-4 = Behavior, CellType, interaction)
anova2_F = nan(1,3);
for r=1:3
    if size(anova2_tbl,1) >= r+1 && ~isempty(anova2_tbl{r+1,6})
        anova2_F(r) = anova2_tbl{r+1,6};
    end
end
figure(fign);subplot(pn1,pn2,6);
xticks([1:6]);xticklabels(bgroup);xlim([.5 6.5]);xlabel('Behavior Type');
ylabel('Theta Modulation Index');
title({['2-way ANOVA F (Beh, Type, BehxType): ',num2str(anova2_F,3)]; ...
       ['2-way ANOVA p: ',num2str(anova2_p',2)]; ...
       ['signrank (run>immob) z: ',num2str(stats_sr,3),'  p: ',num2str(comp_sr,2)]});
ylim([0 1]);
legend(unittype4_padded);
stats6 = struct('anova2_F',anova2_F,'anova2_p',anova2_p','ns',ns,'sr_z',stats_sr,'sr_p',comp_sr,'sr_ns',ns_sr);

% 4. below generate Figure 2h - peak firing rate normalized to immobility
% Peak rate: the phase bin with the maximum rate (all cell types).
figure(fign);subplot(pn1,pn2,7);comp=[];stats=[];ns=[];
for i=1:4
    ind=min(neuron_fireindexall(:,:,1),[],2)>=spike_N_cutoff & neuronall(:,4)==types(i);
    y=squeeze(neuron_fireindexall(ind,:,4));
    y=y./y(:,1);
    hold on;shaded_errbar([1:6],y',defaultcolor6(mod(i-1,6)+1,:));
    [pv,~,stat]=signrank(y(:,6),1,"tail","right",'method','approximate');
    comp(i)=pv;stats(i)=stat.zval;ns(i)=size(y,1);

    % Source Data 2h (Inf written as NaN).
    n_i = sum(ind);
    y_sd = reshape(y, n_i, 6); y_sd(~isfinite(y_sd)) = NaN;
    T2h = [T2h; [sd_ids(neuronall(ind,:), i, n_i), ...
                 array2table(y_sd, 'VariableNames', strcat('rate_ratio_', beh_tag))]];
end
source_data_write('2h', T2h);
xticks([1:6]);xticklabels(bgroup);xlim([.5 6.5]);xlabel('Behavior Type');ylim([1 5]);
ylabel('Peak Rate / Rate at Immobility');
title({['signrank (run/immob>1) z: ',num2str(stats,3)]; ['p: ',num2str(comp,2)]});
stats7 = struct('sr_run_z',stats,'sr_run_p',comp,'ns',ns);

% 5. below generate Figure 2l - peak phase by behavior
% CA1 PN uses the major-peak phase, the other three the global peak phase.
figure(fign);subplot(pn1,pn2,8);comp=[];ns=[];stats=[];
for i=1
    ind=min(ca1_index(:,:,1),[],2)>=spike_N_cutoff;
    y=squeeze(ca1_bimodality(ind,:,i,9));
    y(~(ca1_index(ind,:,1)>=spike_N_cutoff))=NaN;
    %indy=sum(isinf(y) | isnan(y),2)==0;y=y(indy,:);
    hold on;shaded_errbar([1:6],y',defaultcolor6(i,:),1);
    n1=size(y,1);idp=ones(n1,1)*[1:6];
    ok = isfinite(y(:));
    [pval,ww_tbl] = circ_wwtest(y(ok)*pi/180,idp(ok));
    comp(i)=pval;
    if ~isempty(ww_tbl) && size(ww_tbl,1)>=2
        stats(i)=ww_tbl{2,5};
    else
        stats(i)=NaN;
    end
    ns(i)=size(y,1);        % neurons, as in the other panels; the test used sum(ok) angles

    % Source Data 2l, CA1 PN branch: the major-peak phase.
    n_i = sum(ind);
    y_sd = reshape(y, n_i, 6); y_sd(~isfinite(y_sd)) = NaN;
    T2l = [T2l; [sd_ids(ca1(ind,:), i, n_i), ...
                 table(repmat({'major_peak_phase'}, n_i, 1), 'VariableNames', {'measure'}), ...
                 array2table(y_sd, 'VariableNames', strcat('peak_phase_deg_', beh_tag))]];
end
for i=2:4
    ind=min(neuron_fireindexall(:,:,1),[],2)>=spike_N_cutoff & neuronall(:,4)==types(i);
    y=squeeze(neuron_fireindexall(ind,:,3));
    %indy=sum(isinf(y) | isnan(y),2)==0;y=y(indy,:);
    hold on;shaded_errbar([1:6],y',defaultcolor6(mod(i-1,6)+1,:),1);
    idp=ones(size(y,1),1)*[1:6];
    ok = isfinite(y(:));
    [pval,ww_tbl] = circ_wwtest(y(ok)*pi/180,idp(ok));
    comp(i)=pval;
    if ~isempty(ww_tbl) && size(ww_tbl,1)>=2
        stats(i)=ww_tbl{2,5};
    else
        stats(i)=NaN;
    end
    ns(i)=size(y,1);

    n_i = sum(ind);
    y_sd = reshape(y, n_i, 6); y_sd(~isfinite(y_sd)) = NaN;
    T2l = [T2l; [sd_ids(neuronall(ind,:), i, n_i), ...
                 table(repmat({'global_peak_phase'}, n_i, 1), 'VariableNames', {'measure'}), ...
                 array2table(y_sd, 'VariableNames', strcat('peak_phase_deg_', beh_tag))]];
end
source_data_write('2l', T2l);
xticks([1:6]);xticklabels(bgroup);xlim([.5 6.5]);xlabel('Behavior Type');
ylabel('Peak Phase (deg)');
title({['circ\_wwtest F: ',num2str(stats,3)]; ['p: ',num2str(comp,2)]});
ylim([0 360])
stats8 = struct('ww_F',stats,'ww_p',comp,'ns',ns);

%---------------------------------------------------------------------------------
% Write all stats to a txt file
stats_txt_path = fullfile(datadir, 'Figure_2_neuron_stats.txt');
fid = fopen(stats_txt_path,'w');
fprintf(fid,'Figure 2 neuron - stats summary\n');
fprintf(fid,'Generated: %s\n', datestr(now,'yyyy-mm-dd HH:MM:SS'));
fprintf(fid,'spike_N_cutoff = %d\n', spike_N_cutoff);
fprintf(fid,'Cell-type order (i=1..4): %s | %s | %s | %s\n', unittype4{:});
fprintf(fid,'Behavior order (b=1..6): %s\n\n', strjoin(beh_names_raw,', '));

% Subplot 5
fprintf(fid,'========== Subplot 5: Phase-Locked Proportion ==========\n');
fprintf(fid,'Test: right-tail binomial P(X>=k|n,0.05) per (cell type, behavior)\n');
fprintf(fid,'Per-behavior denominator n1 (rows=cell types, cols=behaviors):\n');
for i=1:4
    fprintf(fid,'  %-22s %s\n', unittype4{i}, mat2str(stats5.ns(i,:)));
end
fprintf(fid,'Binomial p-values:\n');
for i=1:4
    fprintf(fid,'  %-22s %s\n', unittype4{i}, num2str(stats5.bin_p(i,:),'%.3g  '));
end
% Subplot 6
fprintf(fid,'\n========== Subplot 6: Theta Modulation Index ==========\n');
fprintf(fid,'Test 1: two-way ANOVA (Behavior x CellType, interaction model)\n');
fprintf(fid,'  Behavior         F = %7.3f, p = %.3g\n', stats6.anova2_F(1), stats6.anova2_p(1));
fprintf(fid,'  CellType         F = %7.3f, p = %.3g\n', stats6.anova2_F(2), stats6.anova2_p(2));
fprintf(fid,'  Behavior*Type    F = %7.3f, p = %.3g\n', stats6.anova2_F(3), stats6.anova2_p(3));
fprintf(fid,'  Per cell-type N: ');
for i=1:4
    fprintf(fid,'%s=%d  ', unittype4{i}, stats6.ns(i));
end
fprintf(fid,'\n');
fprintf(fid,'Test 2: right-tail paired signrank (mod index, run > immob)\n');
for i=1:4
    fprintf(fid,'  %-22s z = %7.3f, p = %.3g, N = %d\n', unittype4{i}, stats6.sr_z(i), stats6.sr_p(i), stats6.sr_ns(i));
end

% Subplot 7
fprintf(fid,'\n========== Subplot 7: Peak Rate / Rate at Immobility ==========\n');
fprintf(fid,'Test: right-tail signrank H0: run/immob = 1\n');
for i=1:4
    fprintf(fid,'  %-22s z = %7.3f, p = %.3g, N = %d\n', unittype4{i}, stats7.sr_run_z(i), stats7.sr_run_p(i), stats7.ns(i));
end

% Subplot 8
fprintf(fid,'\n========== Subplot 8: Peak Phase ==========\n');
fprintf(fid,'Test: Watson-Williams (circ_wwtest) across 6 behaviors\n');
for i=1:4
    fprintf(fid,'  %-22s F = %7.3f, p = %.3g, N = %d\n', unittype4{i}, stats8.ww_F(i), stats8.ww_p(i), stats8.ns(i));
end

fclose(fid);
fprintf('Stats written to %s\n', stats_txt_path);

figure(fign);figure_title='Figure_2_neuron';
set(findall(gcf, 'Type', 'Line'),'LineWidth',2,'MarkerSize', 6);set(gcf,'color','w');
set(findobj(gcf,'type','axes'),'FontSize',10,'TitleFontSizeMultiplier',0.8);
save_figure(figure_title);