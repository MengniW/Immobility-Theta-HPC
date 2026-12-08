% generate_Figure4_ef_duration.m
% -----------------------------------------------------------------------------
% Figure 4e, f: probability of coding the center platform (e) and remote reward zones
% (f) during theta vs sharp-wave ripples (SWR), by behavior, at reward and center
% (paired signed-rank tests, theta vs SWR).
%
% Input: figure4_future_prediction_data_final<suffix> (from
%   Figure4_future_prediction_data_final); history_dependent = 1 for the paper.
% Output: one figure, statistics printed to the console, and Source Data for
%   Figure 4e and 4f.
% Requires: Statistics toolbox.
% -----------------------------------------------------------------------------
clear all;close all;
paths = setup_paths();

%% Parameters
homedir = paths.session_index_dir;
datadir = paths.processed_data_dir;
none_cutoff = -1;
history_dependent = 1;
reward_dis_cut = 70;
n_cutoff = 5;

if history_dependent
    decode_file = 'ThetaCycle_Decode_Info_dHPC2';
    save_suffix = '_history_dependent';
    disp('Using history-dependent decoding (original)');
else
    decode_file = 'ThetaCycle_Decode_Info_dHPC2_noPositionTransition';
    save_suffix = '_history_independent';
    disp('Using history-INdependent decoding: noPositionTransition');
end

%% Load data
cd(datadir);
save_filename = ['figure4_future_prediction_data_final', save_suffix];
load(save_filename);

% Combine forced and free
indi_all = (pksetsall3(:, 7) > 0 & pksetsall3(:, 7) <= 3) | ...
           ((pksetsall3(:, 7) >= 4 & pksetsall3(:, 7) <= 7) );
ind_qualifyReward = pksetsall3(:,3) >= reward_dis_cut & pksetsall3(:,3)<125 & pksetsall3(:,27)<=30;
ind_qualifyCenter = pksetsall3(:,28)<=30;

if history_dependent
    mode_str = 'history-dependent';
else
    mode_str = 'history-independent';
end

bname = {'Reward', 'Center'};
behavior_type = behavior_labels();

%% Center Platform Coding (Theta vs SWR) by behavior type
disp('Computing Center platform coding comparison...');

center_theta16  = nan(16, 6, 4);
center_ripple16 = nan(16, 6, 4);

for in = 1:16
    for v = 1:6
        for b = 1:2
            if b == 1; indb = ind_qualifyReward; else; indb = ind_qualifyCenter; end
            indin = pksetsall3(:, 45) == in & indi_all & indb;

            a_theta = squeeze(deseq_thetaall(indin, b, v, 1));
            valid_mask = isfinite(a_theta) & squeeze(deseq_thetaall(indin, b, v, 35)) >= n_cutoff;
            center_theta16(in, v, b)   = nanmean(a_theta(valid_mask) > 0);
            center_theta16(in, v, b+2) = nanmean(a_theta(valid_mask));

            a_ripple = squeeze(deseq_rippleall(indin, b, v, 1));
            valid_mask = isfinite(a_ripple) & squeeze(deseq_rippleall(indin, b, v, 35)) >= n_cutoff;
            center_ripple16(in, v, b)   = nanmean(a_ripple(valid_mask) > 0);
            center_ripple16(in, v, b+2) = nanmean(a_ripple(valid_mask));
        end
    end
end

%% Remote Reward Coding (Nonlocal Arms) by behavior type
disp('Computing Remote reward coding comparison...');

remote_theta16  = nan(16, 6, 4);
remote_ripple16 = nan(16, 6, 4);

for in = 1:16
    for v = 1:6
        for b = 1:2
            if b == 1; indb = ind_qualifyReward; else; indb = ind_qualifyCenter; end
            indin = pksetsall3(:, 45) == in & indi_all & indb;

            a_theta = squeeze(deseq_thetaall(indin, b, v, 15));
            valid_mask = isfinite(a_theta) & squeeze(deseq_thetaall(indin, b, v, 35)) >= n_cutoff;
            remote_theta16(in, v, b)   = nanmean(a_theta(valid_mask) > 0);
            remote_theta16(in, v, b+2) = nanmean(a_theta(valid_mask));

            a_ripple = squeeze(deseq_rippleall(indin, b, v, 15));
            valid_mask = isfinite(a_ripple) & squeeze(deseq_rippleall(indin, b, v, 35)) >= n_cutoff;
            remote_ripple16(in, v, b)   = nanmean(a_ripple(valid_mask) > 0);
            remote_ripple16(in, v, b+2) = nanmean(a_ripple(valid_mask));
        end
    end
end

%% Combined Figure: Center + Remote
disp('Creating combined figure...');

figure('Name', ['Center & Remote Coding: Theta vs SWR - ' mode_str], 'Position', [50 50 1400 900]);

n_v = 6;
n_ripple_v = 3;
n_sessions = 16;
n1_jitter = 0.06;
bar_width = 0.35;
fs = 15;

color_theta  = [0 0 0];
color_ripple = [0 0.4470 0.7410];

x_reward = 1:n_v;
x_center = (1:n_v) + n_v + 1;

combined_stats = struct();
combined_stats.center = struct('p', nan(2, n_v), 'signedrank', nan(2, n_v), 'zval', nan(2, n_v), 'n_theta', nan(2, n_v), 'n_ripple', nan(2, n_v));
combined_stats.remote = struct('p', nan(2, n_v), 'signedrank', nan(2, n_v), 'zval', nan(2, n_v), 'n_theta', nan(2, n_v), 'n_ripple', nan(2, n_v));

% Last column: panel (subplot 1 is Figure 4e, subplot 2 is Figure 4f).
panel_specs = {
    'center', center_theta16, center_ripple16, 'left',  'Center coding probability',         'Center Coding',                        '4e';
    'remote', remote_theta16, remote_ripple16, 'right', 'Remote reward coding probability',  'Remote Reward Coding (Nonlocal Arms)', '4f';
};

for sp = 1:size(panel_specs, 1)
    fname     = panel_specs{sp, 1};
    theta16   = panel_specs{sp, 2};
    ripple16  = panel_specs{sp, 3};
    tail_dir  = panel_specs{sp, 4};
    ylab      = panel_specs{sp, 5};
    ttl       = panel_specs{sp, 6};

    subplot(2, 1, sp);
    hold on;
    comp_all = nan(2, n_v);

    for b = 1:2
        if b == 1; x_b = x_reward; else; x_b = x_center; end
        mu_theta  = nan(1, n_v); sem_theta  = nan(1, n_v);
        mu_ripple = nan(1, n_v); sem_ripple = nan(1, n_v);

        for v = 1:n_v
            f1_theta = squeeze(theta16(:, v, b+2));
            valid_t = ~isnan(f1_theta);
            combined_stats.(fname).n_theta(b, v) = sum(valid_t);
            mu_theta(v)  = nanmean(f1_theta);
            sem_theta(v) = nanstd(f1_theta) / sqrt(sum(valid_t));

            if v <= n_ripple_v
                f1_ripple = squeeze(ripple16(:, v, b+2));
                valid_r = ~isnan(f1_ripple);
                combined_stats.(fname).n_ripple(b, v) = sum(valid_r);
                mu_ripple(v)  = nanmean(f1_ripple);
                sem_ripple(v) = nanstd(f1_ripple) / sqrt(sum(valid_r));

                paired_mask = ~isnan(f1_theta) & ~isnan(f1_ripple);
                if sum(paired_mask) >= 3
                    [p, ~, stats] = signrank(f1_theta(paired_mask), f1_ripple(paired_mask), 'tail', tail_dir, 'method', 'exact');
                    comp_all(b, v) = p;
                    combined_stats.(fname).p(b, v) = p;
                    if isfield(stats, 'signedrank'); combined_stats.(fname).signedrank(b, v) = stats.signedrank; end
                    if isfield(stats, 'zval');       combined_stats.(fname).zval(b, v)       = stats.zval;       end
                end
            else
                combined_stats.(fname).n_ripple(b, v) = 0;
            end
        end

        hb1 = bar(x_b(1:n_ripple_v) - bar_width/2, mu_theta(1:n_ripple_v), bar_width, 'FaceColor', color_theta, 'FaceAlpha', 0.4, 'EdgeColor', 'k');
        bar(x_b(n_ripple_v+1:end), mu_theta(n_ripple_v+1:end), bar_width, 'FaceColor', color_theta, 'FaceAlpha', 0.4, 'EdgeColor', 'k');
        hb2 = bar(x_b(1:n_ripple_v) + bar_width/2, mu_ripple(1:n_ripple_v), bar_width, 'FaceColor', color_ripple, 'FaceAlpha', 0.4, 'EdgeColor', 'k');
        errorbar(x_b(1:n_ripple_v) - bar_width/2, mu_theta(1:n_ripple_v),  sem_theta(1:n_ripple_v),  'k.', 'LineWidth', 1.5);
        errorbar(x_b(n_ripple_v+1:end),           mu_theta(n_ripple_v+1:end), sem_theta(n_ripple_v+1:end), 'k.', 'LineWidth', 1.5);
        errorbar(x_b(1:n_ripple_v) + bar_width/2, mu_ripple(1:n_ripple_v), sem_ripple(1:n_ripple_v), 'k.', 'LineWidth', 1.5);

        for v = 1:n_v
            f1_theta = squeeze(theta16(:, v, b+2));
            jit = n1_jitter * randn(n_sessions, 1);
            if v <= n_ripple_v
                scatter(x_b(v) - bar_width/2 + jit, f1_theta,  10, [0.3 0.3 0.3], 'filled', 'MarkerFaceAlpha', 0.7);
                f1_ripple = squeeze(ripple16(:, v, b+2));
                scatter(x_b(v) + bar_width/2 + jit, f1_ripple, 10, color_ripple,  'filled', 'MarkerFaceAlpha', 0.7);
            else
                scatter(x_b(v) + jit, f1_theta, 10, [0.3 0.3 0.3], 'filled', 'MarkerFaceAlpha', 0.7);
            end
        end
    end

    ylimits = ylim;
    for b = 1:2
        if b == 1; x_b = x_reward; else; x_b = x_center; end
        for v = 1:n_ripple_v
            if comp_all(b, v) < 0.05
                text(x_b(v), ylimits(2) * 0.95, '*', 'HorizontalAlignment', 'center', 'FontSize', fs, 'Color', 'r');
            end
        end
    end
    xline(n_v + 0.5, '--', 'Color', [0.5 0.5 0.5]);
    xlim([0.5 x_center(end)+0.5]);
    xticks([x_reward, x_center]);
    xticklabels([behavior_type, behavior_type]);
    xtickangle(45);
    ylabel(ylab, 'FontSize', fs);
    text(mean(x_reward), ylimits(2) * 1.02, 'Reward', 'HorizontalAlignment', 'center', 'FontSize', fs, 'FontWeight', 'bold');
    text(mean(x_center), ylimits(2) * 1.02, 'Center', 'HorizontalAlignment', 'center', 'FontSize', fs, 'FontWeight', 'bold');
    title({ttl, ...
        ['Reward P: ' num2str(combined_stats.(fname).p(1, 1:n_ripple_v), '%.2e ') ' W: ' num2str(combined_stats.(fname).signedrank(1, 1:n_ripple_v), '%.1f ')], ...
        ['Center P: ' num2str(combined_stats.(fname).p(2, 1:n_ripple_v), '%.2e ') ' W: ' num2str(combined_stats.(fname).signedrank(2, 1:n_ripple_v), '%.1f ')]}, ...
        'FontSize', fs);
    legend([hb1, hb2], {'Theta', 'SWR'}, 'Location', 'best', 'FontSize', fs);
end

sgtitle(['Center & Remote Coding: Theta vs SWR by Behavior Type - ' mode_str], 'FontSize', fs);
set(gcf, 'Color', 'w');
set(findobj(gcf, 'type', 'axes'), 'FontSize', fs);
save_figure(['Figure4_ef_center_remote_coding' save_suffix]);

%% Source Data: Figure 4e (center coding) and Figure 4f (remote reward coding)
% One row per session (the dots over each bar). Values are the per-session mean
% decoded probability (slice b+2), as plotted. SWR has 3 behaviors per zone, theta 6.
assert(history_dependent == 1, ...
    'Figure 4e/4f are published from history-dependent decoding; cache says %d.', history_dependent);
beh_tags = behavior_labels('tags');
assert(numel(beh_tags) == n_v, ...
    'behavior_labels gives %d states but the panel draws %d.', numel(beh_tags), n_v);
for sp = 1:size(panel_specs, 1)
    theta16  = panel_specs{sp, 2};
    ripple16 = panel_specs{sp, 3};
    T = table((1:n_sessions)', 'VariableNames', {'session'});
    for b = 1:2                      % 1 = rat at reward, 2 = rat at the center platform
        for v = 1:n_v
            T.(['theta_' lower(bname{b}) '_' beh_tags{v}]) = theta16(:, v, b+2);
        end
    end
    for b = 1:2
        for v = 1:n_ripple_v
            T.(['SWR_' lower(bname{b}) '_' beh_tags{v}]) = ripple16(:, v, b+2);
        end
    end
    source_data_write(panel_specs{sp, 7}, T);
end

%% Print stats summary
disp('=== Stats Summary (signrank exact) ===');
for fn = {'center', 'remote'}
    s = combined_stats.(fn{1});
    fprintf('\n--- %s ---\n', fn{1});
    for b = 1:2
        fprintf('%s: N_theta=[%s], N_ripple=[%s], P=[%s], W_signed=[%s]\n', bname{b}, ...
            num2str(s.n_theta(b,:)), num2str(s.n_ripple(b,:)), ...
            num2str(s.p(b,:), '%.4f '), num2str(s.signedrank(b,:), '%.1f '));
    end
end

disp('Done.');
