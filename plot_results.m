function plot_results(varargin)
% PLOT_RESULTS  Reproduce Figures 4, 5 and print Table I from saved .mat files.
%
% Usage:
%   plot_results()          – load from ./results/ and plot all
%   plot_results('fig4')    – Fig. 4 only
%   plot_results('fig5')    – Fig. 5 only
%   plot_results('table1')  – Table I only

if nargin == 0
    targets = {'fig4','fig5','table1'};
else
    targets = varargin;
end

%% ── Figure 4 ─────────────────────────────────────────────────────────────
if any(strcmp(targets,'fig4'))
    d = load('results/fig4_data.mat');

    line_styles = {'-o','-s','-^','-d','-v'};
    colors = {[0.2 0.2 0.8], [0.8 0.2 0.2], [0.2 0.7 0.2], ...
              [0.9 0.5 0.1], [0.5 0.2 0.8]};
    labels = {'eType-II outdated (Rel. 16)', ...
              'eType-II Doppler – ideal pred.', ...
              'AR pred., angle-delay (M=4)', ...
              'AR pred., angle-delay (M=10)', ...
              'AR pred., antenna-freq (M=4)'};

    figure('Name','Figure 4 – Efficiency vs SNR');
    hold on; grid on;
    for sc = 1:numel(d.scenarios_fig4)
        plot(d.SNR_dB_fig4, d.eff_fig4(:,sc), line_styles{sc}, ...
             'Color', colors{sc}, 'LineWidth', 1.5, ...
             'MarkerSize', 7, 'DisplayName', labels{sc});
    end
    xlabel('SNR [dB]', 'FontSize', 12);
    ylabel('Spectral Efficiency [bits/RE]', 'FontSize', 12);
    title(sprintf('Efficiency vs SNR (v = %d km/h)', d.v_fig4), 'FontSize', 13);
    legend('Location','northwest', 'FontSize', 10);
    set(gca, 'FontSize', 11);
    xlim([min(d.SNR_dB_fig4), max(d.SNR_dB_fig4)]);
    ylim([0, ceil(max(d.eff_fig4(:)))]);
    saveas(gcf, 'results/figure4.png');
    saveas(gcf, 'results/figure4.fig');
    fprintf('Figure 4 saved to results/figure4.{png,fig}\n');
end

%% ── Figure 5 ─────────────────────────────────────────────────────────────
if any(strcmp(targets,'fig5'))
    d = load('results/fig5_data.mat');

    line_styles = {'-o','-s','-^','-d'};
    colors = {[0.2 0.2 0.8], [0.8 0.2 0.2], [0.2 0.7 0.2], [0.9 0.5 0.1]};

    figure('Name','Figure 5 – SGCS vs Prediction Time');
    hold on; grid on;
    for v_idx = 1:numel(d.speeds_fig5)
        plot(d.pred_times, d.sgcs_fig5(:,v_idx), line_styles{v_idx}, ...
             'Color', colors{v_idx}, 'LineWidth', 1.5, ...
             'MarkerSize', 7, ...
             'DisplayName', sprintf('v = %d km/h', d.speeds_fig5(v_idx)));
    end
    xlabel('Prediction Time [ms]', 'FontSize', 12);
    ylabel('SGCS', 'FontSize', 12);
    title('SGCS vs Prediction Time – AR Angle-Delay (M=4)', 'FontSize', 13);
    legend('Location','northeast', 'FontSize', 10);
    set(gca, 'FontSize', 11);
    xlim([1, 10]); ylim([0, 1]);
    yline(0.6, '--k', 'SGCS = 0.6', 'FontSize', 10, 'LabelHorizontalAlignment','right');
    xticks(1:10);
    saveas(gcf, 'results/figure5.png');
    saveas(gcf, 'results/figure5.fig');
    fprintf('Figure 5 saved to results/figure5.{png,fig}\n');
end

%% ── Table I ──────────────────────────────────────────────────────────────
if any(strcmp(targets,'table1'))
    d = load('results/table1_data.mat');

    fprintf('\n');
    fprintf('──────────────────────────────────────────────────────────────\n');
    fprintf('Table I – Spectral Efficiency and Feedback Overhead\n');
    fprintf('         SNR = 15 dB\n');
    fprintf('──────────────────────────────────────────────────────────────\n');

    % Header
    fprintf('%-20s | %-28s | %-28s\n', '', '30 km/h', '60 km/h');
    fprintf('%-20s | %-13s %-13s | %-13s %-13s\n', ...
            'Config / Scenario', 'Eff [bits/RE]', 'Bits (i1+i2)', ...
            'Eff [bits/RE]', 'Bits (i1+i2)');
    fprintf('%s\n', repmat('-',1,80));

    for cfg_idx = 1:numel(d.configs)
        fprintf('\n%s:\n', d.configs(cfg_idx).name);
        for sc_idx = 1:numel(d.scenarios_table)
            fprintf('  %-20s | %12.4f  %12d | %12.4f  %12d\n', ...
                d.scenarios_table{sc_idx}, ...
                d.eff_table(cfg_idx,sc_idx,1), ...
                round(d.bits_table(cfg_idx,sc_idx,1)), ...
                d.eff_table(cfg_idx,sc_idx,2), ...
                round(d.bits_table(cfg_idx,sc_idx,2)));
        end
        % Print gain of scenario (c) rel.18 vs (b) rel.16 outdated
        if numel(d.scenarios_table) >= 3
            for v_idx = 1:numel(d.speeds_table)
                gain = (d.eff_table(cfg_idx,3,v_idx) - d.eff_table(cfg_idx,2,v_idx)) ...
                        / d.eff_table(cfg_idx,2,v_idx) * 100;
                oh_gain = (d.bits_table(cfg_idx,3,v_idx) - d.bits_table(cfg_idx,2,v_idx)) ...
                           / d.bits_table(cfg_idx,2,v_idx) * 100;
                fprintf('  [Δeff vs outdated @ %d km/h: +%.1f%%, Δoverhead: +%.1f%%]\n', ...
                        d.speeds_table(v_idx), gain, oh_gain);
            end
        end
    end
    fprintf('──────────────────────────────────────────────────────────────\n\n');
end
end
