%% MAIN_SIM.m
%  Reproduce Figures 4, 5 and Table I from:
%  "Channel Prediction Strategy for 3GPP Release 18 Enhanced Type-II
%   Doppler Codebook", WiMob 2024.
%
%  Requirements: MATLAB 5G Toolbox, LTE Toolbox (optional)
%  Typical runtime: several hours on a workstation (2000 MC frames)
%
%  Results are saved to ./results/ and figures are generated automatically.
% ─────────────────────────────────────────────────────────────────────────

clc; clear; close all;
addpath(fileparts(mfilename('fullpath')));   % ensure helpers are on path

rng(42, 'mt19937ar');  % global seed for reproducibility

%% ── 0. Build shared tables ───────────────────────────────────────────────
fprintf('[%s] Building MCS + MI tables...\n', datetime('now','Format','HH:mm:ss'));
[mcs, mi_table] = build_mcs_table();
fprintf('  Done. MCS table has %d entries.\n', numel(mcs));

%% ── 1. Sweep parameters ──────────────────────────────────────────────────
SNR_dB_fig4  = -5 : 2.5 : 30;            % Fig. 4 SNR axis
speeds_fig5  = [30, 60, 90, 120];        % km/h
pred_times   = 1:10;                     % ms  (Fig. 5 x-axis)
SNR_table    = 15;                       % dB  (Table I)
N_frames     = 2000;

% Scenarios for Fig. 4
scenarios_fig4 = {'rel16_outdated', ...  % eType-II "outdated"
                  'rel18_ideal',    ...  % eType-II Doppler, ideal pred
                  'rel18_ar_ad',    ...  % AR prediction, angle-delay (M=4)
                  'rel18_ar_ad_M10',...  % AR prediction, angle-delay (M=10)
                  'rel18_ar_af'};        % AR prediction, antenna-freq

% For Fig. 4 the paper fixes v=30 km/h, paramCombination-r18=6
params_base = get_sim_params();

%% ── 2. Create results directory ──────────────────────────────────────────
if ~exist('results', 'dir'), mkdir('results'); end

%% ── 3. FIG. 4 ──  Efficiency vs SNR  ────────────────────────────────────
fprintf('\n=== Figure 4: Efficiency vs SNR @ 30 km/h ===\n');
v_fig4    = 30;   % km/h
fd_fig4   = v_fig4/3.6 * params_base.fc / params_base.c_light;

eff_fig4 = zeros(numel(SNR_dB_fig4), numel(scenarios_fig4));

for s_idx = 1:numel(SNR_dB_fig4)
    snr_dB = SNR_dB_fig4(s_idx);
    fprintf('  SNR = %+5.1f dB ... ', snr_dB);
    params = params_base;
    params.N0     = 10^(-snr_dB/10);   % noise power (signal normalised to 1)
    params.fd_max = fd_fig4;

    % M=4 vs M=10 for angle-delay scenarios
    params.M_pred = params.Mnu;         % = 4 by default

    eff_frame = zeros(N_frames, numel(scenarios_fig4));

    parfor frame = 1:N_frames
        seed = frame * 1000 + s_idx;
        [H_meas, H_true_pred] = generate_channel_frame(params, seed);

        for sc = 1:numel(scenarios_fig4)
            sc_name = scenarios_fig4{sc};
            p_loc   = params;
            if strcmp(sc_name, 'rel18_ar_ad_M10')
                p_loc.Mnu   = 10;
                p_loc.K0    = ceil(2*p_loc.beta*p_loc.L*10*p_loc.Q);
                sc_name_run = 'rel18_ar_ad';
            else
                sc_name_run = sc_name;
            end
            res = run_mc_frame(H_meas, H_true_pred, p_loc, mcs, mi_table, ...
                               sc_name_run);
            eff_frame(frame, sc) = res.efficiency;
        end
    end
    eff_fig4(s_idx, :) = mean(eff_frame, 1);
    fprintf('eff = [%s] bits/RE\n', ...
            num2str(eff_fig4(s_idx,:), '%.3f '));
end

save('results/fig4_data.mat', 'SNR_dB_fig4', 'eff_fig4', 'scenarios_fig4', 'v_fig4');
fprintf('Saved results/fig4_data.mat\n');

%% ── 4. FIG. 5 ── SGCS vs prediction time ────────────────────────────────
fprintf('\n=== Figure 5: SGCS vs prediction time ===\n');
sgcs_fig5 = zeros(numel(pred_times), numel(speeds_fig5));

for v_idx = 1:numel(speeds_fig5)
    v_kmh = speeds_fig5(v_idx);
    fd    = v_kmh/3.6 * params_base.fc / params_base.c_light;
    fprintf('  v = %d km/h:\n', v_kmh);

    params = params_base;
    params.N0     = 10^(-SNR_table/10);
    params.fd_max = fd;

    for t_idx = 1:numel(pred_times)
        t_ms = pred_times(t_idx);
        % Adjust delta_d to achieve t_ms ms prediction time
        % Prediction time = (l * m + N4 - 1) * slot_dur [ms]
        % Keep l=l_pred from params, adjust by changing delta_d
        % For Fig. 5: pred_time ≈ (delta_ms + (N4-1)*m*slot_dur)
        params_t = params;
        params_t.delta_ms    = t_ms;
        params_t.delta_slots = round(t_ms / params_t.slot_dur_ms);
        params_t.delta_d     = (params_t.delta_slots + 1) / (params_t.m + 1);
        % Clamp delta_d to be a valid integer
        params_t.delta_d     = max(1, round(params_t.delta_d));
        params_t.l_pred      = params_t.K + params_t.delta_d - 1;

        sgcs_frames = zeros(N_frames, params.N4);

        parfor frame = 1:N_frames
            seed = frame * 100 + v_idx * 10 + t_idx;
            [H_meas, H_true_pred] = generate_channel_frame(params_t, seed);
            res = run_mc_frame(H_meas, H_true_pred, params_t, mcs, mi_table, ...
                               'rel18_ar_ad');
            sgcs_frames(frame, :) = res.sgcs';
        end
        % Average over N4 slots and frames
        sgcs_fig5(t_idx, v_idx) = mean(sgcs_frames(:));
    end
    fprintf('    SGCS = [%s]\n', num2str(sgcs_fig5(:,v_idx)', '%.3f '));
end

save('results/fig5_data.mat', 'pred_times', 'sgcs_fig5', 'speeds_fig5');
fprintf('Saved results/fig5_data.mat\n');

%% ── 5. TABLE I ── Efficiency and overhead at SNR=15 dB ─────────────────
fprintf('\n=== Table I: Efficiency and Overhead @ SNR = %d dB ===\n', SNR_table);
configs = params_base.configs;
speeds_table = [30, 60];

% Scenarios: (a) rel16 up-to-date, (b) rel16 outdated, (c) rel18 AR AD
scenarios_table = {'rel16_uptodate', 'rel16_outdated', 'rel18_ar_ad'};
n_cfgs = numel(configs);
n_sc   = numel(scenarios_table);
n_spd  = numel(speeds_table);

eff_table    = zeros(n_cfgs, n_sc, n_spd);
bits_table   = zeros(n_cfgs, n_sc, n_spd);

for cfg_idx = 1:n_cfgs
    cfg = configs(cfg_idx);
    fprintf('\n  Config %s:\n', cfg.name);

    for v_idx = 1:n_spd
        v_kmh = speeds_table(v_idx);
        fd    = v_kmh/3.6 * params_base.fc / params_base.c_light;

        params = params_base;
        params.N0     = 10^(-SNR_table/10);
        params.fd_max = fd;
        params.L      = cfg.L;
        params.beta   = cfg.beta;
        params.Mnu    = ceil(cfg.p_nu_12 * params.N3);
        params.K0     = ceil(2*cfg.beta*cfg.L*params.Mnu*params.Q);

        fprintf('    v = %d km/h:\n', v_kmh);
        for sc_idx = 1:n_sc
            sc_name = scenarios_table{sc_idx};
            eff_frames    = zeros(N_frames, 1);
            rank_dist_all = zeros(N_frames, params.max_rank);

            parfor frame = 1:N_frames
                seed = frame * 17 + cfg_idx * 1300 + v_idx * 500 + sc_idx * 50;
                [H_meas, H_true_pred] = generate_channel_frame(params, seed);
                res = run_mc_frame(H_meas, H_true_pred, params, mcs, mi_table, ...
                                   sc_name);
                eff_frames(frame)        = res.efficiency;
                rank_dist_all(frame,:)   = res.rank_dist(:)';
            end

            eff_table(cfg_idx, sc_idx, v_idx) = mean(eff_frames);
            mean_rank_dist = mean(rank_dist_all, 1)';
            % Compute feedback bits
            [b18, b16] = compute_feedback_bits(params, mean_rank_dist, cfg);
            if contains(sc_name, 'rel18')
                bits_table(cfg_idx, sc_idx, v_idx) = b18;
            else
                bits_table(cfg_idx, sc_idx, v_idx) = b16;
            end

            fprintf('      %s: eff=%.4f bits/RE, bits=%d\n', ...
                    sc_name, eff_table(cfg_idx,sc_idx,v_idx), ...
                    round(bits_table(cfg_idx,sc_idx,v_idx)));
        end
    end
end

save('results/table1_data.mat', 'eff_table', 'bits_table', ...
     'scenarios_table', 'speeds_table', 'configs');
fprintf('\nSaved results/table1_data.mat\n');

%% ── 6. Generate figures ──────────────────────────────────────────────────
fprintf('\n=== Generating Figures ===\n');
plot_results();

fprintf('\n=== Simulation complete. All results saved in ./results/ ===\n');
