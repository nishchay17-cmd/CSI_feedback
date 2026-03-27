function result = run_mc_frame(H_meas, H_true_pred, params, mcs, mi_table, scenario)
% RUN_MC_FRAME  Process one Monte Carlo frame and return efficiency and metrics.
%
% The frame covers K measurement slots + δ processing delay + N4 prediction
% slots.  The returned efficiency is the mean over the N4 predicted slots.
%
% Inputs
%   H_meas      – [NR × NTx × N3 × K]   measurement window
%   H_true_pred – [NR × NTx × N3 × N4]  true channels at prediction slots
%   params      – simulation parameters
%   mcs         – MCS table struct array
%   mi_table    – MI lookup table struct
%   scenario    – string, one of:
%       'rel16_uptodate'   Rel.16 eType-II with perfect (up-to-date) CSI
%       'rel16_outdated'   Rel.16 eType-II with last CSI-RS slot only
%       'rel18_ideal'      Rel.18 Doppler with ideal (oracle) prediction
%       'rel18_ar_ad'      Rel.18 AR prediction in angle-delay (M=params.M_pred)
%       'rel18_ar_af'      Rel.18 AR prediction in antenna-frequency domain
%
% Output
%   result – struct with fields:
%       .efficiency   – mean spectral efficiency [bits/RE] over N4 slots
%       .rank_dist    – [max_rank×1] fraction of slots with each rank
%       .sgcs         – [N4×1] SGCS per predicted slot (for rel18_ar_* only)

%% ── Spatial basis and delay basis (common to all scenarios) ──────────────
[W1, q1_star, q2_star] = beam_selection(H_meas, params);

N4  = params.N4;
N3  = params.N3;
NR  = params.NR;
NTx = params.NTx;
Mnu = params.Mnu;

%% ── Compute H^{pcq} for relevant slots ──────────────────────────────────
% Measurement compressed channels (for AR predictor)
[~, Uf_M] = build_and_select_freq_basis(H_meas, W1, Mnu, params);
C_meas     = transform_angle_delay(H_meas, W1, Uf_M);   % [2L × M × K × NR]

% Proper compressed channel via full Uf
Uf_full = exp(1j*2*pi*(0:N3-1)'*(0:N3-1)/N3) / sqrt(N3);
for ni = 1:N4
    for r = 1:NR
        Hs_r = squeeze(H_true_pred(r,:,:,ni));    % [NTx × N3] — no transpose
        H_pcq_true(r,:,:,ni) = W1.' * Hs_r;       % [2L × N3]
    end
end

%% ── Build predicted compressed channels based on scenario ────────────────
switch scenario
    case 'rel16_uptodate'
        % Use true channel at each prediction slot directly
        H_pcq_use = H_pcq_true;   % [NR × 2L × N3 × N4]

    case 'rel16_outdated'
        % Use only the last CSI-RS measurement (slot K, index K in H_meas)
        H_pcq_last = zeros(NR, 2*params.L, N3, 'like', 1+1j);
        for r = 1:NR
            Hs_r = squeeze(H_meas(r,:,:,params.K));    % [NTx × N3] — no transpose
            H_pcq_last(r,:,:) = W1.' * Hs_r;
        end
        H_pcq_use = repmat(H_pcq_last, [1,1,1,N4]);

    case 'rel18_ideal'
        H_pcq_use = H_pcq_true;

    case {'rel18_ar_ad', 'rel18_ar_af'}
        %% AR prediction
        if strcmp(scenario, 'rel18_ar_af')
            % Antenna-frequency domain: skip spatial compression
            % Predict H^{s,pcq}_r(k) = full antenna channel (no W1)
            % equivalent to using an identity-like W1 (all 2N1N2 antennas)
            W1_af = eye(NTx);                  % no spatial compression
            [~, Uf_M_af] = build_and_select_freq_basis(H_meas, W1_af, Mnu, params);
            C_meas_af = transform_angle_delay(H_meas, W1_af, Uf_M_af);
            C_pred_af = ar_channel_predict(C_meas_af, params);   % [NTx × M × N4 × NR]
            % Reconstruct
            H_pcq_pred = zeros(NR, 2*params.L, N3, N4, 'like', 1+1j);
            C_full_pred = reconstruct_angle_freq(C_pred_af, Uf_M_af);  % [NR × NTx × N3 × N4]
            for ni = 1:N4
                for r = 1:NR
                    Hs_r_pred = squeeze(C_full_pred(r,:,:,ni))';  % [NTx × N3]
                    H_pcq_pred(r,:,:,ni) = W1.' * Hs_r_pred;
                end
            end
            H_pcq_use = H_pcq_pred;
        else
            % Angle-delay domain prediction (standard)
            C_pred = ar_channel_predict(C_meas, params);   % [2L × M × N4 × NR]
            H_pcq_use_raw = reconstruct_angle_freq(C_pred, Uf_M);  % [NR × 2L × N3 × N4]
            H_pcq_use = H_pcq_use_raw;
        end
    otherwise
        error('Unknown scenario: %s', scenario);
end

%% ── Precoder computation and efficiency per predicted slot ───────────────
eff_slots = zeros(N4, 1);
nu_slots  = zeros(N4, 1);
sgcs_slots = zeros(N4, 1);

is_rel18 = contains(scenario, 'rel18');
is_ideal_mcs_per_slot = strcmp(scenario, 'rel18_ideal') && ...
                         isfield(params, 'mcs_matched_per_slot') && ...
                         params.mcs_matched_per_slot;

if is_rel18
    %% Rel.18: single report covering all N4 slots
    % BCC computation + TD basis selection + quantisation
    [W2x_aligned, Wf_cell] = compute_bcc_matrices(H_pcq_use, params);
    [WD_cell, W2tilde_cell] = select_td_basis_and_compress(W2x_aligned, Wf_cell, params);
    [W2_quant, ~]           = quantize_etype2_doppler(W2tilde_cell, params);

    % MCS/rank determined from first predicted slot
    H_first = squeeze(H_true_pred(:,:,:,1));   % [NR × NTx × N3]  true channel
    nu_max = min(params.max_rank, min(NR, 2*params.L));
    sinr_all = zeros(nu_max, N3);
    % Compute SINR for each rank using ideal precoder from true channel
    for nu_cand = 1:nu_max
        W_pcq_first = zeros(NTx, N3, nu_cand, 'like', 1+1j);
        for t = 1:N3
            Hpcq_t = squeeze(H_pcq_use(:,:,t,1));  % [NR × 2L]
            [~,~,V] = svd(Hpcq_t, 'econ');
            for l = 1:nu_cand
                W_pcq_first(:,t,l) = W1 * V(:,l);
            end
        end
        sinr_tmp = compute_lmmse_sinr(H_first, W_pcq_first, params.N0);
        sinr_all(1:nu_cand, :) = sinr_tmp;
    end
    [mcs_idx_sel, nu_sel] = select_mcs_rank(sinr_all, params.N0, mcs, mi_table, params);

    % Build precoders for all N4 slots
    W_slots = compute_precoder_rel18(W1, W2_quant, Wf_cell, WD_cell, nu_sel, N4);

    for ni = 1:N4
        H_ni   = squeeze(H_true_pred(:,:,:,ni));  % [NR × NTx × N3] TRUE
        W_ni   = W_slots{ni};                       % [NTx × N3 × nu_sel]

        if is_ideal_mcs_per_slot
            % Re-select MCS per slot using true channel
            sinr_ni = zeros(nu_sel, N3);
            for nu_c = 1:nu_sel
                sinr_ni(nu_c,:) = compute_lmmse_sinr(H_ni, ...
                                    W_ni(:,:,1:nu_c), params.N0);
            end
            [mcs_idx_ni, ~] = select_mcs_rank(sinr_ni, params.N0, mcs, mi_table, params);
        else
            mcs_idx_ni = mcs_idx_sel;
        end

        sinr_ni = compute_lmmse_sinr(H_ni, W_ni, params.N0);
        snr_eff = 0;
        for l = 1:nu_sel
            snr_eff = snr_eff + miesm(sinr_ni(l,:)', mcs(mcs_idx_ni).mod_order, mi_table);
        end
        snr_eff = snr_eff / nu_sel;

        [eff_ni, ~] = compute_harq_efficiency(snr_eff, mcs(mcs_idx_ni), mi_table, params);
        eff_slots(ni) = eff_ni * nu_sel;   % sum over layers

        % SGCS
        H_pcq_ni_pred = squeeze(H_pcq_use(:,:,:,ni));
        H_pcq_ni_true = squeeze(H_pcq_true(:,:,:,ni));
        sgcs_slots(ni) = compute_sgcs(H_pcq_ni_true, H_pcq_ni_pred);
        nu_slots(ni) = nu_sel;
    end

else
    %% Rel.16: separate precoder per slot
    for ni = 1:N4
        H_ni    = squeeze(H_true_pred(:,:,:,ni));   % [NR × NTx × N3]
        H_pcq_ni = squeeze(H_pcq_use(:,:,:,ni));    % [NR × 2L × N3]
        % Use Rel.16 precoder
        W_ni = compute_precoder_rel16(W1, H_pcq_ni, Mnu);

        nu_max_r16 = size(W_ni, 3);
        sinr_all   = zeros(nu_max_r16, N3);
        for nu_c = 1:nu_max_r16
            sinr_all(nu_c, :) = compute_lmmse_sinr(H_ni, W_ni(:,:,1:nu_c), params.N0);
        end
        [mcs_idx, nu_sel] = select_mcs_rank(sinr_all, params.N0, mcs, mi_table, params);

        sinr_sel = compute_lmmse_sinr(H_ni, W_ni(:,:,1:nu_sel), params.N0);
        snr_eff = 0;
        for l = 1:nu_sel
            snr_eff = snr_eff + miesm(sinr_sel(l,:)', mcs(mcs_idx).mod_order, mi_table);
        end
        snr_eff = snr_eff / nu_sel;

        [eff_ni, ~] = compute_harq_efficiency(snr_eff, mcs(mcs_idx), mi_table, params);
        eff_slots(ni) = eff_ni * nu_sel;
        nu_slots(ni)  = nu_sel;
    end
end

result.efficiency = mean(eff_slots);
result.rank_dist  = histcounts(nu_slots, 0.5:params.max_rank+0.5)' / N4;
result.sgcs       = sgcs_slots;
end
