function [mcs, mi_table] = build_mcs_table()
% BUILD_MCS_TABLE  Return 3GPP TS 38.214 Table 5.1.3.1-2 MCS entries
%   and pre-computed AWGN mutual-information (MI) curves used by MIESM.
%
% Outputs
%   mcs      – struct array (29 entries, MCS index 0..28)
%              .mod_order  – bits per symbol (2=QPSK,4=16QAM,6=64QAM,8=256QAM)
%              .code_rate  – effective code rate (× 1024 / 1024)
%              .spectral_eff – bits per RE  = mod_order × code_rate
%   mi_table – struct with pre-computed MI vs SNR per modulation order
%              .snr_dB     – common SNR axis  [-10 .. 40] dB
%              .mi_qpsk    – MI for QPSK  (max 2 bits/sym)
%              .mi_16qam   – MI for 16QAM (max 4 bits/sym)
%              .mi_64qam   – MI for 64QAM (max 6 bits/sym)
%              .mi_256qam  – MI for 256QAM(max 8 bits/sym)

%% ── MCS Table 5.1.3.1-2 (64/256QAM, 29 entries, indices 0..28) ─────────
% [mod_order, target_code_rate_x1024]
raw = [...
    2,  120;  % 0
    2,  157;  % 1
    2,  193;  % 2
    2,  251;  % 3
    2,  308;  % 4
    2,  379;  % 5
    2,  449;  % 6
    2,  526;  % 7
    2,  602;  % 8
    2,  679;  % 9
    4,  340;  % 10
    4,  378;  % 11
    4,  434;  % 12
    4,  490;  % 13
    4,  553;  % 14
    4,  616;  % 15
    4,  658;  % 16
    6,  438;  % 17
    6,  466;  % 18
    6,  517;  % 19
    6,  567;  % 20
    6,  616;  % 21
    6,  666;  % 22
    6,  719;  % 23
    6,  772;  % 24
    8,  682;  % 25
    8,  711;  % 26
    8,  754;  % 27
    8,  797]; % 28

n_mcs = size(raw, 1);
for i = 1:n_mcs
    mcs(i).index        = i - 1;  %#ok<AGROW>
    mcs(i).mod_order    = raw(i, 1);
    mcs(i).code_rate    = raw(i, 2) / 1024;
    mcs(i).spectral_eff = raw(i, 1) * raw(i, 2) / 1024;
end

%% ── Pre-compute MI vs SNR for MIESM ─────────────────────────────────────
snr_dB   = (-10 : 0.5 : 40)';
snr_lin  = 10.^(snr_dB / 10);
N_snr    = numel(snr_dB);
N_mc     = 2000;    % Monte-Carlo integration points

mi_table.snr_dB  = snr_dB;
mi_table.mi_qpsk  = zeros(N_snr, 1);
mi_table.mi_16qam = zeros(N_snr, 1);
mi_table.mi_64qam = zeros(N_snr, 1);
mi_table.mi_256qam= zeros(N_snr, 1);

for k = 1:N_snr
    mi_table.mi_qpsk(k)   = awgn_mi_qam(snr_lin(k),  2, N_mc);
    mi_table.mi_16qam(k)  = awgn_mi_qam(snr_lin(k),  4, N_mc);
    mi_table.mi_64qam(k)  = awgn_mi_qam(snr_lin(k),  6, N_mc);
    mi_table.mi_256qam(k) = awgn_mi_qam(snr_lin(k),  8, N_mc);
end
end

% ── local helper: AWGN MI for Gray-labelled M-QAM ──────────────────────
function mi = awgn_mi_qam(snr_lin, bits_per_sym, N_mc)
% Compute AWGN mutual information (BICM capacity) for M-QAM
% Uses Monte-Carlo integration.
M = 2^bits_per_sym;

% Generate M-QAM constellation (Gray-coded, normalised to unit avg power)
if bits_per_sym == 2      % QPSK
    M_sq = 2;
    xi = (2*(0:M_sq-1) - (M_sq-1)) / sqrt(2);
    [XI, YI] = meshgrid(xi, xi);
    C = (XI(:) + 1j*YI(:))';   % 1 × M
else
    M_sq = sqrt(M);
    xi = (2*(0:M_sq-1) - (M_sq-1));
    [XI, YI] = meshgrid(xi, xi);
    C = (XI(:) + 1j*YI(:))';
    C = C / sqrt(mean(abs(C).^2));
end

sigma2 = 1 / (2 * snr_lin);    % per-dimension noise variance
mi = 0;
for s_idx = 1:M
    x = C(s_idx);
    % Add N_mc noise realisations
    noise = sqrt(sigma2) * (randn(1, N_mc) + 1j*randn(1, N_mc));
    y = x + noise;
    % Log-likelihood ratio sum
    d2 = abs(y - C').^2;        % M × N_mc
    llr = -d2 / (2*sigma2);
    log_sum = log_sum_exp(llr);  % 1 × N_mc
    mi = mi + mean(log_sum - llr(s_idx, :));
end
mi = bits_per_sym - mi / (M * log(2));
mi = max(0, min(bits_per_sym, mi));
end

function out = log_sum_exp(x)
% Numerically stable log-sum-exp along dim 1
x_max = max(x, [], 1);
out   = log(sum(exp(x - x_max), 1)) + x_max;
end
