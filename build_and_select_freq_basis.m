function [Uf_full, Uf_M] = build_and_select_freq_basis(H_meas, W1, M, params)
% BUILD_AND_SELECT_FREQ_BASIS
%   Builds the full N3-point IDFT frequency-domain codebook B (Eqs. 6–7
%   with q3=0) and greedily selects the M best delay vectors following
%   Eq. (10) of the paper.
%
% Inputs
%   H_meas  – [NR × NTx × N3 × K]
%   W1      – [NTx × 2L]  spatial basis from beam_selection
%   M       – number of delay vectors to select
%   params  – simulation parameters
%
% Outputs
%   Uf_full – [N3 × N3]  full IDFT codebook  (columns = DFT vectors)
%   Uf_M    – [N3 × M]   selected M delay columns

N3  = params.N3;
NR  = params.NR;
K   = params.K;

%% ── Full IDFT codebook B with q3=0 (Eqs. 6–7) ───────────────────────────
% y_{n3}(0)[k] = exp(j*2*pi*n3*k / N3)   (plain N3-point IDFT basis)
n3_vec = (0 : N3-1);
k_vec  = (0 : N3-1)';
Uf_full = exp(1j * 2*pi * k_vec * n3_vec / N3) / sqrt(N3);  % [N3 × N3]

%% ── Spatially compressed channel H^{s,pcq}_r(k) = W1^T * H^s_r(k) ───────
% H_meas(r, tx, t, k);  W1 is [NTx × 2L]
% H_r^s(k) in Eq.(10) is [2N1N2 × N3], so H^{s,pcq}_r(k) = W1^T [2L × N3]
L2 = size(W1, 2);   % = 2L
Hpcq = zeros(NR, L2, N3, K, 'like', 1+1j);
for r = 1:NR
    for k = 1:K
        Hs_r = squeeze(H_meas(r,:,:,k));    % [NTx × N3]  — no transpose needed
        Hpcq(r,:,:,k) = W1.' * Hs_r;       % [2L×NTx] * [NTx×N3] = [2L×N3]
    end
end

%% ── Greedy sequential delay vector selection (Eq. 10) ───────────────────
% Criterion: max over y in B  sum_{r,k} (H^{s,pcq}_r(k) * y)^H (H^{s,pcq}_r(k) * y)
%          = max over y      sum_{r,k} || H^{s,pcq}_r(k) * y ||^2
%          = max over y      y^H * G * y
% where G = sum_{r,k} (H^{s,pcq}_r(k))^H H^{s,pcq}_r(k)  [N3 × N3]

G = zeros(N3, N3);
for r = 1:NR
    for k = 1:K
        Hpcq_rk = squeeze(Hpcq(r,:,:,k));  % [2L × N3]
        G = G + Hpcq_rk' * Hpcq_rk;        % [N3 × N3]
    end
end

selected_cols = zeros(1, M);
remaining     = true(1, N3);

for m_idx = 1:M
    powers     = zeros(1, N3);
    for c = 1:N3
        if remaining(c)
            y = Uf_full(:, c);
            powers(c) = real(y' * G * y);
        end
    end
    powers(~remaining) = -inf;
    [~, best]   = max(powers);
    selected_cols(m_idx) = best;
    remaining(best) = false;
end

Uf_M = Uf_full(:, selected_cols);   % [N3 × M]
end
