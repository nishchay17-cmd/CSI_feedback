function [W2_quant, n_bits] = quantize_etype2_doppler(W2tilde, params)
% QUANTIZE_ETYPE2_DOPPLER  Quantise Rel. 18 eType-II Doppler BCC matrices
%   following 3GPP TS 38.214 §6.3.1.1.3 / §6.3.1.1.5.
%
% Scheme summary (per spatial layer l)
%  1. Identify strongest coefficient (SC): maximum |w_{i,f,q}|
%  2. Normalise all coefficients by the SC amplitude.
%  3. Amplitude: 4-bit codebook  A_m = sqrt(2^(m-15)), m=0..14; 0 (m=15)
%     → 15 non-zero levels + zero flag.
%  4. Phase:     3-bit (8-PSK)   θ_k = k*π/4, k=0..7
%  5. Select KNZ non-zero coefficients per layer (max K0 = ceil(2βLMνQ))
%  6. Report: bitmap (NZC indicator) + amplitudes + phases
%
% Inputs
%   W2tilde – {max_rank} cell; W2tilde{l} ∈ ℂ^{2L × Mnu*Q}  unquantised BCCs
%   params  – simulation parameters
%
% Outputs
%   W2_quant – {max_rank} cell; W2_quant{l} ∈ ℂ^{2L × Mnu*Q}  quantised BCCs
%   n_bits   – [max_rank × 1]  bits used for i2 (BCCs) per layer

%% ── Amplitude codebook A_m (4-bit, 16 levels) ───────────────────────────
% A_m = sqrt(2^(m-15)) for m = 0..14,  A_15 = 0  (zero placeholder)
amp_levels = sqrt(2.^((0:14) - 15));   % 15 non-zero levels
amp_levels(end+1) = 0;                 % index 16 (MATLAB) = 0

%% ── Phase codebook (3-bit, 8-PSK) ───────────────────────────────────────
n_phase   = 2^params.phase_bits;       % = 8
phase_cb  = exp(1j * 2*pi * (0:n_phase-1)' / n_phase);  % 8-point

K0        = params.K0;                 % max NZC per layer
max_rank  = numel(W2tilde);

W2_quant = cell(max_rank, 1);
n_bits   = zeros(max_rank, 1);

for l = 1:max_rank
    W = W2tilde{l};              % [2L × Mnu*Q]  complex unquantised
    [sz1, sz2] = size(W);
    n_coeff = sz1 * sz2;         % total coefficients

    % Flatten to vector for easier processing
    w_vec   = W(:);              % [n_coeff × 1]

    % Number of non-zero coefficients to report (capped at K0)
    K_NZ = min(K0, n_coeff);

    % Sort by magnitude to select top-K_NZ coefficients
    [~, sort_idx] = sort(abs(w_vec), 'descend');
    nzc_idx       = sort_idx(1:K_NZ);

    % Strongest coefficient index
    sc_idx  = nzc_idx(1);
    sc_val  = w_vec(sc_idx);
    sc_amp  = abs(sc_val);

    % Normalise
    w_norm  = w_vec / sc_amp;         % SC has |w|=1 after normalisation

    % Quantise non-zero coefficients
    w_q    = zeros(n_coeff, 1, 'like', 1+1j);
    bits_used = 0;

    for kk = 1:K_NZ
        idx  = nzc_idx(kk);
        c    = w_norm(idx);
        a_c  = abs(c);
        ph_c = angle(c);

        % Amplitude quantisation: nearest level in amp_levels (excl. zero)
        [~, best_amp_idx] = min(abs(amp_levels(1:end-1) - a_c));
        a_q = amp_levels(best_amp_idx);

        % Phase quantisation: nearest 8-PSK point
        [~, best_ph_idx] = min(abs(angle(phase_cb) - ph_c));
        ph_q = angle(phase_cb(best_ph_idx));

        w_q(idx) = a_q * exp(1j * ph_q);

        % Bit count: amplitude (4 bits) + phase (3 bits) per non-SC coeff
        % SC: only phase is reported (amplitude = 1, no bits for amplitude)
        if kk == 1
            bits_used = bits_used + params.phase_bits;   % SC: phase only
        else
            bits_used = bits_used + params.amp_bits + params.phase_bits;
        end
    end

    % NZC bitmap: K_NZ bits (which coefficients are non-zero)
    bits_used = bits_used + n_coeff;  % bitmap for all positions

    % Re-scale back (undo the SC normalisation)
    W2_quant{l} = sc_amp * reshape(w_q, sz1, sz2);
    n_bits(l)   = bits_used;
end
end
