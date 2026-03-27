function sgcs = compute_sgcs(H_pcq_true, H_pcq_pred)
% COMPUTE_SGCS  Squared Generalised Cosine Similarity (SGCS) between the
%   true and predicted compressed channels.
%
% Definition (from paper Sec. V):
%   SGCS(ι) = E { 1/N3 Σ_t | H_t^{pcq}(ι)^H * H~_t^{pcq}(ι) |^2
%                              / (||H_t^{pcq}||  ||H~_t^{pcq}||) }
%
%   where the expectation is replaced by the sample mean over Monte Carlo
%   frames and the norm is the Frobenius norm.
%
% Inputs
%   H_pcq_true – [NR × 2L × N3]  true compressed channel for slot ι
%   H_pcq_pred – [NR × 2L × N3]  predicted compressed channel for slot ι
%
% Output
%   sgcs – scalar SGCS value for this slot/frame

N3 = size(H_pcq_true, 3);
vals = zeros(N3, 1);

for t = 1:N3
    Ht   = squeeze(H_pcq_true(:,:,t));   % [NR × 2L]
    Hp   = squeeze(H_pcq_pred(:,:,t));   % [NR × 2L]
    num  = abs(Ht(:)' * Hp(:))^2;        % |<H,H~>_F|^2
    denom = norm(Ht,'fro')^2 * norm(Hp,'fro')^2;
    if denom > 0
        vals(t) = num / denom;
    else
        vals(t) = 0;
    end
end
sgcs = mean(vals);
end

% ──────────────────────────────────────────────────────────────────────────

function [total_bits_r18, total_bits_r16] = compute_feedback_bits(params, ...
                                            nu_dist, config)
% COMPUTE_FEEDBACK_BITS  Compute CSI feedback overhead for Rel. 18
%   eType-II Doppler (i1 + i2) and Rel. 16 eType-II, following
%   3GPP TS 38.214 §6.3.1.1.3 / §6.3.1.1.5.
%
% Inputs
%   params   – simulation parameters
%   nu_dist  – [max_rank × 1]  fraction of frames with each rank
%              (used to weight the overhead by rank probability)
%   config   – config struct with fields: p_nu_12, p_nu_34, beta, L
%
% Outputs
%   total_bits_r18 – total bits for i1+i2 Rel. 18 (average over rank dist.)
%   total_bits_r16 – total bits for i1+i2 Rel. 16

L    = config.L;
N3   = params.N3;
N4   = params.N4;
Q    = params.Q;
O1   = params.O1;
O2   = params.O2;
N1   = params.N1;
N2   = params.N2;
NTx  = params.NTx;

max_rank = numel(nu_dist);
bits_r18 = zeros(max_rank, 1);
bits_r16 = zeros(max_rank, 1);

for nu = 1:max_rank
    % Rank-specific delay count Mnu
    if nu <= 2
        p_nu = config.p_nu_12;
    else
        p_nu = config.p_nu_34;
    end
    Mnu_nu  = ceil(p_nu * N3);
    K0_nu   = ceil(2 * config.beta * L * Mnu_nu * Q);   % Rel. 18
    K0_r16  = ceil(2 * config.beta * L * Mnu_nu);        % Rel. 16 (no Q)

    %% ── Part i1 bits ─────────────────────────────────────────────────────
    % Common to both Rel. 16 and 18:
    %  - Beam group (q1,q2)     : log2(O1*O2) bits
    %  - RI                     : log2(max_rank) bits
    %  - L beam indices         : already encoded in W1 selection
    %    (approximately 2*log2(N1*N2) bits for 2 beam indices, shared)
    i1_common = ceil(log2(O1*O2)) + ...           % rotation indices
                ceil(log2(N1*N2)) * 2 + ...        % 2 beam index pairs (approx)
                ceil(log2(max_rank));               % RI

    % Rel. 18 additional i1: Q Doppler indices per layer
    %  - P_{log2(N4-1 choose Q-1)}-bit indicator per layer
    td_bits_per_layer = ceil(log2(max(1, nchoosek(N4, Q))));
    i1_r18 = i1_common + nu * td_bits_per_layer;
    i1_r16 = i1_common;

    %% ── Part i2 bits (BCCs) ──────────────────────────────────────────────
    amp_bits   = params.amp_bits;     % = 4
    phase_bits = params.phase_bits;   % = 3
    % SC: phase only (amp=1 implicit)
    % Other NZC: amp + phase
    % Bitmap: K0 bits per layer
    NZC_r18 = min(K0_nu,  2*L*Mnu_nu*Q);
    NZC_r16 = min(K0_r16, 2*L*Mnu_nu);

    i2_r18 = nu * (NZC_r18 +                             % bitmap
                   phase_bits +                           % SC phase
                   (NZC_r18-1)*(amp_bits+phase_bits));    % others

    i2_r16 = nu * (NZC_r16 +
                   phase_bits +
                   (NZC_r16-1)*(amp_bits+phase_bits));

    bits_r18(nu) = i1_r18 + i2_r18;
    bits_r16(nu) = i1_r16 + i2_r16;
end

% Weight by rank distribution
total_bits_r18 = bits_r18' * nu_dist(:) / sum(nu_dist);
total_bits_r16 = bits_r16' * nu_dist(:) / sum(nu_dist);
end
