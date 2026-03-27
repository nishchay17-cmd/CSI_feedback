function [W2x_aligned, Wf] = compute_bcc_matrices(H_pcq, params)
% COMPUTE_BCC_MATRICES  Compute the Beam Combining Coefficient (BCC)
%   matrices W2_x^(l)_{ι} for each predicted slot ι and layer l, then
%   apply phase-continuity alignment (Step 2 of Fig. 3 flowchart) and
%   select the frequency-domain (delay) basis W_f^(l).
%
% Procedure per slot ι, layer l
%   1. For each sub-band t: H^{pcq}_t(ι) ∈ ℂ^{NR × 2L}
%      Compute SVD: H^{pcq}_t = U Σ V^H
%      v_l = V[:,l] = l-th right singular vector  (1-based rank l)
%   2. Stack: W2x^(l)[:,t] = v_l   →  W2x^(l) ∈ ℂ^{2L × N3}
%   3. Phase alignment across slots (see phase_align subroutine)
%   4. Transform to angle-delay: W2~^(l) = W2x^(l) * Uf_M  ∈ ℂ^{2L × Mν}
%   5. Greedy FD basis selection (shared across all N4 slots)
%
% Inputs
%   H_pcq   – [NR × 2L × N3 × N4]  predicted compressed channels
%   params  – simulation parameters
%
% Outputs
%   W2x_aligned – {max_rank}  cell: W2x_aligned{l}[2L × N3 × N4]  BCC matrices
%   Wf          – {max_rank}  cell: Wf{l}[N3 × Mnu]  FD compression basis

NR   = size(H_pcq, 1);
L2   = size(H_pcq, 2);
N3   = size(H_pcq, 3);
N4   = size(H_pcq, 4);
Mnu  = params.Mnu;

max_rank = min(params.max_rank, min(NR, L2));

W2x_aligned = cell(max_rank, 1);
Wf          = cell(max_rank, 1);

for l = 1:max_rank
    W2x_l = zeros(L2, N3, N4, 'like', 1+1j);  % [2L × N3 × N4]

    for ni = 1:N4
        for t = 1:N3
            Hpcq_t = squeeze(H_pcq(:,:,t,ni));  % [NR × 2L]
            [~, ~, V] = svd(Hpcq_t, 'econ');
            if l <= size(V,2)
                W2x_l(:, t, ni) = V(:, l);       % l-th right singular vector
            end
        end
    end

    % Phase alignment across slots to remove SVD phase ambiguity
    W2x_l = phase_align_across_slots(W2x_l);

    % FD basis: select Mnu best DFT columns (shared across all N4 slots)
    % Build IDFT codebook for delay compression (same as Eq. 10 but on W2x)
    Uf_full = exp(1j*2*pi*(0:N3-1)'*(0:N3-1)/N3) / sqrt(N3);  % [N3×N3]

    % Power criterion: sum over slots of || W2x(:,:,ι) * y ||_F^2
    G_fd = zeros(N3, N3);
    for ni = 1:N4
        Wx = squeeze(W2x_l(:,:,ni));  % [2L × N3]
        G_fd = G_fd + Wx' * Wx;       % [N3 × N3]
    end

    selected = zeros(1, Mnu);
    remaining = true(1, N3);
    for m = 1:Mnu
        gains = zeros(1, N3);
        for c = 1:N3
            if remaining(c)
                y = Uf_full(:,c);
                gains(c) = real(y' * G_fd * y);
            end
        end
        gains(~remaining) = -inf;
        [~, bi] = max(gains);
        selected(m) = bi;
        remaining(bi) = false;
    end

    Wf{l} = Uf_full(:, selected);     % [N3 × Mnu]
    W2x_aligned{l} = W2x_l;          % [2L × N3 × N4]
end
end

% ── Phase alignment across prediction slots ────────────────────────────────
function W2x = phase_align_across_slots(W2x)
% Remove phase ambiguity introduced by per-slot SVD by aligning each slot
% to the reference (ι=1).  For each column index (t), project slot ι>1
% onto slot 1 and rotate to maximise correlation.
%
% W2x: [2L × N3 × N4]
[~, N3, N4] = size(W2x);

for t = 1:N3
    v_ref = W2x(:, t, 1);    % reference vector
    for ni = 2:N4
        v = W2x(:, t, ni);
        % Phase rotation: θ = angle(v_ref^H * v)
        phase_corr = exp(-1j * angle(v_ref' * v));
        W2x(:, t, ni) = v * phase_corr;
    end
end
end
