function [WD, W2tilde] = select_td_basis_and_compress(W2x_aligned, Wf, params)
% SELECT_TD_BASIS_AND_COMPRESS
%   Implements the Doppler/time-domain (TD) basis selection (Eq. 17) and
%   the full space-frequency-time BCC compression for Rel. 18 eType-II
%   Doppler codebook.
%
% For each layer l:
%   1. Transform each W2x^(l)_{ι} to angle-delay:
%         W2~^(l)_{ι} = W2x^(l)_{ι} * Wf^(l)   ∈ ℂ^{2L × Mν}
%   2. Build combined coefficient vectors w~^(l)_{2,i,f} (Eq. 16)
%         stacking N4 samples for each (i,f)
%   3. Select Q DFT vectors from N4-point DFT codebook (Eq. 17)
%   4. Project: W2^^(l) = W2x^(l) * [Wf^(l) ⊗ WD^(l)]   ∈ ℂ^{2L × Mν*Q}
%
% Inputs
%   W2x_aligned – {max_rank} cell; W2x_aligned{l} = [2L × N3 × N4]
%   Wf          – {max_rank} cell; Wf{l}          = [N3 × Mnu]
%   params      – simulation parameters
%
% Outputs
%   WD     – {max_rank}  WD{l} ∈ ℂ^{N4 × Q}  TD/Doppler basis per layer
%   W2tilde– {max_rank}  W2tilde{l} ∈ ℂ^{2L × Mnu*Q}  compressed BCCs

Q    = params.Q;
N4   = params.N4;
Mnu  = params.Mnu;
max_rank = numel(W2x_aligned);

% N4-point DFT codebook C  (columns are candidate Doppler vectors)
DFT_C = exp(-1j*2*pi*(0:N4-1)'*(0:N4-1)/N4) / sqrt(N4);  % [N4 × N4]

WD      = cell(max_rank, 1);
W2tilde = cell(max_rank, 1);

for l = 1:max_rank
    W2x_l = W2x_aligned{l};   % [2L × N3 × N4]
    Wf_l  = Wf{l};             % [N3 × Mnu]
    L2    = size(W2x_l, 1);
    N4_   = size(W2x_l, 3);    % sanity check (= N4)

    % Step 1: Angle-delay BCC matrices per slot
    %   W2tilde_slot{ι} = W2x_l(:,:,ι) * Wf_l   [2L × Mnu]
    W2tilde_slots = zeros(L2, Mnu, N4_, 'like', 1+1j);
    for ni = 1:N4_
        W2tilde_slots(:,:,ni) = squeeze(W2x_l(:,:,ni)) * Wf_l;
    end

    % Step 2: Build w~_{2,i,f} vectors (Eq. 16) – one per (angle, delay) pair
    % w~_{2,i,f} = [W2~_{2,0,i,f}, ..., W2~_{2,N4-1,i,f}]  ∈ ℂ^{N4}
    % Stored as W2_stacked: [L2 × Mnu × N4] with the time index last

    % Step 3: Greedy TD basis selection (Eq. 17)
    % z_n = argmax_{z in C\{z0,..,z_{n-1}}} sum_{i,f} |w~_{i,f}^T z|
    selected_td = zeros(1, Q);
    remaining   = true(1, N4_);

    for q = 1:Q
        gains = zeros(1, N4_);
        for c = 1:N4_
            if remaining(c)
                z = DFT_C(:, c);            % [N4 × 1]
                % sum over all (i, f) pairs of |W2tilde_slots(i,f,:) * z|
                g = 0;
                for ni_inner = 1:N4_
                    g = g + real(sum(abs(squeeze(W2tilde_slots(:,:,ni_inner)) * ...
                                      conj(z(ni_inner))).^2, 'all'));
                end
                % Vectorised version of above criterion
                % W2tilde_slots: [L2 × Mnu × N4]
                % Criterion: sum_{i,f} | sum_ι W2tilde(i,f,ι)*conj(z(ι)) |^2
                W_flat = reshape(W2tilde_slots, L2*Mnu, N4_);  % [L2*Mnu × N4]
                proj   = W_flat * conj(z);                      % [L2*Mnu × 1]
                gains(c) = sum(abs(proj).^2);
            end
        end
        gains(~remaining) = -inf;
        [~, best]       = max(gains);
        selected_td(q)  = best;
        remaining(best) = false;
    end

    WD{l} = DFT_C(:, selected_td);   % [N4 × Q]

    % Step 4: Project BCC into angle-delay-Doppler domain (Eq. 18)
    % W2^^(l) = W2x^(l)_stacked * (Wf^(l) ⊗ WD^(l))
    % where W2x^(l)_stacked ∈ ℂ^{2L × N3*N4} columns ordered:
    %   [W2x_{N4-1}|...|W2x_0] time first, then freq
    % (see Appendix)
    W2x_stacked = reshape(permute(W2x_l, [1,3,2]), L2, N4_*size(W2x_l,2));
    % Reorder: time-first stacking → [2L × N4*N3]
    % Kronecker basis: [Wf ⊗ WD] ∈ ℂ^{N3*N4 × Mnu*Q}
    KronBasis = kron(Wf_l, WD{l});   % [N3*N4... wait, need Wf^H not Wf
    % From Eq. (18): W2^^(l) = W2x_stacked * (Wf ⊗ WD)
    % W2x_stacked shaped as [2L × N3*N4] - time stacked then freq
    % Re-read Appendix: columns ordered "first in time (increasing slot)
    %   then in frequency (increasing SB index)"
    % So column (t*N4 + ι) maps to SB t, slot ι → shape [2L × N4*N3]
    W2x_tf = reshape(permute(W2x_l, [1,3,2]), L2, N4_*size(W2x_l,2));
    % [2L × N4 × N3] → permute → [2L × N3 × N4] already
    % Actually from Appendix eq (23): the stacked W2x^x is [2L × N3*N4]
    % arranged as: ι=0 cols first, then ι=1, etc. (time first)
    W2x_time_first = reshape(W2x_l, L2, [], 1);
    % W2x_l: [2L × N3 × N4]; reshape to [2L × N3*N4] col order: N3 varies fast
    % then N4 varies slow. But we want time-first → permute to [2L × N4 × N3]
    W2x_time_first = reshape(permute(W2x_l, [1,3,2]), L2, N4_*N3);

    % Kronecker product [Wf ⊗ WD] ∈ ℂ^{N3*N4 × Mnu*Q}
    % This is applied as: W2^^(l) = W2x_time_first * kron(Wf, WD)
    % Dimensions: [2L × N3*N4] × [N3*N4 × Mnu*Q] = [2L × Mnu*Q]
    % But from the paper's (15): W = W1 W2^^ (Wf⊗WD)^H
    % And from (18): W2^^ = W2x^x * (Wf⊗WD)
    % So (Wf⊗WD) ∈ ℂ^{N3*N4... need to think about dimensions
    % Wf: [N3 × Mnu], WD: [N4 × Q]
    % kron(Wf,WD): [N3*N4 × Mnu*Q]  BUT ordering matters

    % From Eq (22) in Appendix: precoder for SB t, slot ι is
    %   W1 * W2^^ * (y_t ⊗ z_ι)
    % where y_t is t-th col of Wf^H, z_ι is ι-th col of WD^H
    % So the effective basis for the compression is (y_t ⊗ z_ι)
    % → basis matrix = kron(Wf, WD) where (t,ι) pair indexes column (t-1)*Q+q

    Kron = kron(Wf_l, WD{l});                 % [N3*N4 × Mnu*Q]  ← wrong order
    % Need to match: col order of W2x_time_first is (ι,t) pairs
    % W2x_time_first col j: j = ι*N3 + t  (ι=slot, t=subband, 0-based)
    % kron(WD, Wf) col j: j indexes (q,m) pair → (WD_col_q ⊗ Wf_col_m)
    % rows indexed by (ι,t) pair: row i = ι*N3 + t
    % matches if basis col (q*Mnu + m) has row (ι,t) = WD(ι,q)*Wf(t,m) ✓
    Kron = kron(WD{l}, Wf_l);                 % [N4*N3 × Q*Mnu]

    W2tilde{l} = W2x_time_first * Kron;        % [2L × Q*Mnu]
end
end
