function [W1, q1_star, q2_star] = beam_selection(H_meas, params)
% BEAM_SELECTION  Select L spatial-domain IDFT beams following Algorithm 1.
%
% Computes the wideband covariance R = R11 + R22 (Eq. 9), then greedily
% selects L beams from the oversampled IDFT codebook.  The rotation indices
% q1*, q2* are chosen jointly for the first beam, then fixed for all
% subsequent beams.
%
% Inputs
%   H_meas  – [NR × NTx × N3 × K]  measurement channel matrices
%   params  – simulation parameters
%
% Outputs
%   W1      – [NTx × 2L]  spatial-domain basis (block-diagonal, Eq. 3)
%             W1 = blkdiag(U, U) where U = [u_0 ... u_{L-1}] ∈ ℂ^{N1N2 × L}
%   q1_star – selected rotation index for horizontal dimension
%   q2_star – selected rotation index for vertical dimension

NR  = params.NR;   NTx  = params.NTx;
N1  = params.N1;   N2   = params.N2;
O1  = params.O1;   O2   = params.O2;
N3  = params.N3;   K    = params.K;
L   = params.L;
N12 = N1 * N2;     % ports per polarisation

%% ── Wideband covariance  R = R11 + R22 (Eq. 9) ──────────────────────────
% H_meas(r, tx, t, k);  rearrange to H_bar_r(tx, t, k) for each rx r,
% then sum outer products over (t, k).
R11 = zeros(N12, N12);
R22 = zeros(N12, N12);

norm_fac = K * N3;
for k = 1:K
    for t = 1:N3
        Hk = squeeze(H_meas(:,:,t,k));   % [NR × NTx]
        % Split into two polarisations: cols 1..N12 and N12+1..NTx
        Hk1 = Hk(:, 1:N12)';             % [N12 × NR]
        Hk2 = Hk(:, N12+1:end)';         % [N12 × NR]
        R11 = R11 + Hk1 * Hk1' / norm_fac;
        R22 = R22 + Hk2 * Hk2' / norm_fac;
    end
end
R_total = R11 + R22;   % combined covariance [N12 × N12]

%% ── Algorithm 1: greedy beam selection ───────────────────────────────────
% Build candidate beams over full oversampled grid O1*N1 × O2*N2
beam_list = zeros(N12, O1*N1 * O2*N2);
beam_info  = zeros(O1*N1 * O2*N2, 4); % [n1, n2, q1, q2]
idx = 0;
for n1 = 0:N1-1
    for n2 = 0:N2-1
        for q1 = 0:O1-1
            for q2 = 0:O2-1
                idx = idx + 1;
                beam_list(:,idx) = build_idft_beam(n1,n2,q1,q2,N1,N2,O1,O2);
                beam_info(idx,:) = [n1, n2, q1, q2];
            end
        end
    end
end
n_cand = idx;

% Step i=0: jointly select n1, n2, q1, q2 for maximum power
gains = real(diag(beam_list' * R_total * beam_list));  % [n_cand × 1]
[~, best_idx] = max(gains);
n1_sel(1) = beam_info(best_idx, 1);
n2_sel(1) = beam_info(best_idx, 2);
q1_star   = beam_info(best_idx, 3);
q2_star   = beam_info(best_idx, 4);

% Remaining beams: same q1*, q2* but different (n1, n2)
% Restrict to beams with the selected rotation
fixed_mask = (beam_info(:,3) == q1_star) & (beam_info(:,4) == q2_star);
fixed_beams = beam_list(:, fixed_mask);          % [N12 × N1*N2]
fixed_info  = beam_info(fixed_mask, 1:2);         % [N1*N2 × 2]

% Build unit beams for the selected grid
U = zeros(N12, L);
U(:,1) = build_idft_beam(n1_sel(1), n2_sel(1), q1_star, q2_star, N1,N2,O1,O2);

used_pairs = n1_sel(1)*N2 + n2_sel(1);  % encoded index
for li = 2:L
    % Evaluate all remaining candidates under fixed (q1*,q2*)
    used_set = n1_sel(1:li-1)*N2 + n2_sel(1:li-1);
    g2 = real(diag(fixed_beams' * R_total * fixed_beams));
    for ii = 1:size(fixed_info,1)
        enc = fixed_info(ii,1)*N2 + fixed_info(ii,2);
        if ismember(enc, used_set)
            g2(ii) = -inf;
        end
    end
    [~, bi] = max(g2);
    n1_sel(li) = fixed_info(bi,1);     %#ok<AGROW>
    n2_sel(li) = fixed_info(bi,2);     %#ok<AGROW>
    U(:,li) = build_idft_beam(n1_sel(li), n2_sel(li), q1_star, q2_star, ...
                               N1, N2, O1, O2);
end

%% ── Assemble block-diagonal W1 (Eq. 3) ─────────────────────────────────
W1 = blkdiag(U, U);   % [2*N12 × 2L] = [NTx × 2L]
end
