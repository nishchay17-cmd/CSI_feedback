function W_slots = compute_precoder_rel18(W1, W2_quant, Wf, WD, nu, N4)
% COMPUTE_PRECODER_REL18  Reconstruct the N4 precoder matrices from the
%   compressed Rel. 18 eType-II Doppler codebook report (Eq. 15):
%
%       W^(l)(ι) = W1 * W2^^{(l)} * (W_f^(l) ⊗ W_D^(l)(ι))^H
%
%   For slot ι, the effective basis column is (y_t ⊗ z_ι), so:
%       W^(l)(:,t,ι) = W1 * W2^^{(l)} * (Wf(:,m) ⊗ WD(ι,q))^H for each m,q
%
%   The full multi-layer precoder for slot ι is assembled across layers.
%
% Inputs
%   W1       – [NTx × 2L]
%   W2_quant – {nu}  cell; W2_quant{l} ∈ ℂ^{2L × Mnu*Q}
%   Wf       – {nu}  cell; Wf{l}       ∈ ℂ^{N3  × Mnu}
%   WD       – {nu}  cell; WD{l}       ∈ ℂ^{N4  × Q}
%   nu       – transmission rank
%   N4       – number of predicted slots
%
% Output
%   W_slots  – {N4}  cell; W_slots{ι}  ∈ ℂ^{NTx × N3 × nu}
%              W_slots{ι}(:,t,l) = precoding vector for slot ι, SB t, layer l

NTx = size(W1, 1);
N3  = size(Wf{1}, 1);
Q   = size(WD{1}, 2);
Mnu = size(Wf{1}, 2);

W_slots = cell(N4, 1);
for ni = 1:N4
    W_ni = zeros(NTx, N3, nu, 'like', 1+1j);
    for l = 1:nu
        W2l  = W2_quant{l};   % [2L × Mnu*Q]
        Wf_l = Wf{l};          % [N3  × Mnu]
        WD_l = WD{l};          % [N4  × Q]
        z_ni = WD_l(ni, :).';  % Q-element Doppler vector for slot ι

        % Reconstruct per-subband precoding vectors
        % For SB t: precoder = W1 * W2l * (Wf_l(t,:).' ⊗ z_ni)^*
        %                    = W1 * W2l * kron(conj(Wf_l(t,:).'), conj(z_ni))
        for t = 1:N3
            y_t = Wf_l(t, :).';                    % [Mnu × 1]
            basis_vec = kron(y_t, z_ni);            % [Mnu*Q × 1]
            W_ni(:, t, l) = W1 * (W2l * conj(basis_vec));
        end
    end
    W_slots{ni} = W_ni;
end
end

% ──────────────────────────────────────────────────────────────────────────

function W = compute_precoder_rel16(W1, H_pcq, Mnu)
% COMPUTE_PRECODER_REL16  Construct the Rel. 16 eType-II precoder (Eq. 14)
%   from a single compressed channel H_pcq:
%
%       W^(l) = W1 * W2~^(l) * W_f^(l)^H
%
% Inputs
%   W1     – [NTx × 2L]
%   H_pcq  – [NR × 2L × N3]  compressed channel (one slot)
%   Mnu    – number of delay components
%
% Output
%   W      – [NTx × N3 × nu]  precoder for all sub-bands

NR  = size(H_pcq, 1);
L2  = size(H_pcq, 2);
N3  = size(H_pcq, 3);
NTx = size(W1, 1);
nu  = min(NR, L2);

% FD (delay) basis: greedy selection
Uf_full = exp(1j*2*pi*(0:N3-1)'*(0:N3-1)/N3) / sqrt(N3);
G_fd = zeros(N3, N3);
for r = 1:NR
    A = squeeze(H_pcq(r,:,:));  % [2L × N3]
    G_fd = G_fd + A' * A;
end
selected = zeros(1, Mnu);
remaining = true(1, N3);
for m = 1:Mnu
    g = zeros(1, N3);
    for c = 1:N3
        if remaining(c)
            y = Uf_full(:,c);
            g(c) = real(y' * G_fd * y);
        end
    end
    g(~remaining) = -inf;
    [~,bi] = max(g);
    selected(m) = bi;
    remaining(bi) = false;
end
Wf = Uf_full(:, selected);   % [N3 × Mnu]

W = zeros(NTx, N3, nu, 'like', 1+1j);
for l = 1:nu
    W2x_l = zeros(L2, N3, 'like', 1+1j);
    for t = 1:N3
        Hpcq_t = squeeze(H_pcq(:,:,t));  % [NR × 2L]
        [~,~,V] = svd(Hpcq_t, 'econ');
        if l <= size(V,2)
            W2x_l(:,t) = V(:,l);
        end
    end
    % FD compression
    W2tilde_l = W2x_l * Wf;              % [2L × Mnu]
    % Reconstruct
    for t = 1:N3
        y_t = Wf(t,:).';                 % [Mnu × 1]
        W(:,t,l) = W1 * (W2tilde_l * conj(y_t));
    end
end
end
