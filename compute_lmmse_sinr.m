function sinr = compute_lmmse_sinr(H, W, N0)
% COMPUTE_LMMSE_SINR  Compute per-layer per-sub-band SINR at the output
%   of the LMMSE receiver after spatial whitening.
%
% LMMSE SINR for layer l at sub-band t:
%   SINR_l = 1 / (N0 * [(He^H He + N0 I)^{-1}]_{ll}) - 1
%
% Inputs
%   H   – [NR × NTx × N3]   channel matrices for all sub-bands
%   W   – [NTx × N3 × nu]   precoder matrices
%   N0  – noise power per antenna (= 1/SNR_linear)
%
% Output
%   sinr – [nu × N3]  per-layer per-sub-band SINR (linear)

[~, ~, N3] = size(H);
nu = size(W, 3);
sinr = zeros(nu, N3);

for t = 1:N3
    Ht = squeeze(H(:,:,t));       % [NR × NTx]
    Wt = squeeze(W(:,t,:));       % [NTx × nu]
    if nu == 1, Wt = Wt(:); end   % ensure column vector

    He    = Ht * Wt;                   % [NR × nu]
    A     = He' * He + N0 * eye(nu);   % [nu × nu]
    A_inv = A \ eye(nu);
    for l = 1:nu
        sinr(l, t) = max(0, real(1 / (N0 * A_inv(l,l))) - 1);
    end
end
end
