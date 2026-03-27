function C = transform_angle_delay(H_slots, W1, Uf_M)
% TRANSFORM_ANGLE_DELAY  Project channel matrices into the angle-delay
%   domain as per Equation (8):
%
%       C_r(k) = W1^T  *  H^s_r(k)  *  U_f^{(M)}
%
%   H^s_r(k) ∈ ℂ^{NTx × N3}  (spatial-frequency channel for RX r, slot k)
%   W1       ∈ ℂ^{NTx × 2L}  (spatial-domain basis)
%   Uf_M     ∈ ℂ^{N3 × M}    (selected M delay vectors)
%   C_r(k)   ∈ ℂ^{2L × M}    (angle-delay coefficient matrix)
%
% Inputs
%   H_slots – [NR × NTx × N3 × Nslots]  channel matrices (any number of slots)
%   W1      – [NTx × 2L]
%   Uf_M    – [N3 × M]
%
% Output
%   C – [2L × M × Nslots × NR]  angle-delay representation
%       C(:,:,k,r) = W1.' * H^s_r(k) * Uf_M

[NR, NTx, N3, Nslots] = size(H_slots);  %#ok<ASGLU>
L2 = size(W1,  2);   % = 2L
M  = size(Uf_M, 2);

C = zeros(L2, M, Nslots, NR, 'like', 1+1j);

for r = 1:NR
    for k = 1:Nslots
        Hs_r = squeeze(H_slots(r, :, :, k));    % [NTx × N3] — no transpose needed
        C(:,:,k,r) = W1.' * Hs_r * Uf_M;        % [2L×NTx]*[NTx×N3]*[N3×M] = [2L×M]
    end
end
end
