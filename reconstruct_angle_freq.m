function H_pcq = reconstruct_angle_freq(C_slots, Uf_M)
% RECONSTRUCT_ANGLE_FREQ  Inverse-transform from angle-delay to angle-
%   frequency domain (Eq. 13):
%
%       H~^{pcq}_r(ι) = C~_r(ι) * U_f^{(M)H}
%
%   where C~_r(ι) ∈ ℂ^{2L × M} and the result is ℂ^{2L × N3}.
%
% Inputs
%   C_slots – [2L × M × Nslots × NR]  angle-delay coefficients
%   Uf_M    – [N3 × M]  selected delay basis
%
% Output
%   H_pcq   – [NR × 2L × N3 × Nslots]  predicted compressed channel
%             H_pcq(r,:,:,ι) = C_r(ι) * Uf_M^H    [2L × N3]

[L2, M, Nslots, NR] = size(C_slots);
N3 = size(Uf_M, 1);

H_pcq = zeros(NR, L2, N3, Nslots, 'like', 1+1j);

for r = 1:NR
    for k = 1:Nslots
        C_rk = squeeze(C_slots(:,:,k,r));   % [2L × M]
        H_pcq(r,:,:,k) = C_rk * Uf_M';     % [2L × N3]
    end
end
end
