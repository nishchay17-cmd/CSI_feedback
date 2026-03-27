function snr_eff = miesm(sinr_vec, mod_order, mi_table)
% MIESM  Mutual Information Effective SNR Mapping.
%
% Maps per-sub-band SINR values to a single effective SNR:
%   1. MI_k = f_MI(SINR_k, mod_order)  per sub-band
%   2. MI_eff = mean(MI_k)
%   3. SNR_eff = f_MI^{-1}(MI_eff, mod_order)
%
% Inputs
%   sinr_vec  – vector of linear SINR values (one per sub-band)
%   mod_order – bits per symbol (2=QPSK, 4=16QAM, 6=64QAM, 8=256QAM)
%   mi_table  – struct from build_mcs_table() with .snr_dB and .mi_* fields
%
% Output
%   snr_eff – scalar effective SNR [linear]

sinr_dB = 10*log10(max(sinr_vec(:), 1e-10));

switch mod_order
    case 2,  mi_curve = mi_table.mi_qpsk;
    case 4,  mi_curve = mi_table.mi_16qam;
    case 6,  mi_curve = mi_table.mi_64qam;
    case 8,  mi_curve = mi_table.mi_256qam;
    otherwise, mi_curve = mi_table.mi_qpsk;
end

mi_vals    = interp1(mi_table.snr_dB, mi_curve, sinr_dB, 'linear', 'extrap');
mi_vals    = max(0, min(mod_order, mi_vals));
mi_eff     = mean(mi_vals);
snr_eff_dB = interp1(mi_curve, mi_table.snr_dB, mi_eff, 'linear', 'extrap');
snr_eff    = 10^(snr_eff_dB / 10);
end
