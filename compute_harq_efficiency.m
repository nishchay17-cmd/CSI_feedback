function [eff, bler_final] = compute_harq_efficiency(snr_eff, mcs_entry, mi_table, params)
% COMPUTE_HARQ_EFFICIENCY  Throughput with Chase-combining HARQ.
%
% Chase combining: SNR accumulates linearly across retransmissions.
% Expected efficiency = SE × P(success within max_retx+1 tx) / E[n_tx]
%
% Inputs
%   snr_eff   – effective SNR [linear] at 1st transmission
%   mcs_entry – scalar mcs struct (.mod_order, .code_rate, .spectral_eff)
%   mi_table  – unused here (kept for interface consistency)
%   params    – simulation parameters (.max_retx)

mod_order  = mcs_entry.mod_order;
code_rate  = mcs_entry.code_rate;
se         = mcs_entry.spectral_eff;
snr_thresh = 2^(code_rate * mod_order) - 1;
n_tx_max   = params.max_retx + 1;   % = 4

bler = zeros(n_tx_max, 1);
for tx = 1:n_tx_max
    bler(tx) = estimate_bler(tx * snr_eff, snr_thresh);
end

p_success       = zeros(n_tx_max, 1);
p_still_failing = 1;
for tx = 1:n_tx_max
    p_success(tx)   = (1 - bler(tx)) * p_still_failing;
    p_still_failing = p_still_failing * bler(tx);
end

E_tx       = sum((1:n_tx_max)' .* p_success) + n_tx_max * p_still_failing;
P_total    = sum(p_success);
eff        = se * P_total / E_tx;
bler_final = 1 - P_total;
end

% ── local helper ──────────────────────────────────────────────────────────
function bler = estimate_bler(snr_eff, snr_thresh)
kappa = 1.5;
bler  = 1 ./ (1 + exp(kappa * (10*log10(snr_eff) - 10*log10(snr_thresh))));
bler  = max(1e-5, min(1-1e-5, bler));
end
