function [best_mcs_idx, best_nu] = select_mcs_rank(sinr_all, N0, mcs, mi_table, params)
% SELECT_MCS_RANK  Link adaptation: select rank and MCS maximising spectral
%   efficiency subject to estimated BLER <= target_BLER.
%
% Inputs
%   sinr_all    – [max_rank × N3]  per-layer per-sub-band SINR (linear)
%   N0          – noise power (unused directly, kept for interface consistency)
%   mcs         – MCS struct array from build_mcs_table()
%   mi_table    – MI lookup struct from build_mcs_table()
%   params      – simulation parameters (.max_rank, .target_BLER)
%
% Outputs
%   best_mcs_idx – 1-based index into mcs array
%   best_nu      – selected transmission rank

best_se      = -inf;
best_mcs_idx = 1;
best_nu      = 1;

for nu = 1:params.max_rank
    if nu > size(sinr_all, 1), break; end
    sinr_nu = sinr_all(1:nu, :);

    for m = numel(mcs):-1:1
        mod_order  = mcs(m).mod_order;
        code_rate  = mcs(m).code_rate;
        tgt_se     = mcs(m).spectral_eff;

        snr_eff_layers = zeros(nu, 1);
        for l = 1:nu
            snr_eff_layers(l) = miesm(sinr_nu(l,:)', mod_order, mi_table);
        end
        snr_eff_avg   = mean(snr_eff_layers);
        snr_threshold = 2^(code_rate * mod_order) - 1;
        bler_est      = estimate_bler(snr_eff_avg, snr_threshold);

        if bler_est <= params.target_BLER
            se = nu * tgt_se;
            if se > best_se
                best_se      = se;
                best_mcs_idx = m;
                best_nu      = nu;
            end
            break;
        end
    end
end

if best_se < 0
    best_mcs_idx = 1;
    best_nu      = 1;
end
end

% ── local helper ──────────────────────────────────────────────────────────
function bler = estimate_bler(snr_eff, snr_thresh)
kappa = 1.5;
bler  = 1 ./ (1 + exp(kappa * (10*log10(snr_eff) - 10*log10(snr_thresh))));
bler  = max(1e-5, min(1-1e-5, bler));
end
