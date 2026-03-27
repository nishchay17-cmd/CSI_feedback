function [C_pred, phi_all] = ar_channel_predict(C_meas, params)
% AR_CHANNEL_PREDICT  Fit an AR(P) model to each angle-delay coefficient
%   and predict N4 future slots using the Yule-Walker method.
%
% Model (Eq. 11):  c(K + n) = Σ_{p=0}^{P-1} φ(p) * c(K + n - p - 1)
%   for n = 0, 1, ..., (l - K + N4 - 1)
%   where the prediction window starts at l = K + delta_d - 1.
%
% AR coefficients estimated via the sample autocorrelation (Eq. 12) and
% Yule-Walker equations solved with the Levinson-Durbin algorithm.
%
% Inputs
%   C_meas  – [2L × M × K × NR]  measured angle-delay coefficients
%   params  – simulation parameters (K, P, N4, l_pred)
%
% Outputs
%   C_pred  – [2L × M × N4 × NR]  predicted angle-delay channels
%             index ι=1..N4 corresponds to undersampled slot l,..,l+N4-1
%   phi_all – [P × 2L × M × NR]   fitted AR coefficients (for debug)

K  = params.K;
P  = params.P;
N4 = params.N4;
l  = params.l_pred;   % first prediction slot on undersampled grid
[L2, M, ~, NR] = size(C_meas);

% Total multi-step horizon: need slots K, K+1, ..., l+N4-1
n_ahead = l - K + N4;    % = delta_d + N4 - 1 = 3+4-1 = 6 steps

C_pred  = zeros(L2, M, N4, NR, 'like', 1+1j);
phi_all = zeros(P, L2, M, NR);

for r = 1:NR
    for ii = 1:L2
        for ff = 1:M
            % Extract K measurement samples (complex scalar time-series)
            x = squeeze(C_meas(ii, ff, :, r));   % [K × 1]

            % Autocorrelation estimate (Eq. 12) — biased version (÷K)
            % The biased estimator (÷K) always produces a positive-semidefinite
            % Toeplitz matrix, which is required for a valid Yule-Walker solve.
            % The unbiased version (÷(K-p)) can violate positive-definiteness
            % for small K, making the solve ill-conditioned and pushing poles
            % outside the unit circle.
            gamma = zeros(P+1, 1);
            for p = 0:P
                gamma(p+1) = sum(x(p+1:K) .* conj(x(1:K-p))) / K;
            end

            % Yule-Walker: solve Hermitian Toeplitz system  Γ * φ = γ_rhs
            % For complex signals γ(-p) = conj(γ(p)), so Γ must be Hermitian:
            %   Γ = toeplitz(gamma(1:P), conj(gamma(1:P)))
            % Using toeplitz(gamma) alone gives a symmetric matrix, which
            % corrupts the solve for complex-valued angle-delay coefficients.
            Gamma     = toeplitz(gamma(1:P), conj(gamma(1:P)));  % [P × P] Hermitian
            gamma_rhs = gamma(2:P+1);               % [P × 1]
            % Tikhonov regularisation — prevents blow-up when Gamma is
            % near-singular (e.g. pure sinusoid where AR(P-1) suffices).
            % λ = 1e-4 × γ(0) keeps it relative to signal power.
            lambda = 1e-4 * real(gamma(1));
            phi = (Gamma + lambda * eye(P)) \ gamma_rhs;

            % ── Pole stabilisation ────────────────────────────────────────
            % Reflect any pole outside the unit circle: z_k → 1/conj(z_k).
            % Preserves Doppler frequency (pole angle) while guaranteeing
            % bounded recursive prediction.
            coeffs = [1; -phi];
            poles  = roots(coeffs);
            for pk = 1:P
                if abs(poles(pk)) > 0.999    % margin avoids unit-circle poles
                    poles(pk) = 0.999 / abs(poles(pk)) * poles(pk);
                end
            end
            new_coeffs = poly(poles);
            phi = -new_coeffs(2:end).';      % always reconstruct from (possibly clipped) poles

            phi_all(:, ii, ff, r) = phi;

            % Multi-step recursive prediction (Eq. 11)
            buf = x;    % working buffer, will be extended
            for n = 0 : n_ahead-1
                % c(K+n) = Σ_{p=0}^{P-1} φ(p) * c(K+n-p-1)
                c_new = 0;
                for p = 0:P-1
                    idx_past = K + n - p - 1;   % 0-based → use buf(idx+1)
                    if idx_past < K
                        c_new = c_new + phi(p+1) * x(idx_past + 1);
                    else
                        c_new = c_new + phi(p+1) * buf(idx_past + 1);
                    end
                end
                buf(K + n + 1) = c_new;
            end

            % Extract prediction window: slots l, l+1, ..., l+N4-1
            % buf is 1-indexed; slot index s (0-based) → buf(s+1)
            for ni = 1:N4
                slot_0based = l + ni - 1;
                C_pred(ii, ff, ni, r) = buf(slot_0based + 1);
            end
        end
    end
end
end
