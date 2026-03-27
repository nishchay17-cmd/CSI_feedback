%% SANITY_CHECK.m
%  Fast self-test of each module (no 5G Toolbox needed for most tests).
%  Run this BEFORE main_sim.m to catch any issues early.
%  Expected runtime: ~5 minutes.
% ─────────────────────────────────────────────────────────────────────────

clc; clear;
addpath(fileparts(mfilename('fullpath')));

pass = true;
fprintf('=== Sanity checks for Rel.18 Doppler codebook simulation ===\n\n');

%% ── 1. Parameters ────────────────────────────────────────────────────────
test_header('1. get_sim_params');
params = get_sim_params();
assert(params.NTx == 32,     'NTx should be 32');
assert(params.NR  == 4,      'NR should be 4');
assert(params.Mnu == 4,      'Mnu should be 4 (ceil(1/4*13)=4)');
assert(params.N3  == 13,     'N3 should be 13');
assert(params.P   == 3,      'AR order P should be 3');
test_pass();

%% ── 2. IDFT beam construction ────────────────────────────────────────────
test_header('2. build_idft_beam');
u  = build_idft_beam(0, 0, 0, 0, 8, 2, 4, 4);
assert(abs(norm(u) - 1) < 1e-10, 'Beam should be unit-norm');
% Beams at n1=0 and n1=4 point in opposite spatial directions (half DFT apart)
% and must be nearly orthogonal — inner product should be small.
% Note: q1=0 vs q1=1 is only a 1/32-cycle shift → beams are almost identical
% (|inner product| ~ 0.90), so that is NOT a valid orthogonality test.
u2 = build_idft_beam(4, 0, 0, 0, 8, 2, 4, 4);
assert(abs(u2'*u) < 0.2, 'Beams at n1=0 and n1=4 should be nearly orthogonal');
test_pass();

%% ── 3. Beam selection ────────────────────────────────────────────────────
test_header('3. beam_selection');
% Create synthetic measurement data
rng(7);
NR=4; NTx=32; N3=13; K=12; L=4;
H_meas = (randn(NR,NTx,N3,K) + 1j*randn(NR,NTx,N3,K))/sqrt(2);
params.L = L;
[W1, ~, ~] = beam_selection(H_meas, params);
assert(isequal(size(W1), [32, 8]), 'W1 should be [NTx × 2L] = [32×8]');
% Columns should be unit-norm
col_norms = vecnorm(W1(:,1:4));
assert(all(abs(col_norms - 1) < 1e-9), 'W1 columns should be unit-norm');
test_pass();

%% ── 4. Angle-delay transformation ───────────────────────────────────────
test_header('4. transform_angle_delay (roundtrip)');
[~, Uf_M] = build_and_select_freq_basis(H_meas, W1, params.Mnu, params);
assert(isequal(size(Uf_M), [13, 4]), 'Uf_M should be [N3 × Mnu]');
C = transform_angle_delay(H_meas, W1, Uf_M);
assert(isequal(size(C), [8, 4, 12, 4]), 'C should be [2L × M × K × NR]');
test_pass();

%% ── 5. AR predictor ─────────────────────────────────────────────────────
test_header('5. ar_channel_predict');
% Signal = sum of 3 complex sinusoids at fixed scale=1.
% (Random per-element scale was the old approach but made the ground-truth
%  comparison wrong since the test didn't track each element's specific scale.)
rng(42);
K_  = 12; N4_ = 4; L2_ = 8; M_ = 4; NR_ = 4;
f1 = 0.05; f2 = 0.13; f3 = 0.21;
t_meas = (0 : K_-1)';
base_meas = exp(1j*2*pi*f1*t_meas) + 0.6*exp(1j*2*pi*f2*t_meas) + 0.3*exp(1j*2*pi*f3*t_meas);
C_test = zeros(L2_, M_, K_, NR_);
for r = 1:NR_
    for ii = 1:L2_
        for ff = 1:M_
            C_test(ii,ff,:,r) = base_meas;   % fixed scale, no random variation
        end
    end
end
params_test        = params;
params_test.K      = K_;
params_test.N4     = N4_;
params_test.l_pred = K_ + params.delta_d - 1;
[C_pred_test, ~]   = ar_channel_predict(C_test, params_test);
assert(isequal(size(C_pred_test), [L2_, M_, N4_, NR_]), 'C_pred size mismatch');
% Stability: after pole stabilisation, predicted power must stay within
% 10× of signal power. 100× was the pre-stabilisation safety margin.
pred_power   = mean(abs(C_pred_test(:)).^2);
signal_power = mean(abs(base_meas).^2);
assert(pred_power < 10 * signal_power, ...
    sprintf('AR prediction blew up: pred_power=%.2f, signal_power=%.2f', ...
            pred_power, signal_power));
test_pass();

%% ── 6. MCS / MIESM tables ────────────────────────────────────────────────
test_header('6. build_mcs_table');
fprintf('  (This may take ~1 min for MC integration...)\n');
[mcs, mi_table] = build_mcs_table();
assert(numel(mcs) == 29, 'MCS table should have 29 entries');
assert(mcs(1).spectral_eff > 0, 'MCS 0 should have positive spectral eff');
assert(mcs(end).spectral_eff > mcs(1).spectral_eff, 'MCS table overall trend should be increasing');
% 3GPP TS 38.214 Table 5.1.3.1-2 has one known intentional dip at the
% 16QAM→64QAM transition: MCS16 (2.5703) > MCS17 (2.5664) by 0.004 bits/RE.
% This is correct per the standard — allow dips no larger than 0.01 bits/RE.
diffs = diff([mcs.spectral_eff]);
assert(all(diffs >= -0.01), ...
    sprintf('MCS table has unexpected efficiency drop: min diff = %.4f', min(diffs)));
assert(numel(mi_table.snr_dB) > 50, 'MI table should have many SNR points');
test_pass();

%% ── 7. LMMSE SINR ────────────────────────────────────────────────────────
test_header('7. compute_lmmse_sinr');
N0  = 0.1;
H_t = randn(4,32,13) + 1j*randn(4,32,13);
W_t = randn(32,13,2) + 1j*randn(32,13,2);
W_t = W_t / sqrt(2);
sinr_t = compute_lmmse_sinr(H_t, W_t, N0);
assert(isequal(size(sinr_t), [2,13]), 'SINR should be [nu × N3]');
assert(all(sinr_t(:) >= 0), 'SINR must be non-negative');
test_pass();

%% ── 8. Quantisation ─────────────────────────────────────────────────────
test_header('8. quantize_etype2_doppler');
L2q = 8; Mq = 8;   % Mnu*Q = 4*2
W2_raw = cell(2,1);
for l=1:2, W2_raw{l} = randn(L2q,Mq) + 1j*randn(L2q,Mq); end
[W2_q, nb] = quantize_etype2_doppler(W2_raw, params);
assert(numel(W2_q) == 2,     'Should have 2 layers');
assert(nb(1) > 0,            'Non-zero bits for layer 1');
assert(isequal(size(W2_q{1}), size(W2_raw{1})), 'Size preserved');
% Quantisation error should not exceed ~50% of max magnitude
for l=1:2
    rel_err = norm(W2_q{l}-W2_raw{l},'fro') / norm(W2_raw{l},'fro');
    assert(rel_err < 0.5, sprintf('Layer %d quantisation error too large: %.3f', l, rel_err));
end
test_pass();

%% ── 9. End-to-end smoke test (synthetic channel, no 5G Toolbox) ─────────
test_header('9. Full pipeline smoke test (synthetic channel)');
fprintf('  Generating synthetic channel...\n');
rng(99);
N4_  = params.N4;
NR_  = params.NR;
NTx_ = params.NTx;
N3_  = params.N3;
K_   = params.K;
v    = 30;   % km/h
fd   = v/3.6 * params.fc / params.c_light;
slot_hz = params.SCS * 14 * params.m;   % effective Doppler per sample

H_meas_s  = zeros(NR_, NTx_, N3_, K_);
H_pred_s  = zeros(NR_, NTx_, N3_, N4_);
for r=1:NR_
    h_path = randn(NTx_,1) + 1j*randn(NTx_,1);
    h_path = h_path / norm(h_path);
    for k=1:K_
        t_k = (k-1) * params.m / (params.SCS * 14);
        phase = exp(1j*2*pi*fd*t_k);
        for sb=1:N3_
            H_meas_s(r,:,sb,k) = (h_path * phase).';
        end
    end
    for ni=1:N4_
        t_ni = (params.l_pred + ni - 1) * params.m / (params.SCS * 14);
        phase = exp(1j*2*pi*fd*t_ni);
        for sb=1:N3_
            H_pred_s(r,:,sb,ni) = (h_path * phase).';
        end
    end
end
params.N0 = 10^(-15/10);
params.fd_max = fd;

[mcs_test, mi_test] = build_mcs_table();
res = run_mc_frame(H_meas_s, H_pred_s, params, mcs_test, mi_test, 'rel18_ar_ad');

assert(isfield(res,'efficiency'), 'result must have efficiency field');
assert(isfield(res,'sgcs'),       'result must have sgcs field');
assert(res.efficiency >= 0,      'Efficiency must be non-negative');
assert(all(res.sgcs >= 0 & res.sgcs <= 1+1e-9), 'SGCS must be in [0,1]');
fprintf('  Efficiency = %.4f bits/RE\n', res.efficiency);
fprintf('  SGCS = [%s]\n', num2str(res.sgcs', '%.3f '));
test_pass();

%% ── Summary ──────────────────────────────────────────────────────────────
fprintf('\n');
if pass
    fprintf('✓  All sanity checks PASSED.  Ready to run main_sim.m\n\n');
else
    fprintf('✗  Some checks FAILED.  Fix errors before running main_sim.m\n\n');
end

% ── Helper functions ───────────────────────────────────────────────────────
function test_header(name)
    fprintf('  Testing: %s ... ', name);
end
function test_pass()
    fprintf('PASS\n');
end
