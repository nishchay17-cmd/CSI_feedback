function [H_meas, H_true_pred] = generate_channel_frame(params, frame_seed)
% GENERATE_CHANNEL_FRAME  Generate per-sub-band channel matrices for one
%   Monte Carlo frame using the 5G Toolbox nrCDLChannel object.
%
% Inputs
%   params     – simulation parameter struct from get_sim_params()
%   frame_seed – integer seed for reproducible but independent frames
%
% Outputs
%   H_meas      – [NR × NTx × N3 × K]  measurement window channels
%                 H_meas(:,:,t,k) is the NR×NTx matrix for sub-band t,
%                 CSI-RS slot k (k = 1..K on undersampled grid)
%   H_true_pred – [NR × NTx × N3 × N4] true channels at prediction slots
%                 Used as oracle ("ideal prediction") and as ground-truth
%                 for the SGCS metric.
%
% Notes on time grid
%   Undersampled slot k (0-based)  →  actual slot k*m
%   Measurement slots : k = 0 .. K-1
%   Prediction slots  : k = l, l+1, .., l+N4-1  where l = K+delta_d-1

%% ── Unpack key dimensions ────────────────────────────────────────────────
NR   = params.NR;
NTx  = params.NTx;
N3   = params.N3;
N1   = params.N1;
N2   = params.N2;
K    = params.K;
m    = params.m;
N4   = params.N4;
NSB  = params.NSB;
NRB  = params.NRB;
l    = params.l_pred;   % first prediction slot (undersampled index)

%% ── Actual slot indices required ─────────────────────────────────────────
meas_slots = (0 : K-1) * m;                    % K measurement actual-slots
pred_slots = (l : l+N4-1) * m;                 % N4 prediction actual-slots
% Intermediate "gap" slots needed for multi-step AR prediction
gap_slots  = (K : l-1) * m;
all_slots  = sort(unique([meas_slots, gap_slots, pred_slots]));
n_slots_total = max(all_slots) + 1;

%% ── Carrier configuration ────────────────────────────────────────────────
carrier = nrCarrierConfig;
carrier.SubcarrierSpacing = params.SCS / 1e3;  % kHz
carrier.NSizeGrid         = NRB;               % 52 RBs

waveInfo     = nrOFDMInfo(carrier);
sr           = waveInfo.SampleRate;            % sample rate [Hz]
sym_per_slot = 14;                             % normal CP
slot_samples = round(sr / (params.SCS * sym_per_slot));

%% ── CDL-C channel object ─────────────────────────────────────────────────
channel = nrCDLChannel;
channel.DelayProfile          = 'CDL-C';
channel.DelaySpread           = params.delay_spread;
channel.MaximumDopplerShift   = params.fd_max;
channel.CarrierFrequency      = params.fc;
channel.SampleRate            = sr;
channel.NormalizePathGains    = true;
channel.NormalizeChannelOutputs = false;
channel.RandomStream          = 'mt19937ar with seed';
channel.Seed                  = frame_seed;

% Transmit antenna array: N1×N2 dual-pol planar array = 32 ports
% Size convention: [M_H, M_V, P, Mg_H, Mg_V]
channel.TransmitAntennaArray.Size        = [N1, N2, 2, 1, 1];
channel.TransmitAntennaArray.ElementSpacing = [0.5, 0.5, 0, 0]; % half-λ
channel.TransmitAntennaArray.PolarizationAngles = [45, -45];
channel.TransmitAntennaArray.Element     = 'isotropic';

% Receive antenna array: 2×1 dual-pol = 4 ports
channel.ReceiveAntennaArray.Size         = [2, 1, 2, 1, 1];
channel.ReceiveAntennaArray.ElementSpacing = [0.5, 0.5, 0, 0];
channel.ReceiveAntennaArray.PolarizationAngles = [90, 0];
channel.ReceiveAntennaArray.Element      = 'isotropic';

% Random UE speed direction (uniform over [0, 2π))
rng(frame_seed + 1e6);
phi = 2 * pi * rand();
channel.UTDirectionOfTravel = [cos(phi); sin(phi); 0];

%% ── Generate path gains for entire frame ─────────────────────────────────
n_samples = n_slots_total * slot_samples + 512; % extra for settling
tx_zeros  = zeros(n_samples, NTx);

[~, pathGains, sampleTimes] = channel(tx_zeros);
pathFilters = getPathFilters(channel);

%% ── Extract per-sub-band channel at each required slot ───────────────────
H_meas      = zeros(NR, NTx, N3, K,  'like', 1+1j);
H_true_pred = zeros(NR, NTx, N3, N4, 'like', 1+1j);
H_gap       = zeros(NR, NTx, N3, numel(gap_slots), 'like', 1+1j);

for ii = 1:numel(all_slots)
    slot_idx = all_slots(ii);
    carrier.NSlot = slot_idx;

    % Perfect timing offset and channel estimate
    offset  = nrPerfectTimingEstimate(carrier, pathGains, pathFilters, ...
                                      sampleTimes);
    H_full  = nrPerfectChannelEstimate(carrier, pathGains, pathFilters, ...
                                       offset, sampleTimes);
    % H_full: [Nsc × Nsym × NRx × NTx]  Nsc = NRB*12
    Nsc     = size(H_full, 1);

    % Average over OFDM symbols within the slot
    H_sym   = mean(H_full, 2);          % [Nsc × 1 × NRx × NTx]
    H_sym   = squeeze(H_sym);           % [Nsc × NRx × NTx]

    if NTx == 1 || NR == 1             % guard for edge cases
        H_sym = reshape(H_sym, Nsc, NR, NTx);
    end

    % Average over 12 sub-carriers in each sub-band (PRB)
    H_prb   = reshape(H_sym, 12, NRB, NR, NTx);
    H_prb   = squeeze(mean(H_prb, 1));  % [NRB × NR × NTx]

    % Average over NSB PRBs in each sub-band
    H_sb    = zeros(N3, NR, NTx);
    for sb = 1:N3
        idx_range     = (sb-1)*NSB + 1 : sb*NSB;
        H_sb(sb,:,:)  = mean(H_prb(idx_range,:,:), 1);
    end
    % Rearrange to [NR × NTx × N3]
    H_slot = permute(H_sb, [2, 3, 1]);  % [NR × NTx × N3]

    % Store in correct output array
    if ismember(slot_idx, meas_slots)
        k = find(meas_slots == slot_idx, 1);
        H_meas(:,:,:,k) = H_slot;
    elseif ismember(slot_idx, pred_slots)
        n = find(pred_slots == slot_idx, 1);
        H_true_pred(:,:,:,n) = H_slot;
    else
        g = find(gap_slots == slot_idx, 1);
        H_gap(:,:,:,g) = H_slot;
    end
end

% Gap channels are generated but not returned (used internally by AR
% predictor if needed); here we only expose measurement & prediction.
end
