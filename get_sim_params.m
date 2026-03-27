function params = get_sim_params()
% GET_SIM_PARAMS  Return all simulation parameters for 3GPP Rel.18
%   eType-II Doppler codebook simulation.
%
%   Reference: "Channel Prediction Strategy for 3GPP Release 18 Enhanced
%   Type-II Doppler Codebook", WiMob 2024.

%% ── Antenna ─────────────────────────────────────────────────────────────
params.N1   = 8;                    % horizontal antenna ports (per pol.)
params.N2   = 2;                    % vertical antenna ports  (per pol.)
params.NTx  = 2*params.N1*params.N2;% total BS ports = 32
params.NR   = 4;                    % UE receive antennas

%% ── Oversampling factors (3GPP defaults) ─────────────────────────────────
params.O1   = 4;
params.O2   = 4;
params.O3   = 2;   % not used in prediction (paper fixes q3=0)

%% ── Carrier / OFDM ──────────────────────────────────────────────────────
params.SCS     = 30e3;              % sub-carrier spacing  [Hz]
params.fc      = 3.5e9;            % carrier frequency    [Hz]
params.c_light = 3e8;              % speed of light       [m/s]
params.N3      = 13;               % number of sub-bands
params.NSB     = 4;                % PRBs per sub-band
params.NRB     = params.N3 * params.NSB; % 52 RBs total

%% ── CSI-RS / reporting ───────────────────────────────────────────────────
params.K       = 12;    % buffered CSI-RS measurements
params.m       = 2;     % slot gap between CSI-RS resources
params.N4      = 4;     % predicted slots
params.d       = 2;     % prediction spacing (= m for aperiodic)

% Processing delay: delta = delta_d*(m+1) - 1
% With delta = 8 slots (4 ms at 30 kHz SCS → 0.5 ms/slot) and m=2:
% delta_d = (8+1)/3 = 3
params.delta_ms    = 4;            % total processing delay [ms]
% Slot duration at μ=1 (30 kHz SCS): 1 subframe (1ms) / 2 slots = 0.5 ms
% General formula: slot_dur_ms = 15 / (SCS_kHz) = 15 / 30 = 0.5 ms
% Bug note: 1e3/(SCS_Hz*14) gives SYMBOL duration (0.00238ms), not slot duration
params.slot_dur_ms = 15 / (params.SCS / 1e3);         % = 0.5 ms at 30 kHz
params.delta_slots = round(params.delta_ms / params.slot_dur_ms); % = 8
params.delta_d     = round((params.delta_slots + 1) / (params.m + 1)); % = 3 (must be integer)

% First prediction slot index on undersampled grid
% l = K + delta_d - 1  = 12 + 3 - 1 = 14
params.l_pred = params.K + params.delta_d - 1;

%% ── CDL-C channel ────────────────────────────────────────────────────────
params.delay_spread = 363e-9;      % RMS delay spread [s]  (CDL-C)

%% ── AR prediction ────────────────────────────────────────────────────────
params.P = 3;                       % AR model order

%% ── Codebook – paramCombination-r18 = 6 (config c) ─────────────────────
params.L      = 4;                  % spatial domain beams
params.p_nu   = 1/4;               % delay fraction (all ranks)
params.beta   = 3/4;               % NZC budget fraction
params.Q      = 2;                  % Doppler components

% Derived per-rank delay count  Mnu = ceil(p_nu * N3)
% For p_nu = 1/4, N3=13: Mnu = ceil(3.25) = 4
params.Mnu    = ceil(params.p_nu * params.N3);  % = 4

% NZC budget K0 = ceil(2*beta*L*Mnu*Q)
params.K0     = ceil(2 * params.beta * params.L * params.Mnu * params.Q);

%% ── Monte-Carlo ─────────────────────────────────────────────────────────
params.N_frames     = 2000;
params.target_BLER  = 0.10;
params.max_retx     = 3;            % max Chase re-transmissions (4 total)
params.max_rank     = 4;

%% ── Quantisation (TS 38.214 Rel.18) ─────────────────────────────────────
% Amplitude:  4-bit ( levels 0 … 15 )   A_m = sqrt(2^(m-15)) for m=0..14, 0 for m=15
params.amp_bits   = 4;
params.phase_bits = 3;              % 8-PSK phase quantisation

%% ── Three codebook configs for Table I ──────────────────────────────────
params.configs(1) = struct('p_nu_12',1/4,'p_nu_34',1/8,'beta',1/2,'L',2,'name','Config (a)');
params.configs(2) = struct('p_nu_12',1/2,'p_nu_34',1/4,'beta',1/2,'L',4,'name','Config (b)');
params.configs(3) = struct('p_nu_12',1/4,'p_nu_34',1/4,'beta',3/4,'L',4,'name','Config (c)');
end
