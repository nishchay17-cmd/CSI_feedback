# Rel.18 eType-II Doppler Codebook Simulation
**Reference:** "Channel Prediction Strategy for 3GPP Release 18 Enhanced Type-II
Doppler Codebook", Berrah, Visoz, Le Ruyet. WiMob 2024.

---

## Requirements

| Toolbox | Required for |
|---------|-------------|
| MATLAB 5G Toolbox | `nrCDLChannel`, `nrPerfectChannelEstimate`, `nrCarrierConfig` |
| MATLAB LTE Toolbox | Optional (not directly used) |
| Parallel Computing Toolbox | `parfor` in main_sim.m (falls back to `for` without it) |

Tested on MATLAB R2023a/R2024a.

---

## File Structure

```
rel18_doppler_sim/
│
├── main_sim.m              ← TOP-LEVEL: run this to reproduce all results
├── sanity_check.m          ← Run FIRST to verify all modules
├── plot_results.m          ← Standalone figure/table generator from .mat files
│
├── get_sim_params.m        ← All paper parameters (Section V)
├── build_mcs_table.m       ← TS 38.214 Table 5.1.3.1-2 + AWGN MI curves
│
│   ─── Channel & Basis ────────────────────────────────────────────────────
├── generate_channel_frame.m   CDL-C channel via nrCDLChannel (5G Toolbox)
├── build_idft_beam.m          Eqs. (4)–(5): 2-D oversampled IDFT beam
├── beam_selection.m           Eq. (9) + Algorithm 1: greedy beam selection
├── build_and_select_freq_basis.m  Eqs. (6)–(7) + (10): delay basis selection
├── transform_angle_delay.m    Eq. (8): H → angle-delay domain
├── reconstruct_angle_freq.m   Eq. (13): angle-delay → angle-freq (inverse)
│
│   ─── Prediction ──────────────────────────────────────────────────────────
├── ar_channel_predict.m       Eqs. (11)–(12): Yule-Walker AR(P) prediction
│
│   ─── Codebook & Quantisation ─────────────────────────────────────────────
├── compute_bcc_matrices.m     SVD-based BCC matrix computation + FD selection
├── select_td_basis_and_compress.m  Eq. (17): Doppler basis + Tucker compress
├── quantize_etype2_doppler.m  TS 38.214: 4-bit amplitude + 3-bit phase quant.
├── compute_precoders.m        Eqs. (14)–(15): Rel.16 and Rel.18 precoders
│
│   ─── Link Budget ──────────────────────────────────────────────────────────
├── link_adaptation.m          LMMSE SINR, MIESM, MCS/rank selection, HARQ
├── metrics.m                  SGCS metric + feedback overhead bits
│
│   ─── Core MC Loop ────────────────────────────────────────────────────────
└── run_mc_frame.m             Single-frame processor (all scenarios)
```

---

## How to Run

### Step 1 — Sanity check (5 min, mostly without CDL channel)
```matlab
cd rel18_doppler_sim
sanity_check
```
All 9 tests should print `PASS`.

### Step 2 — Full simulation (hours, 2000 frames × all sweeps)
```matlab
main_sim
```
Results are saved to `./results/`:
- `fig4_data.mat`, `figure4.{png,fig}`
- `fig5_data.mat`, `figure5.{png,fig}`
- `table1_data.mat` (printed to console)

### Step 3 — Plot from saved data (if you want to re-plot)
```matlab
plot_results             % all figures
plot_results('fig4')     % specific figure
plot_results('table1')   % print table only
```

---

## Simulation Scenarios

| Scenario string | Description |
|-----------------|-------------|
| `rel16_outdated` | Rel. 16 eType-II using last CSI-RS slot only (no prediction) |
| `rel16_uptodate` | Rel. 16 eType-II with oracle channel (upper bound) |
| `rel18_ideal` | Rel. 18 eType-II Doppler with oracle (ideal) prediction |
| `rel18_ar_ad` | Rel. 18 AR prediction in **angle-delay** domain (paper method) |
| `rel18_ar_af` | Rel. 18 AR prediction in **antenna-frequency** domain (baseline) |

---

## Key Implementation Notes

### CDL-C Channel (`generate_channel_frame.m`)
- Uses `nrCDLChannel` with `DelayProfile='CDL-C'`, `DelaySpread=363e-9`
- Antenna arrays match paper: BS = 8×2 dual-pol (32 ports), UE = 2×1 dual-pol (4 ports)
- Perfect channel estimate via `nrPerfectChannelEstimate`
- Per-sub-band channel = mean over 12 SC × NSB PRBs

### Codebook Parameters (TS 38.214)
| Parameter | paramCombination-r18=6 (Config c) |
|-----------|----------------------------------|
| L | 4 |
| p_ν (rank 1,2) | 1/4 → M_ν = 4 |
| β | 3/4 |
| Q | 2 |
| K0 | ceil(2 × 3/4 × 4 × 4 × 2) = 48 NZC max |

### AR Prediction (Equations 11–12)
- Yule-Walker estimated via `toeplitz` + `\` (Levinson-Durbin equivalent)
- Multi-step prediction is recursive (each predicted step feeds back)
- Processing delay δ=4 ms → 8 slots at 30 kHz SCS → delta_d=3

### Quantisation (TS 38.214 §6.3.1.1.5)
- Amplitude: 4-bit codebook  A_m = √(2^(m-15))
- Phase: 8-PSK (3 bits)
- Strongest coefficient: phase only (amplitude = 1 implicitly)
- NZC bitmap: 1 bit per potential coefficient

### MIESM Link Adaptation
- AWGN MI curves computed by Monte Carlo integration (2000 pts, inside `build_mcs_table`)
- Effective SNR mapped via per-layer MI average
- HARQ: Chase combining, up to 4 transmissions (max_retx=3)

### SGCS Metric
- Computed between predicted H_pcq and true H_pcq
- Averaged over N3 sub-bands per slot, then over N4 slots and N_frames

---

## Expected Results (approximate, matching paper)

### Figure 4 (v=30 km/h)
- At SNR=15 dB: AR angle-delay (M=4) ≈ AR angle-delay (M=10) in efficiency
- Angle-delay M=4 outperforms antenna-freq (2.5× fewer coefficients with same efficiency)

### Figure 5
- SGCS ≥ 0.6 at 60 km/h after 10 ms prediction time
- SGCS degrades with speed; 30 km/h maintains >0.9 throughout

### Table I (SNR=15 dB)
- Config (c) Rel.18 vs outdated Rel.16:
  - 30 km/h: ~50% efficiency gain, ~81% overhead increase
  - 60 km/h: ~93% efficiency gain, ~76% overhead increase
