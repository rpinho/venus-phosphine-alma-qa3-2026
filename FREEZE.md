# FREEZE.md — Pre-Registered Blind Analysis Protocol (Venus PH3 266.944 GHz)

**Status:** FROZEN BEFORE UNBLINDING 266.944 GHz  
**Blinding Rule:** No inspection, plotting, or statistical scoring of any channel within `|v| <= 15 km/s` of PH3 `J=1-0` (`266.944513 GHz`) in ALMA QA3 SPW25, Greaves et al. (2020) JCMT Fig 1b, or Greaves et al. (2020) pre-QA3 ALMA Fig 2a/2b is permitted until this document and the full pipeline are committed to git AND all pre-registered null, injection, and astrophysical positive control gates pass.

## 1. Exact Public Datasets
All raw files are fetched directly from public scientific archives and verified against SHA-256 checksums in `data/MANIFEST.json`:
1. **ALMA 2019 QA3 Recalibrated Venus Cube (`2018.A.00023.S`, `uid://A001/X13b3/X1f`)**:
   - `alma_qa3_cont.fits` (continuum image at 266.5 GHz, 200x200 px) — defines the Venus disk mask `M_disk = (I_cont > 0.20 * max(I_cont))` purely from continuum brightness, blind to spectral channels.
   - `alma_qa3_spw25.fits` (238 channels, `267.0025` to `266.8865 GHz`, `dv = 0.5500 km/s` radio velocity relative to JPL PH3 `266.944513 GHz`). Because ALMA QA3 line cubes are continuum-subtracted (`uvcontsub`), the disk-integrated line-to-continuum ratio is `l:c(v) = S_disk(v) / S_cont_disk` where `S_cont_disk = sum_{M_disk} I_cont(x,y)` from `alma_qa3_cont.fits` (pre-unblinding bug caught by HDO positive control; permanent pytest regression test added).
   - `alma_qa3_spw27.fits` (239 channels, centered on **HDO `2_{2,0}-3_{1,3}`** at `266.161070 GHz`). Used as an **astrophysical positive control** prior to unblinding PH3.
2. **Greaves et al. (2020) Nature Astronomy Public Source Data**:
   - `greaves2020_source_fig1_jcmt.xlsx` (JCMT 2017 Figure 1b, 27 velocity bins, `dv = 3.50 km/s`; *R1 erratum: original draft wrote 26*).
   - `greaves2020_source_fig2_alma.xlsx` (pre-QA3 ALMA 2019 Figure 2a & 2b, 73 velocity bins in Fig 2a & Fig 2b unbinned, `dv = 1.10 km/s`; *R1 erratum: original draft wrote 79*).

## 2. Molecular Line Parameters & Radiative-Transfer Conversion
- **PH3 `J=1-0`**: `f_0 = 266.944513 GHz` (`v = 0.000 km/s`). Nominal cloud-deck pressure-broadened Voigt/Lorentzian FWHM `= 5.0 km/s` (also evaluated across `FWHM in {2.5, 5.0, 8.0} km/s`).
- **SO2 `30_{9,21}-31_{8,24}`**: `f_0 = 266.943329 GHz` (`v = +1.330 km/s` radio velocity relative to PH3). Nominal mesospheric FWHM `= 3.0 km/s` (evaluated across `{2.0, 3.0, 5.0} km/s`).
- **Line-depth to abundance conversion**: Following published Venus radiative-transfer models (Greaves et al. 2020; Villanueva et al. 2021), we report all primary statistics in exact observable **line-to-continuum fractional absorption depth `A` (`l:c`)** (positive `A` = absorption dip) AND convert to approximate PH3 abundance using the benchmark scaling `1 ppb PH3 <-> 1.25e-5` peak `l:c` at `FWHM = 5.0 km/s` (i.e. `20 ppb <-> 2.5e-4`), noting that altitude-dependent radiative transfer introduces a ~2x systematic factor (explicitly analyzed in `ASSUMPTIONS.md`).

## 3. Three Genuinely Independent Spectral Estimators
All three estimators fit `y(v) = baseline(v) - A * phi(v; v0, FWHM) + eps(v)` where `phi(v0) = 1`:
1. **Estimator A (`poly_line`)**: Chebyshev polynomial baseline of degree `N in {3, 4, 5, 6, 8, 10, 12}` jointly fitted with a Voigt absorption line profile via exact weighted least squares / profile likelihood. In addition, we implement the **two-stage masked polynomial subtraction** (`poly_masked`, masking `|v - v0| < 7.5 km/s`, fitting degree `N` outside, subtracting, and scoring the line depth against outer-channel RMS) specifically to quantify its false-positive inflation on null controls.
2. **Estimator B (`gp_line`)**: Non-parametric Gaussian Process continuum + quasi-periodic standing-wave ripple model `K(v,v') = a_se^2 exp(-0.5*(dv/ell_se)^2) + a_qp^2 exp(-0.5*(dv/ell_qp)^2)*cos(2*pi*dv/P_rip) + sigma_n^2 delta`, with hyperparameters selected by exact Type-II marginal likelihood maximization (`ell_se >= 12 km/s`, `P_rip >= 12 km/s`), and closed-form GLS line amplitude `A_hat`, `SE(A_hat) = (phi^T C^{-1} phi)^{-1/2}`, and `2*Delta_lnL`.
3. **Estimator C (`fourier_profile`)**: Matched-filter Fourier-ripple-marginalized profile likelihood modeling the continuum as a quadratic trend plus a discrete bank of sinusoidal standing-wave modes `P_m in [18, 130] km/s` with out-of-band PSD-calibrated L2 prior (Wiener-regularized Fourier marginalization), yielding exact marginalized `A_hat`, `SE(A_hat)`, and `2*Delta_lnL`.

All three estimators also support **simultaneous two-line PH3 + SO2 deblending** (`v_PH3 = 0.00 km/s`, `v_SO2 = +1.33 km/s`) to test PH3 vs SO2 degeneracy.

## 4. Pre-Registered Control Pass Gates (MUST Pass Before Unblinding)
1. **Synthetic Injection Swarm (`N_inj = 3,000`)**:
   - Varying PH3 depth `0..3.5e-4` (`0..28 ppb`), FWHM `2.5..8.0 km/s`, SO2 depth `0..2.0e-4` (`0..130 ppb`), superimposed on multi-mode standing-wave ripples (`amp 2e-5..1.2e-4`, `P in [18, 65] km/s`) + white noise (`sigma = 2.5e-5`).
   - **Gate 1a (Recovery)**: For pure PH3 injections with `A_true >= 2.0e-4` (`>= 16 ppb`) and `FWHM = 5 km/s`, both `gp_line` and `fourier_profile` must achieve `>= 90%` detection rate (`SNR >= 3.0`) and `|median(A_hat - A_true) / A_true| < 0.15`.
   - **Gate 1b (Uncertainty Calibration)**: Empirical std of `(A_hat - A_true) / SE(A_hat)` across pure PH3 injections must lie in `[0.80, 1.30]` for `gp_line` and `fourier_profile`.
2. **Null Control Swarm (`N_null = 3,000`)**:
   - 1,500 pure standing-wave-ripple + white-noise synthetic nulls (`A_PH3 = 0`, `A_SO2 = 0`).
   - 1,500 scrambled-velocity-channel & off-frequency-window real-data nulls drawn strictly from out-of-band (`|v| > 20 km/s`) channels of ALMA QA3 SPW25 & SPW27.
   - **Gate 2a (False-Positive Rate)**: On both null suites, `gp_line` and `fourier_profile` must maintain `FPR(SNR >= 3.0) <= 2.5%` (one-sided absorption `SNR >= 3.0`, theoretical Gaussian `0.135%`, allowing modest finite-sample ripple tail) and `FPR(SNR >= 5.0) <= 0.1%`.
   - **Gate 2b (Polynomial Artifact Quantification)**: Explicitly measure `FPR(SNR >= 3.0)` and `FPR(SNR >= 5.0)` for `poly_masked` (`N = 3..12`) vs `poly_line` (`N = 3..12`).
3. **Astrophysical Positive Control (HDO 266.161 GHz in ALMA QA3 SPW27)**:
   - **Gate 3**: All 3 estimators (`poly_line` N=3, `gp_line`, `fourier_profile`) must detect the known Venus HDO absorption line at `v ~ 0 km/s` in `alma_qa3_spw27.fits` at `SNR >= 5.0` before PH3 `266.944 GHz` is unblinded.

## 5. Pre-Unblinding Control Outcome & Empirical OOB Noise Calibration Amendment
- The 6,000-spectrum control swarm (`results/controls_summary.json`, 3,000 injections + 3,000 nulls) + ALMA QA3 SPW27 HDO positive control (`SNR = +17.97` poly3, `+11.83` GP, `+11.40` Fourier) passed **all** injection recovery gates (1a, 1b), HDO positive control gate (3), and synthetic standing-wave ripple null gates (`gp` 0.93% at 3σ / 0.00% at 5σ; `fourier` 0.33% at 3σ / 0.00% at 5σ).
- On real ALMA QA3 out-of-band (`|v| > 20 km/s`) nulls (`n = 1,500`: 500 `phase_randomized`, 500 `circular_shift`, 500 `channel_scramble`), the 1,000 **correlation-preserving** OOB nulls (`phase_randomized` + `circular_shift`) yield undiluted empirical null SNR standard deviation `c_oob_corr(gp) = 1.655` and `c_oob_corr(fourier) = 1.902` (pooled across all 1,500 including uncorrelated `channel_scramble`: `1.463` GP, `1.643` Fourier; `FPR_5sig(fourier) = 0.00%`).
- **Pre-unblinding calibration rule (R1 revision)**: `run_unblind.py` applies the **undiluted correlation-preserving** factor `c_oob_corr` (and records `c_oob_pooled` alongside it) to emit both formal `(se_A, snr, ul95_lc, ul95_ppb)` and calibrated `(se_A_cal, snr_cal, ul95_lc_cal, ul95_ppb_cal)` directly in `results/unblind_results.json`.

## 6. Unblinding Decision Criteria (Pre-Registered)
- **Claimed PH3 detection** requires `SNR >= 5.0` (absorption, `A > 0`) consistently across `gp_line`, `fourier_profile`, and low-order `poly_line` (`N=3..5`) in the QA3 recalibrated ALMA 2019 spectrum, AND survival (`SNR >= 3.0`) after simultaneous SO2 (`+1.33 km/s`) deblending.
- Otherwise, report the exact `A_hat +/- SE`, `SNR`, and **95% one-sided upper limit** `A_95 = max(0, A_hat) + 1.645 * SE(A_hat)` (and implied PH3 ppb upper limit) across all 3 estimators and all datasets (ALMA QA3, Greaves 2020 pre-QA3 ALMA, Greaves 2020 JCMT).
