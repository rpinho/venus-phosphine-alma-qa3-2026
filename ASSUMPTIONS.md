# ASSUMPTIONS.md — Explicit Audit of Every Implicit Physical & Statistical Assumption

Every implicit assumption in the Venus PH3 (266.944 GHz) spectral analysis is listed below with either a mathematical/numerical proof or a concrete counterexample (all reproduced by `scripts/verify_assumptions.py`).

---

## A1. Separation of Standing-Wave Ripple Period from Molecular Line FWHM
- **Implicit Assumption**: Instrumental bandpass ripples have characteristic periods `P_rip >= 15–18 km/s` (`>= 13–16 MHz`), cleanly separable from a pressure-broadened Venus cloud-deck PH3 line (`FWHM ~ 5 km/s`).
- **Proof (Regime where it holds)**:
  - For a `FWHM = 5.0 km/s` Voigt line (`lorentz_frac = 0.7`) over `[-63, +63] km/s`, the normalized cosine similarity with a single sinusoid `cos(2*pi*v/P)` peaks at `0.365` (`P = 35 km/s`) and remains `< 0.37` across all `P in [8, 50] km/s`. Because `gp_line` (`ell_min = 12 km/s`, `P_rip_min = 15 km/s`) and `fourier_profile` (`P_min = 18 km/s`) jointly estimate baseline covariance and line amplitude via GLS, they recover a noiseless `FWHM = 5 km/s` line on a `P = 35 km/s` standing wave with `< 2.5%` bias (`gp_line`: `0.08%`, `fourier_profile`: `2.3%`).
- **Concrete Counterexample (Regime where it breaks)**:
  1. **Low-order polynomial failure**: Over a `126 km/s` passband, a `P = 35 km/s` standing wave completes `3.6` full cycles (`~7` extrema). A degree-6 polynomial has at most `5` extrema and cannot represent it; on a `1.0e-4` standing wave + `2.5e-4` PH3 line, `poly_line(N=6)` biases `A_hat` by **-69.5%** (`7.64e-5` vs `2.50e-4`; permanent regression test `test_regression_low_order_poly_biased_by_short_ripple`).
  2. **Short-period cavity ripple**: A standing wave between telescope secondary and receiver with cavity length `L = 15 m` (JCMT dish scale!) has period `df = c / (2L) = 10.0 MHz` (`11.2 km/s`), violating `P_min = 18 km/s` and leaking directly into any unmodeled baseline residual.

---

## A2. Calibration of High-Order Masked Polynomial Baseline Subtraction
- **Implicit Assumption (Greaves et al. 2020)**: Masking `|v| < 7.5 km/s`, fitting a degree-`N` (`N = 12`) polynomial to outside channels, subtracting it, and computing SNR from outer-channel RMS yields a calibrated null statistic (`SNR ~ N(0, 1)`).
- **Concrete Counterexample (Exact Analytical Proof)**:
  - Even on **pure Gaussian white noise with ZERO ripples**, extrapolating a degree-`N` Chebyshev polynomial across a `15 km/s` masked gap inflates the true variance of the matched-filter amplitude `A_hat` relative to the naive outer-RMS variance by `Var_true / Var_naive = ||w_tot||^2 / ||phi||^2`, while fitting `N+1` parameters suppresses the outer-channel RMS by `(n_out - N - 1)/(n_out - 1)`.
  - Exact analytical SNR standard-deviation inflation factors (`verify_assumptions.py`, `n = 230`, `[-63, +63] km/s`):
    - `N = 3`: `Var_ratio = 1.222`, `SNR std inflation = 1.114x`
    - `N = 6`: `Var_ratio = 1.728`, `SNR std inflation = 1.335x`
    - `N = 8`: `Var_ratio = 2.178`, `SNR std inflation = 1.506x`
    - `N = 10`: `Var_ratio = 2.860`, `SNR std inflation = 1.735x`
    - **`N = 12`: `Var_ratio = 3.905`, `outer_rms_suppression = 0.9403`, `SNR std inflation = 2.038x`**!
  - Thus, on pure white noise alone, `poly_masked(N=12)` inflates the `3σ` one-sided false-positive rate from `0.135%` to **`7.1%` (52x)** and the `5σ` FPR from `2.9e-7` to **`0.71%` (>24,000x)**! When real standing-wave ripples are present, the FPR explodes even further (quantified empirically in `results/controls_summary.json`).

---

## A3. Separability of PH3 `J=1-0` (266.944513 GHz) from Mesospheric SO2 `30(9,21)-31(8,24)` (266.943329 GHz)
- **Implicit Assumption**: A single-line PH3 fit at `266.9445 GHz` is insensitive to the adjacent SO2 rotational transition at `266.9433 GHz`.
- **Concrete Counterexample (Exact Numerical Proof)**:
  - The radio velocity offset is `Delta_v = c * (266.944513 - 266.943329) / 266.944513 = +1.3297 km/s`, which is **smaller than the FWHM of both lines** (`5.0 km/s` for cloud-deck PH3, `3.0 km/s` for mesospheric SO2).
  - Exact inner-product cosine similarity between the two normalized Voigt profiles: **`rho = 0.8403`**.
  - Exact standard-error inflation when simultaneously deblending PH3 + SO2: `1 / sqrt(1 - rho^2) = 1.844x`.
  - **Leakage counterexample**: Injecting pure `100 ppb` mesospheric SO2 (`A_SO2 = 1.5e-4`, `A_PH3 = 0.0`) into a PH3-only fit produces a **spurious PH3 absorption depth of `1.001e-4` (`66.74%` of the SO2 depth, ~`8.0 ppb` fake PH3)**! Therefore, any single-line 266.944 GHz feature cannot be attributed to PH3 without simultaneous SO2 deblending AND independent SO2 abundance constraints from other rotational transitions (e.g., 267.537 GHz).

---

## A4. ALMA Passband Calibration & `uvcontsub` Continuum Normalization
- **Implicit Assumption**: Archival ALMA FITS cubes can be converted directly to `l:c` by normalizing against channel-wise median flux, and bandpass calibration residuals are Gaussian white noise.
- **Concrete Counterexamples**:
  1. **`uvcontsub` normalization failure (caught by HDO 266.161 GHz positive control)**: Official ALMA QA3 `*.cube.I.manual.pbcor.fits` cubes are continuum-subtracted (`uvcontsub`), so `median(S_disk) = -0.168 Jy/beam` while `S_cont_disk = 114,427.9 Jy/beam`. Dividing by `median(S_disk)` flips the sign of real absorption to emission and inflates amplitude by `~1000x` (permanent regression test `test_regression_continuum_subtracted_cube_normalization`).
  2. **Pre-QA3 Callisto calibration bug**: As documented in ALMA QA3 `member.uid___A001_X13b3_X1f.README.txt`, the original 2019 manual calibration left `setjy(..., usescratch=False)` on the ephemeris bandpass calibrator Callisto, introducing strong non-Gaussian passband ripples that disappear in QA3 recalibration.

---

## A5. Disk-Averaged Uniformity & Limb-Darkening
- **Implicit Assumption**: A single continuum-threshold mask (`I_cont >= 0.20 * peak`) yields a spatially uniform `l:c` ratio.
- **Concrete Counterexample**:
  - For an optically thin upper-atmosphere absorber (`tau << 1`) observed at viewing cosine `mu = cos(theta)`, slant optical depth scales as `1/mu`, giving a **`2.765x` deeper `l:c` ratio in the limb annulus (`0.20 <= mu <= 0.45`) than in the disk core (`mu >= 0.70`)** (`verify_assumptions.py`). Conversely, a deep-cloud absorber below the continuum-forming layer is suppressed toward the limb. Comparing `core (>50% peak)` vs `limb annulus (20–50% peak)` in the real ALMA QA3 cube directly tests whether any candidate signal follows physical radiative-transfer geometry.

---

## A6. Constant Radiative-Transfer `l:c -> ppb` Abundance Conversion
- **Implicit Assumption**: Peak `l:c` depth maps linearly to PH3 volume mixing ratio via a fixed constant (`1 ppb <-> 1.25e-5` at `FWHM = 5 km/s`).
- **Concrete Counterexample**:
  - At 267 GHz, Venus's continuum forms near `~55 km` (`T_cont ~ 290 K`). The absorption contrast `Delta_T = T_cont - T_line` is `~35 K` at `60 km` (`T ~ 255 K`) vs `~75 K` in the mesosphere at `75 km` (`T ~ 215 K`) — a **`2.143x` contrast ratio** (`verify_assumptions.py`), compounded by narrower pressure-broadened linewidths at lower pressure. Consequently, all primary statistical tests and 95% upper limits must be reported in exact observable `l:c` units alongside approximate ppb values with a `~2–3x` radiative-transfer systematic uncertainty.
