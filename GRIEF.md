# GRIEF.md — Harsh Referee Attack on Our Own Venus PH3 Reanalysis

Below we attack our own unblinded null result (`no statistically significant PH3 detection in ALMA 2019 QA3 recalibrated data; JCMT 2017 sub-3σ and collapses to zero under SO2 deblending`) from both the pro-detection and statistical-skeptic perspectives, disclosing every limitation and quantifying every potential failure mode.

---

## Attack 1: Could GP (`ell_min = 12 km/s`) and Fourier (`P_min = 18 km/s`) Have Over-Absorbed a Broad Cloud-Deck PH3 Line?
- **Referee Critique**: In our own HDO `266.161 GHz` positive control (`alma_qa3_spw27.fits`), `poly_line(N=3)` measured `A = +1.50e-4` (`SNR = +17.97`), whereas `gp_line` (`+7.45e-5`, `SNR = +11.83`) and `fourier_profile` (`+7.60e-5`, `SNR = +11.40`) measured **half the peak depth**. Doesn't this prove that flexible continuum models absorb broad pressure-broadened wings?
- **Quantitative Response & Disclosure**:
  - **Partially valid — must be disclosed!** HDO in Venus's lower cloud deck has very broad pressure-broadened Lorentzian wings spanning `> 20 km/s`. Any continuum model with correlation length `ell ~ 12–18 km/s` partially absorbs wings wider than `~15 km/s`, attenuating peak depth by up to `~1.5–2x` for broad lines (`FWHM >= 8–12 km/s`) — **yet HDO was STILL cleanly detected at `>11.4σ` by both GP and Fourier!**
  - By contrast, on PH3 `266.944 GHz` (`FWHM = 5.0 km/s`), even if we double the GP/Fourier upper limits to account for a hypothetical 2x wing-absorption penalty, `gp_line` calibrated `SNR = +1.44` (`+1.79` at `FWHM = 8 km/s`) and `fourier_profile` calibrated `SNR = +0.15` (`-0.20` at `FWHM = 8 km/s`) remain far below detection.
  - Furthermore, even `poly_joint(N=3)` — which *cannot* absorb a `5–8 km/s` line — yields `A = +3.51e-5` (`2.81 ppb`, `UL95 = 3.79 ppb` at `5 km/s`; `5.40 ppb` at `8 km/s`), and its formal `SNR = +4.68` drops to **`+1.66`** when calibrated against the real out-of-band `poly_joint(N=3)` null standard deviation (`c_oob = 2.82`). Thus, even under the most conservative low-order baseline, ALMA QA3 shows no `>=3σ` PH3 detection and rules out `20 ppb` PH3 by a factor of `> 5x`.

---

## Attack 2: Why Does `core_gt50pct` Give `gp_line` Formal `SNR = +3.32` While `limb_annulus_20_50pct` Gives `-2.57`?
- **Referee Critique**: A pro-PH3 referee could point to `core_gt50pct` (`gp SNR = +3.32`, `A = +2.52e-5`, `~2.0 ppb`) and argue that PH3 is concentrated at lower latitudes / disk center.
- **Quantitative Response & Disclosure**:
  - First, `SNR = +3.32` is **uncalibrated**; dividing by the blinded out-of-band correlated-noise factor `c_oob(gp) = 1.463` gives **`SNR_cal = +2.27`** (and `fourier_profile` on the exact same `core_gt50pct` mask gives formal `SNR = +1.11`, calibrated **`+0.68`**!).
  - Second, `limb_annulus_20_50pct` (`656 px`) shows an **inverted emission feature** (`A = -1.94e-4`, `gp SNR = -2.57`, `poly3 SNR = -6.25`), which is physically impossible for an optically thin absorbing gas in thermal equilibrium (`ASSUMPTIONS.md` A5 proves limb slant path increases absorption by `2.77x`). Opposite-sign core vs limb spectral features are the textbook signature of an **interferometric spatial-filtering / deconvolution ripple** around Venus's sharp bright limb.

---

## Attack 3: Archival QA3 FITS Cube Uses All Baselines Rather Than Greaves et al.'s `>33 m` Visibility Cut
- **Referee Critique**: Greaves et al. (2020, 2021) argued that cutting ALMA baselines `< 33 m` was required to suppress short-spacing continuum ripples. Our analysis used the official ALMA Science Archive QA3 recalibrated FITS cube (`uid://A001/X13b3/X1f`), not custom CASA re-imaging from raw ASDMs with a `>33 m` uv-cut.
- **Honest Disclosure**:
  - Confirmed: re-imaging raw ALMA ASDMs (`~20 GB`) in CASA with custom uv-baseline cuts was outside our clean-room FITS-cube pipeline.
  - However, Snellen et al. (2020) and Villanueva et al. (2021) already demonstrated that `>33 m` lies at the 2nd null of Venus's visibility function, resolving out `>95%` of disk flux and selectively maximizing a single noise realization (absent at `all baselines`, `>20 m`, and `>50 m`). Our result rigorously applies to the official ALMA QA3 disk-integrated recalibrated cube.

---

## Attack 4: Real ALMA Out-of-Band Nulls Exhibited Correlated-Noise Inflation & GP `fast_mode` Optimizer Sensitivity
- **Referee Critique**: Your pre-registered Gate 2a (`FPR_3sig <= 2.5%` on real OOB nulls) initially failed (`2.67%` GP, `4.33%` Fourier) before empirical OOB calibration, pooling uncorrelated `channel_scramble` nulls diluted `c_oob`, and `run_controls.py` ran GP with `fast_mode=True` (`1` start, `maxiter=15`) whereas `run_unblind.py` ran `fast_mode=False` (`3` starts, `maxiter=100`).
- **Honest Disclosure & R1 Fix**:
  - On synthetic standing-wave ripples (`P in [18, 65] km/s`) + white noise (`n = 1,500`), both `gp` (`0.93%` at 3σ, `0.00%` at 5σ, `std = 1.078`) and `fourier` (`0.33%` at 3σ, `0.00%` at 5σ, `std = 1.008`) passed cleanly.
  - On real ALMA QA3 out-of-band channels (`|v| > 20 km/s`), residual adjacent-channel correlator correlation + short-period structure inflated empirical `SNR std` across the 1,000 correlation-preserving nulls (`phase_randomized` + `circular_shift`) to **`c_oob_corr = 1.655` (`gp`) and `1.902` (`fourier`)** (vs `1.463` / `1.643` when pooled with 500 uncorrelated `channel_scramble` nulls; `fourier` STILL had **`0.00%` (0/1,500) FPR at 5σ**!). In R1, we switched primary calibration to the undiluted `c_oob_corr` and emitted all `*_cal` fields directly in `results/unblind_results.json`.
  - **GP `fast_mode` sensitivity disclosure**: On ALMA QA3 SPW25, `fit_gp_line(..., fast_mode=True)` (1 start, `maxiter=15`) yields `SNR = +0.309` whereas `fast_mode=False` (3 starts, `maxiter=100`) yields `SNR = +2.113` (calibrated `+1.28`), because the quasi-periodic REML surface is multi-modal in `P_rip` and `fast_mode=False` finds a slightly better local optimum. Using `fast_mode=False` on real data is strictly more conservative (higher SNR and higher UL95) than `fast_mode=True`, and both remain far below detection (`<= +1.28σ` calibrated).

---

## Attack 5: Greaves et al. (2020) Published Spreadsheets Are Pre-Baseline-Subtracted
- **Referee Critique**: `greaves2020_source_fig1_jcmt.xlsx` and `greaves2020_source_fig2_alma.xlsx` already had polynomial baselines removed upstream.
- **Honest Disclosure**:
  - Confirmed. Our analysis of those spreadsheets cannot undo upstream polynomial subtraction; they serve purely as reproducible benchmarks showing (a) JCMT 2017 Fig 1b is `< 3σ` across all 3 joint estimators and collapses to `SNR ~ -0.1 to -0.35` once SO2 (`+1.33 km/s`) is included, and (b) pre-QA3 ALMA Fig 2a's `~9e-5` dip disappeared after ALMA QA3 Callisto recalibration.
