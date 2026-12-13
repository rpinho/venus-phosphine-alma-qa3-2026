# REFEREE_R1.md — Independent CLEAN_ROOM Referee Audit

**Target Repo:** `venus-phosphine-alma-qa3-2026`  
**Audited Commit:** `4d06454` (`Add unblinded results, GRIEF.md referee attack, and final STATUS.md`)  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: MINOR REVISION

**Executive Summary:**  
The core scientific conclusion — **no statistically significant PH3 (266.944 GHz) detection in the official ALMA 2019 QA3 recalibrated Venus cube (`UL95 < 3 ppb`), massive false-positive inflation (`15.87%` at 5σ on real OOB nulls) in Greaves-style `poly_masked(N=12)`, and sub-3σ JCMT 2017 signal that collapses to `SNR ~ -0.35 / -0.11` under simultaneous SO2 deblending** — is **independently verified and survives all referee attacks**. Blinding provenance (`4bf6bef` -> `02af390` before `4d06454`), SHA-256 dataset integrity, all 10 unit/regression tests (`pytest`), and all headline numbers reproduce cleanly.

There are **0 FATAL** errors, but **5 concrete MINOR items** (including a `+16.25%` ALMA synthesized-beam area mismatch in `io.py`, a `13.9x` SO2-vs-PH3 ppb unit bug in `unblind_results.json`, and downward dilution of `c_oob` by pooling uncorrelated `channel_scramble` nulls) must be fixed with regression tests before `ACCEPT`.

---

## 1. Independent Verification Receipts

1. **Test Suite (`pytest`):**  
   Ran `python -m pytest -v`: **10 passed in 0.80s** (0 failures, 0 skipped).
2. **Data Integrity & Blinding Provenance:**  
   - All 5 raw archival files in `data/MANIFEST.json` passed independent SHA-256 verification.
   - `git log --stat` confirms `FREEZE.md`, `src/venus_ph3/`, `results/controls_summary.json`, and `scripts/run_unblind.py` were committed in `4bf6bef`–`02af390` (10:40:27 local) strictly prior to `results/unblind_results.json` in `4d06454` (10:42:25 local).
   - FITS headers confirm `SPECSYS = SOURCE` (Venus rest frame) for both `alma_qa3_spw25.fits` and `alma_qa3_spw27.fits`; HDO absorption minimum in SPW27 sits at `v = +0.128 km/s` (`lc = -1.642e-4`), confirming velocity-frame accuracy.
3. **Headline Number Reproduction (exact match to committed JSONs):**
   - **HDO 266.161 GHz positive control (`alma_qa3_spw27.fits`):** `poly_line_N3 SNR = +17.9653` (diff `0.00`), `gp_line SNR = +11.8300` (diff `3.3e-8`), `fourier_profile SNR = +11.4017` (diff `2.6e-6`).
   - **Real ALMA OOB nulls (`n = 1,500`, `results/controls_summary.json:683-701`):** `poly_masked(N=12)` `24.87%` (3σ) / `15.87%` (5σ) FPR vs `fourier` `4.33%` (3σ) / `0.00%` (5σ) and `gp` `2.67%` (3σ) / `0.67%` (5σ).
   - **ALMA QA3 SPW25 PH3 (`FWHM = 5.0 km/s`):**
     - `gp_line`: reproduced `SNR = +2.1134` -> `SNR_cal = +1.44`, `UL95_cal = 2.75 ppb` (exact match).
     - `fourier_profile`: reproduced `SNR = +0.2492` -> `SNR_cal = +0.15`, `UL95_cal = 1.56 ppb` (exact match).
   - **JCMT 2017 Fig 1b (`greaves2020_source_fig1_jcmt.xlsx`):**
     - `so2_only` `gp_line`: reproduced `SNR = +3.3832` (exact match).
     - Simultaneous PH3+SO2 deblending: reproduced PH3 `SNR = -0.3468` (`gp`) / `-0.1111` (`fourier`) (exact match).

---

## 2. FATAL Items

None.

---

## 3. MINOR Items (Required Revisions)

### M1. Missing ALMA Per-Channel `BEAMS` BINTABLE (`CASAMBM=True`) Area Correction (`+16.25%` Flux-Ratio Bias)
- **Location:** `src/venus_ph3/io.py:100-128`
- **Receipt:** `alma_qa3_cont.fits` has `BUNIT = 'Jy/beam'` with synthesized beam `1.0732" x 0.8618"` (`area = 0.924934 arcsec^2`). Both `alma_qa3_spw25.fits` and `alma_qa3_spw27.fits` have `CASAMBM = True` and an 8,640-byte `BEAMS` BINTABLE extension with larger per-channel beams:
  - SPW25: `1.1466"–1.1538" x 0.9243"–0.9324"` -> `Omega_cont / Omega_line` median **`0.860196`** (range `[0.859751, 0.872788]`, ptp `1.30%`).
  - SPW27: `1.1420"–1.1534" x 0.9242"–0.9339"` -> `Omega_cont / Omega_line` median **`0.859037`** (range `[0.858647, 0.876314]`).
- Because `io.py:128` computes `lc = s_disk / s_cont_disk` directly from `Jy/beam` pixel sums without multiplying by `Omega_cont / Omega_line(ch)`, all ALMA QA3 `l:c` amplitudes, SEs, and `UL95` values are systematically overestimated by **`+16.25%`** (`1 / 0.8602`).
- **Impact check (verified independently):** Applying the exact per-channel `BEAMS` correction leaves SNRs invariant (`GP +2.1135`, `Fourier +0.2492`) and **tightens** the calibrated 95% upper limits from `2.75 ppb` -> **`2.36 ppb`** (`gp_line`) and `1.56 ppb` -> **`1.35 ppb`** (`fourier_profile`).
- **Required fix:** Parse the FITS `BEAMS` BINTABLE (or primary `BMAJ`/`BMIN`) in `io.py`, convert disk sums to Jy (`sum / pixels_per_beam`), and add a pytest regression test. Also fix `io.py:31` (`card[10:].split("/")[0]` truncates string values containing `/`, e.g., `'Jy/beam'` -> `"'Jy"`).

### M2. `so2_only` Reports PH3-Scaled `ppb_hat` Instead of SO2-Scaled `ppb` (`13.9x` Unit Bug) + `lorentz_frac` Mismatch
- **Location:** `scripts/run_unblind.py:25-34, 89-93`; `results/unblind_results.json:247-291, 1285-1329`
- **Receipt:** `run_unblind.py:89-93` passes `so2_only` results through `_pack(..., 3.0)`, which calls `lc_to_ppb_ph3(A_hat, 3.0)` (`1.25e-5` per ppb at 5 km/s) instead of `SO2_LC_PER_PPB_AT_3KMS = 1.5e-6` (`src/venus_ph3/line_models.py:21`, currently unused). In `results/unblind_results.json:1301`, JCMT `so2_only` `gp_line` (`A_hat = 3.458e-4`) is recorded as `ppb_hat = 16.60`, whereas the actual implied SO2 abundance is **`230.5 ppb`** (`13.9x` off). Additionally, `so2_only` defaults to `lorentz_frac = 0.7`, whereas `deblend_ph3_so2` (`run_unblind.py:76`) uses `lorentz_frac = 0.5` for SO2 (minor SNR shift on JCMT GP: `+3.383` vs `+3.365`).
- **Required fix:** Add an explicit `lc_to_ppb_so2` converter using `SO2_LC_PER_PPB_AT_3KMS`, pass `lorentz_frac=0.5` in `so2_only`, and add a pytest unit test.

### M3. Downward Dilution of `c_oob` by Pooling `channel_scramble` Nulls + GP `fast_mode` Calibration Mismatch
- **Location:** `scripts/run_controls.py:46, 85, 183, 263`; `scripts/run_unblind.py:70, 117-124`; `FREEZE.md:44`
- **Receipt A:** `real_oob_scrambled_nulls` (`n = 1,500`) pools 500 `phase_randomized`, 500 `circular_shift`, and 500 `channel_scramble` nulls. Because `channel_scramble` destroys channel-to-channel correlation (`snr_std = 0.965` GP, `0.930` Fourier), pooling it dilutes `c_oob` downward relative to the correlation-preserving OOB modes (`phase_randomized` + `circular_shift`, `n = 1,000`: `c_oob = 1.655` GP, `1.902` Fourier vs pooled `1.463` / `1.643`). Using correlation-preserving-only `c_oob` (without beam correction) shifts ALMA QA3 calibrated results to `GP +1.28σ / 2.94 ppb` and `Fourier +0.13σ / 1.79 ppb` (still null and `<3 ppb`). `FREEZE.md:44` also inaccurately describes the 1,500 nulls as only "phase-randomized and circular-shifted".
- **Receipt B:** `run_controls.py:85` calibrates `gp` with `fast_mode=True` (`1` start, `maxiter=15`), whereas `run_unblind.py:70` runs `fast_mode=False` (`3` starts, `maxiter=100`). On ALMA QA3 SPW25 itself, `fast_mode=True` yields `SNR = +0.309` vs `fast_mode=False` `SNR = +2.113`, showing optimizer non-equivalence.
- **Required fix:** Compute `c_oob` strictly from correlation-preserving OOB nulls (`phase_randomized` + `circular_shift`), document the `fast_mode` difference (or calibrate GP on a subset with `fast_mode=False`), and align `FREEZE.md:44`.

### M4. Calibrated Fields Omitted from `results/unblind_results.json` & Stale Blinding Guard Docstring
- **Location:** `scripts/run_unblind.py:4, 25-43`; `FREEZE.md:45`
- **Receipt:** `FREEZE.md:45` promises `run_unblind.py` reports both formal and calibrated `(SE_cal, SNR_cal, UL95_cal)`, but `results/unblind_results.json` only stores uncalibrated metrics plus `empirical_oob_calibration_factors` (forcing manual post-hoc calculation for `STATUS.md`). Also, `scripts/run_unblind.py:4` still claims `HARD GUARD: Refuses to run unless ... ALL_GATES_PASSED is True`, contradicting `controls_summary.json:1023` (`"ALL_GATES_PASSED": false`) and the pre-unblinding amendment in `02af390`.
- **Required fix:** Emit `se_A_cal`, `snr_cal`, `ul95_lc_cal`, and `ul95_ppb_cal` directly in `results/unblind_results.json` and update the docstring to match the committed `02af390` guard logic.

### M5. Minor Documentation & Hygiene Discrepancies
- `FREEZE.md:13-14` states JCMT Fig 1b has `26` velocity bins and pre-QA3 ALMA Fig 2a/2b has `79` bins; the actual xlsx files and `unblind_results.json` contain `27` and `73` bins respectively.
- `data/raw/alma_qa3_readme.txt` is untracked in `git status` (add to `.gitignore` or `MANIFEST.json`).
- `STATUS.md:19` notes fresh-clone reproducibility verification was still pending; execute and record a clean fresh-clone rerun after applying M1–M4.
