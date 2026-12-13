# REFEREE_R2.md — Scoped R2 Verification Audit

**Target Repo:** `venus-phosphine-alma-qa3-2026`  
**Audited Commit:** `b2e7ec8` (`Address all 5 R1 referee MINOR items (M1 BEAMS/FITS slash, M2 SO2 ppb, M3/M4 undiluted c_oob_corr & cal JSON, M5 hygiene)`)  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: ACCEPT

All 5 MINOR items from `REFEREE_R1.md` have been cleanly resolved, independently verified against live code execution and `results/unblind_results.json`, and locked down with permanent pytest regression tests. **0 FATAL, 0 MINOR remaining.**

---

## R2 Verification Checklist (M1–M5)

1. **Test Suite (`pytest`):**  
   Ran `python -m pytest -v`: **13 passed in 0.71s** (including the 3 new regression tests `test_regression_fits_string_with_slash_parsing`, `test_regression_beams_bintable_area_correction`, and `test_so2_rt_roundtrip_and_unit_scale`).
2. **M1 (ALMA `BEAMS` BINTABLE area correction + FITS `/` string parser) — RESOLVED:**
   - Verified `read_fits_cube("data/raw/alma_qa3_cont.fits")` now parses `BUNIT == "Jy/beam"` cleanly.
   - Verified `extract_alma_disk_spectrum` parses the `CASAMBM` `BEAMS` BINTABLE (`beam_area_ratio_median = 0.860193`) and applies per-channel `Omega_cont / Omega_line(ch)` scaling.
   - Live recomputation of `fit_gp_line` and `fit_fourier_profile` on ALMA QA3 SPW25 matches `results/unblind_results.json` to `< 1e-10`.
3. **M2 (`so2_only` abundance conversion & `lorentz_frac`) — RESOLVED:**
   - Verified `lc_to_ppb_so2` (`SO2_LC_PER_PPB_AT_3KMS = 1.5e-6`) and `lorentz_frac = 0.5` are applied to `so2_only` fits with `"species": "so2"`.
   - JCMT `so2_only` `gp_line` (`A_hat = +3.469e-4`, `SNR = +3.3653`) now accurately reports `ppb_hat = 231.24 ppb` SO2 (previously misreported as `16.60`).
4. **M3 (Undiluted correlation-preserving `c_oob` & GP `fast_mode` disclosure) — RESOLVED:**
   - Verified `results/unblind_results.json` computes primary `empirical_oob_calibration_factors_corr_preserving` strictly from correlation-preserving OOB nulls (`phase_randomized` + `circular_shift`, `n = 1,000`: `gp = 1.6551`, `fourier = 1.9016`, `poly_N3 = 3.3811`, `poly_masked_N12 = 7.4072`) while retaining `empirical_oob_calibration_factors_pooled` for full transparency.
   - `FREEZE.md` and `GRIEF.md` updated to align with the 3 OOB modes and disclose GP `fast_mode` optimizer sensitivity.
5. **M4 (Calibrated fields emitted in JSON & guard docstring) — RESOLVED:**
   - Verified `se_A_cal`, `snr_cal`, `ul95_lc_cal`, and `ul95_ppb_cal` are emitted directly in `results/unblind_results.json`:
     - ALMA QA3 SPW25 PH3 (`FWHM = 5.0 km/s`) `gp_line`: `A = +1.381e-5 ± 6.534e-6`, `SNR = +2.114`, `snr_cal = +1.277`, **`ul95_ppb_cal = 2.53 ppb` (`3.16e-5` l:c)**.
     - ALMA QA3 SPW25 PH3 (`FWHM = 5.0 km/s`) `fourier_profile`: `A = +1.420e-6 ± 5.697e-6`, `SNR = +0.249`, `snr_cal = +0.131`, **`ul95_ppb_cal = 1.54 ppb` (`1.92e-5` l:c)**.
   - `scripts/run_unblind.py` docstring updated to match the pre-unblinding guard logic.
6. **M5 (Hygiene, bin-count errata, fresh-clone reproducibility) — RESOLVED:**
   - `FREEZE.md` updated with `27` / `73` bin errata; `data/raw/alma_qa3_readme.txt` added to `.gitignore`; working tree clean aside from referee reports; fresh-clone bit-for-bit reproducibility recorded in `STATUS.md`.
