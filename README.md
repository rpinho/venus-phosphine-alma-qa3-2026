# Blind Reanalysis of Venus Phosphine (PH₃ 266.944 GHz) in ALMA QA3 Recalibrated Data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25159245.svg)](https://doi.org/10.5281/zenodo.25159245)

A pre-registered, blind, multi-estimator reanalysis of the claimed phosphine ($\mathrm{PH_3}\ J=1\text{–}0$, 266.944513 GHz) absorption feature in Venus's atmosphere using the official ALMA Science Archive QA3 recalibrated FITS cubes (`2018.A.00023.S`, `uid://A001/X13b3/X1f`) and Greaves et al. (2020) *Nature Astronomy* public source data (JCMT 2017 & pre-QA3 ALMA 2019).

> **AI-Assistance & Review Disclosure:** Directed by Ricardo Pinho; analysis and independent blind `CLEAN_ROOM` refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

---

## Key Result

**No statistically significant $\mathrm{PH_3}$ absorption is detected in the official ALMA 2019 QA3 recalibrated Venus cube (`SPW25`).**

Using three genuinely independent spectral estimators—calibrated against a **6,000-spectrum pre-unblinding control swarm** (3,000 synthetic $\mathrm{PH_3}$/$\mathrm{SO_2}$ injections + 3,000 null controls) and validated on Venus's known **HDO 266.161 GHz** positive control (`SPW27`, detected at $+11.4\sigma$ to $+18.0\sigma$ across all three estimators)—we obtain:

| Dataset & Estimator ($\mathrm{FWHM} = 5.0\ \mathrm{km/s}$) | Peak Depth $\hat{A} \pm \mathrm{SE}$ (l:c) | Formal SNR | Calibrated SNR ($c_{\mathrm{oob,corr}}$) | 95% UL (formal) | **95% UL (calibrated)** |
|---|---:|---:|---:|---:|---:|
| **ALMA QA3 SPW25 — GP (`gp_line`)** | $+1.38 \times 10^{-5} \pm 6.53 \times 10^{-6}$ | $+2.11\sigma$ | **$+1.28\sigma$** | $1.96\ \mathrm{ppb}$ | **$2.53\ \mathrm{ppb}$** ($3.16 \times 10^{-5}$ l:c) |
| **ALMA QA3 SPW25 — Fourier (`fourier_profile`)** | $+1.42 \times 10^{-6} \pm 5.70 \times 10^{-6}$ | $+0.25\sigma$ | **$+0.13\sigma$** | $0.86\ \mathrm{ppb}$ | **$1.54\ \mathrm{ppb}$** ($1.92 \times 10^{-5}$ l:c) |
| **ALMA QA3 SPW25 — Joint Poly $N=3$** | $+3.02 \times 10^{-5} \pm 6.45 \times 10^{-6}$ | $+4.68\sigma$ | **$+1.38\sigma$** | $3.26\ \mathrm{ppb}$ | **$5.28\ \mathrm{ppb}$** ($6.61 \times 10^{-5}$ l:c) |
| **ALMA QA3 SPW25 — Joint Poly $N=12$** | $-3.63 \times 10^{-6} \pm 4.40 \times 10^{-6}$ | $-0.82\sigma$ | **$-0.27\sigma$** | $0.58\ \mathrm{ppb}$ | **$1.80\ \mathrm{ppb}$** ($2.25 \times 10^{-5}$ l:c) |
| **ALMA QA3 SPW25 — Masked Poly $N=12$** | $-1.06 \times 10^{-5} \pm 2.73 \times 10^{-6}$ | $-3.89\sigma$ | **$-0.52\sigma$** | $0.36\ \mathrm{ppb}$ | **$2.66\ \mathrm{ppb}$** ($3.32 \times 10^{-5}$ l:c) |

*Note on abundance scaling:* All primary statistics are reported in exact observable line-to-continuum fractional depth (`l:c`, positive = absorption) using exact per-channel `CASAMBM` `BEAMS` BINTABLE area normalization ($\Omega_{\mathrm{cont}}/\Omega_{\mathrm{line}}$ median $= 0.860193$). Approximate $\mathrm{PH_3}$ ppb values use the benchmark $1\ \mathrm{ppb} \leftrightarrow 1.25 \times 10^{-5}$ peak `l:c` at $\mathrm{FWHM}=5.0\ \mathrm{km/s}$ (see [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for radiative-transfer altitude sensitivity).

### Supporting Findings
1. **Why high-order masked polynomials produce false positives:** Across 1,500 synthetic standing-wave-ripple nulls ($A_{\mathrm{PH_3}} = 0$), two-stage masked degree-12 polynomial subtraction (`poly_masked(N=12)`) produced **29.53% false positives at $\ge 3\sigma$ and 22.33% at $\ge 5\sigma$** ($\mathrm{SNR\ std} = 9.36$), and **24.87% ($\ge 3\sigma$) / 15.87% ($\ge 5\sigma$)** on 1,500 real ALMA out-of-band nulls. By contrast, `gp_line` and `fourier_profile` achieved **0.00% false positives at $5\sigma$** on synthetic ripple nulls while recovering 100.0% of planted 15–25 ppb $\mathrm{PH_3}$ injections ($|\text{bias}| < 0.8\%$).
2. **Simultaneous $\mathrm{PH_3}+\mathrm{SO_2}$ deblending & JCMT 2017 benchmark:** In Greaves et al. (2020) JCMT 2017 Fig 1b, all three joint estimators are sub-$3\sigma$ (`gp` $+2.39\sigma$, `fourier` $+2.92\sigma$, `poly3` $+2.86\sigma$), an $\mathrm{SO_2}$-only model at $+1.33\ \mathrm{km/s}$ fits better (`gp` $+3.37\sigma$, $231\ \mathrm{ppb}$ $\mathrm{SO_2}$), and simultaneous $\mathrm{PH_3}+\mathrm{SO_2}$ deblending collapses $\mathrm{PH_3}$ to **`SNR = -0.35` (`gp`) / `-0.11` (`fourier`)**.
3. **Pre-QA3 ALMA artifact disappears after QA3 recalibration:** The $\sim 9 \times 10^{-5}$ dip (`+13.3σ` GP) in Greaves et al. (2020) pre-QA3 ALMA Fig 2a vanishes in the official QA3 recalibrated cube.
4. **Inverted limb-vs-core spatial signature:** In ALMA QA3 SPW25, the `limb_annulus_20_50pct` shows an *inverted* emission feature (`gp SNR = -2.57`, `poly3 SNR = -6.25`), opposite to optically thin limb brightening (`ASSUMPTIONS.md` A5), characteristic of an interferometric spatial-filtering ripple.

---

## Repository Structure

- [`FREEZE.md`](FREEZE.md) — Pre-registered blind analysis protocol, pass gates, and empirical OOB calibration rule.
- [`ASSUMPTIONS.md`](ASSUMPTIONS.md) — Physical and statistical assumptions with executable proofs/counterexamples (`scripts/verify_assumptions.py`).
- [`GRIEF.md`](GRIEF.md) — Harsh self-critique disclosing all limitations (GP/Fourier wing absorption, core-vs-limb ripple, archive all-baselines vs `>33 m` uv-cut, OOB correlated-noise inflation, GP `fast_mode` optimizer sensitivity, and upstream-flattened Greaves 2020 spreadsheets).
- [`REFEREE_R1.md`](REFEREE_R1.md) & [`REFEREE_R2.md`](REFEREE_R2.md) — Independent blind `CLEAN_ROOM` referee reports (R2 verdict: **`ACCEPT`**, 0 FATAL, 0 MINOR).
- [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md) — Verified fact sheet for citation and public communication.
- `data/MANIFEST.json` — Exact URLs and SHA-256 checksums for all archival ALMA QA3 FITS cubes and Greaves et al. (2020) source spreadsheets.
- `src/venus_ph3/` — Pure-Python/NumPy/SciPy FITS & XLSX readers, Voigt line models, GP/Fourier/Polynomial estimators, and synthetic/OOB null generators.
- `scripts/` — `fetch_data.py`, `verify_assumptions.py`, `run_controls.py`, `run_unblind.py`.
- `tests/test_pipeline.py` — 13 unit and regression tests (including FITS `/` string parsing, `CASAMBM` `BEAMS` BINTABLE area scaling, `uvcontsub` normalization, and $\mathrm{SO_2}$ radiative-transfer scaling).
- `results/` — Machine-readable JSON outputs (`assumptions_verification.json`, `controls_summary.json`, `unblind_results.json`).

---

## Quick Reproduction

Only `numpy`, `scipy`, and `pytest` are required (no `astropy` or `openpyxl` needed).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run unit & regression test suite (13 tests, ~0.7s)
PYTHONPATH=src pytest -v

# 2. Fetch official ALMA QA3 FITS cubes & verify SHA-256 checksums (~72 MB total)
python3 scripts/fetch_data.py

# 3. Verify executable assumptions & proofs
PYTHONPATH=src python3 scripts/verify_assumptions.py

# 4. Reproduce unblinded results on ALMA QA3 + Greaves 2020 benchmarks (~10s)
PYTHONPATH=src python3 scripts/run_unblind.py

# 5. (Optional) Re-run the full 6,000-spectrum control swarm (~19 min on Apple M4)
PYTHONPATH=src python3 scripts/run_controls.py
```

---

## Credit & Archival Data Sources

- **ALMA Observatory** — Program `2018.A.00023.S` (`uid://A001/X13b3/X1f`), QA3 recalibrated Venus continuum and SPW25/SPW27 FITS cubes (ALMA Science Archive).
- **Greaves et al. (2020)**, *Nature Astronomy* 5, 655–664 — Public Source Data spreadsheets (`MOESM6_ESM.xlsx`, `MOESM7_ESM.xlsx`).
- **JPL Molecular Spectroscopy Catalog / CDMS / HITRAN** — Rest frequencies for $\mathrm{PH_3}\ J=1\text{–}0$ (266.944513 GHz), $\mathrm{SO_2}\ 30_{9,21}\text{–}31_{8,24}$ (266.943329 GHz), and $\mathrm{HDO}\ 2_{2,0}\text{–}3_{1,3}$ (266.161070 GHz).
- Prior critical reanalyses establishing the polynomial-ripple and $\mathrm{SO_2}$-blending framework: Snellen et al. (2020), Villanueva et al. (2021), Thompson (2021), Akins et al. (2021), and Lincowski et al. (2021).

## Citation

If you use this reanalysis, code, or results, please cite:

> Pinho, R. (2026). *Blind Reanalysis of Venus Phosphine (PH₃ 266.944 GHz) in ALMA QA3 Recalibrated Data* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25159245

```bibtex
@dataset{pinho_2026_venus_phosphine_alma_qa3,
  author       = {Pinho, Ricardo},
  title        = {{Blind Reanalysis of Venus Phosphine (PH3 266.944 GHz) in ALMA QA3 Recalibrated Data}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25159245},
  url          = {https://doi.org/10.5281/zenodo.25159245}
}
```

## License

- **Source code (`src/`, `scripts/`, `tests/`):** MIT License.
- **Documentation, protocols, referee reports, and results (`*.md`, `results/*.json`, `data/MANIFEST.json`):** Creative Commons Attribution 4.0 International (CC-BY-4.0).
- See [`LICENSE`](LICENSE) for full terms.
