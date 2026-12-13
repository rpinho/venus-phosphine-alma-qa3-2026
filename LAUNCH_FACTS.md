# LAUNCH_FACTS.md — Verified Numbers & Claim Boundaries

**Project:** Blind Reanalysis of Venus Phosphine ($\mathrm{PH_3}$ 266.944 GHz) in ALMA QA3 Recalibrated Data  
**Author:** Ricardo Pinho (ORCID `0009-0006-2744-2599`)  
**Repository:** `https://github.com/rpinho/venus-phosphine-alma-qa3-2026`  
**Zenodo DOI:** `https://doi.org/10.5281/zenodo.25159245` (Concept DOI: `10.5281/zenodo.25159244`)  
**Referee Status:** Independent blind `CLEAN_ROOM` R2 **`ACCEPT`** (`0 FATAL`, `0 MINOR`, 13/13 pytest passing; see `REFEREE_R2.md`).  
**Disclosure:** Directed by Ricardo Pinho; analysis and independent blind `CLEAN_ROOM` refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

---

## Verified Headline Numbers (Source: `results/unblind_results.json` & `results/controls_summary.json`)

1. **ALMA 2019 QA3 Recalibrated SPW25 ($\mathrm{PH_3}$ 266.944513 GHz, $\mathrm{FWHM} = 5.0\ \mathrm{km/s}$, beam-area ratio median $= 0.860193$):**
   - **GP (`gp_line`):** $\hat{A} = +1.38 \times 10^{-5} \pm 6.53 \times 10^{-6}$ l:c, formal $\mathrm{SNR} = +2.11$, calibrated $\mathrm{SNR}_{\mathrm{cal}} = +1.28$ ($c_{\mathrm{oob,corr}} = 1.655$), formal $\mathrm{UL}_{95} = 1.96\ \mathrm{ppb}$, **calibrated $\mathrm{UL}_{95} = 2.53\ \mathrm{ppb}$** ($3.16 \times 10^{-5}$ l:c).
   - **Fourier (`fourier_profile`):** $\hat{A} = +1.42 \times 10^{-6} \pm 5.70 \times 10^{-6}$ l:c, formal $\mathrm{SNR} = +0.25$, calibrated $\mathrm{SNR}_{\mathrm{cal}} = +0.13$ ($c_{\mathrm{oob,corr}} = 1.902$), formal $\mathrm{UL}_{95} = 0.86\ \mathrm{ppb}$, **calibrated $\mathrm{UL}_{95} = 1.54\ \mathrm{ppb}$** ($1.92 \times 10^{-5}$ l:c).
   - **Joint Chebyshev Polynomial:** swings from $+4.68\sigma$ ($N=3$, calibrated $+1.38\sigma$, $\mathrm{UL}_{95,\mathrm{cal}} = 5.28\ \mathrm{ppb}$) and $+7.02\sigma$ ($N=6$, masked $+11.79\sigma$) down to **$-0.82\sigma$ ($N=12$, masked $-3.89\sigma$)**.
   - **Disk vs Limb Anisotropy:** `core_gt50pct` gives formal `gp SNR = +3.32` (calibrated $+2.01$; `fourier` calibrated $+0.58$), while `limb_annulus_20_50pct` gives **inverted emission** (`gp SNR = -2.57`, `poly3 SNR = -6.25`), opposite to optically thin limb brightening.

2. **Pre-Unblinding 6,000-Spectrum Control Swarm & Positive Control:**
   - **HDO 266.161 GHz Positive Control (`SPW27`):** Detected cleanly across all three estimators (`poly_line_N3`: $+17.97\sigma$, `gp_line`: $+11.83\sigma$, `fourier_profile`: $+11.40\sigma$).
   - **Pure $\mathrm{PH_3}$ Injections (`15–25 ppb`, $\mathrm{FWHM}=5\ \mathrm{km/s}$):** `100.0%` recovery for `gp_line` and `fourier_profile`, $|\text{bias}| < 0.8\%$, $z\text{-std} \in [1.01, 1.09]$.
   - **Pure $\mathrm{SO_2}$ (`100 ppb`, `0 ppb PH3`):** Single-line $\mathrm{PH_3}$-only fit produces `98.75%` (`gp`) / `95.75%` (`fourier`) false $\mathrm{PH_3}$ detections; simultaneous $\mathrm{PH_3}+\mathrm{SO_2}$ deblending drops false $\mathrm{PH_3}$ to `0.25%` while recovering $\mathrm{SO_2}$ at `100.0%`.
   - **Synthetic Standing-Wave Ripple Nulls ($n = 1,500$):** `gp_line` `0.93%` ($\ge 3\sigma$) / `0.00%` ($\ge 5\sigma$); `fourier_profile` `0.33%` ($\ge 3\sigma$) / `0.00%` ($\ge 5\sigma$); **`poly_masked(N=12)` `29.53%` ($\ge 3\sigma$) / `22.33%` ($\ge 5\sigma$)** (`SNR std = 9.36`).
   - **Real ALMA Out-of-Band Nulls ($n = 1,500$):** `poly_masked(N=12)` `24.87%` ($\ge 3\sigma$) / `15.87%` ($\ge 5\sigma$); correlation-preserving OOB nulls ($n=1,000$) give $c_{\mathrm{oob,corr}} = 1.655$ (`gp`), $1.902$ (`fourier`), $3.381$ (`poly_N3`), $7.407$ (`poly_masked_N12`).

3. **Greaves et al. (2020) Public Source Data Benchmarks:**
   - **JCMT 2017 Fig 1b:** Sub-$3\sigma$ across all three joint estimators (`gp` $+2.39\sigma$, `fourier` $+2.92\sigma$, `poly3` $+2.86\sigma$); $\mathrm{SO_2}$-only at $+1.33\ \mathrm{km/s}$ fits better (`gp` $+3.37\sigma$, $231\ \mathrm{ppb}$ $\mathrm{SO_2}$); simultaneous $\mathrm{PH_3}+\mathrm{SO_2}$ deblending collapses $\mathrm{PH_3}$ to **`-0.35σ` (`gp`) / `-0.11σ` (`fourier`)**.
   - **Pre-QA3 ALMA 2019 Fig 2a:** $\sim 8.7 \times 10^{-5}$ dip (`+13.3σ` GP) present in pre-QA3 data disappears after ALMA QA3 recalibration.

---

## Claim Boundaries (What We Do NOT Claim)

- We do **not** claim to have re-imaged raw ALMA visibility ASDMs in CASA with custom `>33 m` uv-baseline cuts; our result applies strictly to the official ALMA Science Archive QA3 recalibrated FITS cubes.
- We do **not** claim that ppb abundance conversions are exact radiative-transfer retrievals; altitude-dependent radiative transfer introduces a $\sim 2\times$ systematic uncertainty (all primary tests are in exact observable `l:c`).
- This work is an independent open-science reanalysis and has **not** undergone external journal peer review.
