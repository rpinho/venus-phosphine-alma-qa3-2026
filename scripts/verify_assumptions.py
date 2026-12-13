#!/usr/bin/env python3
"""Executable mathematical/numerical proofs and counterexamples for ASSUMPTIONS.md."""
from __future__ import annotations

import json
import pathlib
import sys

import numpy as np
from numpy.polynomial.chebyshev import chebvander

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from venus_ph3.estimators import fit_fourier_profile, fit_gp_line, fit_poly_line
from venus_ph3.line_models import SO2_OFFSET_KMS, voigt_profile


def main() -> None:
    v = np.linspace(-63.0, 63.0, 230)
    out = {}

    # A1: Standing-wave ripple period vs Voigt FWHM cosine similarity & attenuation
    phi5 = voigt_profile(v, 0.0, 5.0, 0.7)
    phi5_norm = phi5 / np.linalg.norm(phi5)
    a1_overlaps = {}
    for p_rip in [8.0, 10.0, 12.0, 15.0, 18.0, 25.0, 35.0, 50.0]:
        c_wave = np.cos(2.0 * np.pi * v / p_rip)
        c_wave -= c_wave.mean()
        rho = float(abs(np.dot(phi5_norm, c_wave / np.linalg.norm(c_wave))))
        a1_overlaps[str(p_rip)] = round(rho, 4)

    # Counterexample: broad line FWHM=15 km/s vs nominal FWHM=5 km/s under GP (ell_min=12)
    y_narrow = -2.5e-4 * voigt_profile(v, 0.0, 5.0, 0.7)
    y_broad = -2.5e-4 * voigt_profile(v, 0.0, 15.0, 0.7)
    r_gp_narrow = fit_gp_line(v, y_narrow, fwhm_kms=5.0, fast_mode=True)
    r_gp_broad = fit_gp_line(v, y_broad, fwhm_kms=15.0, fast_mode=True)
    out["A1_ripple_vs_fwhm"] = {
        "cosine_similarity_fwhm5_vs_period_kms": a1_overlaps,
        "gp_recovery_ratio_fwhm5": round(float(r_gp_narrow["A_hat"] / 2.5e-4), 4),
        "gp_recovery_ratio_fwhm15": round(float(r_gp_broad["A_hat"] / 2.5e-4), 4),
    }

    # A2: Analytical Runge extrapolation variance inflation for masked degree-N polynomials
    u = 2.0 * (v - v.min()) / (v.max() - v.min()) - 1.0
    out_mask = np.abs(v) >= 7.5
    phi_norm2 = float(np.sum(phi5**2))
    a2_vif = {}
    for deg in [3, 4, 5, 6, 8, 10, 12]:
        B = chebvander(u, deg)
        B_out = B[out_mask]
        # Extrapolation covariance of polynomial residual across full band:
        # Var(resid) = sigma^2 * (I + B (B_out^T B_out)^{-1} B^T) inside masked window
        # Exact variance of matched-filter A_hat = -(phi^T resid) / ||phi||^2:
        # Let w_vec = phi - B_out_proj; specifically A_hat = (-phi^T y + phi^T B (B_out^T B_out)^{-1} B_out^T y_out) / ||phi||^2
        # For white noise sigma^2 I:
        BtB_inv = np.linalg.pinv(B_out.T @ B_out)
        c_vec = B_out @ (BtB_inv @ (B.T @ phi5))  # weights on y_out from polynomial extrapolation
        # Total weight vector on y (size n):
        w_tot = -phi5.copy()
        w_tot[out_mask] += c_vec
        var_true_ratio = float(np.sum(w_tot**2) / phi_norm2)  # true Var(A_hat) / naive Var(A_hat)
        # Plus outer-channel RMS suppression factor: E[rms_out^2] = sigma^2 * (n_out - deg - 1) / (n_out - 1)
        n_out = int(np.sum(out_mask))
        rms_supp = float((n_out - deg - 1) / (n_out - 1))
        total_snr_inflation = float(np.sqrt(var_true_ratio / rms_supp))
        a2_vif[str(deg)] = {
            "true_to_naive_var_ratio": round(var_true_ratio, 3),
            "outer_rms_suppression": round(rms_supp, 4),
            "exact_white_noise_snr_std_inflation": round(total_snr_inflation, 3),
        }
    out["A2_masked_poly_runge_inflation"] = a2_vif

    # A3: Exact PH3 (0 km/s, FWHM 5) vs SO2 (+1.33 km/s, FWHM 3) profile overlap & degeneracy
    phi_so2 = voigt_profile(v, SO2_OFFSET_KMS, 3.0, 0.5)
    rho_ph3_so2 = float(np.dot(phi5, phi_so2) / (np.linalg.norm(phi5) * np.linalg.norm(phi_so2)))
    vif_deblend = float(1.0 / np.sqrt(1.0 - rho_ph3_so2**2))
    # Pure 100 ppb SO2 (1.5e-4) fitted with PH3-only template (noiseless)
    y_pure_so2 = -1.5e-4 * phi_so2
    r_leak = fit_poly_line(v, y_pure_so2, v0=0.0, fwhm_kms=5.0, degree=3)
    out["A3_so2_ph3_blend"] = {
        "velocity_separation_kms": round(float(SO2_OFFSET_KMS), 4),
        "profile_cosine_similarity": round(rho_ph3_so2, 4),
        "deblend_se_inflation_factor": round(vif_deblend, 3),
        "pure_100ppb_so2_false_ph3_depth_lc": float(r_leak["A_hat"]),
        "leakage_fraction_of_so2_depth": round(float(r_leak["A_hat"] / 1.5e-4), 4),
    }

    # A5: Limb-darkening slant path contrast (optically thin upper-atmos vs deep cloud)
    mu = np.linspace(0.2, 1.0, 100)
    # Optically thin absorber: depth ~ 1/mu; continuum ~ mu^0.15
    lc_core = float(np.mean(1.0 / mu[mu >= 0.7]))
    lc_limb = float(np.mean(1.0 / mu[mu <= 0.45]))
    out["A5_limb_slant_path_ratio"] = {
        "optically_thin_limb_to_core_depth_ratio": round(lc_limb / lc_core, 3),
    }

    # A6: Radiative-transfer altitude contrast (cloud deck 55 km T=290K vs mesosphere 75 km T=215K)
    t_cont = 290.0
    dt_cloud = t_cont - 255.0  # 35 K contrast at ~60 km
    dt_meso = t_cont - 215.0   # 75 K contrast at ~75 km
    out["A6_rt_altitude_sensitivity"] = {
        "contrast_ratio_meso_to_cloud": round(dt_meso / dt_cloud, 3),
    }

    res_p = ROOT / "results" / "assumptions_verification.json"
    res_p.parent.mkdir(exist_ok=True)
    res_p.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
