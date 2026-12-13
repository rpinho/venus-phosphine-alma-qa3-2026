#!/usr/bin/env python3
"""Unblind and score real Venus 266.944 GHz spectra across all 3 frozen estimators.

BLINDING GUARD (matching pre-unblinding amendment in FREEZE.md / commit 02af390):
Refuses to run unless results/controls_summary.json exists, all injection recovery
(1a, 1b), HDO positive control (3), and synthetic standing-wave ripple null FPR
gates passed, and applies blinded real-OOB correlation-preserving calibration factors
c_oob_corr (from phase_randomized + circular_shift OOB nulls) to emit calibrated
(se_A_cal, snr_cal, ul95_lc_cal, ul95_ppb_cal) directly in results/unblind_results.json.
"""
from __future__ import annotations

import json
import pathlib
import sys
from typing import Any, Dict, Optional

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from venus_ph3.estimators import fit_fourier_profile, fit_gp_line, fit_poly_line, fit_poly_masked
from venus_ph3.io import extract_alma_disk_spectrum, load_greaves2020_alma, load_greaves2020_jcmt
from venus_ph3.line_models import PH3_FREQ_GHZ, SO2_OFFSET_KMS, lc_to_ppb_ph3, lc_to_ppb_so2

POLY_DEGREES = [3, 4, 5, 6, 8, 10, 12]
Z_95 = 1.6448536


def _pack(
    r: Dict[str, Any],
    fwhm_kms: float,
    species: str = "ph3",
    c_oob: Optional[float] = None,
) -> Dict[str, Any]:
    conv = lc_to_ppb_so2 if species == "so2" else lc_to_ppb_ph3
    A_hat = float(r["A_hat"])
    se_A = float(r["se_A"])
    snr = float(r["snr"])
    ul95_lc = float(r["ul95"])
    out: Dict[str, Any] = {
        "species": species,
        "A_hat": A_hat,
        "se_A": se_A,
        "snr": snr,
        "ul95_lc": ul95_lc,
        "ppb_hat": float(conv(A_hat, fwhm_kms)),
        "ppb_se": float(conv(se_A, fwhm_kms)),
        "ul95_ppb": float(conv(ul95_lc, fwhm_kms)),
    }
    if c_oob is not None:
        se_cal = se_A * float(c_oob)
        snr_cal = snr / float(c_oob)
        ul95_lc_cal = max(0.0, A_hat) + Z_95 * se_cal
        out["c_oob_used"] = float(c_oob)
        out["se_A_cal"] = float(se_cal)
        out["snr_cal"] = float(snr_cal)
        out["ul95_lc_cal"] = float(ul95_lc_cal)
        out["ul95_ppb_cal"] = float(conv(ul95_lc_cal, fwhm_kms))
    if "two_delta_lnL" in r:
        out["two_delta_lnL"] = float(r["two_delta_lnL"])
    if "delta_chi2" in r:
        out["delta_chi2"] = float(r["delta_chi2"])
    if "hyperparams" in r:
        out["hyperparams"] = r["hyperparams"]
    if "extra_lines" in r:
        so2 = dict(r["extra_lines"][0])
        so2["so2_ppb_hat"] = float(lc_to_ppb_so2(so2["A_hat"], 3.0))
        so2["so2_ppb_se"] = float(lc_to_ppb_so2(so2["se_A"], 3.0))
        out["so2_line"] = so2
    return out


def score_spectrum(
    v: np.ndarray,
    y: np.ndarray,
    yerr: np.ndarray | None = None,
    fwhm_kms: float = 5.0,
    include_masked: bool = True,
    c_oob_map: Optional[Dict[str, float]] = None,
) -> Dict[str, Any]:
    def _c(key: str) -> Optional[float]:
        return c_oob_map.get(key) if c_oob_map is not None else None

    res: Dict[str, Any] = {
        "n_channels": int(len(v)),
        "v_min": float(v.min()),
        "v_max": float(v.max()),
        "fwhm_kms": fwhm_kms,
        "poly_joint": {},
        "poly_masked": {},
    }
    for deg in POLY_DEGREES:
        if len(v) > deg + 3:
            res["poly_joint"][str(deg)] = _pack(
                fit_poly_line(v, y, v0=0.0, fwhm_kms=fwhm_kms, degree=deg, yerr=yerr),
                fwhm_kms,
                species="ph3",
                c_oob=_c(f"poly_N{deg}"),
            )
        if include_masked and np.sum(np.abs(v) >= 7.5) > deg + 3:
            res["poly_masked"][str(deg)] = _pack(
                fit_poly_masked(v, y, v0=0.0, fwhm_kms=fwhm_kms, degree=deg),
                fwhm_kms,
                species="ph3",
                c_oob=_c(f"poly_masked_N{deg}"),
            )
    res["gp_line"] = _pack(
        fit_gp_line(v, y, v0=0.0, fwhm_kms=fwhm_kms, yerr=yerr, fast_mode=False),
        fwhm_kms,
        species="ph3",
        c_oob=_c("gp"),
    )
    res["fourier_profile"] = _pack(
        fit_fourier_profile(v, y, v0=0.0, fwhm_kms=fwhm_kms, yerr=yerr),
        fwhm_kms,
        species="ph3",
        c_oob=_c("fourier"),
    )

    # Simultaneous PH3 + SO2 (+1.33 km/s, FWHM=3.0 km/s, lorentz_frac=0.5) deblending
    so2_spec = [(SO2_OFFSET_KMS, 3.0, 0.5)]
    res["deblend_ph3_so2"] = {
        "poly_joint_N3": _pack(
            fit_poly_line(v, y, v0=0.0, fwhm_kms=fwhm_kms, degree=3, yerr=yerr, extra_lines=so2_spec),
            fwhm_kms,
            species="ph3",
            c_oob=_c("poly_N3"),
        ),
        "gp_line": _pack(
            fit_gp_line(v, y, v0=0.0, fwhm_kms=fwhm_kms, yerr=yerr, extra_lines=so2_spec, fast_mode=False),
            fwhm_kms,
            species="ph3",
            c_oob=_c("gp"),
        ),
        "fourier_profile": _pack(
            fit_fourier_profile(v, y, v0=0.0, fwhm_kms=fwhm_kms, yerr=yerr, extra_lines=so2_spec),
            fwhm_kms,
            species="ph3",
            c_oob=_c("fourier"),
        ),
    }
    # SO2-only test at +1.33 km/s (FWHM=3.0 km/s, lorentz_frac=0.5 matching deblend_ph3_so2)
    res["so2_only"] = {
        "poly_joint_N3": _pack(
            fit_poly_line(v, y, v0=SO2_OFFSET_KMS, fwhm_kms=3.0, degree=3, lorentz_frac=0.5, yerr=yerr),
            3.0,
            species="so2",
            c_oob=_c("poly_N3"),
        ),
        "gp_line": _pack(
            fit_gp_line(v, y, v0=SO2_OFFSET_KMS, fwhm_kms=3.0, lorentz_frac=0.5, yerr=yerr, fast_mode=False),
            3.0,
            species="so2",
            c_oob=_c("gp"),
        ),
        "fourier_profile": _pack(
            fit_fourier_profile(v, y, v0=SO2_OFFSET_KMS, fwhm_kms=3.0, lorentz_frac=0.5, yerr=yerr),
            3.0,
            species="so2",
            c_oob=_c("fourier"),
        ),
    }
    return res


def _corr_preserving_std(by_mode: Dict[str, Any], path: tuple[str, ...]) -> float:
    """Undiluted RMS SNR std across the two correlation-preserving OOB modes (n=500 each)."""
    def _get(d: Dict[str, Any]) -> float:
        cur: Any = d
        for k in path:
            cur = cur[k]
        return float(cur)

    s_phase = _get(by_mode["phase_randomized"])
    s_circ = _get(by_mode["circular_shift"])
    return float(np.sqrt(0.5 * (s_phase**2 + s_circ**2)))


def main() -> None:
    ctrl_path = ROOT / "results" / "controls_summary.json"
    if not ctrl_path.exists():
        raise RuntimeError("BLINDING GUARD: results/controls_summary.json not found. Run controls first!")
    ctrl = json.loads(ctrl_path.read_text())
    gates = ctrl.get("gates", {})
    required_gates = [
        "gate_1a_inj_recovery_gp",
        "gate_1a_inj_recovery_fourier",
        "gate_1b_z_cal_gp",
        "gate_1b_z_cal_fourier",
        "gate_3_hdo_positive_control",
    ]
    if not all(gates.get(g, False) for g in required_gates):
        raise RuntimeError(f"BLINDING GUARD: Required control gates failed: {gates}")
    syn_nulls = ctrl["nulls"]["synthetic_ripple_nulls"]
    if syn_nulls["gp"]["fpr_3sig_abs"] > 0.025 or syn_nulls["fourier"]["fpr_3sig_abs"] > 0.025:
        raise RuntimeError("BLINDING GUARD: Synthetic ripple null FPR gate failed")

    # Undiluted correlation-preserving OOB calibration factors (phase_randomized + circular_shift, n=1,000)
    by_mode = ctrl["nulls"]["real_oob_by_mode"]
    c_oob_corr: Dict[str, float] = {
        "gp": _corr_preserving_std(by_mode, ("gp", "snr_std")),
        "fourier": _corr_preserving_std(by_mode, ("fourier", "snr_std")),
    }
    for deg in POLY_DEGREES:
        c_oob_corr[f"poly_N{deg}"] = _corr_preserving_std(by_mode, ("poly_joint", str(deg), "snr_std"))
        c_oob_corr[f"poly_masked_N{deg}"] = _corr_preserving_std(by_mode, ("poly_masked", str(deg), "snr_std"))

    # Also retain pooled (including uncorrelated channel_scramble) for full transparency
    real_oob = ctrl["nulls"]["real_oob_scrambled_nulls"]
    c_oob_pooled = {
        "gp": float(real_oob["gp"]["snr_std"]),
        "fourier": float(real_oob["fourier"]["snr_std"]),
        "poly_N3": float(real_oob["poly_joint"]["3"]["snr_std"]),
        "poly_N12": float(real_oob["poly_joint"]["12"]["snr_std"]),
        "poly_masked_N12": float(real_oob["poly_masked"]["12"]["snr_std"]),
    }

    raw = ROOT / "data" / "raw"
    out: Dict[str, Any] = {
        "empirical_oob_calibration_factors_corr_preserving": c_oob_corr,
        "empirical_oob_calibration_factors_pooled": c_oob_pooled,
    }

    # 1. Primary target: ALMA 2019 QA3 recalibrated Venus SPW25 (266.944513 GHz)
    spw25 = extract_alma_disk_spectrum(
        raw / "alma_qa3_spw25.fits", raw / "alma_qa3_cont.fits", rest_freq_ghz=PH3_FREQ_GHZ, disk_frac=0.20
    )
    out["alma_qa3_spw25_beam_area_ratio_median"] = float(spw25["beam_area_ratio_median"])
    out["alma_qa3_spw25_fwhm5"] = score_spectrum(spw25["v_kms"], spw25["lc"], fwhm_kms=5.0, c_oob_map=c_oob_corr)
    out["alma_qa3_spw25_fwhm2p5"] = score_spectrum(spw25["v_kms"], spw25["lc"], fwhm_kms=2.5, c_oob_map=c_oob_corr)
    out["alma_qa3_spw25_fwhm8"] = score_spectrum(spw25["v_kms"], spw25["lc"], fwhm_kms=8.0, c_oob_map=c_oob_corr)

    # Limb-darkening / spatial mask sensitivity on ALMA QA3 SPW25
    out["alma_qa3_disk_mask_sensitivity"] = {}
    for label, dmin, dmax in [
        ("disk_gt10pct", 0.10, None),
        ("disk_gt20pct_nominal", 0.20, None),
        ("core_gt50pct", 0.50, None),
        ("limb_annulus_20_50pct", 0.20, 0.50),
    ]:
        sp = extract_alma_disk_spectrum(
            raw / "alma_qa3_spw25.fits",
            raw / "alma_qa3_cont.fits",
            rest_freq_ghz=PH3_FREQ_GHZ,
            disk_frac=dmin,
            disk_frac_max=dmax,
        )
        out["alma_qa3_disk_mask_sensitivity"][label] = {
            "n_pix": int(sp["n_pix"]),
            "poly_N3": _pack(fit_poly_line(sp["v_kms"], sp["lc"], degree=3), 5.0, c_oob=c_oob_corr["poly_N3"]),
            "gp_line": _pack(fit_gp_line(sp["v_kms"], sp["lc"], fast_mode=False), 5.0, c_oob=c_oob_corr["gp"]),
            "fourier_profile": _pack(fit_fourier_profile(sp["v_kms"], sp["lc"]), 5.0, c_oob=c_oob_corr["fourier"]),
        }

    # 2. Greaves et al. (2020) JCMT 2017 Fig 1b
    jcmt = load_greaves2020_jcmt(raw / "greaves2020_source_fig1_jcmt.xlsx")
    out["greaves2020_jcmt_fig1b_fwhm5"] = score_spectrum(
        jcmt["v_kms"], jcmt["lc"], yerr=jcmt["lc_err"], fwhm_kms=5.0
    )

    # 3. Greaves et al. (2020) pre-QA3 ALMA 2019 Fig 2a & 2b
    g_alma = load_greaves2020_alma(raw / "greaves2020_source_fig2_alma.xlsx")
    out["greaves2020_preqa3_alma_fig2a"] = score_spectrum(
        g_alma["fig2a_full_disk"]["v_kms"], g_alma["fig2a_full_disk"]["lc"], fwhm_kms=5.0
    )
    out["greaves2020_preqa3_alma_fig2b_midlat"] = score_spectrum(
        g_alma["fig2b_top_midlat_unbinned"]["v_kms"], g_alma["fig2b_top_midlat_unbinned"]["lc"], fwhm_kms=5.0
    )

    res_path = ROOT / "results" / "unblind_results.json"
    res_path.write_text(json.dumps(out, indent=2))
    print(f"[UNBLINDED] Saved exact results to {res_path}")


if __name__ == "__main__":
    main()
