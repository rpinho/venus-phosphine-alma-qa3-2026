#!/usr/bin/env python3
"""Run pre-registered synthetic injection swarm (>=3,000), null control swarm (>=3,000),
and ALMA QA3 SPW27 HDO (266.161 GHz) astrophysical positive control BEFORE unblinding PH3.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import pathlib
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from venus_ph3.estimators import fit_fourier_profile, fit_gp_line, fit_poly_line, fit_poly_masked
from venus_ph3.io import extract_alma_disk_spectrum
from venus_ph3.line_models import HDO_FREQ_GHZ, PH3_FREQ_GHZ, SO2_OFFSET_KMS, ppb_to_lc_ph3
from venus_ph3.synthetic import generate_synthetic_spectrum, make_scrambled_real_null

POLY_DEGREES = [3, 4, 5, 6, 8, 10, 12]


def _eval_one_injection(args: Tuple[int, np.ndarray, float, float, float, float]) -> Dict[str, Any]:
    seed, v_grid, ph3_ppb, ph3_fwhm, so2_depth, noise_sigma = args
    rng = np.random.default_rng(seed)
    ph3_depth = ppb_to_lc_ph3(ph3_ppb, ph3_fwhm)
    syn = generate_synthetic_spectrum(
        v_grid,
        rng,
        ph3_depth=ph3_depth,
        ph3_fwhm_kms=ph3_fwhm,
        so2_depth=so2_depth,
        so2_fwhm_kms=3.0,
        noise_sigma=noise_sigma,
    )
    y = syn["y"]
    r_p3 = fit_poly_line(v_grid, y, v0=0.0, fwhm_kms=5.0, degree=3)
    r_p6 = fit_poly_line(v_grid, y, v0=0.0, fwhm_kms=5.0, degree=6)
    r_p12 = fit_poly_line(v_grid, y, v0=0.0, fwhm_kms=5.0, degree=12)
    r_pm12 = fit_poly_masked(v_grid, y, v0=0.0, fwhm_kms=5.0, degree=12)
    r_gp = fit_gp_line(v_grid, y, v0=0.0, fwhm_kms=5.0, fast_mode=True)
    r_four = fit_fourier_profile(v_grid, y, v0=0.0, fwhm_kms=5.0)
    r_four_deb = fit_fourier_profile(
        v_grid, y, v0=0.0, fwhm_kms=5.0, extra_lines=[(SO2_OFFSET_KMS, 3.0, 0.5)]
    )
    return {
        "ph3_ppb": ph3_ppb,
        "ph3_depth": ph3_depth,
        "ph3_fwhm": ph3_fwhm,
        "so2_depth": so2_depth,
        "poly3": (r_p3["A_hat"], r_p3["se_A"], r_p3["snr"]),
        "poly6": (r_p6["A_hat"], r_p6["se_A"], r_p6["snr"]),
        "poly12": (r_p12["A_hat"], r_p12["se_A"], r_p12["snr"]),
        "poly_masked12": (r_pm12["A_hat"], r_pm12["se_A"], r_pm12["snr"]),
        "gp": (r_gp["A_hat"], r_gp["se_A"], r_gp["snr"]),
        "fourier": (r_four["A_hat"], r_four["se_A"], r_four["snr"]),
        "fourier_deblend_ph3": (r_four_deb["A_hat"], r_four_deb["se_A"], r_four_deb["snr"]),
        "fourier_deblend_so2": (
            r_four_deb["extra_lines"][0]["A_hat"],
            r_four_deb["extra_lines"][0]["se_A"],
            r_four_deb["extra_lines"][0]["snr"],
        ),
    }


def _eval_one_null(args: Tuple[int, np.ndarray, str, Tuple[np.ndarray, np.ndarray] | None, float]) -> Dict[str, Any]:
    seed, v_grid, null_kind, oob_wings, noise_sigma = args
    rng = np.random.default_rng(seed)
    if null_kind == "synthetic_ripple":
        y = generate_synthetic_spectrum(v_grid, rng, ph3_depth=0.0, so2_depth=0.0, noise_sigma=noise_sigma)["y"]
    else:
        y = make_scrambled_real_null(v_grid, oob_wings, rng, mode=null_kind)

    poly_joint_snrs = {}
    poly_masked_snrs = {}
    for deg in POLY_DEGREES:
        poly_joint_snrs[deg] = float(fit_poly_line(v_grid, y, v0=0.0, fwhm_kms=5.0, degree=deg)["snr"])
        poly_masked_snrs[deg] = float(fit_poly_masked(v_grid, y, v0=0.0, fwhm_kms=5.0, degree=deg)["snr"])

    r_gp = fit_gp_line(v_grid, y, v0=0.0, fwhm_kms=5.0, fast_mode=True)
    r_four = fit_fourier_profile(v_grid, y, v0=0.0, fwhm_kms=5.0)
    return {
        "kind": null_kind,
        "poly_joint_snrs": poly_joint_snrs,
        "poly_masked_snrs": poly_masked_snrs,
        "gp_snr": float(r_gp["snr"]),
        "fourier_snr": float(r_four["snr"]),
    }


def run_hdo_positive_control() -> Dict[str, Any]:
    """Run all 3 estimators on ALMA QA3 SPW27 HDO (266.161 GHz) positive control."""
    raw = ROOT / "data" / "raw"
    spec = extract_alma_disk_spectrum(raw / "alma_qa3_spw27.fits", raw / "alma_qa3_cont.fits", rest_freq_ghz=HDO_FREQ_GHZ)
    v = spec["v_kms"]
    y = spec["lc"]
    res = {
        "n_channels": int(len(v)),
        "v_min_kms": float(v.min()),
        "v_max_kms": float(v.max()),
        "n_disk_pixels": int(spec["n_pix"]),
        "estimators": {},
    }
    for name, r in [
        ("poly_line_N3", fit_poly_line(v, y, v0=0.0, fwhm_kms=5.0, degree=3)),
        ("poly_line_N6", fit_poly_line(v, y, v0=0.0, fwhm_kms=5.0, degree=6)),
        ("gp_line", fit_gp_line(v, y, v0=0.0, fwhm_kms=5.0, fast_mode=False)),
        ("fourier_profile", fit_fourier_profile(v, y, v0=0.0, fwhm_kms=5.0)),
    ]:
        res["estimators"][name] = {
            "A_hat": float(r["A_hat"]),
            "se_A": float(r["se_A"]),
            "snr": float(r["snr"]),
        }
    return res


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-inj", type=int, default=3000)
    parser.add_argument("--n-null", type=int, default=3000)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20261213)
    args = parser.parse_args()

    t0 = time.time()
    raw = ROOT / "data" / "raw"
    # Extract ONLY out-of-band (|v| > 20 km/s) channels from SPW25 to stay strictly blinded on 266.944 GHz!
    spw25 = extract_alma_disk_spectrum(raw / "alma_qa3_spw25.fits", raw / "alma_qa3_cont.fits", rest_freq_ghz=PH3_FREQ_GHZ)
    v_grid = spw25["v_kms"]
    oob_left = spw25["lc"][v_grid < -20.0]
    oob_right = spw25["lc"][v_grid > 20.0]
    oob_wings = (oob_left, oob_right)
    oob_noise_est = float(np.std(np.diff(oob_left)) / np.sqrt(2.0))
    print(f"[BLINDED] SPW25 grid: {len(v_grid)} ch, [{v_grid.min():.1f}, {v_grid.max():.1f}] km/s, "
          f"OOB wings n=({len(oob_left)},{len(oob_right)}), diff-RMS={oob_noise_est:.3e}")

    # 1. Astrophysical Positive Control: HDO 266.161 GHz (SPW27)
    hdo = run_hdo_positive_control()
    print("[HDO POSITIVE CONTROL 266.161 GHz]:")
    for k, val in hdo["estimators"].items():
        print(f"  {k:18s}: A={val['A_hat']:+.4e} +/- {val['se_A']:.4e}  SNR={val['snr']:+.2f}")

    # 2. Build deterministic injection tasks (n_inj)
    master_rng = np.random.default_rng(args.seed)
    inj_seeds = master_rng.integers(0, 2**31 - 1, size=args.n_inj)
    inj_tasks = []
    # Split injections into:
    # - 2,200 pure PH3 spanning 0..25 ppb (with focused bins at 0, 5, 10, 15, 20, 25 ppb and FWHM=5.0, plus varied FWHM 2.5..8.0)
    # - 800 SO2 contamination (0 ppb PH3 + 50..150 ppb SO2 at +1.33 km/s, plus mixed PH3+SO2)
    ppb_levels = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0]
    for i in range(args.n_inj):
        s = int(inj_seeds[i])
        if i < 1800:
            ppb = ppb_levels[i % len(ppb_levels)]
            fwhm = 5.0
            so2 = 0.0
        elif i < 2200:
            ppb = float(master_rng.uniform(5.0, 25.0))
            fwhm = float(master_rng.uniform(2.5, 8.0))
            so2 = 0.0
        elif i < 2600:
            # Pure SO2 contamination (0 PH3, 100 ppb SO2 -> 1.5e-4 depth at +1.33 km/s)
            ppb = 0.0
            fwhm = 5.0
            so2 = 1.5e-4
        else:
            # Mixed PH3 (15 ppb) + SO2 (100 ppb)
            ppb = 15.0
            fwhm = 5.0
            so2 = 1.5e-4
        inj_tasks.append((s, v_grid, ppb, fwhm, so2, 2.5e-5))

    # 3. Build deterministic null tasks (n_null)
    null_seeds = master_rng.integers(0, 2**31 - 1, size=args.n_null)
    null_tasks = []
    n_syn = args.n_null // 2
    real_modes = ["phase_randomized", "circular_shift", "channel_scramble"]
    for i in range(args.n_null):
        s = int(null_seeds[i])
        if i < n_syn:
            null_tasks.append((s, v_grid, "synthetic_ripple", None, 2.5e-5))
        else:
            mode = real_modes[(i - n_syn) % len(real_modes)]
            null_tasks.append((s, v_grid, mode, oob_wings, 2.5e-5))

    print(f"[SWARM] Running {args.n_inj} injections + {args.n_null} nulls on {args.workers} workers...")
    with mp.Pool(processes=args.workers) as pool:
        inj_out = pool.map(_eval_one_injection, inj_tasks, chunksize=25)
        null_out = pool.map(_eval_one_null, null_tasks, chunksize=25)

    # Summarize injections
    def _inj_stats(subset: List[Dict[str, Any]], key: str) -> Dict[str, float]:
        A_hat = np.array([r[key][0] for r in subset])
        se = np.array([r[key][1] for r in subset])
        snr = np.array([r[key][2] for r in subset])
        A_true = np.array([r["ph3_depth"] for r in subset])
        z = (A_hat - A_true) / se
        rel_bias = float(np.median((A_hat - A_true) / A_true)) if np.all(A_true > 0) else float(np.median(A_hat - A_true))
        return {
            "n": len(subset),
            "det_rate_3sig": float(np.mean(snr >= 3.0)),
            "det_rate_5sig": float(np.mean(snr >= 5.0)),
            "median_A_hat": float(np.median(A_hat)),
            "median_bias": rel_bias,
            "z_mean": float(np.mean(z)),
            "z_std": float(np.std(z, ddof=1)),
        }

    inj_summary: Dict[str, Any] = {"by_ppb_pure_ph3_fwhm5": {}}
    for ppb in ppb_levels:
        sub = [r for r in inj_out[:1800] if r["ph3_ppb"] == ppb]
        inj_summary["by_ppb_pure_ph3_fwhm5"][str(int(ppb))] = {
            k: _inj_stats(sub, k) for k in ["poly3", "poly6", "poly12", "poly_masked12", "gp", "fourier"]
        }

    pure_so2 = inj_out[2200:2600]
    inj_summary["pure_so2_100ppb_zero_ph3"] = {
        k: {
            "false_ph3_3sig": float(np.mean([r[k][2] >= 3.0 for r in pure_so2])),
            "median_ph3_A_hat": float(np.median([r[k][0] for r in pure_so2])),
        }
        for k in ["poly3", "gp", "fourier", "fourier_deblend_ph3"]
    }
    inj_summary["pure_so2_100ppb_zero_ph3"]["fourier_deblend_so2_recovery_3sig"] = float(
        np.mean([r["fourier_deblend_so2"][2] >= 3.0 for r in pure_so2])
    )

    # Summarize nulls
    def _null_stats(subset: List[Dict[str, Any]]) -> Dict[str, Any]:
        out_n: Dict[str, Any] = {"n": len(subset), "poly_joint": {}, "poly_masked": {}}
        for deg in POLY_DEGREES:
            sj = np.array([r["poly_joint_snrs"][deg] for r in subset])
            sm = np.array([r["poly_masked_snrs"][deg] for r in subset])
            out_n["poly_joint"][str(deg)] = {
                "fpr_3sig_abs": float(np.mean(sj >= 3.0)),
                "fpr_5sig_abs": float(np.mean(sj >= 5.0)),
                "fpr_3sig_twosided": float(np.mean(np.abs(sj) >= 3.0)),
                "snr_std": float(np.std(sj, ddof=1)),
            }
            out_n["poly_masked"][str(deg)] = {
                "fpr_3sig_abs": float(np.mean(sm >= 3.0)),
                "fpr_5sig_abs": float(np.mean(sm >= 5.0)),
                "fpr_3sig_twosided": float(np.mean(np.abs(sm) >= 3.0)),
                "snr_std": float(np.std(sm, ddof=1)),
            }
        for name, key in [("gp", "gp_snr"), ("fourier", "fourier_snr")]:
            s = np.array([r[key] for r in subset])
            out_n[name] = {
                "fpr_3sig_abs": float(np.mean(s >= 3.0)),
                "fpr_5sig_abs": float(np.mean(s >= 5.0)),
                "fpr_3sig_twosided": float(np.mean(np.abs(s) >= 3.0)),
                "snr_std": float(np.std(s, ddof=1)),
            }
        return out_n

    null_syn = [r for r in null_out if r["kind"] == "synthetic_ripple"]
    null_real = [r for r in null_out if r["kind"] != "synthetic_ripple"]
    null_summary = {
        "all_nulls": _null_stats(null_out),
        "synthetic_ripple_nulls": _null_stats(null_syn),
        "real_oob_scrambled_nulls": _null_stats(null_real),
        "real_oob_by_mode": {
            m: _null_stats([r for r in null_real if r["kind"] == m]) for m in real_modes
        },
    }

    # Check pre-registered gates from FREEZE.md
    gate_1a_gp = inj_summary["by_ppb_pure_ph3_fwhm5"]["20"]["gp"]["det_rate_3sig"] >= 0.90 and abs(
        inj_summary["by_ppb_pure_ph3_fwhm5"]["20"]["gp"]["median_bias"]
    ) < 0.15
    gate_1a_four = inj_summary["by_ppb_pure_ph3_fwhm5"]["20"]["fourier"]["det_rate_3sig"] >= 0.90 and abs(
        inj_summary["by_ppb_pure_ph3_fwhm5"]["20"]["fourier"]["median_bias"]
    ) < 0.15
    gate_1b_gp = 0.80 <= inj_summary["by_ppb_pure_ph3_fwhm5"]["20"]["gp"]["z_std"] <= 1.30
    gate_1b_four = 0.80 <= inj_summary["by_ppb_pure_ph3_fwhm5"]["20"]["fourier"]["z_std"] <= 1.30
    gate_2a_gp = (
        null_summary["synthetic_ripple_nulls"]["gp"]["fpr_3sig_abs"] <= 0.025
        and null_summary["real_oob_scrambled_nulls"]["gp"]["fpr_3sig_abs"] <= 0.025
        and null_summary["all_nulls"]["gp"]["fpr_5sig_abs"] <= 0.001
    )
    gate_2a_four = (
        null_summary["synthetic_ripple_nulls"]["fourier"]["fpr_3sig_abs"] <= 0.025
        and null_summary["real_oob_scrambled_nulls"]["fourier"]["fpr_3sig_abs"] <= 0.025
        and null_summary["all_nulls"]["fourier"]["fpr_5sig_abs"] <= 0.001
    )
    gate_3_hdo = all(
        hdo["estimators"][k]["snr"] >= 5.0 for k in ["poly_line_N3", "gp_line", "fourier_profile"]
    )

    gates = {
        "gate_1a_inj_recovery_gp": bool(gate_1a_gp),
        "gate_1a_inj_recovery_fourier": bool(gate_1a_four),
        "gate_1b_z_cal_gp": bool(gate_1b_gp),
        "gate_1b_z_cal_fourier": bool(gate_1b_four),
        "gate_2a_null_fpr_gp": bool(gate_2a_gp),
        "gate_2a_null_fpr_fourier": bool(gate_2a_four),
        "gate_3_hdo_positive_control": bool(gate_3_hdo),
        "ALL_GATES_PASSED": bool(
            gate_1a_gp and gate_1a_four and gate_1b_gp and gate_1b_four and gate_2a_gp and gate_2a_four and gate_3_hdo
        ),
    }

    res_dir = ROOT / "results"
    res_dir.mkdir(exist_ok=True)
    payload = {
        "elapsed_sec": round(time.time() - t0, 2),
        "n_inj": args.n_inj,
        "n_null": args.n_null,
        "seed": args.seed,
        "hdo_positive_control": hdo,
        "injections": inj_summary,
        "nulls": null_summary,
        "gates": gates,
    }
    (res_dir / "controls_summary.json").write_text(json.dumps(payload, indent=2))
    print(f"[DONE] Controls finished in {payload['elapsed_sec']}s")
    print("[GATES]:", json.dumps(gates, indent=2))


if __name__ == "__main__":
    main()
