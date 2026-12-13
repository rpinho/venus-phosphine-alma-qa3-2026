"""Unit and regression tests for venus_ph3 pipeline."""
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from venus_ph3.estimators import (
    _gls_reml_nll_and_grad,
    fit_fourier_profile,
    fit_gp_line,
    fit_poly_line,
    fit_poly_masked,
)
from venus_ph3.line_models import (
    PH3_FREQ_GHZ,
    SO2_FREQ_GHZ,
    SO2_OFFSET_KMS,
    lc_to_ppb_ph3,
    lc_to_ppb_so2,
    ppb_to_lc_ph3,
    ppb_to_lc_so2,
    voigt_profile,
)
from venus_ph3.synthetic import generate_synthetic_spectrum


def test_voigt_exact_fwhm_and_peak():
    v = np.linspace(-30.0, 30.0, 12001)
    for fwhm in [2.0, 5.0, 8.0]:
        for lor in [0.0, 0.5, 0.7, 1.0]:
            p = voigt_profile(v, v0_kms=0.0, fwhm_kms=fwhm, lorentz_frac=lor)
            assert np.isclose(np.max(p), 1.0, atol=1e-6)
            half_val = voigt_profile(np.array([0.5 * fwhm]), 0.0, fwhm, lor)[0]
            assert np.isclose(half_val, 0.5, atol=0.015), f"fwhm={fwhm}, lor={lor}, half={half_val}"


def test_so2_offset_velocity():
    # SO2 266.943329 GHz is at lower frequency than PH3 266.944513 GHz -> positive radio velocity +1.33 km/s
    assert 1.32 < SO2_OFFSET_KMS < 1.34
    assert np.isclose(PH3_FREQ_GHZ - SO2_FREQ_GHZ, 0.001184, atol=1e-6)


def test_rt_roundtrip():
    for ppb in [1.0, 5.0, 20.0]:
        for fwhm in [3.0, 5.0, 8.0]:
            assert np.isclose(lc_to_ppb_ph3(ppb_to_lc_ph3(ppb, fwhm), fwhm), ppb, rtol=1e-12)


def test_all_three_estimators_recover_noiseless_line_with_ripple():
    v = np.linspace(-60.0, 60.0, 220)
    true_A = 2.5e-4
    baseline = 1.0e-4 * np.sin(2.0 * np.pi * v / 35.0 + 0.7) + 5e-5 * (v / 60.0)
    y = baseline - true_A * voigt_profile(v, 0.0, 5.0, 0.7) + np.random.default_rng(42).normal(0, 1e-6, len(v))

    # Over 120 km/s, P=35 km/s has 3.43 cycles (~7 extrema), requiring deg>=10 for polynomials
    r_poly12 = fit_poly_line(v, y, v0=0.0, fwhm_kms=5.0, degree=12)
    r_gp = fit_gp_line(v, y, v0=0.0, fwhm_kms=5.0, fast_mode=True)
    r_four = fit_fourier_profile(v, y, v0=0.0, fwhm_kms=5.0)

    for name, r in [("poly12", r_poly12), ("gp", r_gp), ("fourier", r_four)]:
        assert abs(r["A_hat"] - true_A) / true_A < 0.08, f"{name} failed recovery: {r['A_hat']} vs {true_A}"
        assert r["snr"] > 20.0, f"{name} low SNR: {r['snr']}"


def test_regression_low_order_poly_biased_by_short_ripple():
    """Regression test: degree-6 polynomial cannot fit a 3.4-cycle standing wave and severely biases A_hat."""
    v = np.linspace(-60.0, 60.0, 220)
    true_A = 2.5e-4
    baseline = 1.0e-4 * np.sin(2.0 * np.pi * v / 35.0 + 0.7) + 5e-5 * (v / 60.0)
    y = baseline - true_A * voigt_profile(v, 0.0, 5.0, 0.7) + np.random.default_rng(42).normal(0, 1e-6, len(v))
    r_poly6 = fit_poly_line(v, y, v0=0.0, fwhm_kms=5.0, degree=6)
    assert abs(r_poly6["A_hat"] - true_A) / true_A > 0.30


def test_gp_analytical_reml_gradient_matches_finite_diff():
    v = np.linspace(-40.0, 40.0, 60)
    dv = v[:, None] - v[None, :]
    y = np.random.default_rng(99).normal(0, 1e-4, len(v))
    M = np.column_stack([np.ones(len(v)), -voigt_profile(v, 0.0, 5.0, 0.7)])
    theta = np.log([5e-5, 25.0, 8e-5, 45.0, 30.0, 2e-5])
    f0, g_ana = _gls_reml_nll_and_grad(theta, dv, y, M, None)
    eps = 1e-6
    g_num = np.zeros_like(theta)
    for j in range(len(theta)):
        tp = theta.copy()
        tm = theta.copy()
        tp[j] += eps
        tm[j] -= eps
        fp, _ = _gls_reml_nll_and_grad(tp, dv, y, M, None)
        fm, _ = _gls_reml_nll_and_grad(tm, dv, y, M, None)
        g_num[j] = (fp - fm) / (2.0 * eps)
    np.testing.assert_allclose(g_ana, g_num, rtol=1e-4, atol=1e-5)


def test_two_line_deblending_separates_so2_from_ph3():
    v = np.linspace(-60.0, 60.0, 220)
    rng = np.random.default_rng(123)
    # Pure SO2 injection (0 PH3, 2.0e-4 SO2 at +1.33 km/s)
    y = -2.0e-4 * voigt_profile(v, SO2_OFFSET_KMS, 3.0, 0.5) + rng.normal(0, 5e-6, len(v))
    r = fit_fourier_profile(v, y, v0=0.0, fwhm_kms=5.0, extra_lines=[(SO2_OFFSET_KMS, 3.0, 0.5)])
    assert abs(r["A_hat"]) < 3.0e-5, f"PH3 leakage too large: {r['A_hat']}"
    so2_res = r["extra_lines"][0]
    assert abs(so2_res["A_hat"] - 2.0e-4) < 2.5e-5, f"SO2 not recovered: {so2_res}"
    assert so2_res["corr_with_primary"] < -0.3  # PH3 and SO2 are negatively correlated (blended)


def test_poly_masked_runs_and_returns_expected_keys():
    v = np.linspace(-60.0, 60.0, 220)
    syn = generate_synthetic_spectrum(v, np.random.default_rng(7), ph3_depth=0.0)
    r = fit_poly_masked(v, syn["y"], degree=12)
    assert np.isfinite(r["snr"])
    assert np.isfinite(r["A_hat"])


def test_regression_continuum_subtracted_cube_normalization(tmp_path):
    """Regression test: ALMA uvcontsub line cubes have median(s_disk) ~ 0 (possibly negative).

    Dividing by median(s_disk) flips sign and blows up l:c by ~1000x; must divide by sum(I_cont[mask]).
    """
    from venus_ph3.io import extract_alma_disk_spectrum

    def _write_minimal_fits(path, arr, extra_cards=None):
        arr = np.asarray(arr, dtype=">f4")
        dims = list(reversed(arr.shape))
        cards = [
            f"{'SIMPLE':8s}= {'T':>20s}",
            f"{'BITPIX':8s}= {-32:20d}",
            f"{'NAXIS':8s}= {len(dims):20d}",
        ]
        for i, d in enumerate(dims, 1):
            cards.append(f"{f'NAXIS{i}':8s}= {d:20d}")
        if extra_cards:
            cards.extend(extra_cards)
        cards.append("END")
        hdr = "".join(c.ljust(80) for c in cards).encode("ascii")
        pad = (2880 - (len(hdr) % 2880)) % 2880
        data = arr.tobytes()
        dpad = (2880 - (len(data) % 2880)) % 2880
        path.write_bytes(hdr + b" " * pad + data + b"\x00" * dpad)

    ny, nx, nc = 10, 10, 40
    cont = np.zeros((1, 1, ny, nx), dtype=np.float32)
    cont[0, 0, 2:8, 2:8] = 10.0  # 36 disk pixels -> s_cont_disk = 360.0
    cube = np.zeros((1, nc, ny, nx), dtype=np.float32)
    # Slight negative baseline offset (-0.01 per pixel -> -0.36 total) + absorption dip of -0.002*10 at ch 20
    cube[0, :, 2:8, 2:8] = -0.01
    cube[0, 19:22, 2:8, 2:8] -= 0.02

    cont_p = tmp_path / "cont.fits"
    cube_p = tmp_path / "cube.fits"
    _write_minimal_fits(cont_p, cont)
    _write_minimal_fits(
        cube_p,
        cube,
        extra_cards=[
            f"{'CRVAL3':8s}= {2.6695e11:20.10E}",
            f"{'CDELT3':8s}= {-5.0e5:20.10E}",
            f"{'CRPIX3':8s}= {1.0:20.10E}",
        ],
    )
    sp = extract_alma_disk_spectrum(cube_p, cont_p, rest_freq_ghz=266.944513, trim_edge_channels=0)
    assert sp["is_cont_sub"] is True
    assert np.isclose(sp["cont_level"], 360.0)
    # Peak absorption dip should be negative in l:c at ~ -0.003 (NOT +200!)
    assert -0.005 < float(np.min(sp["lc"])) < -0.002


def test_regression_real_oob_null_has_no_splice_discontinuity():
    """Regression test: real OOB null must never splice left & right wings across a jump."""
    from venus_ph3.synthetic import make_scrambled_real_null

    v = np.linspace(-63.0, 63.0, 230)
    # Left wing sits at -2e-4, right wing sits at +2e-4 (4e-4 jump across blinded gap)
    w_left = -2e-4 + 1e-5 * np.sin(np.linspace(0, 4, 79))
    w_right = +2e-4 + 1e-5 * np.cos(np.linspace(0, 4, 79))
    rng = np.random.default_rng(1234)
    for mode in ["circular_shift", "phase_randomized"]:
        null_y = make_scrambled_real_null(v, (w_left, w_right), rng, mode=mode)
        max_step = float(np.max(np.abs(np.diff(null_y))))
        assert max_step < 5e-5, f"{mode} had splice discontinuity jump {max_step:.2e}"


def test_regression_fits_string_with_slash_parsing():
    """M1 regression test: quoted FITS string values containing '/' (e.g. 'Jy/beam') must not be truncated."""
    from venus_ph3.io import _parse_fits_card_value

    card = "BUNIT   = 'Jy/beam '           /Brightness (pixel) unit                         "
    assert _parse_fits_card_value(card) == "Jy/beam"


def test_regression_beams_bintable_area_correction(tmp_path):
    """M1 regression test: per-channel CASAMBM BEAMS BINTABLE must scale l:c by Omega_cont / Omega_line(ch)."""
    import struct
    from venus_ph3.io import extract_alma_disk_spectrum, read_fits_beams_arcsec

    def _pad2880(b: bytes, fill: bytes) -> bytes:
        rem = len(b) % 2880
        return b if rem == 0 else b + fill * (2880 - rem)

    def _hdr_bytes(cards):
        return _pad2880("".join(c.ljust(80) for c in cards).encode("ascii"), b" ")

    ny, nx, nc = 8, 8, 12
    # Continuum: BMAJ=1.0" (1/3600 deg), BMIN=0.8" (0.8/3600 deg) -> Omega_cont = 0.80 arcsec^2
    cont = np.zeros((1, 1, ny, nx), dtype=">f4")
    cont[0, 0, 2:6, 2:6] = 10.0
    cont_cards = [
        "SIMPLE  =                    T",
        "BITPIX  =                  -32",
        "NAXIS   =                    4",
        f"NAXIS1  = {nx:20d}",
        f"NAXIS2  = {ny:20d}",
        "NAXIS3  =                    1",
        "NAXIS4  =                    1",
        f"BMAJ    = {1.0/3600.0:20.12E}",
        f"BMIN    = {0.8/3600.0:20.12E}",
        "BUNIT   = 'Jy/beam '           /Brightness unit",
        "END",
    ]
    cont_p = tmp_path / "cont_beam.fits"
    cont_p.write_bytes(_hdr_bytes(cont_cards) + _pad2880(cont.tobytes(), b"\x00"))

    # Cube: uvcontsub with uniform -0.01 per disk pixel, BEAMS BINTABLE with 1.25" x 1.0" -> Omega_line = 1.25
    # Exact beam area ratio = 0.80 / 1.25 = 0.64 -> lc = (-0.01 / 10.0) * 0.64 = -0.00064
    cube = np.zeros((1, nc, ny, nx), dtype=">f4")
    cube[0, :, 2:6, 2:6] = -0.01
    cube_cards = [
        "SIMPLE  =                    T",
        "BITPIX  =                  -32",
        "NAXIS   =                    4",
        f"NAXIS1  = {nx:20d}",
        f"NAXIS2  = {ny:20d}",
        f"NAXIS3  = {nc:20d}",
        "NAXIS4  =                    1",
        f"CRVAL3  = {2.6695e11:20.10E}",
        f"CDELT3  = {-5.0e5:20.10E}",
        f"CRPIX3  = {1.0:20.10E}",
        "CASAMBM =                    T",
        "END",
    ]
    beam_cards = [
        "XTENSION= 'BINTABLE'",
        "BITPIX  =                    8",
        "NAXIS   =                    2",
        "NAXIS1  =                   20",
        f"NAXIS2  = {nc:20d}",
        "PCOUNT  =                    0",
        "GCOUNT  =                    1",
        "TFIELDS =                    5",
        "EXTNAME = 'BEAMS   '",
        f"NCHAN   = {nc:20d}",
        "NPOL    =                    1",
        "END",
    ]
    beam_rows = b"".join(struct.pack(">fffii", 1.25, 1.0, 0.0, ch, 0) for ch in range(nc))
    cube_p = tmp_path / "cube_beam.fits"
    cube_p.write_bytes(
        _hdr_bytes(cube_cards)
        + _pad2880(cube.tobytes(), b"\x00")
        + _hdr_bytes(beam_cards)
        + _pad2880(beam_rows, b"\x00")
    )

    bmaj, bmin = read_fits_beams_arcsec(cube_p)
    assert np.allclose(bmaj, 1.25) and np.allclose(bmin, 1.0)
    sp = extract_alma_disk_spectrum(cube_p, cont_p, rest_freq_ghz=266.944513, trim_edge_channels=0)
    assert np.isclose(sp["beam_area_ratio_median"], 0.64, rtol=1e-6)
    assert np.allclose(sp["lc"], -0.00064, rtol=1e-5)


def test_so2_rt_roundtrip_and_unit_scale():
    """M2 regression test: SO2 ppb conversion uses SO2_LC_PER_PPB_AT_3KMS (1.5e-6), not PH3 scaling."""
    assert np.isclose(lc_to_ppb_so2(3.458e-4, 3.0), 230.5333, rtol=1e-3)
    for ppb in [10.0, 100.0, 250.0]:
        for fwhm in [2.0, 3.0, 5.0]:
            assert np.isclose(lc_to_ppb_so2(ppb_to_lc_so2(ppb, fwhm), fwhm), ppb, rtol=1e-12)
