"""Synthetic Venus spectrum generator for null & planted-injection control swarms."""
from __future__ import annotations

from typing import Dict, Optional

import numpy as np

from .line_models import SO2_OFFSET_KMS, voigt_profile


def generate_synthetic_spectrum(
    v_kms: np.ndarray,
    rng: np.random.Generator,
    ph3_depth: float = 0.0,
    ph3_fwhm_kms: float = 5.0,
    so2_depth: float = 0.0,
    so2_fwhm_kms: float = 3.0,
    noise_sigma: float = 2.5e-5,
    ripple_amp_range: tuple[float, float] = (2.0e-5, 1.2e-4),
    ripple_period_range: tuple[float, float] = (18.0, 65.0),
    n_ripple_modes: int = 3,
    poly_trend_amp: float = 8.0e-5,
) -> Dict[str, np.ndarray | float]:
    """Generate a realistic synthetic Venus l:c spectrum with standing-wave ripples and optional PH3/SO2."""
    v = np.asarray(v_kms, dtype=np.float64)
    u = 2.0 * (v - v.min()) / (v.max() - v.min()) - 1.0

    # Smooth low-order bandpass curvature
    c0 = rng.normal(0.0, 0.2 * poly_trend_amp)
    c1 = rng.normal(0.0, poly_trend_amp)
    c2 = rng.normal(0.0, poly_trend_amp)
    baseline = c0 + c1 * u + c2 * (2.0 * u**2 - 1.0)

    # Multi-mode standing-wave baseline ripples
    for _ in range(n_ripple_modes):
        amp = rng.uniform(ripple_amp_range[0], ripple_amp_range[1]) / np.sqrt(n_ripple_modes)
        period = rng.uniform(ripple_period_range[0], ripple_period_range[1])
        phase = rng.uniform(0.0, 2.0 * np.pi)
        baseline = baseline + amp * np.sin(2.0 * np.pi * v / period + phase)

    signal = np.zeros_like(v)
    if ph3_depth != 0.0:
        signal -= ph3_depth * voigt_profile(v, 0.0, ph3_fwhm_kms, lorentz_frac=0.7)
    if so2_depth != 0.0:
        signal -= so2_depth * voigt_profile(v, SO2_OFFSET_KMS, so2_fwhm_kms, lorentz_frac=0.5)

    noise = rng.normal(0.0, noise_sigma, size=len(v))
    y = baseline + signal + noise
    return {
        "v_kms": v,
        "y": y,
        "baseline": baseline,
        "signal": signal,
        "noise": noise,
        "ph3_depth": ph3_depth,
        "so2_depth": so2_depth,
    }


def make_scrambled_real_null(
    v_grid: np.ndarray,
    oob_wings: tuple[np.ndarray, np.ndarray],
    rng: np.random.Generator,
    mode: str = "phase_randomized",
) -> np.ndarray:
    """Create a null spectrum from contiguous real out-of-band (|v| > 20 km/s) ALMA wings.

    Never splices left (v < -20) directly onto right (v > +20) across the blinded gap,
    preventing artificial step-function discontinuities. Uses symmetric reflection-padding
    on a randomly chosen contiguous wing to preserve exact local correlation & ripple PSD.
    """
    n = len(v_grid)
    w_left, w_right = oob_wings
    wing = np.asarray(w_left if rng.random() < 0.5 else w_right, dtype=np.float64)
    # Remove linear trend so reflection-padding has zero jump and smooth derivative
    x = np.linspace(-1.0, 1.0, len(wing))
    coef = np.polyfit(x, wing, 1)
    wing_detr = wing - np.polyval(coef, x)
    # Symmetric reflection creates a C0-continuous periodic sequence of length 2*len(wing)
    refl = np.concatenate([wing_detr, wing_detr[::-1]])
    if mode == "channel_scramble":
        return rng.choice(wing_detr, size=n, replace=True)
    if mode == "circular_shift":
        tiled = np.tile(refl, int(np.ceil(n / len(refl))) + 2)
        start = int(rng.integers(0, len(refl)))
        return tiled[start : start + n].copy()
    if mode == "phase_randomized":
        tiled = np.tile(refl, int(np.ceil(n / len(refl))) + 1)[:n]
        fft = np.fft.rfft(tiled)
        amps = np.abs(fft)
        phases = rng.uniform(0.0, 2.0 * np.pi, size=len(fft))
        phases[0] = 0.0
        if n % 2 == 0:
            phases[-1] = 0.0
        return np.fft.irfft(amps * np.exp(1j * phases), n=n)
    raise ValueError(f"Unknown null mode: {mode}")
