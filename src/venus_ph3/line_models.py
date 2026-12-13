"""Molecular line catalog constants, exact Voigt profiles, and RT abundance scaling."""
from __future__ import annotations

import numpy as np
from scipy.special import wofz

C_KMS = 299792.458

# JPL Molecular Spectroscopy Catalog rest frequencies (GHz)
PH3_FREQ_GHZ = 266.944513
SO2_FREQ_GHZ = 266.943329
HDO_FREQ_GHZ = 266.161070

# Exact radio velocity of SO2 30(9,21)-31(8,24) relative to PH3 J=1-0 (km/s)
SO2_OFFSET_KMS = C_KMS * (PH3_FREQ_GHZ - SO2_FREQ_GHZ) / PH3_FREQ_GHZ  # +1.32964 km/s

# Benchmark radiative-transfer conversion factor (Greaves+2020 / Villanueva+2021):
# 1 ppb PH3 in Venus cloud deck (FWHM ~ 5 km/s) <-> 1.25e-5 peak l:c depth (20 ppb <-> 2.5e-4)
PH3_LC_PER_PPB_AT_5KMS = 1.25e-5
# Benchmark mesospheric SO2 (FWHM ~ 3 km/s): 100 ppb SO2 <-> 1.5e-4 peak l:c depth
SO2_LC_PER_PPB_AT_3KMS = 1.5e-6


def voigt_profile(
    v_kms: np.ndarray,
    v0_kms: float = 0.0,
    fwhm_kms: float = 5.0,
    lorentz_frac: float = 0.7,
) -> np.ndarray:
    """Unit-peak Voigt line profile with exact FWHM = fwhm_kms.

    Parameters
    ----------
    v_kms : velocity grid (km/s)
    v0_kms : line center velocity (km/s)
    fwhm_kms : full width at half maximum (km/s), > 0
    lorentz_frac : fraction of FWHM from Lorentzian broadening in [0, 1]
                   (0 = pure Gaussian, 1 = pure Lorentzian, 0.7 = Venus cloud-deck Voigt)
    """
    if fwhm_kms <= 0:
        raise ValueError("fwhm_kms must be positive")
    if not (0.0 <= lorentz_frac <= 1.0):
        raise ValueError("lorentz_frac must be in [0, 1]")

    dv = np.asarray(v_kms, dtype=np.float64) - v0_kms
    if lorentz_frac == 0.0:
        sigma = fwhm_kms / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        return np.exp(-0.5 * (dv / sigma) ** 2)
    if lorentz_frac == 1.0:
        gamma = 0.5 * fwhm_kms
        return 1.0 / (1.0 + (dv / gamma) ** 2)

    # Olivero & Longbothum (1977) exact inversion for Voigt FWHM:
    # f_V = 0.5346 * f_L + sqrt(0.2166 * f_L^2 + f_G^2)
    # Parameterize f_L = r * f_V, solve for f_G = sqrt((1 - 0.5346*r)^2 - 0.2166*r^2) * f_V
    r = lorentz_frac
    f_l = r * fwhm_kms
    radicand = (1.0 - 0.5346 * r) ** 2 - 0.2166 * r * r
    f_g = np.sqrt(max(radicand, 1e-12)) * fwhm_kms
    gamma = 0.5 * f_l
    sigma = f_g / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    z = (dv + 1j * gamma) / (sigma * np.sqrt(2.0))
    z0 = (1j * gamma) / (sigma * np.sqrt(2.0))
    prof = np.real(wofz(z)) / np.real(wofz(z0))
    return prof


def lc_to_ppb_ph3(lc_depth: float, fwhm_kms: float = 5.0) -> float:
    """Convert peak l:c absorption depth to approximate Venus cloud-deck PH3 ppb."""
    # Scale by integrated equivalent width relative to nominal 5 km/s line
    return float(lc_depth / PH3_LC_PER_PPB_AT_5KMS * (fwhm_kms / 5.0))


def ppb_to_lc_ph3(ppb: float, fwhm_kms: float = 5.0) -> float:
    """Convert Venus cloud-deck PH3 ppb to approximate peak l:c absorption depth."""
    return float(ppb * PH3_LC_PER_PPB_AT_5KMS * (5.0 / fwhm_kms))


def lc_to_ppb_so2(lc_depth: float, fwhm_kms: float = 3.0) -> float:
    """Convert peak l:c absorption depth to approximate Venus mesospheric SO2 ppb."""
    return float(lc_depth / SO2_LC_PER_PPB_AT_3KMS * (fwhm_kms / 3.0))


def ppb_to_lc_so2(ppb: float, fwhm_kms: float = 3.0) -> float:
    """Convert Venus mesospheric SO2 ppb to approximate peak l:c absorption depth."""
    return float(ppb * SO2_LC_PER_PPB_AT_3KMS * (3.0 / fwhm_kms))
