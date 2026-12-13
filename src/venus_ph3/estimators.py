"""Three genuinely independent spectral continuum+line estimators for Venus PH3/SO2."""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

from .line_models import voigt_profile


def _scale_u(v: np.ndarray) -> np.ndarray:
    vmin, vmax = float(np.min(v)), float(np.max(v))
    if vmax <= vmin:
        return np.zeros_like(v, dtype=np.float64)
    return 2.0 * (v - vmin) / (vmax - vmin) - 1.0


def _build_line_columns(
    v: np.ndarray,
    v0: float,
    fwhm_kms: float,
    lorentz_frac: float,
    extra_lines: Optional[Sequence[Tuple[float, float, float]]] = None,
) -> np.ndarray:
    """Build absorption line design matrix with negative unit-peak Voigt profiles."""
    cols = [-voigt_profile(v, v0, fwhm_kms, lorentz_frac)]
    if extra_lines:
        for ev0, efwhm, elor in extra_lines:
            cols.append(-voigt_profile(v, ev0, efwhm, elor))
    return np.column_stack(cols)


def fit_poly_line(
    v: np.ndarray,
    y: np.ndarray,
    v0: float = 0.0,
    fwhm_kms: float = 5.0,
    degree: int = 3,
    lorentz_frac: float = 0.7,
    yerr: Optional[np.ndarray] = None,
    extra_lines: Optional[Sequence[Tuple[float, float, float]]] = None,
) -> Dict[str, object]:
    """Estimator 1: Joint Chebyshev polynomial baseline (degree N) + Voigt absorption line(s)."""
    v = np.asarray(v, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n = len(v)
    u = _scale_u(v)
    B = chebvander(u, degree)  # (n, degree+1)
    L = _build_line_columns(v, v0, fwhm_kms, lorentz_frac, extra_lines)
    n_lines = L.shape[1]
    X = np.hstack([B, L])
    p = X.shape[1]
    if n <= p:
        raise ValueError(f"Insufficient channels ({n}) for degree={degree} and {n_lines} line(s)")

    if yerr is not None:
        w = 1.0 / np.asarray(yerr, dtype=np.float64) ** 2
    else:
        w = np.ones(n, dtype=np.float64)

    # Full model WLS
    Xw = X * w[:, None]
    XtWX = X.T @ Xw
    XtWy = Xw.T @ y
    cov_raw = np.linalg.pinv(XtWX)
    beta = cov_raw @ XtWy
    resid = y - X @ beta
    chi2_alt = float(np.sum(w * resid**2))
    dof = n - p
    chi2_red = chi2_alt / dof

    # Scale variance: if yerr is None, use empirical s^2; if yerr given, protect against underestimated yerr
    scale = chi2_red if yerr is None else max(1.0, chi2_red)
    cov = cov_raw * scale

    # Null model (baseline only, no lines)
    Bw = B * w[:, None]
    beta0 = np.linalg.pinv(B.T @ Bw) @ (Bw.T @ y)
    resid0 = y - B @ beta0
    chi2_null = float(np.sum(w * resid0**2))
    delta_chi2 = max(0.0, (chi2_null - chi2_alt) / scale)

    idx_line0 = degree + 1
    A_hat = float(beta[idx_line0])
    se_A = float(np.sqrt(max(cov[idx_line0, idx_line0], 1e-30)))
    snr = A_hat / se_A

    out: Dict[str, object] = {
        "estimator": f"poly_line_N{degree}",
        "degree": degree,
        "A_hat": A_hat,
        "se_A": se_A,
        "snr": float(snr),
        "delta_chi2": float(delta_chi2),
        "chi2_red": float(chi2_red),
        "rms_resid": float(np.std(resid, ddof=1)),
        "ul95": float(max(0.0, A_hat) + 1.6448536 * se_A),
        "baseline": B @ beta[: degree + 1],
        "model": X @ beta,
    }
    if n_lines > 1:
        extra_res = []
        for j in range(1, n_lines):
            idx_j = degree + 1 + j
            Aj = float(beta[idx_j])
            sej = float(np.sqrt(max(cov[idx_j, idx_j], 1e-30)))
            rho = float(cov[idx_line0, idx_j] / max(se_A * sej, 1e-30))
            extra_res.append({"A_hat": Aj, "se_A": sej, "snr": float(Aj / sej), "corr_with_primary": rho})
        out["extra_lines"] = extra_res
    return out


def fit_poly_masked(
    v: np.ndarray,
    y: np.ndarray,
    v0: float = 0.0,
    fwhm_kms: float = 5.0,
    degree: int = 12,
    mask_halfwidth_kms: float = 7.5,
    lorentz_frac: float = 0.7,
) -> Dict[str, object]:
    """Two-stage masked polynomial baseline subtraction (reproducing Greaves+2020 / Snellen+2020).

    Fits degree-N Chebyshev polynomial strictly outside |v - v0| < mask_halfwidth_kms,
    extrapolates across the masked window, subtracts, and scores line depth against outer RMS.
    """
    v = np.asarray(v, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    u = _scale_u(v)
    B = chebvander(u, degree)
    out_mask = np.abs(v - v0) >= mask_halfwidth_kms
    if np.sum(out_mask) <= degree + 2:
        raise ValueError(f"Too few unmasked channels ({np.sum(out_mask)}) for degree={degree}")

    B_out = B[out_mask]
    y_out = y[out_mask]
    c_poly, _, _, _ = np.linalg.lstsq(B_out, y_out, rcond=None)
    baseline = B @ c_poly
    resid = y - baseline

    phi = voigt_profile(v, v0, fwhm_kms, lorentz_frac)
    phi_norm2 = float(np.sum(phi**2))
    # Matched-filter absorption amplitude (positive = absorption dip)
    A_hat = float(-np.sum(phi * resid) / phi_norm2)
    rms_out = float(np.std(resid[out_mask], ddof=1))
    se_naive = rms_out / np.sqrt(phi_norm2)
    snr_naive = A_hat / max(se_naive, 1e-30)

    return {
        "estimator": f"poly_masked_N{degree}",
        "degree": degree,
        "A_hat": A_hat,
        "se_A": float(se_naive),
        "snr": float(snr_naive),
        "rms_out": rms_out,
        "ul95": float(max(0.0, A_hat) + 1.6448536 * se_naive),
        "baseline": baseline,
        "resid": resid,
    }


def _gp_kernel(
    dv: np.ndarray,
    a_se: float,
    ell_se: float,
    a_qp: float,
    ell_qp: float,
    p_rip: float,
    sigma_n: float,
    yerr: Optional[np.ndarray] = None,
) -> np.ndarray:
    K = (a_se**2) * np.exp(-0.5 * (dv / ell_se) ** 2)
    K += (a_qp**2) * np.exp(-0.5 * (dv / ell_qp) ** 2) * np.cos(2.0 * np.pi * dv / p_rip)
    diag_add = sigma_n**2 + 1e-18
    if yerr is not None:
        K[np.diag_indices_from(K)] += diag_add + yerr**2
    else:
        K[np.diag_indices_from(K)] += diag_add
    return K


def _gls_reml_nll_and_grad(
    theta: np.ndarray,
    dv: np.ndarray,
    y: np.ndarray,
    M: np.ndarray,
    yerr: Optional[np.ndarray],
) -> Tuple[float, np.ndarray]:
    """Exact REML negative log-likelihood and analytical gradient wrt log-hyperparameters."""
    a_se, ell_se, a_qp, ell_qp, p_rip, sigma_n = np.exp(theta)
    dv2 = dv * dv
    E_se = np.exp(-0.5 * dv2 / (ell_se * ell_se))
    E_qp = np.exp(-0.5 * dv2 / (ell_qp * ell_qp))
    ang = (2.0 * np.pi / p_rip) * dv
    C_qp = np.cos(ang)
    S_qp = np.sin(ang)

    K_se = (a_se * a_se) * E_se
    K_qp = (a_qp * a_qp) * E_qp * C_qp
    K = K_se + K_qp
    diag_add = sigma_n * sigma_n + 1e-18
    if yerr is not None:
        K[np.diag_indices_from(K)] += diag_add + yerr * yerr
    else:
        K[np.diag_indices_from(K)] += diag_add

    try:
        c, lower = cho_factor(K, lower=True, check_finite=False)
    except np.linalg.LinAlgError:
        return 1e30, np.zeros(6, dtype=np.float64)

    n = len(y)
    logdet_K = 2.0 * float(np.sum(np.log(np.diag(c))))
    Kinv_y = cho_solve((c, lower), y, check_finite=False)
    Kinv_M = cho_solve((c, lower), M, check_finite=False)
    Mt_Kinv_M = M.T @ Kinv_M
    try:
        cm, lower_m = cho_factor(Mt_Kinv_M, lower=True, check_finite=False)
    except np.linalg.LinAlgError:
        return 1e30, np.zeros(6, dtype=np.float64)

    logdet_M = 2.0 * float(np.sum(np.log(np.diag(cm))))
    beta = cho_solve((cm, lower_m), M.T @ Kinv_y, check_finite=False)
    r = y - M @ beta
    Py = cho_solve((c, lower), r, check_finite=False)  # equals P @ y
    quad = float(r @ Py)
    nll = 0.5 * (quad + logdet_K + logdet_M)

    # Exact projection matrix P = K^{-1} - K^{-1} M (M^T K^{-1} M)^{-1} M^T K^{-1}
    Kinv = cho_solve((c, lower), np.eye(n, dtype=np.float64), check_finite=False)
    Minv_MtKinv = cho_solve((cm, lower_m), Kinv_M.T, check_finite=False)
    P = Kinv - Kinv_M @ Minv_MtKinv
    Q = P - np.outer(Py, Py)  # d(nll)/d(theta_j) = 0.5 * sum(Q * dK/dtheta_j)

    # Derivatives dK/d(log param) = param * dK/d(param)
    g0 = 0.5 * float(np.sum(Q * (2.0 * K_se)))
    g1 = 0.5 * float(np.sum(Q * (K_se * (dv2 / (ell_se * ell_se)))))
    g2 = 0.5 * float(np.sum(Q * (2.0 * K_qp)))
    g3 = 0.5 * float(np.sum(Q * (K_qp * (dv2 / (ell_qp * ell_qp)))))
    g4 = 0.5 * float(np.sum(Q * ((a_qp * a_qp) * E_qp * S_qp * ang)))
    g5 = 0.5 * float(np.sum(np.diag(Q)) * (2.0 * sigma_n * sigma_n))
    return nll, np.array([g0, g1, g2, g3, g4, g5], dtype=np.float64)


def fit_gp_line(
    v: np.ndarray,
    y: np.ndarray,
    v0: float = 0.0,
    fwhm_kms: float = 5.0,
    lorentz_frac: float = 0.7,
    yerr: Optional[np.ndarray] = None,
    extra_lines: Optional[Sequence[Tuple[float, float, float]]] = None,
    ell_min_kms: float = 12.0,
    p_rip_min_kms: float = 15.0,
    fast_mode: bool = False,
) -> Dict[str, object]:
    """Estimator 2: Gaussian Process non-parametric continuum + quasi-periodic ripple + Voigt line.

    Uses exact REML hyperparameter optimization (with analytical gradients) and closed-form GLS.
    """
    v = np.asarray(v, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n = len(v)
    dv = v[:, None] - v[None, :]
    L = _build_line_columns(v, v0, fwhm_kms, lorentz_frac, extra_lines)
    n_lines = L.shape[1]
    M = np.column_stack([np.ones(n, dtype=np.float64), L])

    y_std = max(float(np.std(y)), 1e-6)
    diff_std = max(float(np.std(np.diff(y))) / np.sqrt(2.0), 1e-7)
    y_span = max(float(np.max(v) - np.min(v)), 20.0)

    bounds = [
        (np.log(1e-8), np.log(5.0 * y_std)),           # log a_se
        (np.log(ell_min_kms), np.log(2.5 * y_span)),   # log ell_se
        (np.log(1e-8), np.log(5.0 * y_std)),           # log a_qp
        (np.log(ell_min_kms), np.log(4.0 * y_span)),   # log ell_qp
        (np.log(p_rip_min_kms), np.log(1.5 * y_span)), # log P_rip
        (np.log(max(diff_std * 0.1, 1e-8)), np.log(3.0 * y_std)),  # log sigma_n
    ]

    p_starts = [28.0] if fast_mode else [20.0, 35.0, 55.0]
    best_res = None
    for p0 in p_starts:
        p0_clamped = float(np.clip(p0, p_rip_min_kms * 1.05, 1.4 * y_span))
        x0 = np.log([0.5 * y_std, max(25.0, ell_min_kms * 1.2), 0.5 * y_std, max(40.0, ell_min_kms * 1.5), p0_clamped, diff_std])
        res = minimize(
            _gls_reml_nll_and_grad,
            x0,
            args=(dv, y, M, yerr),
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={"maxiter": 15, "ftol": 1e-4, "gtol": 1e-2} if fast_mode else {"maxiter": 100},
        )
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    a_se, ell_se, a_qp, ell_qp, p_rip, sigma_n = np.exp(best_res.x)
    K = _gp_kernel(dv, a_se, ell_se, a_qp, ell_qp, p_rip, sigma_n, yerr)
    c, lower = cho_factor(K, lower=True, check_finite=False)
    Kinv_y = cho_solve((c, lower), y, check_finite=False)
    Kinv_M = cho_solve((c, lower), M, check_finite=False)
    cov = np.linalg.pinv(M.T @ Kinv_M)
    beta = cov @ (M.T @ Kinv_y)

    # Profile log-likelihood ratio at learned GP covariance (H1 vs H0: A=0)
    r1 = y - M @ beta
    quad1 = float(r1 @ cho_solve((c, lower), r1, check_finite=False))
    M0 = np.ones((n, 1), dtype=np.float64)
    Kinv_M0 = cho_solve((c, lower), M0, check_finite=False)
    beta0 = np.linalg.pinv(M0.T @ Kinv_M0) @ (M0.T @ Kinv_y)
    r0 = y - M0 @ beta0
    quad0 = float(r0 @ cho_solve((c, lower), r0, check_finite=False))
    two_dlnl = max(0.0, quad0 - quad1)

    A_hat = float(beta[1])
    se_A = float(np.sqrt(max(cov[1, 1], 1e-30)))
    snr = A_hat / se_A

    # Posterior mean of GP continuum baseline
    K_cont = _gp_kernel(dv, a_se, ell_se, a_qp, ell_qp, p_rip, 0.0, None)
    gp_baseline = float(beta[0]) + K_cont @ cho_solve((c, lower), r1, check_finite=False)

    out: Dict[str, object] = {
        "estimator": "gp_line",
        "A_hat": A_hat,
        "se_A": se_A,
        "snr": float(snr),
        "two_delta_lnL": float(two_dlnl),
        "ul95": float(max(0.0, A_hat) + 1.6448536 * se_A),
        "hyperparams": {
            "a_se": float(a_se),
            "ell_se": float(ell_se),
            "a_qp": float(a_qp),
            "ell_qp": float(ell_qp),
            "p_rip": float(p_rip),
            "sigma_n": float(sigma_n),
        },
        "baseline": gp_baseline,
        "model": gp_baseline + L @ beta[1:],
    }
    if n_lines > 1:
        extra_res = []
        for j in range(1, n_lines):
            Aj = float(beta[1 + j])
            sej = float(np.sqrt(max(cov[1 + j, 1 + j], 1e-30)))
            rho = float(cov[1, 1 + j] / max(se_A * sej, 1e-30))
            extra_res.append({"A_hat": Aj, "se_A": sej, "snr": float(Aj / sej), "corr_with_primary": rho})
        out["extra_lines"] = extra_res
    return out


def fit_fourier_profile(
    v: np.ndarray,
    y: np.ndarray,
    v0: float = 0.0,
    fwhm_kms: float = 5.0,
    lorentz_frac: float = 0.7,
    yerr: Optional[np.ndarray] = None,
    extra_lines: Optional[Sequence[Tuple[float, float, float]]] = None,
    p_min_kms: float = 18.0,
) -> Dict[str, object]:
    """Estimator 3: Matched-filter Fourier-ripple-marginalized profile likelihood.

    Models continuum as unpenalized quadratic trend [1, u, u^2] plus discrete standing-wave
    Fourier modes (periods P_m >= p_min_kms) with REML-calibrated Gaussian prior variance tau^2.
    """
    v = np.asarray(v, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n = len(v)
    u = _scale_u(v)
    v_span = max(float(np.max(v) - np.min(v)), 20.0)

    # Discrete Fourier standing-wave bank from P_max = 1.5 * v_span down to p_min_kms
    f_fund = 1.0 / (1.5 * v_span)
    f_max = 1.0 / p_min_kms
    k_max = max(1, int(np.floor(f_max / f_fund)))
    freqs = np.arange(1, k_max + 1, dtype=np.float64) * f_fund
    phase = 2.0 * np.pi * v[:, None] * freqs[None, :]
    F = np.hstack([np.cos(phase), np.sin(phase)])  # (n, m_f), m_f = 2*k_max
    m_f = F.shape[1]

    U_trend = np.column_stack([np.ones(n), u, u**2])
    L = _build_line_columns(v, v0, fwhm_kms, lorentz_frac, extra_lines)
    n_lines = L.shape[1]
    M = np.hstack([U_trend, L])

    y_std = max(float(np.std(y)), 1e-6)
    diff_std = max(float(np.std(np.diff(y))) / np.sqrt(2.0), 1e-7)
    yerr2 = np.asarray(yerr, dtype=np.float64) ** 2 if yerr is not None else np.zeros(n, dtype=np.float64)
    eye_mf = np.eye(m_f, dtype=np.float64)

    def _woodbury_solve(sigma_n: float, tau: float, B_rhs: np.ndarray):
        """Exact C^{-1} B_rhs and log|C| for C = diag(d) + tau^2 F F^T via O(m_f^3) Woodbury."""
        d = sigma_n**2 + 1e-18 + yerr2
        inv_d = 1.0 / d
        inv_d_F = F * inv_d[:, None]
        # Capacitance matrix A = I + tau^2 F^T D^{-1} F  (m_f x m_f)
        A_cap = eye_mf + (tau**2) * (F.T @ inv_d_F)
        c_cap, low_cap = cho_factor(A_cap, lower=True, check_finite=False)
        logdet_C = float(np.sum(np.log(d))) + 2.0 * float(np.sum(np.log(np.diag(c_cap))))
        inv_d_B = B_rhs * inv_d[:, None] if B_rhs.ndim == 2 else B_rhs * inv_d
        Ft_invd_B = F.T @ inv_d_B
        tmp = cho_solve((c_cap, low_cap), Ft_invd_B, check_finite=False)
        Cinv_B = inv_d_B - (tau**2) * (inv_d_F @ tmp)
        return Cinv_B, logdet_C

    def reml_nll(params: np.ndarray) -> float:
        sigma_n, tau = np.exp(params)
        try:
            Cinv_y, logdet_C = _woodbury_solve(sigma_n, tau, y)
            Cinv_M, _ = _woodbury_solve(sigma_n, tau, M)
        except np.linalg.LinAlgError:
            return 1e30
        Mt_Cinv_M = M.T @ Cinv_M
        try:
            cm, lower_m = cho_factor(Mt_Cinv_M, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return 1e30
        logdet_M = 2.0 * float(np.sum(np.log(np.diag(cm))))
        beta = cho_solve((cm, lower_m), M.T @ Cinv_y, check_finite=False)
        r = y - M @ beta
        Cinv_r = Cinv_y - Cinv_M @ beta
        quad = float(r @ Cinv_r)
        return 0.5 * (quad + logdet_C + logdet_M)

    bounds = [
        (np.log(max(diff_std * 0.1, 1e-8)), np.log(3.0 * y_std)),
        (np.log(1e-8), np.log(5.0 * y_std)),
    ]
    res = minimize(
        reml_nll,
        np.log([diff_std, 0.3 * y_std]),
        method="L-BFGS-B",
        bounds=bounds,
    )
    sigma_n, tau = np.exp(res.x)
    Cinv_y, _ = _woodbury_solve(sigma_n, tau, y)
    Cinv_M, _ = _woodbury_solve(sigma_n, tau, M)
    cov = np.linalg.pinv(M.T @ Cinv_M)
    beta = cov @ (M.T @ Cinv_y)

    r1 = y - M @ beta
    Cinv_r1 = Cinv_y - Cinv_M @ beta
    quad1 = float(r1 @ Cinv_r1)
    Cinv_U = Cinv_M[:, :3]
    beta0 = np.linalg.pinv(U_trend.T @ Cinv_U) @ (U_trend.T @ Cinv_y)
    r0 = y - U_trend @ beta0
    Cinv_r0 = Cinv_y - Cinv_U @ beta0
    quad0 = float(r0 @ Cinv_r0)
    two_dlnl = max(0.0, quad0 - quad1)

    idx_line0 = 3
    A_hat = float(beta[idx_line0])
    se_A = float(np.sqrt(max(cov[idx_line0, idx_line0], 1e-30)))
    snr = A_hat / se_A

    # Posterior mean of Fourier ripple baseline: tau^2 F (F^T C^{-1} r1)
    fourier_rip = (tau**2) * (F @ (F.T @ Cinv_r1))
    baseline = U_trend @ beta[:3] + fourier_rip

    out: Dict[str, object] = {
        "estimator": "fourier_profile",
        "A_hat": A_hat,
        "se_A": se_A,
        "snr": float(snr),
        "two_delta_lnL": float(two_dlnl),
        "ul95": float(max(0.0, A_hat) + 1.6448536 * se_A),
        "n_fourier_modes": int(k_max),
        "hyperparams": {"sigma_n": float(sigma_n), "tau_ripple": float(tau), "p_min_kms": float(p_min_kms)},
        "baseline": baseline,
        "model": baseline + L @ beta[3:],
    }
    if n_lines > 1:
        extra_res = []
        for j in range(1, n_lines):
            Aj = float(beta[idx_line0 + j])
            sej = float(np.sqrt(max(cov[idx_line0 + j, idx_line0 + j], 1e-30)))
            rho = float(cov[idx_line0, idx_line0 + j] / max(se_A * sej, 1e-30))
            extra_res.append({"A_hat": Aj, "se_A": sej, "snr": float(Aj / sej), "corr_with_primary": rho})
        out["extra_lines"] = extra_res
    return out
