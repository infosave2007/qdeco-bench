"""2D quantum chaos ensembles, Wigner-surmise spacing ratios, and Spectral Form Factors.

Provides:
  - Integrable 2D continuum rectangle and tight-binding lattice (Poisson benchmark)
  - Desymmetrized 2D stadium cavity with smooth radial core and Peierls magnetic flux
    demonstrating clean Poisson -> GOE -> GUE transitions on Hermitian operators
  - Adjacent level-spacing ratio <r> statistics with standard errors (mean +/- stderr)
    and closed-form Atas et al. (2013) Wigner surmises
  - Polynomial spectral unfolding and Gaussian-filtered Spectral Form Factor (SFF)
    extracting dip, linear scrambling ramp slope, and Heisenberg plateau
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.linalg import eigvalsh

R_MEAN_POISSON = 2.0 * math.log(2.0) - 1.0  # ~0.38629
R_MEAN_GOE = 0.5307
R_MEAN_GUE = 0.5996


def wigner_surmise_r_pdf(r_vals: np.ndarray, ensemble: str) -> np.ndarray:
    """Closed-form Atas et al. (2013) level-spacing ratio density P(r) for r in [0, 1]."""
    r = np.asarray(r_vals, dtype=np.float64)
    key = ensemble.lower()
    if key == "poisson":
        return 2.0 / ((1.0 + r) ** 2)
    if key == "goe":
        return (27.0 / 4.0) * (r + r * r) / ((1.0 + r + r * r) ** 2.5)
    if key == "gue":
        return (81.0 * math.sqrt(3.0) / (2.0 * math.pi)) * ((r + r * r) ** 2) / ((1.0 + r + r * r) ** 4.0)
    raise ValueError(f"Unknown ensemble '{ensemble}'; expected 'poisson', 'goe', or 'gue'")


def spacing_ratios(
    evals: np.ndarray,
    lo_frac: float = 0.15,
    hi_frac: float = 0.85,
) -> np.ndarray:
    """Compute adjacent spacing ratios r_n = min(s_n, s_{n-1}) / max(s_n, s_{n-1})."""
    if not (0.0 <= lo_frac < hi_frac <= 1.0):
        raise ValueError("Require 0 <= lo_frac < hi_frac <= 1")
    e_sorted = np.sort(np.real(evals))
    n = len(e_sorted)
    sub = e_sorted[int(lo_frac * n) : int(hi_frac * n)]
    s = np.diff(sub)
    s_pos = s[s > 1.0e-11]
    return np.minimum(s_pos[:-1], s_pos[1:]) / np.maximum(s_pos[:-1], s_pos[1:])


def spacing_ratio_stats(
    evals: np.ndarray,
    lo_frac: float = 0.15,
    hi_frac: float = 0.85,
) -> dict[str, Any]:
    """Compute mean adjacent spacing ratio <r> and its standard error."""
    ratios = spacing_ratios(evals, lo_frac=lo_frac, hi_frac=hi_frac)
    n_r = len(ratios)
    if n_r == 0:
        raise ValueError("Insufficient positive level spacings to compute statistics")
    mean_r = float(np.mean(ratios))
    stderr_r = float(np.std(ratios, ddof=1) / math.sqrt(n_r)) if n_r > 1 else 0.0
    return {"mean": mean_r, "stderr": stderr_r, "n_ratios": int(n_r)}


def spacing_ratio_histogram(ratios: np.ndarray, n_bins: int = 12) -> dict[str, list[float]]:
    """Normalized histogram of adjacent level-spacing ratios on [0, 1]."""
    counts, edges = np.histogram(ratios, bins=np.linspace(0.0, 1.0, n_bins + 1), density=True)
    centers = 0.5 * (edges[:-1] + edges[1:])
    return {
        "r_centers": [float(x) for x in centers],
        "P_r": [float(y) for y in counts],
    }


def build_integrable_2d_continuum(
    aspect_ratio: float = 0.5 * math.pi,
    n_max: int = 32,
    max_levels: int = 600,
) -> np.ndarray:
    """Energy spectrum of an integrable 2D continuum rectangle with irrational aspect ratio."""
    if aspect_ratio <= 0.0 or n_max < 2 or max_levels < 1:
        raise ValueError("Invalid parameters for continuum spectrum")
    m_i = np.arange(1, n_max, dtype=np.float64)
    n_i = np.arange(1, n_max, dtype=np.float64)
    evals = np.sort((m_i[:, None] ** 2 + aspect_ratio * (n_i[None, :] ** 2)).ravel())
    return evals[:max_levels]


def build_integrable_2d_lattice(
    nx: int = 29,
    ny: int = 25,
    ty: float = 0.5 * math.pi,
) -> tuple[np.ndarray, float]:
    """Eigenvalues and Hermiticity error of an integrable 2D rectangle with incommensurate hopping."""
    if nx < 2 or ny < 2:
        raise ValueError("Lattice dimensions must be >= 2")
    n_sites = nx * ny
    tx = 1.0
    h = np.zeros((n_sites, n_sites), dtype=np.float64)
    for ix in range(nx):
        for iy in range(ny):
            idx = ix * ny + iy
            h[idx, idx] = 2.0 * (tx + ty)
            if ix + 1 < nx:
                jdx = (ix + 1) * ny + iy
                h[idx, jdx] = -tx
                h[jdx, idx] = -tx
            if iy + 1 < ny:
                jdx = ix * ny + (iy + 1)
                h[idx, jdx] = -ty
                h[jdx, idx] = -ty
    herm_err = float(np.max(np.abs(h - h.T.conj())))
    return eigvalsh(h), herm_err


def build_magnetic_cavity_2d(
    cx: float = 0.52,
    cy: float = 0.37,
    alpha_flux: float = 0.137,
    nx: int = 34,
    ny: int = 24,
) -> tuple[np.ndarray, float, int]:
    """Eigenvalues of a 2D stadium + off-center regular-core cavity with Peierls magnetic flux."""
    if nx < 6 or ny < 6:
        raise ValueError("Cavity grid dimensions must be >= 6")
    xs = np.linspace(0.0, 1.45, nx)
    ys = np.linspace(0.0, 1.00, ny)
    dx = xs[1] - xs[0]

    active_coords: list[tuple[int, int, float, float, float]] = []
    coord_to_idx: dict[tuple[int, int], int] = {}
    r_core_cut = 0.21
    for ix, xv in enumerate(xs):
        for iy, yv in enumerate(ys):
            inside_stadium = True if xv <= 0.75 else ((xv - 0.75) / 0.70) ** 2 + (yv / 1.00) ** 2 <= 1.0
            r_c = math.hypot(xv - cx, yv - cy)
            if inside_stadium and r_c >= r_core_cut:
                coord_to_idx[(ix, iy)] = len(active_coords)
                active_coords.append((ix, iy, xv, yv, r_c))

    n_sites = len(active_coords)
    dtype = np.complex128 if alpha_flux != 0.0 else np.float64
    h = np.zeros((n_sites, n_sites), dtype=dtype)
    ell = 0.28
    mass_p = 0.35

    for idx, (ix, iy, _, _, r_c) in enumerate(active_coords):
        v_reg = 3.2 * (2.0 * mass_p * r_c * r_c) / (r_c ** 3 + 2.0 * mass_p * ell * ell)
        h[idx, idx] = 4.0 + v_reg * (dx * dx) * 18.0
        if (ix + 1, iy) in coord_to_idx:
            jdx = coord_to_idx[(ix + 1, iy)]
            h[idx, jdx] = -1.0
            h[jdx, idx] = -1.0
        if (ix, iy + 1) in coord_to_idx:
            jdx = coord_to_idx[(ix, iy + 1)]
            phase = np.exp(1j * 2.0 * math.pi * alpha_flux * ix) if alpha_flux != 0.0 else 1.0
            hop = -1.0 * phase
            h[idx, jdx] = hop
            h[jdx, idx] = np.conjugate(hop)

    herm_err = float(np.max(np.abs(h - h.T.conj())))
    return eigvalsh(h), herm_err, n_sites


def unfold_spectrum(
    evals: np.ndarray,
    lo_frac: float = 0.12,
    hi_frac: float = 0.88,
    deg: int = 4,
) -> np.ndarray:
    """Polynomial spectral unfolding normalized strictly to unit mean level spacing."""
    e_s = np.sort(np.real(evals))
    n = len(e_s)
    sub = e_s[int(lo_frac * n) : int(hi_frac * n)]
    idx = np.arange(len(sub), dtype=np.float64)
    poly = np.polyfit(sub, idx, deg=deg)
    unfolded = np.polyval(poly, sub)
    mean_sp = max(float(np.mean(np.diff(unfolded))), 1.0e-12)
    return (unfolded - unfolded[0]) / mean_sp


def spectral_form_factor(
    unfolded: np.ndarray,
    taus: np.ndarray,
    sigma_frac: float = 0.22,
    smooth_window: int = 1,
) -> np.ndarray:
    """Gaussian-filtered Spectral Form Factor K(tau) with normalization sum w_n^2 = 1."""
    center = 0.5 * (unfolded[0] + unfolded[-1])
    sig = max(sigma_frac * (unfolded[-1] - unfolded[0]), 1.0e-12)
    w = np.exp(-0.5 * ((unfolded - center) / sig) ** 2)
    w = w / math.sqrt(float(np.sum(w * w)))
    phases = np.exp(-1j * 2.0 * math.pi * np.outer(taus, unfolded))
    k_raw = np.abs(phases @ w) ** 2
    if smooth_window > 1:
        kernel = np.ones(smooth_window, dtype=np.float64) / smooth_window
        return np.convolve(k_raw, kernel, mode="same")
    return k_raw


def analyze_sff_regimes(taus: np.ndarray, k_vals: np.ndarray) -> dict[str, Any]:
    """Extract slope-dip minimum, linear scrambling ramp slope, and Heisenberg plateau mean."""
    dip_mask = (taus >= 0.06) & (taus <= 0.25)
    ramp_mask = (taus >= 0.22) & (taus <= 0.85)
    plat_mask = (taus >= 1.05) & (taus <= 1.42)
    return {
        "dip_min": float(np.min(k_vals[dip_mask])),
        "ramp_slope": float(np.polyfit(taus[ramp_mask], k_vals[ramp_mask], 1)[0]),
        "plateau_mean": float(np.mean(k_vals[plat_mask])),
    }
