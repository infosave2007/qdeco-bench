"""Tests for 2D quantum chaos ensembles, Wigner surmises, and Spectral Form Factors."""
from __future__ import annotations

import math

import numpy as np

from qdeco_bench.chaos import (
    analyze_sff_regimes,
    build_integrable_2d_continuum,
    build_integrable_2d_lattice,
    build_magnetic_cavity_2d,
    spacing_ratio_histogram,
    spacing_ratios,
    spectral_form_factor,
    unfold_spectrum,
    wigner_surmise_r_pdf,
)


def test_wigner_surmise_pdf_normalized() -> None:
    trapz_fn = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    r = np.linspace(0.0, 1.0, 1001)
    for ens in ("poisson", "goe", "gue"):
        pdf = wigner_surmise_r_pdf(r, ens)
        norm = float(trapz_fn(pdf, r))
        assert abs(norm - 1.0) < 1.0e-4


def test_poisson_to_goe_to_gue_and_sff_ramp() -> None:
    ev_p, herm_p = build_integrable_2d_lattice(29, 25)
    ev_g, herm_g, n_sites = build_magnetic_cavity_2d(alpha_flux=0.0)
    ev_u, herm_u, _ = build_magnetic_cavity_2d(alpha_flux=0.137)

    assert max(herm_p, herm_g, herm_u) < 1.0e-13
    assert n_sites > 500

    r_p = float(np.mean(spacing_ratios(ev_p)))
    r_g = float(np.mean(spacing_ratios(ev_g)))
    r_u = float(np.mean(spacing_ratios(ev_u)))

    assert 0.34 < r_p < 0.44
    assert 0.48 < r_g < 0.56
    assert 0.57 < r_u < 0.64
    assert r_p < r_g < r_u

    hist = spacing_ratio_histogram(spacing_ratios(ev_u))
    assert len(hist["r_centers"]) == 12

    taus = np.linspace(0.03, 1.50, 90)
    pois_runs = [
        spectral_form_factor(unfold_spectrum(build_integrable_2d_continuum(asp)), taus)
        for asp in (0.5 * math.pi, math.sqrt(2.0), math.sqrt(3.0), math.sqrt(5.0), math.e / 2.0)
    ]
    k_p = np.convolve(np.mean(pois_runs, axis=0), np.ones(7, dtype=np.float64) / 7.0, mode="same")

    gue_runs = []
    for cx, cy in ((0.52, 0.37), (0.56, 0.41), (0.48, 0.34), (0.54, 0.35), (0.50, 0.40)):
        ev_c, _, _ = build_magnetic_cavity_2d(cx=cx, cy=cy, alpha_flux=0.137)
        gue_runs.append(spectral_form_factor(unfold_spectrum(ev_c), taus))
    k_u = np.convolve(np.mean(gue_runs, axis=0), np.ones(5, dtype=np.float64) / 5.0, mode="same")

    reg_p = analyze_sff_regimes(taus, k_p)
    reg_u = analyze_sff_regimes(taus, k_u)

    assert reg_u["dip_min"] < 0.45
    assert reg_u["ramp_slope"] > 0.55
    assert reg_u["ramp_slope"] > 2.5 * max(reg_p["ramp_slope"], 0.01)
