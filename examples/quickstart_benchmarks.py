#!/usr/bin/env python3
"""Quickstart showcase running all three modules of qdeco-bench."""
from __future__ import annotations

import math

import numpy as np

from qdeco_bench import (
    DEFAULT_OPTOMECHANICAL_PLATFORMS,
    analyze_sff_regimes,
    analyze_wavefunction_uncertainty,
    build_integrable_2d_continuum,
    build_integrable_2d_lattice,
    build_magnetic_cavity_2d,
    evaluate_hardware_t2_floors,
    evaluate_platform_budget,
    make_double_slit_vortex_target,
    run_pointer_dephasing_benchmark,
    solve_2d_fokker_planck,
    spacing_ratios,
    spectral_form_factor,
    unfold_spectrum,
)


def main() -> None:
    print("=== 1. Five-Channel Optomechanical Decoherence Budgets ===")
    for cfg in DEFAULT_OPTOMECHANICAL_PLATFORMS:
        b = evaluate_platform_budget(cfg)
        print(f"  {b['name']}: Gamma_DP={b['Gamma_DP_Hz']:.2e} Hz, SNR_DP={b['SNR_DP']:.2e}, bottleneck={b['dominant_bottleneck_channel']}")

    print("\n=== 2. Hardware T2_DP Ceiling Audit ===")
    for hw in evaluate_hardware_t2_floors():
        print(f"  {hw['platform']}: T2_DP={hw['T2_DP_limit_s']:.2e} s (lab={hw['lab_T2_s']:.2e} s)")

    print("\n=== 3. CPTP Lindblad Pointer Einselection & 2D Double-Slit Relaxation ===")
    ein = run_pointer_dephasing_benchmark(p0=0.70, gamma=1.5)
    print(f"  Lindblad (0.70/0.30): born_drift={ein['max_born_weight_drift']:.2e}, S_vN={ein['S_vN_final']:.5f}")

    _, dx, p_eq, rho_0 = make_double_slit_vortex_target()
    fp = solve_2d_fokker_planck(p_eq, rho_0, dx, diffusion_d=1.0, dt=0.125, n_steps=120)
    print(f"  2D Fokker-Planck: F: {fp['F0']:.3f} -> {fp['F_final']:.4f}, corr: {fp['corr_0']:.3f} -> {fp['corr_final']:.4f}")

    x = np.linspace(-14.0, 14.0, 2048, endpoint=False)
    gauss = analyze_wavefunction_uncertainty(x, np.exp(-0.25 * (x ** 2)))
    print(f"  Gaussian control: dx*dp={gauss['Heisenberg_dx_dp']:.5f}, BBM={gauss['BBM_sum_Sx_Sp']:.5f}")

    print("\n=== 4. 2D Quantum Chaos & Spectral Form Factor ===")
    ev_p, _ = build_integrable_2d_lattice()
    ev_g, _, _ = build_magnetic_cavity_2d(alpha_flux=0.0)
    ev_u, _, _ = build_magnetic_cavity_2d(alpha_flux=0.137)
    taus = np.linspace(0.03, 1.50, 90)
    pois_runs = [
        spectral_form_factor(unfold_spectrum(build_integrable_2d_continuum(asp)), taus)
        for asp in (0.5 * math.pi, math.sqrt(2.0), math.sqrt(3.0), math.sqrt(5.0), math.e / 2.0)
    ]
    k_p = np.convolve(np.mean(pois_runs, axis=0), np.ones(7) / 7.0, mode="same")
    sff_p = analyze_sff_regimes(taus, k_p)
    sff_u = analyze_sff_regimes(taus, spectral_form_factor(unfold_spectrum(ev_u), taus, smooth_window=5))
    print(
        f"  <r>: Poisson={np.mean(spacing_ratios(ev_p)):.4f}, "
        f"GOE={np.mean(spacing_ratios(ev_g)):.4f}, GUE={np.mean(spacing_ratios(ev_u)):.4f}"
    )
    print(f"  SFF ramp slope: Poisson={sff_p['ramp_slope']:.3f} vs Magnetic GUE={sff_u['ramp_slope']:.3f}")


if __name__ == "__main__":
    main()
