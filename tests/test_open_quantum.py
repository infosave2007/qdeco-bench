"""Tests for CPTP Lindblad master equations, 2D Fokker-Planck, BBM uncertainty, and QSL."""
from __future__ import annotations

import math

import numpy as np

from qdeco_bench.open_quantum import (
    BBM_LOWER_BOUND,
    analyze_wavefunction_uncertainty,
    gup_minimum_length_fm,
    make_double_slit_vortex_target,
    mandelstam_tamm_qsl_s,
    run_pointer_dephasing_benchmark,
    solve_2d_fokker_planck,
)


def test_lindblad_unitary_control_preserves_purity_and_coherence() -> None:
    res = run_pointer_dephasing_benchmark(p0=0.70, omega=2.0, gamma=0.0, dt=0.005, n_steps=400)
    assert abs(res["purity_final"] - 1.0) < 1.0e-9
    assert abs(res["coherence_final"] - res["coherence_0"]) < 1.0e-9
    assert res["S_vN_final"] < 1.0e-9


def test_lindblad_pointer_einselection_preserves_unequal_born_weights() -> None:
    res = run_pointer_dephasing_benchmark(p0=0.70, omega=2.0, gamma=1.5, dt=0.005, n_steps=800)
    assert res["max_trace_err"] < 1.0e-13
    assert res["max_born_weight_drift"] < 1.0e-13
    assert res["min_eigenvalue"] >= -1.0e-14
    assert res["coherence_rel_err"] < 1.0e-6
    assert res["S_vN_vs_Shannon_err"] < 1.0e-4
    assert res["monotone_entropy"]


def test_2d_fokker_planck_double_slit_vortex_relaxation() -> None:
    _, dx, p_eq, rho_0 = make_double_slit_vortex_target(grid_n=41, half_width=4.0)

    neg = solve_2d_fokker_planck(p_eq, rho_0, dx, diffusion_d=0.0, dt=0.125, n_steps=20)
    assert abs(neg["F_final"] - neg["F0"]) < 1.0e-13
    assert abs(neg["L1_final"] - neg["L1_0"]) < 1.0e-13

    flow = solve_2d_fokker_planck(p_eq, rho_0, dx, diffusion_d=1.0, dt=0.125, n_steps=120)
    assert flow["mass_err_max"] < 1.0e-12
    assert flow["monotone_kl"]
    assert flow["monotone_l1"]
    assert flow["F_final"] < 0.05 * flow["F0"]
    assert flow["corr_0"] < 0.50
    assert flow["corr_final"] > 0.985


def test_uncertainty_suite_and_qsl_scaling() -> None:
    x = np.linspace(-14.0, 14.0, 2048, endpoint=False)
    gauss = analyze_wavefunction_uncertainty(x, np.exp(-0.25 * (x ** 2)))
    assert abs(gauss["Heisenberg_dx_dp"] - 0.5) < 1.0e-9
    assert abs(gauss["BBM_sum_Sx_Sp"] - BBM_LOWER_BOUND) < 1.0e-9
    assert abs(gauss["Cramer_Rao_varx_IF"] - 1.0) < 1.0e-9

    psi_cat = np.exp(-((x - 2.5) ** 2) / (4.0 * 0.36)) + np.exp(-((x + 2.5) ** 2) / (4.0 * 0.36))
    cat = analyze_wavefunction_uncertainty(x, psi_cat)
    assert cat["Heisenberg_dx_dp"] > 1.5
    assert 0.0 < cat["BBM_excess"] < 0.6

    assert gup_minimum_length_fm(0.0, 859.0) == 0.0
    assert abs(gup_minimum_length_fm(1.0, 859.0) - 0.229717) < 1.0e-4
    tau_859 = mandelstam_tamm_qsl_s(0.859)
    tau_opt = mandelstam_tamm_qsl_s(2.0e-9)
    assert math.isclose(tau_859 / tau_opt, 2.0e-9 / 0.859, rel_tol=1.0e-12)
