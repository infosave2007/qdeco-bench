"""Tests for 5-channel decoherence budgets, DP/CSL quadrature, dimensional scaling, and validation."""
from __future__ import annotations

import math

import pytest
from scipy.integrate import quad

from qdeco_bench.decoherence import (
    AMU_KG,
    C_LIGHT,
    DEFAULT_OPTOMECHANICAL_PLATFORMS,
    HBAR,
    K_B,
    M_NUCLEON_KG,
    MU_0,
    PlatformConfig,
    blackbody_decoherence_rate_hz,
    csl_rate_hz,
    diosi_penrose_rate_hz,
    diosi_penrose_self_energy_j,
    evaluate_hardware_t2_floors,
    evaluate_platform_budget,
    gas_decoherence_rate_hz,
    magnetic_johnson_noise_hz,
    optical_tweezer_recoil_hz,
    seismic_trap_decoherence_hz,
)


def test_negative_controls_zero_out_cleanly() -> None:
    assert diosi_penrose_rate_hz(1.0e-14, 1.0e-6, 1.0e-6, g_newton=0.0) == 0.0
    assert diosi_penrose_rate_hz(1.0e-14, 1.0e-6, 0.0) == 0.0
    assert csl_rate_hz(1.0e-14, 1.0e-6, 0.0) == 0.0
    assert csl_rate_hz(1.0e-14, 1.0e-6, 1.0e-6, lam_s=0.0) == 0.0
    assert gas_decoherence_rate_hz(0.0, 4.0, 1.0e-6, 1.0e-6) == 0.0
    assert sum(blackbody_decoherence_rate_hz(0.0, 0.0, 1.0e-6, 1.0e-6)) == 0.0
    assert optical_tweezer_recoil_hz(0.0, 1.0e-6, 1.0e-6) == 0.0
    assert magnetic_johnson_noise_hz(0.0, 4.0, 5.0e-3, 1.0e-6, 1.0e-4, -1.0, 1.0e-6) == 0.0
    assert magnetic_johnson_noise_hz(6.0e7, 4.0, 5.0e-3, 1.0e-6, 1.0e-4, -1.0, 1.0e-6, t_wall_m=0.0) == 0.0
    assert seismic_trap_decoherence_hz(1.0e-14, 0.0, 1.0e-30, 1.0e-6) == 0.0


def test_invalid_negative_inputs_raise_value_error() -> None:
    with pytest.raises(ValueError):
        diosi_penrose_self_energy_j(-1.0, 1.0e-6, 1.0e-6)
    with pytest.raises(ValueError):
        csl_rate_hz(1.0e-14, 1.0e-6, 1.0e-6, r_c=0.0)
    with pytest.raises(ValueError):
        gas_decoherence_rate_hz(-1.0, 4.0, 1.0e-6, 1.0e-6)
    with pytest.raises(ValueError):
        blackbody_decoherence_rate_hz(-4.0, 4.0, 1.0e-6, 1.0e-6)
    with pytest.raises(ValueError):
        optical_tweezer_recoil_hz(-1.0, 1.0e-6, 1.0e-6)
    with pytest.raises(ValueError):
        magnetic_johnson_noise_hz(6.0e7, 4.0, 0.0, 1.0e-6, 1.0e-4, -1.0, 1.0e-6)
    with pytest.raises(ValueError):
        seismic_trap_decoherence_hz(1.0e-14, 1.0, -1.0, 1.0e-6)


def test_dp_self_energy_continuous_at_touching_spheres_u2() -> None:
    r = 5.0e-7
    m = 2.0e-15
    e_below = diosi_penrose_self_energy_j(m, r, 2.0 * r * (1.0 - 1.0e-12))
    e_above = diosi_penrose_self_energy_j(m, r, 2.0 * r * (1.0 + 1.0e-12))
    assert abs(e_below - e_above) / e_above < 1.0e-10
    assert math.isfinite(e_below / HBAR)


@pytest.mark.parametrize("alpha", [0.01, 1.0, 5.0, 10.0])
def test_csl_uniform_sphere_matches_independent_3d_quadrature(alpha: float) -> None:
    r_c = 1.0e-7
    radius = alpha * r_c
    mass = 1.0e-15
    dx = 5.0e-6  # saturated regime dx >> r_c
    lam = 1.0e-16
    n_nucl = mass / M_NUCLEON_KG

    def _ref_integrand(u: float) -> float:
        x = u * alpha
        form = 1.0 - x * x / 10.0 if x < 1.0e-5 else 3.0 * (math.sin(x) - x * math.cos(x)) / (x ** 3)
        y = u * (dx / r_c)
        sp = 1.0 - math.sin(y) / y
        return (4.0 / math.sqrt(math.pi)) * (u * u) * math.exp(-(u * u)) * (form * form) * sp

    ref_val, _ = quad(_ref_integrand, 0.0, 9.0, limit=500, epsrel=1.0e-10)
    got = csl_rate_hz(mass, radius, dx, lam_s=lam, r_c=r_c)
    expected = lam * (n_nucl ** 2) * ref_val
    assert math.isclose(got, expected, rel_tol=1.0e-7)


def test_csl_small_displacement_quadratic_stability() -> None:
    r1 = csl_rate_hz(1.0e-15, 1.0e-6, 1.0e-13)
    r2 = csl_rate_hz(1.0e-15, 1.0e-6, 2.0e-13)
    assert r1 > 0.0
    assert math.isclose(r2 / r1, 4.0, rel_tol=1.0e-7)


def test_blackbody_r3_emission_and_detailed_balance() -> None:
    r = 2.0e-7
    dx = 1.0e-7
    sc, em, ab = blackbody_decoherence_rate_hz(4.0, 4.0, r, dx, eps_re=2.1, eps_im=1.0e-3)
    assert sc > 0.0
    # At T_int == T_env, emission equals absorption (detailed balance)
    assert math.isclose(em, ab, rel_tol=1.0e-12)
    # Verify exact R^3 (NOT 4*pi*R^3/3) scaling formula from Romero-Isart 2011
    im_term = 3.0 * 1.0e-3 / (4.1 ** 2 + 1.0e-6)
    kt_hc = (K_B * 4.0) / (HBAR * C_LIGHT)
    expected_em = (16.0 * (math.pi ** 5) / 189.0) * C_LIGHT * (r ** 3) * im_term * (kt_hc ** 6) * (dx ** 2)
    assert math.isclose(em, expected_em, rel_tol=1.0e-12)


def test_magnetic_johnson_half_space_slab_and_shield_scaling() -> None:
    args = (6.0e7, 4.0, 5.0e-3, 1.0e-6, 1.0e-4, -1.0, 1.0e-6)
    # Half-space scales strictly as 1 / d^3
    g_d1 = magnetic_johnson_noise_hz(6.0e7, 4.0, 5.0e-3, 1.0e-6, 1.0e-4, -1.0, 1.0e-6, t_wall_m=None)
    g_d2 = magnetic_johnson_noise_hz(6.0e7, 4.0, 10.0e-3, 1.0e-6, 1.0e-4, -1.0, 1.0e-6, t_wall_m=None)
    assert math.isclose(g_d1 / g_d2, 8.0, rel_tol=1.0e-12)

    # Thin slab scales linearly in t_wall and as 1 / d^4
    g_thin = magnetic_johnson_noise_hz(*args, t_wall_m=1.0e-8)
    g_thin_2x = magnetic_johnson_noise_hz(*args, t_wall_m=2.0e-8)
    assert math.isclose(g_thin_2x / g_thin, 2.0, rel_tol=1.0e-9)

    # Shield attenuation scales strictly linearly
    g_shielded = magnetic_johnson_noise_hz(*args, t_wall_m=1.0e-3, shield_attenuation=1.0e-8)
    g_unshielded = magnetic_johnson_noise_hz(*args, t_wall_m=1.0e-3, shield_attenuation=1.0)
    assert math.isclose(g_shielded / g_unshielded, 1.0e-8, rel_tol=1.0e-12)

    # Exact Biot-Savart coefficients (1/(64 pi) parallel, 1/(32 pi) normal) & spherical demagnetization
    d_wall = 5.0e-3
    rad = 1.0e-6
    b0 = 1.0e-4
    dx = 1.0e-6
    vol = (4.0 / 3.0) * math.pi * (rad ** 3)
    mu_meissner = 1.5 * vol * b0 / MU_0  # chi = -1 -> chi_eff = -3/2
    s_par = (1.0 / (64.0 * math.pi)) * (MU_0 ** 2) * K_B * 4.0 * 6.0e7 / (d_wall ** 3)
    expected_par = 0.5 * ((mu_meissner / HBAR) ** 2) * s_par * (dx ** 2)
    got_par = magnetic_johnson_noise_hz(6.0e7, 4.0, d_wall, rad, b0, -1.0, dx, t_wall_m=None, orientation="parallel")
    got_norm = magnetic_johnson_noise_hz(6.0e7, 4.0, d_wall, rad, b0, -1.0, dx, t_wall_m=None, orientation="normal")
    assert math.isclose(got_par, expected_par, rel_tol=1.0e-12)
    assert math.isclose(got_norm / got_par, 2.0, rel_tol=1.0e-12)

    # Weak susceptibility limit vs Meissner sphere reproduces exact 1.5^2 = 2.25 demagnetization enhancement
    g_weak = magnetic_johnson_noise_hz(6.0e7, 4.0, d_wall, rad, b0, -1.0e-6, dx, t_wall_m=None)
    assert math.isclose(got_par / (g_weak * 1.0e12), 2.25, rel_tol=1.0e-6)

    with pytest.raises(ValueError):
        magnetic_johnson_noise_hz(*args, orientation="diagonal")
    with pytest.raises(ValueError):
        magnetic_johnson_noise_hz(6.0e7, 4.0, d_wall, rad, b0, -3.0, dx)


def test_gas_long_wavelength_joos_zeh_limit_and_explicit_temp() -> None:
    p_mbar = 1.0e-10
    t_gas = 4.0
    r = 1.0e-7
    dx = 1.0e-12  # deep long-wavelength regime dx << lam_th
    m_g = 4.0 * AMU_KG
    expected_jz = (8.0 * math.sqrt(2.0 * math.pi) / 3.0) * ((p_mbar * 100.0) * ((r + 1.5e-10) ** 2) / (HBAR ** 2)) * math.sqrt(m_g * K_B * t_gas) * (dx ** 2)
    got = gas_decoherence_rate_hz(p_mbar, t_gas, r, dx, m_gas_amu=4.0)
    assert math.isclose(got, expected_jz, rel_tol=1.0e-3)

    # No hidden 4 K floor in evaluate_platform_budget: t_gas_k=0.02 produces lower thermal velocity than 4 K
    cfg_cold = PlatformConfig(
        name="ColdGasTest",
        mode="Test",
        radius_m=5.0e-7,
        rho_kg_m3=3515.0,
        dx_m=1.5e-7,
        p_mbar=1.0e-16,
        t_gas_k=0.02,
        t_env_k=0.02,
        t_int_k=0.02,
        eps_re=5.8,
        eps_im=1.0e-4,
    )
    cfg_4k = PlatformConfig(**{**cfg_cold.__dict__, "t_gas_k": 4.0})
    r_cold = evaluate_platform_budget(cfg_cold)["channels_5source"]["gas_Hz"]
    r_4k = evaluate_platform_budget(cfg_4k)["channels_5source"]["gas_Hz"]
    # Fixed-pressure ideal gas collision rate scales strictly as T^{-1/2} (no hidden 4 K floor)
    assert math.isclose(r_cold / r_4k, math.sqrt(4.0 / 0.02), rel_tol=1.0e-9)


def test_seismic_one_sided_psd_quarter_factor() -> None:
    m = 1.0e-14
    omega = 2.0 * math.pi * 1.0e5
    sx = 1.0e-36
    dx = 1.0e-7
    got = seismic_trap_decoherence_hz(m, omega, sx, dx)
    expected = 0.25 * (((m * omega * omega) / HBAR) ** 2) * sx * (dx ** 2)
    assert math.isclose(got, expected, rel_tol=1.0e-12)


def test_default_optomechanical_benchmarks_and_hardware() -> None:
    by_name = {cfg.name: evaluate_platform_budget(cfg) for cfg in DEFAULT_OPTOMECHANICAL_PLATFORMS}
    assert by_name["Vienna_Optical_SiO2_200nm_Trap"]["dominant_bottleneck_channel"] == "optical_recoil_Hz"
    assert by_name["Vienna_Optical_SiO2_200nm_Trap"]["SNR_DP"] < 1.0e-10
    assert by_name["Ground_Laserless_Diamond_1um_FreeFall_NbShield"]["SNR_DP"] > 5.0
    assert 259.0 < by_name["Ground_Meissner_Nb_1um_FreeFall_NbShield"]["Gamma_DP_Hz"] < 261.0
    assert by_name["Ground_Meissner_Nb_1um_FreeFall_NbShield"]["SNR_DP"] > 30.0
    assert by_name["Space_MAQRO_Diamond_500nm_1e16mbar"]["SNR_DP"] > 8.0
    assert by_name["Space_MAQRO_Diamond_1um_1e16mbar"]["SNR_DP"] > 500.0

    rows = {row["platform"]: row for row in evaluate_hardware_t2_floors()}
    assert len(rows) == 8
    assert rows["Superconducting_Transmon_Qubit"]["T2_DP_limit_s"] > 1.0e14
    assert rows["Superconducting_Fluxonium_Qubit"]["T2_DP_limit_s"] > 1.0e12
    assert rows["Diamond_NV_Center_Spin"]["T2_DP_limit_s"] > 1.0e17
    assert rows["Optical_87Sr_Lattice_Clock"]["T2_DP_limit_s"] > 1.0e15
    assert not rows["Superconducting_Transmon_Qubit"]["DP_dominant_over_lab"]
    assert rows["Cryo_Meissner_Nb_1um_Sphere"]["DP_dominant_over_lab"]
    assert 0.003 < rows["Cryo_Meissner_Nb_1um_Sphere"]["T2_DP_limit_s"] < 0.005
