"""Tests for 5-channel decoherence budgets, DP/CSL models, and hardware T2 floors."""
from __future__ import annotations

import math

from qdeco_bench.decoherence import (
    DEFAULT_OPTOMECHANICAL_PLATFORMS,
    HBAR,
    blackbody_decoherence_rate_hz,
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
    assert gas_decoherence_rate_hz(0.0, 4.0, 1.0e-6, 1.0e-6) == 0.0
    assert sum(blackbody_decoherence_rate_hz(0.0, 0.0, 1.0e-6, 1.0e-6)) == 0.0
    assert optical_tweezer_recoil_hz(0.0, 1.0e-6, 1.0e-6) == 0.0
    assert magnetic_johnson_noise_hz(0.0, 4.0, 5.0e-3, 1.0e-6, 1.0e-4, -1.0, 1.0e-6) == 0.0
    assert seismic_trap_decoherence_hz(1.0e-14, 0.0, 1.0e-30, 1.0e-6) == 0.0


def test_dp_self_energy_continuous_at_touching_spheres_u2() -> None:
    r = 5.0e-7
    m = 2.0e-15
    e_below = diosi_penrose_self_energy_j(m, r, 2.0 * r * (1.0 - 1.0e-12))
    e_above = diosi_penrose_self_energy_j(m, r, 2.0 * r * (1.0 + 1.0e-12))
    assert abs(e_below - e_above) / e_above < 1.0e-10
    assert math.isfinite(e_below / HBAR)


def test_default_optomechanical_benchmarks() -> None:
    by_name = {
        cfg.name: evaluate_platform_budget(cfg)
        for cfg in DEFAULT_OPTOMECHANICAL_PLATFORMS
    }
    vienna = by_name["Vienna_Optical_SiO2_200nm_Trap"]
    dia_ff = by_name["Ground_Laserless_Diamond_1um_FreeFall_NbShield"]
    nb_ff = by_name["Ground_Meissner_Nb_1um_FreeFall_NbShield"]
    maqro_500 = by_name["Space_MAQRO_Diamond_500nm_1e16mbar"]
    maqro_1um = by_name["Space_MAQRO_Diamond_1um_1e16mbar"]

    assert vienna["dominant_bottleneck_channel"] == "optical_recoil_Hz"
    assert vienna["SNR_DP"] < 1.0e-10
    assert dia_ff["SNR_DP"] > 5.0
    assert 259.0 < nb_ff["Gamma_DP_Hz"] < 261.0
    assert 30.0 < nb_ff["SNR_DP"] < 32.0
    assert maqro_500["SNR_DP"] > 8.0
    assert maqro_1um["SNR_DP"] > 500.0


def test_hardware_t2_dp_ceiling_hierarchy() -> None:
    rows = {row["platform"]: row for row in evaluate_hardware_t2_floors()}
    transmon = rows["Superconducting_Transmon_Qubit"]
    ion = rows["Trapped_171Yb_Ion"]
    nb1um = rows["Cryo_Meissner_Nb_1um_Sphere"]

    assert transmon["T2_DP_limit_s"] > 1.0e14
    assert not transmon["DP_dominant_over_lab"]
    assert ion["T2_DP_limit_s"] > 1.0e11
    assert not ion["DP_dominant_over_lab"]
    assert nb1um["DP_dominant_over_lab"]
    assert 0.003 < nb1um["T2_DP_limit_s"] < 0.005
