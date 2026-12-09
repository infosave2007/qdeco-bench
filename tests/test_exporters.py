"""Tests for QuTiP / Qiskit Aer noise exporters and parameter sweeps."""
from __future__ import annotations

import importlib.util
import math

import numpy as np
import pytest

from qdeco_bench.decoherence import (
    DEFAULT_OPTOMECHANICAL_PLATFORMS,
    evaluate_platform_budget,
    sweep_platform_parameter,
)
from qdeco_bench.exporters import (
    export_qiskit_noise_params,
    export_qutip_dephasing_spec,
    to_qiskit_noise_model,
    to_qutip_collapse_ops,
)
from qdeco_bench.open_quantum import solve_lindblad_exact

HAS_QUTIP = importlib.util.find_spec("qutip") is not None
HAS_QISKIT_AER = importlib.util.find_spec("qiskit_aer") is not None


def test_qutip_dephasing_spec_reproduces_exact_t2_decay() -> None:
    cfg = DEFAULT_OPTOMECHANICAL_PLATFORMS[2]  # Ground_Meissner_Nb_1um_FreeFall_NbShield
    spec = export_qutip_dephasing_spec(cfg, include_dp=False)
    budget = evaluate_platform_budget(cfg)

    assert math.isclose(spec["gamma_total_hz"], budget["Gamma_env_total_Hz"], rel_tol=1.0e-12)
    assert math.isclose(spec["t2_s"], 1.0 / budget["Gamma_env_total_Hz"], rel_tol=1.0e-12)

    plus = np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    rho0 = np.outer(plus, plus.conj())
    h0 = np.zeros((2, 2), dtype=np.complex128)
    jump_ops = [ch["matrix"] for ch in spec["channels"]]

    t_eval = 0.05
    sol = solve_lindblad_exact(rho0, h0, jump_ops, times=[0.0, t_eval])
    coh_got = float(abs(sol["rho_final"][0, 1]))
    coh_expected = 0.5 * math.exp(-spec["gamma_total_hz"] * t_eval)
    assert math.isclose(coh_got, coh_expected, rel_tol=1.0e-11)


def test_qiskit_noise_params_calibration_and_validation() -> None:
    cfg = DEFAULT_OPTOMECHANICAL_PLATFORMS[2]
    t_gate = 2.5e-6
    params = export_qiskit_noise_params(cfg, gate_time_s=t_gate, include_dp=True)
    budget = evaluate_platform_budget(cfg)
    expected_rate = budget["Gamma_env_total_Hz"] + budget["Gamma_DP_Hz"]

    assert math.isclose(params["gamma_total_hz"], expected_rate, rel_tol=1.0e-12)
    coh_per_gate = math.sqrt(1.0 - params["p_phase"])
    assert math.isclose(coh_per_gate, math.exp(-expected_rate * t_gate), rel_tol=1.0e-11)

    with pytest.raises(ValueError):
        export_qiskit_noise_params(cfg, gate_time_s=0.0)


def test_optional_importerror_when_backend_missing() -> None:
    cfg = DEFAULT_OPTOMECHANICAL_PLATFORMS[2]
    if not HAS_QUTIP:
        with pytest.raises(ImportError, match="qdeco-bench\\[qutip\\]"):
            to_qutip_collapse_ops(cfg)
    if not HAS_QISKIT_AER:
        with pytest.raises(ImportError, match="qdeco-bench\\[qiskit\\]"):
            to_qiskit_noise_model(cfg)


@pytest.mark.skipif(not HAS_QUTIP, reason="Requires optional qutip extra")
def test_live_qutip_mesolve_dephasing_agreement() -> None:
    import qutip

    cfg = DEFAULT_OPTOMECHANICAL_PLATFORMS[2]
    spec = export_qutip_dephasing_spec(cfg, include_dp=False)
    c_ops = to_qutip_collapse_ops(cfg, include_dp=False)
    plus = (qutip.basis(2, 0) + qutip.basis(2, 1)).unit()
    t_eval = 0.05
    res = qutip.mesolve(0.0 * qutip.sigmaz(), plus, [0.0, t_eval], c_ops=c_ops)
    coh_qutip = abs(complex(res.states[-1].full()[0, 1]))
    coh_expected = 0.5 * math.exp(-spec["gamma_total_hz"] * t_eval)
    assert math.isclose(coh_qutip, coh_expected, rel_tol=1.0e-5)


def test_sweep_platform_parameter_scaling_and_validation() -> None:
    cfg = DEFAULT_OPTOMECHANICAL_PLATFORMS[2]
    rows = sweep_platform_parameter(cfg, "p_mbar", [1.0e-16, 1.0e-14, 1.0e-12])
    assert len(rows) == 3
    assert rows[0]["SNR_DP"] > rows[1]["SNR_DP"] > rows[2]["SNR_DP"]

    with pytest.raises(ValueError):
        sweep_platform_parameter(cfg, "nonexistent_param", [1.0])
