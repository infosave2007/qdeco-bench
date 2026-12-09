"""Exporters for calibrated noise channels into QuTiP and Qiskit Aer.

Zero mandatory dependencies beyond numpy/scipy: export_qutip_dephasing_spec and
export_qiskit_noise_params produce deterministic dictionaries and parameters using
only the standard library and numpy, while to_qutip_collapse_ops and
to_qiskit_noise_model lazily construct native QuTiP Qobj and Qiskit Aer NoiseModel
objects when the optional extras `qdeco-bench[qutip]` / `qdeco-bench[qiskit]` are installed.
"""
from __future__ import annotations

import math
from typing import Any, Sequence

import numpy as np

from .decoherence import PlatformConfig, evaluate_platform_budget

_SIGMA_Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)


def export_qutip_dephasing_spec(
    cfg: PlatformConfig,
    include_dp: bool = False,
) -> dict[str, Any]:
    """Convert a 5-channel decoherence budget into calibrated Z-dephasing Lindblad ops.

    For jump operator L_k = sqrt(gamma_k) * sigma_z, the off-diagonal coherence decays as
    exp(-2 * sum_k gamma_k * t). Setting gamma_k = Gamma_k / 2 reproduces the exact
    physical dephasing rate Gamma_total = 1 / T2.
    """
    budget = evaluate_platform_budget(cfg)
    raw_channels = dict(budget["channels_5source"])
    if include_dp:
        raw_channels["dp_collapse_Hz"] = float(budget["Gamma_DP_Hz"])

    channels: list[dict[str, Any]] = []
    gamma_total_hz = 0.0
    for ch_name, rate_hz in raw_channels.items():
        if rate_hz <= 0.0:
            continue
        gamma_total_hz += float(rate_hz)
        lindblad_rate = 0.5 * float(rate_hz)
        op_matrix = math.sqrt(lindblad_rate) * _SIGMA_Z
        channels.append(
            {
                "channel": ch_name,
                "rate_hz": float(rate_hz),
                "lindblad_rate": float(lindblad_rate),
                "matrix": op_matrix,
            }
        )

    t2_s = (1.0 / gamma_total_hz) if gamma_total_hz > 0.0 else float("inf")
    return {
        "platform": cfg.name,
        "include_dp": bool(include_dp),
        "gamma_total_hz": float(gamma_total_hz),
        "t2_s": float(t2_s),
        "channels": channels,
    }


def to_qutip_collapse_ops(
    cfg: PlatformConfig,
    include_dp: bool = False,
) -> list[Any]:
    """Build native `qutip.Qobj` collapse operators [sqrt(Gamma_k/2) * sigmaz()]."""
    try:
        import qutip  # type: ignore[import-not-found]
    except ImportError as exc:
        raise ImportError(
            "QuTiP is required for to_qutip_collapse_ops(). Install with: pip install 'qdeco-bench[qutip]'"
        ) from exc

    spec = export_qutip_dephasing_spec(cfg, include_dp=include_dp)
    sz = qutip.sigmaz()
    return [math.sqrt(item["lindblad_rate"]) * sz for item in spec["channels"]]


def export_qiskit_noise_params(
    cfg: PlatformConfig,
    gate_time_s: float = 1.0e-6,
    include_dp: bool = False,
) -> dict[str, Any]:
    """Compute Qiskit Aer single-gate phase-damping probability p_phase.

    Under `qiskit_aer.noise.phase_damping_error(p)`, coherence scales by sqrt(1 - p) per gate.
    Setting p_phase = 1 - exp(-2 * Gamma_total * gate_time_s) gives exact sqrt(1 - p) = exp(-Gamma_total * t_gate).
    """
    if not math.isfinite(gate_time_s) or gate_time_s <= 0.0:
        raise ValueError(f"gate_time_s must be finite and strictly positive, got {gate_time_s!r}")
    budget = evaluate_platform_budget(cfg)
    gamma_total_hz = float(budget["Gamma_env_total_Hz"])
    if include_dp:
        gamma_total_hz += float(budget["Gamma_DP_Hz"])

    t2_s = (1.0 / gamma_total_hz) if gamma_total_hz > 0.0 else float("inf")
    exponent = 2.0 * gamma_total_hz * gate_time_s
    p_phase = 1.0 if exponent > 700.0 else float(-math.expm1(-exponent))
    return {
        "platform": cfg.name,
        "include_dp": bool(include_dp),
        "gate_time_s": float(gate_time_s),
        "gamma_total_hz": float(gamma_total_hz),
        "t2_s": float(t2_s),
        "p_phase": float(p_phase),
    }


def to_qiskit_noise_model(
    cfg: PlatformConfig,
    gate_time_s: float = 1.0e-6,
    basis_gates: Sequence[str] = ("id", "rz", "sx", "x"),
    include_dp: bool = False,
) -> Any:
    """Build a `qiskit_aer.noise.NoiseModel` populated with calibrated phase damping."""
    try:
        from qiskit_aer.noise import NoiseModel, phase_damping_error  # type: ignore[import-not-found]
    except ImportError as exc:
        raise ImportError(
            "qiskit-aer is required for to_qiskit_noise_model(). Install with: pip install 'qdeco-bench[qiskit]'"
        ) from exc

    params = export_qiskit_noise_params(cfg, gate_time_s=gate_time_s, include_dp=include_dp)
    model = NoiseModel()
    err = phase_damping_error(params["p_phase"])
    model.add_all_qubit_quantum_error(err, list(basis_gates))
    return model
