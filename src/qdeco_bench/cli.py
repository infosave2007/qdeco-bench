"""Command-line interface for qdeco-bench."""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import sys
from typing import Optional, Sequence

import numpy as np

from .chaos import (
    R_MEAN_GOE,
    R_MEAN_GUE,
    R_MEAN_POISSON,
    analyze_sff_regimes,
    build_integrable_2d_continuum,
    build_integrable_2d_lattice,
    build_magnetic_cavity_2d,
    spacing_ratio_stats,
    spectral_form_factor,
    unfold_spectrum,
)
from .decoherence import (
    DEFAULT_OPTOMECHANICAL_PLATFORMS,
    PlatformConfig,
    evaluate_hardware_t2_floors,
    evaluate_platform_budget,
    sweep_platform_parameter,
)
from .exporters import export_qiskit_noise_params, export_qutip_dephasing_spec
from .open_quantum import run_pointer_dephasing_benchmark


def _resolve_platform(name: str) -> PlatformConfig:
    by_name = {cfg.name: cfg for cfg in DEFAULT_OPTOMECHANICAL_PLATFORMS}
    if name not in by_name:
        raise ValueError(f"Unknown platform {name!r}; available: {sorted(by_name)}")
    return by_name[name]


def _cmd_budget(as_json: bool) -> int:
    rows = [evaluate_platform_budget(cfg) for cfg in DEFAULT_OPTOMECHANICAL_PLATFORMS]
    if as_json:
        print(json.dumps({"platforms": rows}, indent=2))
        return 0
    print(f"{'Platform':<46} {'Gamma_DP [Hz]':>13} {'Gamma_env [Hz]':>14} {'SNR_DP':>10} {'Bottleneck':<18}")
    print("-" * 106)
    for row in rows:
        print(
            f"{row['name']:<46} "
            f"{row['Gamma_DP_Hz']:>13.3e} "
            f"{row['Gamma_env_total_Hz']:>14.3e} "
            f"{row['SNR_DP']:>10.2e} "
            f"{row['dominant_bottleneck_channel']:<18}"
        )
    return 0


def _cmd_hardware(as_json: bool) -> int:
    rows = evaluate_hardware_t2_floors()
    if as_json:
        print(json.dumps({"hardware": rows}, indent=2))
        return 0
    print(f"{'Platform':<34} {'Gamma_DP [Hz]':>13} {'T2_DP [s]':>13} {'Lab T2 [s]':>12} {'DP>Lab'}")
    print("-" * 82)
    for row in rows:
        print(
            f"{row['platform']:<34} "
            f"{row['Gamma_DP_Hz']:>13.3e} "
            f"{row['T2_DP_limit_s']:>13.3e} "
            f"{row['lab_T2_s']:>12.2e} "
            f"{str(row['DP_dominant_over_lab'])}"
        )
    return 0


def _cmd_lindblad(p0: float, gamma: float, method: str, as_json: bool) -> int:
    res = run_pointer_dephasing_benchmark(p0=p0, gamma=gamma, method=method)
    if as_json:
        print(json.dumps(res, indent=2))
        return 0
    print(f"Lindblad Z-dephasing (method={res['method']}, p0={res['p0']:.2f}, p1={res['p1']:.2f}, gamma={res['gamma']:.2f}):")
    print(f"  Max trace error       : {res['max_trace_err']:.3e}")
    print(f"  Max Born weight drift : {res['max_born_weight_drift']:.3e}")
    print(f"  Min eigenvalue        : {res['min_eigenvalue']:.3e}")
    print(f"  Coherence rel err     : {res['coherence_rel_err']:.3e}")
    print(f"  S_vN(T) vs Shannon    : {res['S_vN_final']:.6f} vs {res['Shannon_exact']:.6f}")
    return 0


def _cmd_chaos(alpha: float, nx: int, ny: int, as_json: bool) -> int:
    ev_p, herm_p = build_integrable_2d_lattice(nx=max(15, nx - 10), ny=max(15, ny - 6))
    ev_g, herm_g, n_sites = build_magnetic_cavity_2d(alpha_flux=0.0, nx=nx, ny=ny)
    ev_u, herm_u, _ = build_magnetic_cavity_2d(alpha_flux=alpha, nx=nx, ny=ny)

    st_p = spacing_ratio_stats(ev_p)
    st_g = spacing_ratio_stats(ev_g)
    st_u = spacing_ratio_stats(ev_u)

    taus = np.linspace(0.03, 1.50, 90)
    pois_runs = [
        spectral_form_factor(unfold_spectrum(build_integrable_2d_continuum(asp)), taus)
        for asp in (0.5 * math.pi, math.sqrt(2.0), math.sqrt(3.0), math.sqrt(5.0), math.e / 2.0)
    ]
    k_p = np.convolve(np.mean(pois_runs, axis=0), np.ones(7, dtype=np.float64) / 7.0, mode="same")
    k_u = spectral_form_factor(unfold_spectrum(ev_u), taus, smooth_window=5)
    sff_p = analyze_sff_regimes(taus, k_p)
    sff_u = analyze_sff_regimes(taus, k_u)

    payload = {
        "cavity_sites": n_sites,
        "grid": [nx, ny],
        "alpha_flux": alpha,
        "hermiticity_max_err": max(herm_p, herm_g, herm_u),
        "spacing_ratios": {
            "Poisson_2D": st_p,
            "Poisson_ref": R_MEAN_POISSON,
            "GOE_2D": st_g,
            "GOE_ref": R_MEAN_GOE,
            "Magnetic_GUE_2D": st_u,
            "GUE_ref": R_MEAN_GUE,
        },
        "sff": {
            "Poisson_2D": sff_p,
            "Magnetic_GUE_2D": sff_u,
        },
    }
    if as_json:
        print(json.dumps(payload, indent=2))
        return 0
    print(f"2D Spectral Transition (grid={nx}x{ny}, N_sites={n_sites}, alpha={alpha:.3f}):")
    print(f"  <r> Poisson 2D : {st_p['mean']:.4f} +/- {st_p['stderr']:.4f} (ref {R_MEAN_POISSON:.4f})")
    print(f"  <r> Cavity GOE : {st_g['mean']:.4f} +/- {st_g['stderr']:.4f} (ref {R_MEAN_GOE:.4f})")
    print(f"  <r> Flux GUE   : {st_u['mean']:.4f} +/- {st_u['stderr']:.4f} (ref {R_MEAN_GUE:.4f})")
    print(f"  SFF ramp slope : Poisson {sff_p['ramp_slope']:.3f} vs Flux GUE {sff_u['ramp_slope']:.3f}")
    return 0


def _cmd_sweep(
    platform_name: str,
    param: str,
    start: float,
    stop: float,
    points: int,
    log_scale: bool,
    as_json: bool,
    as_csv: bool,
) -> int:
    cfg = _resolve_platform(platform_name)
    if log_scale:
        if start <= 0.0 or stop <= 0.0:
            raise ValueError("--log sweep requires strictly positive --start and --stop")
        values = np.geomspace(start, stop, points).tolist()
    else:
        values = np.linspace(start, stop, points).tolist()
    rows = sweep_platform_parameter(cfg, param, values)
    if as_json:
        print(json.dumps({"platform": platform_name, "param": param, "rows": rows}, indent=2))
        return 0
    if as_csv:
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
        print(buf.getvalue(), end="")
        return 0
    print(f"Parameter sweep on {platform_name} ({param}):")
    print(f"{param:>14} {'Gamma_DP [Hz]':>14} {'Gamma_env [Hz]':>15} {'SNR_DP':>11} {'Bottleneck':<18}")
    print("-" * 76)
    for row in rows:
        print(
            f"{row['value']:>14.3e} "
            f"{row['Gamma_DP_Hz']:>14.3e} "
            f"{row['Gamma_env_total_Hz']:>15.3e} "
            f"{row['SNR_DP']:>11.3e} "
            f"{row['dominant_bottleneck_channel']:<18}"
        )
    return 0


def _cmd_export(
    platform_name: str,
    target: str,
    gate_time_s: float,
    include_dp: bool,
    as_json: bool,
) -> int:
    cfg = _resolve_platform(platform_name)
    if target == "qutip":
        spec = export_qutip_dephasing_spec(cfg, include_dp=include_dp)
        serializable = {
            "platform": spec["platform"],
            "include_dp": spec["include_dp"],
            "gamma_total_hz": spec["gamma_total_hz"],
            "t2_s": spec["t2_s"],
            "channels": [
                {
                    "channel": ch["channel"],
                    "rate_hz": ch["rate_hz"],
                    "lindblad_rate": ch["lindblad_rate"],
                }
                for ch in spec["channels"]
            ],
        }
        if as_json:
            print(json.dumps(serializable, indent=2))
            return 0
        print(f"QuTiP collapse-operator spec for {spec['platform']} (T2 = {spec['t2_s']:.3e} s):")
        for ch in serializable["channels"]:
            print(f"  {ch['channel']:<20}: rate={ch['rate_hz']:.3e} Hz -> c_op = sqrt({ch['lindblad_rate']:.3e}) * sigmaz()")
        return 0

    params = export_qiskit_noise_params(cfg, gate_time_s=gate_time_s, include_dp=include_dp)
    if as_json:
        print(json.dumps(params, indent=2))
        return 0
    print(f"Qiskit Aer phase-damping params for {params['platform']}:")
    print(f"  gamma_total_hz : {params['gamma_total_hz']:.3e} Hz (T2 = {params['t2_s']:.3e} s)")
    print(f"  gate_time_s    : {params['gate_time_s']:.3e} s")
    print(f"  p_phase        : {params['p_phase']:.6e}")
    return 0


def generate_markdown_report() -> str:
    """Generate live-computed Markdown benchmark tables synced with the codebase."""
    budgets = [evaluate_platform_budget(cfg) for cfg in DEFAULT_OPTOMECHANICAL_PLATFORMS]
    hw_rows = evaluate_hardware_t2_floors()

    lines = [
        "### Optomechanical & Free-Fall Decoherence Budgets",
        "",
        "| Platform | `Gamma_DP` [Hz] | `Gamma_CSL_GRW` [Hz] | `Gamma_env` [Hz] | Dominant Channel | `SNR_DP` |",
        "|---|---:|---:|---:|---|---:|",
    ]
    for b in budgets:
        lines.append(
            f"| `{b['name']}` | `{b['Gamma_DP_Hz']:.3e}` | `{b['Gamma_CSL_GRW_Hz']:.3e}` | "
            f"`{b['Gamma_env_total_Hz']:.3e}` | `{b['dominant_bottleneck_channel']}` | `{b['SNR_DP']:.3e}` |"
        )
    lines.extend([
        "",
        "### Quantum Hardware `T2_DP` Ceilings",
        "",
        "| Hardware Platform | `Gamma_DP` [Hz] | `T2_DP` [s] | Lab `T2` [s] | DP Limit < Lab `T2` |",
        "|---|---:|---:|---:|:---:|",
    ])
    for hw in hw_rows:
        flag = "Yes" if hw["DP_dominant_over_lab"] else "No"
        lines.append(
            f"| `{hw['platform']}` | `{hw['Gamma_DP_Hz']:.3e}` | `{hw['T2_DP_limit_s']:.3e}` | "
            f"`{hw['lab_T2_s']:.2e}` | {flag} |"
        )
    return "\n".join(lines)


def _cmd_report(as_json: bool) -> int:
    budgets = [evaluate_platform_budget(cfg) for cfg in DEFAULT_OPTOMECHANICAL_PLATFORMS]
    hw_rows = evaluate_hardware_t2_floors()
    if as_json:
        print(json.dumps({"optomechanical_budgets": budgets, "hardware_t2_floors": hw_rows}, indent=2))
        return 0
    print(generate_markdown_report())
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="qdeco-bench",
        description="Open-source quantum decoherence, Lindblad/Fokker-Planck, and quantum chaos benchmarks.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_budget = sub.add_parser("budget", help="Evaluate 5-channel environmental + DP/CSL decoherence budgets.")
    p_budget.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_hw = sub.add_parser("hardware", help="Compare gravitational T2_DP bounds across hardware platforms.")
    p_hw.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_lind = sub.add_parser("lindblad", help="Run Lindblad pointer einselection benchmark.")
    p_lind.add_argument("--p0", type=float, default=0.70, help="Initial |0> Born probability weight.")
    p_lind.add_argument("--gamma", type=float, default=1.50, help="Dephasing rate gamma.")
    p_lind.add_argument("--method", choices=("exact", "rk4"), default="exact", help="Propagator method.")
    p_lind.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_chaos = sub.add_parser("chaos", help="Run 2D Poisson -> GOE -> GUE and SFF scrambling benchmark.")
    p_chaos.add_argument("--alpha", type=float, default=0.137, help="Peierls magnetic flux parameter.")
    p_chaos.add_argument("--nx", type=int, default=48, help="Grid points along x.")
    p_chaos.add_argument("--ny", type=int, default=34, help="Grid points along y.")
    p_chaos.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_sweep = sub.add_parser("sweep", help="Sweep a physical parameter across a platform budget.")
    p_sweep.add_argument("--platform", default="Ground_Meissner_Nb_1um_FreeFall_NbShield", help="Preset platform name.")
    p_sweep.add_argument("--param", default="p_mbar", help="PlatformConfig field to sweep.")
    p_sweep.add_argument("--start", type=float, default=1.0e-16, help="Sweep start value.")
    p_sweep.add_argument("--stop", type=float, default=1.0e-12, help="Sweep end value.")
    p_sweep.add_argument("--points", type=int, default=5, help="Number of grid points.")
    p_sweep.add_argument("--log", action="store_true", help="Use logarithmic grid spacing.")
    p_sweep.add_argument("--json", action="store_true", help="Emit JSON output.")
    p_sweep.add_argument("--csv", action="store_true", help="Emit CSV output.")

    p_export = sub.add_parser("export", help="Export calibrated QuTiP or Qiskit Aer noise parameters.")
    p_export.add_argument("--platform", default="Ground_Meissner_Nb_1um_FreeFall_NbShield", help="Preset platform name.")
    p_export.add_argument("--target", choices=("qutip", "qiskit"), default="qutip", help="Target framework.")
    p_export.add_argument("--gate-time-s", type=float, default=1.0e-6, help="Gate duration [s] for Qiskit Aer.")
    p_export.add_argument("--include-dp", action="store_true", help="Include Diosi-Penrose collapse channel.")
    p_export.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_report = sub.add_parser("report", help="Generate live-computed Markdown benchmark tables.")
    p_report.add_argument("--json", action="store_true", help="Emit JSON output.")

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "budget":
        return _cmd_budget(args.json)
    if args.command == "hardware":
        return _cmd_hardware(args.json)
    if args.command == "lindblad":
        return _cmd_lindblad(args.p0, args.gamma, args.method, args.json)
    if args.command == "chaos":
        return _cmd_chaos(args.alpha, args.nx, args.ny, args.json)
    if args.command == "sweep":
        return _cmd_sweep(
            args.platform, args.param, args.start, args.stop, args.points, args.log, args.json, args.csv
        )
    if args.command == "export":
        return _cmd_export(args.platform, args.target, args.gate_time_s, args.include_dp, args.json)
    if args.command == "report":
        return _cmd_report(args.json)
    parser.error(f"Unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
