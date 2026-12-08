"""Command-line interface for qdeco-bench."""
from __future__ import annotations

import argparse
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
    spacing_ratios,
    spectral_form_factor,
    unfold_spectrum,
)
from .decoherence import (
    DEFAULT_OPTOMECHANICAL_PLATFORMS,
    evaluate_hardware_t2_floors,
    evaluate_platform_budget,
)
from .open_quantum import run_pointer_dephasing_benchmark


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


def _cmd_lindblad(p0: float, gamma: float, as_json: bool) -> int:
    res = run_pointer_dephasing_benchmark(p0=p0, gamma=gamma)
    if as_json:
        print(json.dumps(res, indent=2))
        return 0
    print(f"Lindblad Z-dephasing (p0={res['p0']:.2f}, p1={res['p1']:.2f}, gamma={res['gamma']:.2f}):")
    print(f"  Max trace error       : {res['max_trace_err']:.3e}")
    print(f"  Max Born weight drift : {res['max_born_weight_drift']:.3e}")
    print(f"  Min eigenvalue        : {res['min_eigenvalue']:.3e}")
    print(f"  Coherence rel err     : {res['coherence_rel_err']:.3e}")
    print(f"  S_vN(T) vs Shannon    : {res['S_vN_final']:.6f} vs {res['Shannon_exact']:.6f}")
    return 0


def _cmd_chaos(alpha: float, nx: int, ny: int, as_json: bool) -> int:
    ev_p, herm_p = build_integrable_2d_lattice(nx=max(15, nx - 5), ny=max(15, ny + 1))
    ev_g, herm_g, n_sites = build_magnetic_cavity_2d(alpha_flux=0.0, nx=nx, ny=ny)
    ev_u, herm_u, _ = build_magnetic_cavity_2d(alpha_flux=alpha, nx=nx, ny=ny)

    r_p = float(np.mean(spacing_ratios(ev_p)))
    r_g = float(np.mean(spacing_ratios(ev_g)))
    r_u = float(np.mean(spacing_ratios(ev_u)))

    taus = np.linspace(0.03, 1.50, 90)
    pois_runs = [
        spectral_form_factor(unfold_spectrum(build_integrable_2d_continuum(asp)), taus)
        for asp in (0.5 * math.pi, math.sqrt(2.0), math.sqrt(3.0), math.sqrt(5.0), math.e / 2.0)
    ]
    kernel_p = np.ones(7, dtype=np.float64) / 7.0
    k_p = np.convolve(np.mean(pois_runs, axis=0), kernel_p, mode="same")
    k_u = spectral_form_factor(unfold_spectrum(ev_u), taus, smooth_window=5)
    sff_p = analyze_sff_regimes(taus, k_p)
    sff_u = analyze_sff_regimes(taus, k_u)

    payload = {
        "cavity_sites": n_sites,
        "alpha_flux": alpha,
        "hermiticity_max_err": max(herm_p, herm_g, herm_u),
        "spacing_ratios": {
            "Poisson_2D": r_p,
            "Poisson_ref": R_MEAN_POISSON,
            "GOE_2D": r_g,
            "GOE_ref": R_MEAN_GOE,
            "Magnetic_GUE_2D": r_u,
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
    print(f"2D Spectral Transition (N_sites={n_sites}, alpha={alpha:.3f}):")
    print(f"  <r> Poisson 2D : {r_p:.4f} (exact {R_MEAN_POISSON:.4f})")
    print(f"  <r> Cavity GOE : {r_g:.4f} (exact {R_MEAN_GOE:.4f})")
    print(f"  <r> Flux GUE   : {r_u:.4f} (exact {R_MEAN_GUE:.4f})")
    print(f"  SFF ramp slope : Poisson {sff_p['ramp_slope']:.3f} vs Flux GUE {sff_u['ramp_slope']:.3f}")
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

    p_lind = sub.add_parser("lindblad", help="Run exact CPTP Lindblad pointer einselection benchmark.")
    p_lind.add_argument("--p0", type=float, default=0.70, help="Initial |0> Born probability weight.")
    p_lind.add_argument("--gamma", type=float, default=1.50, help="Dephasing rate gamma.")
    p_lind.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_chaos = sub.add_parser("chaos", help="Run 2D Poisson -> GOE -> GUE and SFF scrambling benchmark.")
    p_chaos.add_argument("--alpha", type=float, default=0.137, help="Peierls magnetic flux parameter.")
    p_chaos.add_argument("--nx", type=int, default=34, help="Grid points along x.")
    p_chaos.add_argument("--ny", type=int, default=24, help="Grid points along y.")
    p_chaos.add_argument("--json", action="store_true", help="Emit JSON output.")

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "budget":
        return _cmd_budget(args.json)
    if args.command == "hardware":
        return _cmd_hardware(args.json)
    if args.command == "lindblad":
        return _cmd_lindblad(args.p0, args.gamma, args.json)
    if args.command == "chaos":
        return _cmd_chaos(args.alpha, args.nx, args.ny, args.json)
    parser.error(f"Unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
