# qdeco-bench

[![CI](https://github.com/infosave2007/qdeco-bench/actions/workflows/ci.yml/badge.svg)](https://github.com/infosave2007/qdeco-bench/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](pyproject.toml)

**`qdeco-bench`** is an open-source Python benchmark suite for **quantum decoherence budgeting**, **open-quantum-system solvers**, and **2D quantum chaos / spectral scrambling diagnostics**.

It gives quantum hardware engineers, levitated-optomechanics experimentalists, and open-quantum-systems researchers fast, deterministic, dependency-light (`numpy` + `scipy`) tools to audit:

1. **Five-Channel Environmental Decoherence & Collapse Floors (`qdeco_bench.decoherence`)**:
   - Kinetic residual gas scattering (vacuum localization saturation)
   - Blackbody photon Rayleigh scattering + internal thermal dipole emission
   - Optical tweezer photon-recoil heating (Mie-capped)
   - Conductive-wall magnetic Johnson noise (with optional superconducting Meissner screening)
   - Seismic / mechanical trap-gradient noise
   - Extended uniform-sphere Diósi–Penrose (`Gamma_DP`) and Continuous Spontaneous Localization (`CSL`, GRW & Adler) collapse rates + fundamental hardware `T2_DP` ceilings.
2. **CPTP Open-Quantum Solvers & Information Bounds (`qdeco_bench.open_quantum`)**:
   - General N-level RK4 Lindblad master-equation solver with machine-precision trace/positivity diagnostics and unequal Born-weight pointer einselection benchmarks.
   - Mass-conserving 2D finite-volume Crank–Nicolson Fokker–Planck solver for double-slit + phase-vortex relaxation under the H-theorem.
   - Wavefunction uncertainty suite: Robertson–Heisenberg `dx * dp`, Białynicki-Birula–Mycielski (BBM) entropic sum `S_x + S_p >= 1 + ln(pi)`, Quantum Fisher Information Cramér–Rao bound, generalized uncertainty length scales, and Mandelstam–Tamm quantum speed limits.
3. **2D Quantum Chaos & Spectral Form Factor Diagnostics (`qdeco_bench.chaos`)**:
   - Integrable 2D lattice (Poisson), T-symmetric desymmetrized 2D stadium-core cavity (GOE), and Peierls magnetic-flux cavity (GUE) tight-binding Hamiltonians.
   - Adjacent level-spacing ratio `<r>` distributions vs. closed-form Atas et al. (2013) Wigner surmises.
   - Polynomial spectral unfolding and Gaussian-filtered Spectral Form Factor (SFF) extracting slope–dip–ramp–plateau scrambling metrics.

---

## Installation

```bash
pip install -e .
```

For running tests:

```bash
pip install -e ".[dev]"
pytest -v
```

---

## Quickstart (CLI)

```bash
# 1. Compare 5-channel decoherence budgets & DP SNR across optomechanical setups
qdeco-bench budget

# 2. Evaluate gravitational T2_DP floors against real quantum hardware coherence times
qdeco-bench hardware

# 3. Verify CPTP Lindblad pointer einselection with unequal (0.70, 0.30) Born weights
qdeco-bench lindblad --p0 0.70 --gamma 1.5

# 4. Run 2D Poisson -> GOE -> GUE level spacing & SFF scrambling diagnostics
qdeco-bench chaos --alpha 0.137
```

Every subcommand supports `--json` for machine-readable CI/pipeline output.

---

## Python API Example

```python
from qdeco_bench import (
    DEFAULT_OPTOMECHANICAL_PLATFORMS,
    evaluate_platform_budget,
    run_pointer_dephasing_benchmark,
    build_magnetic_cavity_2d,
    spacing_ratios,
)
import numpy as np

# Five-channel decoherence budget on a 1 um cryogenic Meissner Nb sphere
nb_cfg = DEFAULT_OPTOMECHANICAL_PLATFORMS[2]
budget = evaluate_platform_budget(nb_cfg)
print(f"Gamma_DP = {budget['Gamma_DP_Hz']:.2f} Hz, SNR_DP = {budget['SNR_DP']:.2f}, bottleneck = {budget['dominant_bottleneck_channel']}")

# Unequal-weight pointer einselection benchmark (0.70 / 0.30)
ein = run_pointer_dephasing_benchmark(p0=0.70, gamma=1.5)
print(f"Born weight drift = {ein['max_born_weight_drift']:.2e}, S_vN = {ein['S_vN_final']:.5f}")

# 2D magnetic-flux cavity transition to GUE
evals_gue, herm_err, n_sites = build_magnetic_cavity_2d(alpha_flux=0.137)
print(f"Sites = {n_sites}, Hermiticity err = {herm_err:.1e}, <r> = {np.mean(spacing_ratios(evals_gue)):.4f}")
```

Run the bundled showcase script:

```bash
python3 examples/quickstart_benchmarks.py
```

---

## Verified Physical Benchmarks

| Benchmark Architecture | `Gamma_DP` [Hz] | `T2_DP` [s] | Dominant Env. Channel | `SNR_DP` |
|---|---:|---:|---|---:|
| Superconducting Transmon Qubit | `3.16e-15` | `3.16e+14` | Lab noise (`T2 ~ 0.5 ms`) | Blind (`~1e-18`) |
| Trapped `${}^{171}\mathrm{Yb}^+$` Ion | `6.13e-12` | `1.63e+11` | Lab noise (`T2 ~ 10 s`) | Blind (`~1e-11`) |
| Optical `200 nm` $\mathrm{SiO}_2$ Tweezer | `1.75e-03` | `5.71e+02` | Optical photon recoil (`4.02e+13 Hz`) | `4.35e-17` (No-Go) |
| Cryo Free-Fall `1 um` Diamond (`1e-14 mbar`) | `4.37e+01` | `2.29e-02` | Residual gas (`8.28 Hz`) | `5.28` |
| Cryo Free-Fall `1 um` Meissner Nb (`1e-14 mbar`) | `2.60e+02` | `3.85e-03` | Residual gas (`8.28 Hz`) | `31.02` |
| Space MAQRO `1 um` Diamond (`1e-16 mbar`) | `4.37e+01` | `2.29e-02` | Residual gas (`0.083 Hz`) | `528.18` |

---

## Project Layout

```text
qdeco-bench/
├── src/qdeco_bench/
│   ├── __init__.py
│   ├── decoherence.py     # 5-channel env noise, DP/CSL models, hardware T2 ceilings
│   ├── open_quantum.py    # CPTP Lindblad RK4, 2D Crank-Nicolson FP, BBM/QFI/QSL
│   ├── chaos.py           # 2D Poisson/GOE/GUE cavities, <r>, Wigner surmise, SFF
│   └── cli.py             # CLI entry points (`qdeco-bench`)
├── examples/
│   └── quickstart_benchmarks.py
├── tests/
│   ├── test_decoherence.py
│   ├── test_open_quantum.py
│   ├── test_chaos.py
│   └── test_cli.py
├── docs/
│   └── UNITARY_FUND_PROPOSAL.md
├── pyproject.toml
├── LICENSE
└── .github/workflows/ci.yml
```

## Contributing & License

Contributions, additional experimental platform presets, and QuTiP/Qiskit noise-model adapters are welcome via pull request. Licensed under the [MIT License](LICENSE).
