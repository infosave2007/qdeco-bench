# qdeco-bench

[![CI](https://github.com/infosave2007/qdeco-bench/actions/workflows/ci.yml/badge.svg)](https://github.com/infosave2007/qdeco-bench/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](pyproject.toml)

**`qdeco-bench`** is an open-source Python benchmark suite for **5-channel quantum decoherence budgeting**, **open-quantum-system solvers**, and **2D quantum chaos / spectral scrambling diagnostics**.

It gives quantum hardware engineers, levitated-optomechanics experimentalists, and open-quantum-systems researchers fast, deterministic, dependency-light (`numpy` + `scipy`) tools with documented physical regimes ([`docs/MODELS.md`](docs/MODELS.md)):

1. **Five-Channel Environmental Decoherence & Collapse Floors (`qdeco_bench.decoherence`)**:
   - Kinetic residual gas scattering (Joos–Zeh/Hornberger interpolation between long-wavelength $\Delta x^2$ scaling and geometric saturation)
   - Blackbody photon Rayleigh scattering, internal thermal emission, and background absorption (Romero-Isart 2011 $R^3$ dipole model with detailed balance)
   - Optical tweezer photon-recoil heating (Mie-capped Rayleigh cross section)
   - Thermal magnetic Johnson wall noise from Biot–Savart / Henkel–Pötting PSD (half-space $d^{-3}$ and finite slab $t_{\mathrm{wall}}$ with explicit `shield_attenuation`)
   - Seismic / mechanical trap-gradient noise (one-sided displacement PSD $S_x$ convention)
   - Extended uniform-sphere Diósi–Penrose (`Gamma_DP`), uniform-sphere 3D k-space CSL (`GRW` & `Adler`), and hardware `T2_DP` coherence ceilings.
2. **Open-Quantum Solvers & Information Bounds (`qdeco_bench.open_quantum`)**:
   - Strict CPTP Liouvillian superoperator propagator `solve_lindblad_exact` ($\exp(\mathcal{L}t)$ via `scipy.linalg.expm`) plus explicit RK4 solver `solve_lindblad_rk4` for small-step integration.
   - Mass-conserving 2D finite-volume Crank–Nicolson Fokker–Planck solver for double-slit + phase-vortex relaxation under the H-theorem.
   - Wavefunction uncertainty suite: Heisenberg `dx * dp`, Białynicki-Birula–Mycielski (BBM) entropic sum `S_x + S_p >= 1 + ln(pi)`, Quantum Fisher Information, GUP bounds, and Mandelstam–Tamm quantum speed limits.
3. **2D Quantum Chaos & Spectral Form Factor Diagnostics (`qdeco_bench.chaos`)**:
   - Integrable 2D lattices/continuum billiards (Poisson), T-symmetric desymmetrized stadium cavities (GOE), and Peierls magnetic-flux cavities (GUE) with finite-sample `<r> +/- stderr` vs. Atas *et al.* (2013) Wigner surmises (`Poisson: 0.3863`, `GOE: 0.5307`, `GUE: 0.5996`).
   - Polynomial spectral unfolding and Gaussian-filtered Spectral Form Factor (SFF) extracting dip, linear scrambling ramp slope, and plateau.

---

## Installation

```bash
pip install -e .
```

For development and tests:

```bash
pip install -e ".[dev]"
pytest -v
```

---

## Quickstart (CLI)

```bash
# 1. Compare 5-channel decoherence budgets & DP SNR across optomechanical setups
qdeco-bench budget

# 2. Evaluate gravitational T2_DP floors against quantum hardware coherence times
qdeco-bench hardware

# 3. Run CPTP exact exponential Lindblad pointer einselection benchmark (0.70, 0.30)
qdeco-bench lindblad --p0 0.70 --gamma 1.5 --method exact

# 4. Run 2D Poisson -> GOE -> GUE spacing statistics (+/- stderr) & SFF diagnostics
qdeco-bench chaos --alpha 0.137 --nx 48 --ny 34

# 5. Print live-computed Markdown benchmark tables
qdeco-bench report
```

Every subcommand supports `--json` for machine-readable output.

---

## Verified Benchmark Tables

Generated directly from code (`qdeco-bench report` — checked against live code in `tests/test_docs_sync.py`):

<!-- BEGIN:BENCHMARK_TABLES -->
### Optomechanical & Free-Fall Decoherence Budgets

| Platform | `Gamma_DP` [Hz] | `Gamma_CSL_GRW` [Hz] | `Gamma_env` [Hz] | Dominant Channel | `SNR_DP` |
|---|---:|---:|---:|---|---:|
| `Vienna_Optical_SiO2_200nm_Trap` | `1.750e-03` | `9.042e+03` | `4.022e+13` | `optical_recoil_Hz` | `4.351e-17` |
| `Ground_Laserless_Diamond_1um_FreeFall_NbShield` | `4.373e+01` | `4.341e+07` | `8.280e+00` | `gas_Hz` | `5.282e+00` |
| `Ground_Meissner_Nb_1um_FreeFall_NbShield` | `2.600e+02` | `2.581e+08` | `8.280e+00` | `gas_Hz` | `3.140e+01` |
| `Space_MAQRO_Diamond_500nm_1e16mbar` | `1.713e-01` | `5.646e+05` | `2.071e-02` | `gas_Hz` | `8.273e+00` |
| `Space_MAQRO_Diamond_1um_1e16mbar` | `4.373e+01` | `4.341e+07` | `8.280e-02` | `gas_Hz` | `5.282e+02` |

### Quantum Hardware `T2_DP` Ceilings

| Hardware Platform | `Gamma_DP` [Hz] | `T2_DP` [s] | Lab `T2` [s] | DP Limit < Lab `T2` |
|---|---:|---:|---:|:---:|
| `Superconducting_Transmon_Qubit` | `3.163e-15` | `3.161e+14` | `5.00e-04` | No |
| `Trapped_171Yb_Ion` | `6.126e-12` | `1.632e+11` | `1.00e+01` | No |
| `Optical_SiO2_100nm_Sphere` | `7.500e-04` | `1.333e+03` | `1.00e-02` | No |
| `Cryo_Meissner_Nb_1um_Sphere` | `2.600e+02` | `3.847e-03` | `1.00e-01` | Yes |
| `Cryo_10um_Nb_Membrane` | `2.315e+02` | `4.319e-03` | `1.00e-03` | No |
<!-- END:BENCHMARK_TABLES -->

---

## Documentation

- [Physical Models, Equations & Validity Limits](docs/MODELS.md)
- [Changelog](CHANGELOG.md)
- [Contributing Guide](CONTRIBUTING.md)
- [MIT License](LICENSE)
