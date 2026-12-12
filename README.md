# qdeco-bench

[![CI](https://github.com/infosave2007/qdeco-bench/actions/workflows/ci.yml/badge.svg)](https://github.com/infosave2007/qdeco-bench/actions/workflows/ci.yml)
[![PyPI version](https://img.shields.io/pypi/v/qdeco-bench.svg)](https://pypi.org/project/qdeco-bench/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-green.svg)](pyproject.toml)

**`qdeco-bench`** is an open-source Python benchmark suite for **5-channel quantum decoherence budgeting**, **calibrated QuTiP / Qiskit Aer noise export**, **open-quantum-system solvers**, and **2D quantum chaos diagnostics**.

It gives quantum hardware engineers, levitated-optomechanics experimentalists, and open-quantum-systems researchers fast, deterministic, dependency-light (`numpy` + `scipy`) tools with documented physical regimes ([`docs/MODELS.md`](docs/MODELS.md)):

1. **Five-Channel Environmental Decoherence & Collapse Floors (`qdeco_bench.decoherence`)**:
   - Kinetic residual gas scattering (Joos–Zeh/Hornberger interpolation between long-wavelength $\Delta x^2$ scaling and geometric saturation)
   - Blackbody photon Rayleigh scattering, internal thermal emission, and background absorption (Romero-Isart 2011 $R^3$ dipole model with detailed balance)
   - Optical tweezer photon-recoil heating (Mie-capped Rayleigh cross section)
   - Thermal magnetic Johnson wall noise from Biot–Savart / Henkel–Pötting PSD (`1/(64*pi)` parallel, `1/(32*pi)` normal, half-space $d^{-3}$ and finite slab $t_{\mathrm{wall}}$, exact spherical demagnetization $\chi/(1+\chi/3)$, and explicit `shield_attenuation`)
   - Seismic / mechanical trap-gradient noise (one-sided displacement PSD $S_x$ convention)
   - Extended uniform-sphere Diósi–Penrose (`Gamma_DP`), uniform-sphere 3D k-space CSL (`GRW` & `Adler`), parameter sweeps (`sweep_platform_parameter`), and **8** cited hardware `T2_DP` ceilings.
2. **QuTiP & Qiskit Aer Noise-Model Exporters (`qdeco_bench.exporters`)**:
   - Calibrated collapse-operator specifications (`export_qutip_dephasing_spec`, `to_qutip_collapse_ops`) with $\gamma_k = \Gamma_k / 2$ so `qutip.mesolve` reproduces exact physical $T_2 = 1 / \Gamma_{\mathrm{total}}$.
   - Gate-calibrated phase-damping exports (`export_qiskit_noise_params`, `to_qiskit_noise_model`) with $p_{\mathrm{phase}} = 1 - \exp(-2\Gamma_{\mathrm{total}}t_{\mathrm{gate}})$ for Qiskit Aer.
3. **Open-Quantum Solvers & 2D Quantum Chaos (`open_quantum.py`, `chaos.py`)**:
   - Strict CPTP Liouvillian superoperator propagator `solve_lindblad_exact` ($\exp(\mathcal{L}t)$ via `scipy.linalg.expm`) plus explicit RK4 solver `solve_lindblad_rk4`.
   - Mass-conserving 2D finite-volume Crank–Nicolson Fokker–Planck solver (`41x41` double-slit + phase vortex) and BBM/QFI/QSL wavefunction uncertainty bounds.
   - Integrable 2D Poisson, T-symmetric GOE, and magnetic-flux GUE spectra with `<r> +/- stderr` vs. Atas *et al.* (2013) Wigner surmises and Gaussian-filtered SFF.

---

## Installation

Install from [PyPI](https://pypi.org/project/qdeco-bench/) (`numpy` + `scipy` only):

```bash
pip install qdeco-bench
```

With optional simulator integrations or development tests:

```bash
pip install "qdeco-bench[qutip]"
pip install "qdeco-bench[qiskit]"
pip install -e ".[dev]"
pytest -v
```

---

## Quickstart (CLI)

```bash
# 1. Compare 5-channel decoherence budgets & DP SNR across optomechanical setups
qdeco-bench budget

# 2. Evaluate gravitational T2_DP floors across 8 cited quantum hardware platforms
qdeco-bench hardware

# 3. Sweep vacuum pressure on a free-fall Nb sphere (supports --log, --csv, --json)
qdeco-bench sweep --platform Ground_Meissner_Nb_1um_FreeFall_NbShield --param p_mbar --start 1e-16 --stop 1e-12 --points 5 --log

# 4. Export calibrated collapse rates / phase-damping parameters for QuTiP or Qiskit Aer
qdeco-bench export --target qutip
qdeco-bench export --target qiskit --gate-time-s 1e-6

# 5. Run CPTP exact exponential Lindblad & 2D Poisson -> GOE -> GUE chaos checks
qdeco-bench lindblad --p0 0.70 --gamma 1.5 --method exact
qdeco-bench chaos --alpha 0.137 --nx 48 --ny 34
```

Every subcommand supports `--json` for machine-readable CI/pipeline integration.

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
| `Superconducting_Fluxonium_Qubit` | `3.952e-14` | `2.530e+13` | `1.50e-03` | No |
| `Trapped_171Yb_Ion` | `6.126e-12` | `1.632e+11` | `1.00e+01` | No |
| `Diamond_NV_Center_Spin` | `2.799e-19` | `3.573e+18` | `1.50e+00` | No |
| `Optical_87Sr_Lattice_Clock` | `7.872e-17` | `1.270e+16` | `3.00e+01` | No |
| `Optical_SiO2_100nm_Sphere` | `7.500e-04` | `1.333e+03` | `1.00e-02` | No |
| `Cryo_Meissner_Nb_1um_Sphere` | `2.600e+02` | `3.847e-03` | `1.00e-01` | Yes |
| `Cryo_10um_Nb_Membrane` | `2.315e+02` | `4.319e-03` | `1.00e-03` | No |
<!-- END:BENCHMARK_TABLES -->

---

## Documentation & Submission Assets

- [Physical Models, Equations & Validity Limits](docs/MODELS.md)
- [Unitary Foundation Microgrant Proposal](docs/UNITARY_FUND_PROPOSAL.md) & [2-Minute Video Pitch Script](docs/VIDEO_PITCH_SCRIPT.md)
- [PyPI, QOSF & Community Submission Kit](docs/ECOSYSTEM_SUBMISSIONS.md)
- [JOSS Paper Draft (`paper/paper.md`)](paper/paper.md)
- [Changelog](CHANGELOG.md) | [Contributing Guide](CONTRIBUTING.md) | [MIT License](LICENSE)
