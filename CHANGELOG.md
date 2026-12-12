# Changelog

## [0.3.2] - 2026-12-12

### Fixed
- **Exact 3D Biot–Savart Magnetic Johnson Gradient PSD & Spherical Demagnetization (`qdeco_bench.decoherence.magnetic_johnson_noise_hz`):**
  - Replaced the isotropic-style `3/(16*pi)` prefactor with exact Varpula–Poutanen / Henkel–Pötting Biot–Savart integration for normal bias $\mathbf{B}_0 \parallel \hat{z}$: `1/(64*pi)` for parallel separations (`orientation="parallel"`, $\partial_x B_z$, `12x` lower) and `1/(32*pi)` for normal separations (`orientation="normal"`, $\partial_z B_z$, `6x` lower).
  - Applied the exact spherical demagnetization factor $\chi_{\mathrm{eff}} = \chi_{\mathrm{mag}} / (1 + \chi_{\mathrm{mag}}/3)$, giving $\chi_{\mathrm{eff}} = -3/2$ (`2.25x` rate enhancement in $\mu^2$) for an ideal Meissner sphere ($\chi_{\mathrm{mag}} = -1$).
  - Added independent Biot–Savart algebraic and demagnetization verification tests in `tests/test_decoherence.py`.

## [0.3.0] - 2026-12-09

### Added
- **QuTiP & Qiskit Aer Noise-Model Exporters (`src/qdeco_bench/exporters.py`):**
  - `export_qutip_dephasing_spec` & `to_qutip_collapse_ops` converting physical 5-channel decoherence rates into exact `sqrt(Gamma_k / 2) * sigmaz()` Lindblad collapse operators.
  - `export_qiskit_noise_params` & `to_qiskit_noise_model` computing exact gate-level phase-damping probabilities `p_phase = 1 - exp(-2 * Gamma_total * gate_time_s)`.
  - Optional dependency extras `[qutip]` and `[qiskit]` in `pyproject.toml`, plus live `QuTiP` integration test executed in GitHub Actions CI.
- **Parameter Sweeps & Expanded Cited Hardware Presets (`src/qdeco_bench/decoherence.py`):**
  - `sweep_platform_parameter` helper + `qdeco-bench sweep` CLI (`--log`, `--csv`, `--json`).
  - `qdeco-bench export` CLI (`--target qutip|qiskit`).
  - Expanded hardware benchmark table from 5 to **8** cited experimental platforms (`Superconducting_Fluxonium_Qubit`, `Diamond_NV_Center_Spin`, `Optical_87Sr_Lattice_Clock`) with DOIs/citations.
- **Submission & Ecosystem Kit:**
  - `docs/VIDEO_PITCH_SCRIPT.md` (2-minute Unitary Foundation application pitch + terminal demo commands).
  - `docs/ECOSYSTEM_SUBMISSIONS.md` (PyPI, QOSF `awesome-quantum-software`, Discord/GitHub Discussions templates).
  - `paper/paper.md` and `paper/paper.bib` (complete JOSS manuscript draft).

## [0.2.0] - 2026-12-09
- Audited 6 physics/dimensional fixes across CSL, blackbody emission/absorption, Biot–Savart magnetic Johnson noise, Joos–Zeh gas scaling, 1/4 seismic PSD, explicit `t_gas_k`, exact CPTP Liouvillian propagator, `<r> +/- stderr`, `docs/MODELS.md`, and multi-OS CI.

## [0.1.0] - 2026-12-08
- Initial public release.
