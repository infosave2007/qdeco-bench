# Changelog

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
