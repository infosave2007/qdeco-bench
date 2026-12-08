# Unitary Fund Microgrant Application Draft (`qdeco-bench`)

> **Submission Note (`[Personalize before submission]`):**
> Review and personalize fields marked `[Personalize ...]` (applicant biography, GitHub repository URL after pushing, and availability timeline) before submitting via the official Unitary Fund microgrant form.

---

## 1. Project Summary

- **Project Title:** `qdeco-bench`: Open-Source Five-Channel Quantum Decoherence, Lindblad/Fokker–Planck, and Spectral Scrambling Benchmarks
- **Applicant:** Oleg Kirichenko (`urevich55@gmail.com`) — `[Personalize: brief 2-sentence independent researcher / developer background]`
- **License:** MIT Open-Source License
- **Repository:** `[Personalize: https://github.com/infosave2007/qdeco-bench after pushing]`
- **Requested Microgrant:** **\$4,000 USD**

`qdeco-bench` is a lightweight, fully tested Python package (`numpy` + `scipy` only) delivering reproducible physical benchmarks across three interconnected areas of quantum technology:

1. **Five-channel environmental decoherence & collapse budgeting** for levitated optomechanics, superconducting circuits, and trapped ions (residual gas scattering, blackbody Rayleigh/emission photon noise, optical tweezer recoil, magnetic Johnson wall noise with superconducting Meissner shielding, and trap-gradient seismic vibration), directly computing experimental `SNR` and maximum residual vacuum thresholds `P_max`.
2. **CPTP open-quantum-system and quantum-information verification tools**, including a trace- and positivity-preserving Lindblad master-equation solver, a 2D mass-conserving Crank–Nicolson Fokker–Planck Born-relaxation solver, and wavefunction uncertainty metrics (Heisenberg, Białynicki-Birula–Mycielski entropic uncertainty, Quantum Fisher Information, and Mandelstam–Tamm speed limits).
3. **2D quantum chaos & Spectral Form Factor (SFF) diagnostics** enabling clean numerical studies of `Poisson -> GOE -> GUE` transitions in Peierls-flux tight-binding billiards, Wigner-surmise comparisons, and slope–dip–ramp–plateau scrambling ramps.

---

## 2. Problem & Community Need

In macroscopic quantum-superposition experiments and noisy quantum hardware design, researchers regularly compute isolated noise channels in ad-hoc scripts, often overlooking competing bottlenecks—for example, optical tweezer photon recoil (`~4e13 Hz`) completely masking gravitational or anomalous dephasing in `200 nm` silica traps, or unshielded magnetic Johnson noise near metallic cryostat walls. Meanwhile, benchmarks bridging quantum thermodynamics (`S_vN`), entropic uncertainty bounds (`S_x + S_p`), and many-body spectral rigidity (Spectral Form Factors) rarely live in a single lightweight, CI-tested, pip-installable package with strict negative controls.

`qdeco-bench` fills this gap by providing an audited, modular baseline library that requires zero proprietary dependencies, runs its entire unit/physics verification suite in seconds, and exposes both Python APIs and `--json` CLI pipelines.

---

## 3. Technical Deliverables & 12-Week Milestone Plan

Already completed in v0.1.0 (ready at application time):
- Core package (`src/qdeco_bench/{decoherence,open_quantum,chaos,cli}.py`), MIT license, GitHub Actions CI, and unit-test suite verifying analytical limits, conservation laws (`< 1e-13`), and physical negative controls.

Planned deliverables funded by the **\$4,000** Unitary Fund microgrant (Weeks 1–12):
- **Weeks 1–4 — Adapters for QuTiP, Qiskit Aer & PennyLane:** Export calibrated 5-channel `gamma_k` budgets and hardware `T2_DP` ceilings directly into `qutip.Qobj` collapse operators and `qiskit_aer.noise.NoiseModel` thermal/dephasing channels, plus interactive Jupyter tutorials.
- **Weeks 5–8 — Expanded Experimental Presets & Multi-Qubit Lindblad Chains:** Add 10+ published experimental configurations (NV centers, superconducting fluxonium, optical lattice clocks, Penning traps, levitated nanoparticles with active feedback cooling) and sparse vectorized multi-qubit XXZ/SYK scrambling benchmarks with SFF error bars.
- **Weeks 9–12 — PyPI Release, Documentation Site & Benchmarks:** Publish `v0.2.0` to PyPI, build Sphinx/MkDocs API docs with reproducible benchmark notebooks, and integrate automated parameter sweeps (`P_mbar`, `T_env_K`, `radius_m`) into the CLI.

---

## 4. Open-Source Impact & Sustainability

- Permissive **MIT License** ensures barrier-free reuse across academic labs and open-source quantum frameworks.
- Modular `dataclasses` + pure `numpy`/`scipy` architecture keeps maintenance overhead low and CI fast (`< 15s` across Python 3.9–3.12).
- Clear contribution guidelines and negative-control test templates encourage experimental groups to submit PRs with new trap or qubit noise presets.

---

## 5. Budget Breakdown (\$4,000 USD)

| Item | Allocation | Purpose |
|---|---:|---|
| Core Engineering & Ecosystem Adapters (QuTiP / Qiskit) | \$2,600 | Implementation, test coverage, and PyPI `v0.2.0` release |
| Documentation, Tutorials & Interactive Benchmark Notebooks | \$800 | Sphinx/MkDocs site and reproducible optomechanics/SFF notebooks |
| Compute / CI & Benchmarking Infrastructure | \$600 | Multi-architecture CI testing and large-N sparse SFF ensemble validation |
| **Total Requested** | **\$4,000** | |
