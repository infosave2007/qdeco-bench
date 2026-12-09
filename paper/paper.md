---
title: 'qdeco-bench: A Five-Channel Quantum Decoherence Auditor, Open-Quantum Solver Suite, and Noise-Model Exporter'
tags:
  - Python
  - quantum computing
  - quantum decoherence
  - open quantum systems
  - optomechanics
  - quantum chaos
authors:
  - name: Oleg Kirichenko
    orcid: 0009-0001-1036-3265
    affiliation: 1
affiliations:
  - name: Independent Researcher
    index: 1
date: 09 December 2026
bibliography: paper.bib
---

# Summary

`qdeco-bench` is a lightweight, MIT-licensed Python package (`numpy` and `scipy` core dependencies) for auditing environmental decoherence budgets, validating open-quantum-system propagators, benchmarking two-dimensional spectral scrambling, and exporting physically calibrated noise channels into mainstream quantum simulation frameworks (`QuTiP` and `Qiskit Aer`). It provides both a programmable Python API and a JSON/CSV command-line interface (`qdeco-bench`) backed by quadrature-checked physics implementations and automated documentation synchronization.

# Statement of Need

Simulating open quantum hardware and macroscopic superposition experiments requires translating laboratory parameters---vacuum chamber pressure, residual gas temperature, cryostat shield conductivity, optical tweezer intensity, and mechanical trap noise---into Lindblad dephasing rates $\Gamma_k$ or gate-level Kraus error probabilities. In practice, researchers routinely assemble these estimates in ad-hoc scripts, making subtle errors surprisingly common: confusing one-sided and two-sided power spectral densities in seismic trap heating (a $4\times$ error), omitting slab thickness or using an incorrect distance power in Biot--Savart magnetic Johnson noise, overestimating thermal photon emission by replacing $R^3$ dipole polarizability with sphere volume, or relying on large-radius heuristics in Continuous Spontaneous Localization (CSL) models that underestimate collapse rates by nearly $5\times$.

General-purpose quantum frameworks such as `QuTiP` [@Johansson2013] and `Qiskit` [@Qiskit2024] provide powerful master-equation and noisy-circuit engines once jump rates or `NoiseModel` parameters are known, but they do not compute first-principles chamber and environmental decoherence budgets. `qdeco-bench` bridges this gap with a modular, citation-backed physical layer whose output exports directly to `QuTiP` collapse operators and `Qiskit Aer` phase-damping models.

# Functionality and Architecture

The package is structured into four cleanly separated modules:

1. **`qdeco_bench.decoherence`**: Evaluates five simultaneous environmental localization rates---residual kinetic gas scattering interpolating from the long-wavelength Joos--Zeh limit to short-wavelength geometric saturation [@Joos1985], blackbody Rayleigh scattering plus detailed-balance $R^3$ thermal emission and absorption [@RomeroIsart2011], Mie-capped optical tweezer photon recoil, Henkel--Potting Biot--Savart magnetic Johnson wall gradient noise [@Henkel1999] with explicit slab thickness and attenuation, and trap-gradient seismic noise---alongside exact uniform-sphere Di\'osi--Penrose self-energy rates [@Diosi1987; @Penrose1996] and 3D $k$-space CSL quadrature [@Nimmrichter2014]. Includes eight cited hardware $T_2$ coherence presets and parameter-sweep utilities (`sweep_platform_parameter`).
2. **`qdeco_bench.exporters`**: Translates audited 5-channel `PlatformConfig` budgets into calibrated pure-dephasing Lindblad jump rates $\gamma_k = \Gamma_k / 2$ (`export_qutip_dephasing_spec`, `to_qutip_collapse_ops`) and single-gate phase-damping probabilities $p_{\mathrm{phase}} = 1 - \exp(-2\Gamma_{\mathrm{total}}t_{\mathrm{gate}})$ (`export_qiskit_noise_params`, `to_qiskit_noise_model`).
3. **`qdeco_bench.open_quantum`**: Provides a strictly CPTP Liouvillian superoperator matrix-exponential propagator (`solve_lindblad_exact`), a lightweight explicit RK4 integrator (`solve_lindblad_rk4`), a mass-conserving 2D finite-volume Crank--Nicolson Fokker--Planck solver, and wavefunction uncertainty metrics (Heisenberg, Bialynicki-Birula--Mycielski entropic sum, Quantum Fisher Information, and Mandelstam--Tamm quantum speed limits).
4. **`qdeco_bench.chaos`**: Benchmarks integrable Poisson lattices, time-reversal symmetric chaotic cavities (GOE), and Peierls magnetic-flux cavities (GUE) using adjacent level-spacing ratio statistics $\langle r \rangle \pm \mathrm{SE}$ against exact Wigner-surmise curves [@Atas2013] alongside Gaussian-filtered Spectral Form Factors.

# Verification and Physics Audit

Every physical channel is verified in an automated `pytest` suite executed across Linux, macOS, and Windows CI runners (including live `QuTiP` `mesolve` integration tests): independent 3D `scipy.integrate.quad` checks for CSL across $\alpha \in [0.01, 10]$ and picometer small-displacement scaling, detailed-balance equality of thermal blackbody emission and absorption, Biot--Savart $d^{-3}$ and $t_{\mathrm{wall}} d^{-4}$ geometric scaling, Joos--Zeh low-temperature gas limits, strict CPTP positivity under stiff non-commuting Lindblad evolution, and automated synchronization checking that `README.md` tables match live `qdeco-bench report` calculations verbatim.

# Acknowledgements

The author thanks the developers of NumPy, SciPy, QuTiP, and Qiskit for foundational open-source scientific infrastructure.

# References
