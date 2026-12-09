# Unitary Fund Microgrant Application Draft (`qdeco-bench`)

> **Notes Before Submission (`[FILL IN]`):**
> - Fill in the two `[FILL IN]` items in Section 1 & Section 5 (applicant background and weekly time commitment).
> - Verify headings and word limits against the live Unitary Fund microgrant web form before submitting.

---

## 1. Project Overview

- **Project Name:** `qdeco-bench`: Noise-Budget Auditing & QuTiP/Qiskit Export for Quantum Hardware and Optomechanical Systems
- **Requested Grant:** **\$4,000 USD** (12-week scope)
- **Repository:** https://github.com/infosave2007/qdeco-bench (`v0.2.0`, MIT License)
- **Maintainer:** Oleg Kirichenko (`urevich55@gmail.com`) — `[FILL IN: 2 sentences on your software/physics background and weekly hours committed over the 12-week grant]`

---

## 2. Problem & Community Utility

Quantum hardware engineers and levitated-optomechanics groups routinely re-implement environmental decoherence estimates (residual gas scattering, blackbody scattering/emission/absorption, photon recoil, magnetic Johnson wall noise, and mechanical trap noise) across brittle one-off scripts. Errors in PSD conventions ($1$-sided vs. $2$-sided factors), thin-slab vs. half-space wall geometry, or hidden vacuum-temperature floors frequently produce order-of-magnitude discrepancies.

`qdeco-bench` provides a tested, MIT-licensed, pure `numpy` + `scipy` reference baseline (28 automated unit, quadrature, and documentation-sync tests, documented equations in `docs/MODELS.md`) that computes calibrated multi-channel dephasing budgets and compares competing noise bottlenecks across superconducting qubits, trapped ions, optical tweezers, cryogenic free-fall traps, and space architectures.

With Unitary Fund support, `qdeco-bench` will bridge directly into mainstream open-source quantum simulation stacks (**QuTiP** and **Qiskit Aer**) so practitioners can convert physical chamber/trap parameters directly into calibrated open-system noise operators without re-deriving formulas from scattered literature.

---

## 3. Honest Current Project Status

- **What already works (`v0.2.0`):** Pure `numpy`+`scipy` core with independent numerical quadrature cross-checks, exact CPTP Liouvillian propagator (`expm`), 2D Crank–Nicolson Fokker–Planck solver, 2D spectral chaos diagnostics with standard errors, CLI with `--json` and `report` table synchronization, multi-OS CI (Ubuntu/macOS/Windows, Python 3.10–3.13).
- **Current adoption:** Single maintainer, `v0.2.0` just released; **zero external contributors or production users yet**. Building QuTiP/Qiskit Aer exporters and clean PyPI packaging is specifically aimed at making `qdeco-bench` directly adoptable by the existing Unitary Fund software ecosystem.

---

## 4. Work Packages & Acceptance Criteria (12 Weeks, \$4,000)

### WP1 — QuTiP & Qiskit Aer Noise-Model Exporters (Weeks 1–5)
- **Deliverables:** Optional extras (`pip install "qdeco-bench[qutip]"` and `"[qiskit]"`) providing `to_qutip_collapse_ops(cfg)` and `to_qiskit_noise_model(hw_spec)` translating `PlatformConfig` budgets and `HardwarePlatformSpec` into QuTiP `Qobj` rates and Qiskit Aer `phase_damping_error` / `thermal_relaxation_error` channels.
- **Acceptance Criteria:** Automated integration tests in CI verifying exported QuTiP `mesolve` / Qiskit Aer `AerSimulator` dephasing rates match analytical `Gamma_env_total_Hz` within `1%`.

### WP2 — Published Experimental Preset Catalog & CLI Parameter Sweeps (Weeks 6–9)
- **Deliverables:** `10+` peer-reviewed literature presets (superconducting fluxonium, SiV/NV centers in diamond, Yb+ optical clocks, nanoparticle feedback-cooled traps) with DOI citations, plus `qdeco-bench sweep --param pressure_mbar` exporting CSV/JSON sensitivity curves.
- **Acceptance Criteria:** Every preset linked to its published parameter table and verified by unit/regression tests; CLI sweep handles edge cases (`param = 0`) cleanly.

### WP3 — PyPI Release, Documentation Site & Reproducible Notebooks (Weeks 10–12)
- **Deliverables:** Publish `qdeco-bench 0.3.0` on PyPI, build `MkDocs` API documentation site deployed to GitHub Pages, and add 2 Jupyter tutorials (optomechanical bottleneck analysis & QuTiP export walkthrough).
- **Acceptance Criteria:** Fresh `pip install qdeco-bench` passes smoke suite cleanly on Linux/macOS/Windows; tutorials execute cleanly under CI via `nbconvert --execute`.

---

## 5. Risks & Mitigations

| Risk | Mitigation |
|---|---|
| Dependency drift / API changes in QuTiP 5 vs Qiskit Aer | Keep optional exporters strictly isolated behind extra dependencies; core `qdeco_bench` stays `numpy` + `scipy` only with optional CI matrix job. |
| Single maintainer bandwidth | Scope strictly bounded to 3 WPs (12 weeks); `[FILL IN: state guaranteed weekly hours, e.g., 10-12 hrs/week]`. |
| Low initial adoption without community outreach | Publish on PyPI, share reproducible notebooks in Unitary Fund Discord / QuTiP discussions, and add `CITATION.cff` + preset PR template. |

---

## 6. Budget Breakdown (\$4,000 USD)

| Category | Amount | Description |
|---|---:|---|
| Maintainer Engineering (WP1 & WP2) | \$2,800 | QuTiP / Qiskit Aer exporter adapters, 10+ cited presets, CLI sweep, integration tests |
| Documentation, Tutorials & PyPI Release (WP3) | \$800 | MkDocs site, 2 executable tutorial notebooks, PyPI packaging & release automation |
| Benchmarking & Multi-Platform QA | \$400 | Extended CI verification across dependency matrices (`qutip`, `qiskit-aer`, `numpy`/`scipy` min/latest) |
| **Total Requested** | **\$4,000** | |
