# Unitary Foundation Microgrant Application (`qdeco-bench`)

> **Notes Before Submission (`[FILL IN]`):**
> - Fill in the two `[FILL IN]` items in Section 1 & Section 5 (your bio and weekly commitment).
> - Attach a 2-minute screen-recording pitch following [`docs/VIDEO_PITCH_SCRIPT.md`](VIDEO_PITCH_SCRIPT.md).
> - Verify live fields at https://unitary.foundation (Microgrants section).

---

## 1. Project Overview

- **Project Name:** `qdeco-bench`: Five-Channel Physical Decoherence Auditor & QuTiP / Qiskit Aer Noise-Model Exporter
- **Requested Grant:** **\$4,000 USD** (12-week scope)
- **Repository:** https://github.com/infosave2007/qdeco-bench (`v0.3.0`, MIT License)
- **PyPI Package:** https://pypi.org/project/qdeco-bench/ (`pip install qdeco-bench`)
- **Maintainer:** Oleg Kirichenko (`urevich55@gmail.com`) — `[FILL IN: 2 sentences on your software/physics background and weekly hours committed over the 12-week grant]`

---

## 2. Problem & Community Utility

Quantum hardware engineers and levitated-optomechanics groups routinely re-implement environmental decoherence estimates (residual gas scattering, blackbody scattering/emission/absorption, photon recoil, magnetic Johnson wall noise, and mechanical trap noise) across brittle one-off scripts. Errors in PSD conventions ($1$-sided vs. $2$-sided factors), thin-slab vs. half-space wall geometry, or hidden vacuum-temperature floors frequently produce order-of-magnitude discrepancies.

`qdeco-bench` provides a tested, MIT-licensed, pure `numpy` + `scipy` reference baseline (automated unit, 3D quadrature, and documentation-sync tests, full derivations in `docs/MODELS.md`, and multi-OS CI across Linux/macOS/Windows) that computes calibrated multi-channel dephasing budgets and directly exports them to **QuTiP** and **Qiskit Aer**.

With Unitary Foundation support, `qdeco-bench` will mature from its working `v0.3.0` pure-dephasing exporter prototype into a full PyPI-published, documented toolkit supporting thermal relaxation (`T1`/`T2`), spectral-density bath exports, `20+` cited hardware presets, and peer-reviewed JOSS publication.

---

## 3. Honest Current Project Status (`v0.3.0`)

- **What already works today (`v0.3.0`):**
  - Audited 5-channel decoherence budgets verified by independent quadrature (`CSL`, `DP`, Biot--Savart magnetic Johnson, Romero-Isart $R^3$ blackbody, Joos--Zeh gas, 1-sided seismic PSD).
  - Working prototype `export_qutip_dephasing_spec` / `to_qutip_collapse_ops` and `export_qiskit_noise_params` / `to_qiskit_noise_model` (`qdeco-bench export`), plus `qdeco-bench sweep` parameter sweeps and **8** cited hardware `T2_DP` presets.
  - Strictly CPTP Liouvillian superoperator propagator (`expm`), 2D Crank--Nicolson Fokker--Planck solver, 2D chaos diagnostics (`<r> +/- stderr`, SFF), and automated multi-OS CI (including live `QuTiP` integration tests).
- **Current adoption:** Single maintainer; **no external contributors or downstream users yet**. The grant directly targets PyPI distribution, documentation, and full `T1`/`T2`/bath integration so existing QuTiP and Qiskit users can adopt it effortlessly.

---

## 4. Work Packages & Acceptance Criteria (12 Weeks, \$4,000)

### WP1 — Full Thermal Relaxation (`T1`/`T2`) & Bath-Spectrum Adapters for QuTiP and Qiskit Aer (Weeks 1–5)
- **Deliverables:** Extend `qdeco_bench.exporters` beyond pure dephasing to amplitude + thermal relaxation channels (`thermal_relaxation_error` in Qiskit Aer and Redfield/Bloch–Redfield `brmesolve` noise spectra `S_x(omega)`, `S_{grad B}(omega)` in QuTiP).
- **Acceptance Criteria:** Automated CI integration tests verifying both `qutip.mesolve`/`brmesolve` and `qiskit_aer.AerSimulator` match analytical relaxation/dephasing rates within `< 1%`.

### WP2 — Expanded Cited Hardware Preset Catalog (`20+` Systems) & CLI Workflows (Weeks 6–8)
- **Deliverables:** Curated presets with DOIs for superconducting qubits (transmon, fluxonium, cat), trapped ions (`Yb+`, `Ca+`), NV/SiV centers, neutral atom arrays, optical clocks, and levitated silica/diamond/Nb traps, plus batch CSV/JSON comparison reports.
- **Acceptance Criteria:** Every preset cites its primary experimental paper and passes `test_docs_sync.py` + boundary tests.

### WP3 — PyPI Release (`v0.4.0`), Documentation Site, Tutorials & JOSS Submission (Weeks 9–12)
- **Deliverables:** Publish `qdeco-bench` on PyPI, deploy `MkDocs` API documentation site with 2 executable Jupyter tutorials, submit to QOSF `awesome-quantum-software`, and submit the prepared `paper/paper.md` to JOSS.
- **Acceptance Criteria:** Clean `pip install qdeco-bench` smoke check across Linux/macOS/Windows and CI execution of tutorial notebooks.

---

## 5. Risks & Mitigations

| Risk | Mitigation |
|---|---|
| Upstream API drift in `qutip` 5 / `qiskit-aer` | Optional extras (`[qutip]`, `[qiskit]`) stay decoupled from core `numpy`/`scipy` dependencies and are verified in dedicated CI jobs. |
| Single maintainer bandwidth | Narrow 3-WP scope over 12 weeks; `[FILL IN: state guaranteed weekly hours, e.g., 10-12 hrs/week]`. |
| Low early discoverability | PyPI release, QOSF `awesome-quantum-software` PR, Unitary Foundation Discord showcase, and JOSS peer-reviewed software paper. |

---

## 6. Budget Breakdown (\$4,000 USD)

| Category | Amount | Description |
|---|---:|---|
| Engineering & Simulator Integrations (WP1 & WP2) | \$2,600 | Thermal `T1`/`T2` + Redfield bath exporters (`QuTiP`/`Qiskit Aer`), `20+` cited presets, CLI workflows |
| Documentation, Tutorials & PyPI/JOSS Release (WP3) | \$1,000 | MkDocs site, 2 executable Jupyter notebooks, PyPI automation, JOSS publication prep |
| Multi-OS & Optional-Backend CI Testing | \$400 | Live `QuTiP` and `Qiskit Aer` CI matrices across Linux/macOS/Windows |
| **Total Requested** | **\$4,000** | |
