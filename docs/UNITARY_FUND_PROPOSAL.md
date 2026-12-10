# Unitary Foundation Microgrant Application (`qdeco-bench`)

> **Before Submitting at https://unitary.foundation/grants/:**
> - Record the 2-minute screen + voice pitch using [`docs/VIDEO_PITCH_SCRIPT.md`](VIDEO_PITCH_SCRIPT.md).
> - Adjust the `10–12 hrs/week` figure in Sections 1 & 5 only if your schedule differs.
> - Use **Section 7** at the bottom to copy-paste directly into the short Typeform fields.

---

## 1. Project Overview

- **Project Name:** `qdeco-bench` — Five-Channel Physical Decoherence Auditor & QuTiP / Qiskit Aer / Mitiq Noise-Model Exporter
- **Requested Grant:** **\$4,000 USD** (12-week scope, `10–12 hrs/week` committed)
- **Repository:** https://github.com/infosave2007/qdeco-bench (`v0.3.1`, MIT License)
- **PyPI Package:** https://pypi.org/project/qdeco-bench/ (`pip install qdeco-bench`)
- **Software DOI:** https://doi.org/10.5281/zenodo.25017429 (`10.5281/zenodo.25017429`)
- **Maintainer:** Oleg Yuryevich Kirichenko (`urevich55@gmail.com`) · ORCID: [`0009-0001-1036-3265`](https://orcid.org/0009-0001-1036-3265) · Publications: https://infosave2007.github.io/

**Maintainer Track Record:** Independent Researcher & Systems Engineer with a demonstrated record shipping tested, packaged open-source scientific and systems software:
- **[`cmf` / `cortiq-core`](https://github.com/infosave2007/cmf):** Apache-2.0 zero-copy Rust container and runtime for quantized LLMs (`87` GitHub stars, `243` merged PRs, published on crates.io).
- **[`svetoch`](https://github.com/infosave2007/svetoch):** Open-source smartphone optical neural computing bench (`102` modular experiments, NumPy twin, PyPI package, documented on [Optica Open](https://doi.org/10.1364/opticaopen.32743755) and Zenodo).
- **[`regbh-bench`](https://github.com/infosave2007/regbh-bench) & [`vmf`](https://github.com/infosave2007/vmf):** PyPI gravitational-wave / regular-black-hole benchmark suite and a numerical physics verification suite (`1,600+` automated pytest checks).

I commit `10–12 hrs/week` over 12 weeks to deliver `qdeco-bench v0.4.0` cleanly on schedule.

---

## 2. Problem, Landscape Awareness & Ecosystem Alignment

### The Gap
Designing quantum hardware benchmarks, error-mitigation studies, and levitated-optomechanics experiments requires converting laboratory parameters—chamber vacuum pressure, residual gas temperature, cryostat shield thickness and conductivity, optical tweezer power, and seismic trap PSD—into calibrated Lindblad collapse rates or circuit noise models. In practice, groups re-implement these estimates in unverified one-off scripts where subtle convention mismatches cause order-of-magnitude errors:
- mixing one-sided vs. two-sided power spectral densities (`4x` error in trap seismic dephasing);
- omitting finite wall thickness or using an incorrect distance power law in Biot–Savart magnetic Johnson wall noise;
- replacing $R^3$ dipole polarizability with sphere volume in thermal blackbody emission (`4π/3` overestimation);
- relying on large-radius Continuous Spontaneous Localization (CSL) heuristics (`up to 5x` error).

During independent 3D quadrature auditing of our own early prototypes, we caught and fixed six exact physics discrepancies of this kind—precisely why a shared, quadrature-checked reference baseline is needed.

### Landscape Awareness & Ecosystem Synergy
General-purpose quantum simulation and error-mitigation frameworks—including **`QuTiP`**, **`qutip-qip`**, **`Qiskit Aer`**, and Unitary Foundation's **`Mitiq`**—excel once abstract jump rates $\gamma_k$, `T1`/`T2` times, or `NoiseModel` error probabilities are known, **but they do not compute first-principles chamber and environmental decoherence budgets**. Similarly, finite-element or atomic-physics calculators evaluate isolated hardware parameters without exporting ready-to-run noisy master-equation or gate-circuit models.

`qdeco-bench` provides the missing physical-to-simulator bridge (`numpy` + `scipy` core, MIT license), turning real experimental parameters directly into `QuTiP` collapse operators, `Qiskit Aer` noise models, and realistic hardware-grounded error-mitigation testbeds for **`Mitiq`**.

---

## 3. Honest Current Project Status (`v0.3.1` Live Baseline)

Because the foundational `v0.3.1` release is **already built, tested, and published**, grant funds go 100% into new simulation capabilities, hardware presets, documentation, and community adoption—not initial scaffolding.

- **Already live & verified today (`v0.3.1`):**
  - Published on **PyPI** (`pip install qdeco-bench`) and archived on **Zenodo** ([`10.5281/zenodo.25017429`](https://doi.org/10.5281/zenodo.25017429)) with `CITATION.cff` and full derivations in [`docs/MODELS.md`](MODELS.md).
  - Five-channel decoherence auditor (`CSL`, `DP`, Biot–Savart / Henkel–Pötting magnetic Johnson slab & half-space noise, Romero-Isart $R^3$ blackbody emission/absorption with detailed balance, Joos–Zeh gas scattering, and 1-sided seismic PSD), verified by 3D `scipy.integrate.quad` checks.
  - Pure-dephasing prototype exporters (`export_qutip_dephasing_spec`, `to_qutip_collapse_ops`, `export_qiskit_noise_params`, `to_qiskit_noise_model`), CLI parameter sweeps (`qdeco-bench sweep`), and **8** cited hardware `T2_DP` presets.
  - Strictly CPTP Liouvillian superoperator propagator (`scipy.linalg.expm`), 2D finite-volume Crank–Nicolson Fokker–Planck solver, and 2D quantum chaos diagnostics (`<r> +/- stderr`, SFF).
  - **7-job GitHub Actions CI matrix passing green:** Ubuntu (`Python 3.10–3.13`), macOS, Windows, plus a dedicated live `QuTiP 5` `mesolve` integration job (`32 passed, 1 skipped` locally without optional `qutip`).
- **Current adoption (stated candidly):** Single maintainer (`v0.3.1`), **no external contributors or downstream adopters yet**. This microgrant bridges the exact gap between a verified physics backend and broad adoption by `QuTiP`, `Qiskit`, and `Mitiq` practitioners.

---

## 4. Work Packages & Acceptance Criteria (12 Weeks, \$4,000 USD)

### WP1 — Full Thermal Relaxation (`T1`/`T2`), QuTiP Bloch–Redfield Bath Adapters & Mitiq Integration (Weeks 1–5)
- **Deliverables:**
  - Extend `qdeco_bench.exporters` beyond pure dephasing ($T_\phi$) to coupled energy relaxation and thermal excitation (`T1`, `T2`, excited-state thermal population $p_{\mathrm{th}}$) exporting cleanly to `qiskit_aer.noise.thermal_relaxation_error` and multi-channel `QuTiP` jump operators ($\gamma_\downarrow, \gamma_\uparrow, \gamma_\phi$).
  - Add continuous bath power spectral density adapters (`S_x(omega)`, `S_gradB(omega)`) targeting `qutip.brmesolve` (Bloch–Redfield master equation) across physical noise spectra ($1/f$, ohmic thermal, Johnson wall noise).
  - Ship an end-to-end executable benchmark example connecting `qdeco-bench` -> `Qiskit Aer` -> Unitary Foundation's **`Mitiq`** (Zero-Noise Extrapolation & probabilistic error cancellation on physically derived chamber/cryostat noise).
- **Acceptance Criteria:** Automated CI integration tests verifying that live `qutip.mesolve` / `qutip.brmesolve` and `qiskit_aer.AerSimulator` runs match analytical `T1` and `T2` decay rates within `< 1%`, plus automated CI execution of the `Mitiq` example.

### WP2 — Expanded Cited Hardware & Sensor Preset Catalog (`20+` Platforms) & Multi-Parameter Workflows (Weeks 6–9)
- **Deliverables:**
  - Expand the hardware preset library from `8` to **`20+` peer-reviewed systems** with primary DOIs and explicit operating regimes: superconducting qubits (transmon, fluxonium, cat), trapped ions (`Yb+`, `Ca+`), solid-state spins (`NV` and `SiV` centers in diamond), neutral atom tweezers, optical lattice clocks, and levitated silica/diamond/Nb traps.
  - Add 2D parameter-grid sweeps, dominant-channel boundary maps, and batch JSON/CSV comparison reports via `qdeco-bench`.
- **Acceptance Criteria:** Every preset cites a primary experimental DOI in `docs/MODELS.md`, passes unit and boundary-limit checks, and stays automatically verified against generated Markdown tables via `tests/test_docs_sync.py`.

### WP3 — `v0.4.0` Release, MkDocs Documentation Site, CI-Tested Tutorials & Community Onboarding (Weeks 10–12)
- **Deliverables:**
  - Release `qdeco-bench v0.4.0` on PyPI and Zenodo (`10.5281/zenodo.25017429` concept lineage).
  - Deploy a versioned GitHub Pages **`MkDocs` documentation site** featuring API reference docs and **2 CI-executed Jupyter tutorials**: (1) *Chamber-to-QuTiP master-equation simulation* and (2) *Physical cryostat noise export to Qiskit Aer + Mitiq ZNE*.
  - Submit PRs to the QOSF `awesome-quantum-software` index, publish curated `good first issue` onboarding tasks (with `CONTRIBUTING.md`), and host a walkthrough demo in the Unitary Foundation Discord community. *(JOSS submission is planned once the project meets JOSS's 6-month open-community history requirement.)*
- **Acceptance Criteria:** Clean `pip install qdeco-bench` wheel verification across Linux/macOS/Windows, automated execution of both Jupyter notebooks in CI with zero errors, and live published MkDocs documentation.

---

## 5. Risks & Mitigations

| Risk | Mitigation |
|---|---|
| Upstream API changes in `QuTiP 5`, `Qiskit Aer`, or `Mitiq` | Keep simulator adapters strictly optional extras (`[qutip]`, `[qiskit]`, `[mitiq]`) decoupled from core `numpy`/`scipy`, and test against live upstream releases in CI. |
| Single-maintainer bandwidth | Narrow, strictly scoped 3-WP roadmap over 12 weeks backed by `10–12 hrs/week` and an already-working `v0.3.1` core codebase. |
| Low initial external adoption | Ship executable `QuTiP` + `Mitiq` notebooks, list on PyPI and QOSF `awesome-quantum-software`, open accessible contributor issues, and engage users via Unitary Foundation Discord. |

---

## 6. Budget Breakdown (\$4,000 USD)

| Category | Amount | Description |
|---|---:|---|
| Core Engineering & Simulator Adapters (WP1 & WP2) | \$2,600 | `T1`/`T2` thermal relaxation + `brmesolve` bath exporters (`QuTiP`, `Qiskit Aer`, `Mitiq` example), `20+` cited hardware presets, 2D sweep & batch CLI tools |
| Documentation Site, Notebooks & `v0.4.0` Release (WP3) | \$1,000 | GitHub Pages `MkDocs` site, 2 CI-executed Jupyter tutorials, `v0.4.0` PyPI + Zenodo release, community onboarding |
| Multi-OS & Optional-Backend CI Maintenance | \$400 | Dedicated live `QuTiP`, `Qiskit Aer`, and `Mitiq` CI matrix verification across Linux, macOS, and Windows |
| **Total Requested** | **\$4,000** | Fixed Unitary Foundation Microgrant |

---

## 7. Ready-to-Paste Short Form Answers (Unitary Foundation Portal)

Use these condensed blocks when filling out `https://unitary.foundation/grants/`:

- **Project Title:**
  `qdeco-bench: Physical Quantum Decoherence Auditor & QuTiP / Qiskit Aer / Mitiq Noise-Model Exporter`

- **Code / Project URL:**
  `https://github.com/infosave2007/qdeco-bench`

- **Package / DOI / Author Links:**
  `PyPI: https://pypi.org/project/qdeco-bench/ | DOI: https://doi.org/10.5281/zenodo.25017429 | ORCID: https://orcid.org/0009-0001-1036-3265`

- **Short Project Description (~90 words):**
  > `qdeco-bench` is a quadrature-verified, MIT-licensed Python package (`numpy` + `scipy`) that translates physical chamber and hardware parameters—gas pressure, blackbody radiation, photon recoil, Biot–Savart magnetic Johnson wall noise, and trap PSD—into calibrated decoherence budgets exported directly to `QuTiP`, `Qiskit Aer`, and `Mitiq`. Already live on PyPI (`v0.3.1`, 7-job multi-OS CI with live `QuTiP 5` tests), this \$4,000 microgrant funds full `T1`/`T2` thermal-relaxation and `brmesolve` bath adapters, an end-to-end `Mitiq` noise-mitigation benchmark, 20+ cited hardware presets, an MkDocs site with CI-tested notebooks, and `v0.4.0`.

- **Why is this useful for the open-source quantum ecosystem?**
  > Frameworks like `QuTiP`, `Qiskit Aer`, and `Mitiq` require users to supply noise rates manually. Researchers routinely write ad-hoc scripts where PSD normalization (`4x`), Biot–Savart wall geometry, or blackbody scaling (`4π/3`) errors silently distort predictions. `qdeco-bench` provides a single audited, citation-backed physical layer feeding ready-to-run noise models directly into those open-source tools, giving circuit-mitigation researchers and optomechanics/qubit teams reproducible physical baselines.

- **About You / Background:**
  > Independent researcher and systems engineer (`urevich55@gmail.com`, ORCID `0009-0001-1036-3265`) with a proven record shipping open-source scientific tools: `cmf`/`cortiq-core` (Rust LLM container, 87 GitHub stars, 243 merged PRs, crates.io), `svetoch` (smartphone optical computing bench, 102 experiments, Optica Open `10.1364/opticaopen.32743755`, PyPI), `regbh-bench` (PyPI), and `vmf` (1,600+ automated verification checks). Committing 10–12 hrs/week over 12 weeks.

- **2-Minute Video Link:**
  `[Record 2-minute QuickTime pitch via docs/VIDEO_PITCH_SCRIPT.md, upload Unlisted to YouTube/Vimeo/Drive, and paste link]`
