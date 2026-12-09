# Changelog

## [0.2.0] - 2026-12-09

### Physics & Numerical Accuracy Fixes
- **CSL Uniform-Sphere Rate (`csl_rate_hz`):** Replaced the heuristic `(3 / (2 * alpha^2))^1.5` approximation (which underpredicted up to ~4.9x for `R >> r_c`) with exact 3D k-space uniform-sphere quadrature and analytical small-`dx` factorization for stability down to picometer displacements.
- **Blackbody Decoherence (`blackbody_decoherence_rate_hz`):** Fixed internal thermal emission prefactor from sphere volume `(4/3) pi R^3` to exact `R^3` (removing an extraneous `4*pi/3` factor) and added background photon absorption at `t_env_k` satisfying detailed balance (`Gamma_emit == Gamma_absorb` at thermal equilibrium). Returns a 3-tuple `(scatter, emit, absorb)`.
- **Magnetic Johnson Wall Noise (`magnetic_johnson_noise_hz`):** Fixed SI dimensional error (missing length power in `1/d^4` term) using Biot–Savart / Henkel–Pötting gradient noise for both half-space (`1/d^3`) and finite-thickness slabs (`1/d^3 - 1/(d+t_wall)^3`), and promoted `1e-8` shielding factor from a magic boolean into an explicit `shield_attenuation` float parameter.
- **Residual Gas Scattering (`gas_decoherence_rate_hz`):** Corrected long-wavelength exponent to `(8*pi/3) * (dx/lam_th)^2` matching the exact Joos–Zeh / Hornberger hard-sphere coefficient `8*sqrt(2*pi)/3`.
- **Seismic Trap Noise (`seismic_trap_decoherence_hz`):** Applied exact `1/4` factor matching the standard one-sided engineering displacement PSD `S_x [m^2/Hz]`.
- **Explicit Gas Temperature (`PlatformConfig`):** Added explicit `t_gas_k`, `t_wall_m`, and `shield_attenuation` fields; removed the hidden `max(t_env_k, 4.0)` floor.

### Solvers, Diagnostics & CLI
- Added strictly CPTP matrix-exponential Liouvillian propagator `build_liouvillian_superoperator` & `solve_lindblad_exact` (`run_pointer_dephasing_benchmark` defaults to `"exact"`; clarified RK4 documentation regarding large-step positivity).
- Added `spacing_ratio_stats` returning mean `<r>` alongside finite-sample standard error (`stderr`) and updated `qdeco-bench chaos` default grid to `48x34`.
- Added input domain validation (`ValueError` on negative physical parameters).
- Added `qdeco-bench report` subcommand generating Markdown tables synced to README.

### Documentation, Packaging & CI
- Added `docs/MODELS.md`, `CHANGELOG.md`, `CONTRIBUTING.md`, `CITATION.cff`.
- Rewrote `docs/UNITARY_FUND_PROPOSAL.md` around 3 scoped `$4,000` work packages.
- Expanded CI matrix to Ubuntu (Python 3.10–3.13), macOS (3.12), Windows (3.12), plus sdist/wheel build verification.
- Expanded test suite to 28 automated unit, physics-quadrature, and README-sync tests.

## [0.1.0] - 2026-12-08
- Initial public release.
