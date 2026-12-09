"""Open-quantum-system solvers and quantum-information uncertainty benchmarks.

Includes:
  - Exact CPTP Liouvillian superoperator propagator (via matrix exponential expm)
  - General N-level explicit RK4 Lindblad integrator (high accuracy for small gamma*dt;
    unlike the superoperator exponential, RK4 does not strictly enforce positivity at large dt)
  - Pointer-state einselection and unequal Born-weight conservation benchmark
  - Mass-conserving 2D finite-volume Crank-Nicolson Fokker-Planck solver
  - Wavefunction uncertainty suite: Heisenberg, Bialynicki-Birula-Mycielski (BBM)
    entropic sum, Quantum Fisher Information, GUP minimum length, and Mandelstam-Tamm QSL
"""
from __future__ import annotations

import math
from typing import Any, Sequence

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csc_matrix, eye as sp_eye
from scipy.sparse.linalg import splu

HBAR_C_MEV_FM = 197.3269804
HBAR_GEV_S = 6.582119569e-25
BBM_LOWER_BOUND = 1.0 + math.log(math.pi)
_TRAPZ = getattr(np, "trapezoid", None) or getattr(np, "trapz")


def _validate_square_operator(mat: np.ndarray, name: str) -> np.ndarray:
    arr = np.asarray(mat, dtype=np.complex128)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1] or arr.shape[0] == 0:
        raise ValueError(f"{name} must be a non-empty square 2D array, got shape {arr.shape}")
    return arr


def _diagnostics_from_trajectory(
    rhos: Sequence[np.ndarray],
    times: Sequence[float],
    diag_init: np.ndarray,
) -> dict[str, Any]:
    max_tr_err = 0.0
    max_herm_err = 0.0
    max_diag_drift = 0.0
    min_eig_seen = float("inf")
    t_hist: list[float] = []
    svn_hist: list[float] = []
    purity_hist: list[float] = []

    for t_cur, rho in zip(times, rhos):
        tr_err = abs(float(np.real(np.trace(rho))) - 1.0)
        herm_err = float(np.max(np.abs(rho - rho.conj().T)))
        evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
        max_tr_err = max(max_tr_err, tr_err)
        max_herm_err = max(max_herm_err, herm_err)
        min_eig_seen = min(min_eig_seen, float(np.min(evals)))
        diag_cur = np.real(np.diag(rho))
        max_diag_drift = max(max_diag_drift, float(np.max(np.abs(diag_cur - diag_init))))

        ev_pos = evals[evals > 1.0e-15]
        svn = float(-np.sum(ev_pos * np.log(ev_pos))) if len(ev_pos) > 0 else 0.0
        t_hist.append(float(t_cur))
        svn_hist.append(svn)
        purity_hist.append(float(np.real(np.trace(rho @ rho))))

    rho_end = np.asarray(rhos[-1], dtype=np.complex128)
    return {
        "rho_final": rho_end,
        "T_final": float(times[-1]),
        "max_trace_err": float(max_tr_err),
        "max_hermiticity_err": float(max_herm_err),
        "max_diag_drift": float(max_diag_drift),
        "min_eigenvalue": float(min_eig_seen),
        "purity_final": float(np.real(np.trace(rho_end @ rho_end))),
        "t_grid": t_hist,
        "S_vN_t": svn_hist,
        "purity_t": purity_hist,
    }


def build_liouvillian_superoperator(
    hamiltonian: np.ndarray,
    jump_ops: Sequence[np.ndarray],
) -> np.ndarray:
    """Build the exact d^2 x d^2 column-vectorized Liouvillian L in vec(d rho/dt) = L vec(rho).

    Using vec(A X B) = (B^T kron A) vec(X) in Fortran/column-major order:
      -i [H, rho] = -i (I kron H - H^T kron I) vec(rho)
      L_k rho L_k^dag - 0.5 (L_k^dag L_k rho + rho L_k^dag L_k)
        = (L_k^* kron L_k - 0.5 (I kron N_k + N_k^T kron I)) vec(rho).
    """
    h_op = _validate_square_operator(hamiltonian, "hamiltonian")
    dim = h_op.shape[0]
    ident = np.eye(dim, dtype=np.complex128)
    liouv = -1j * (np.kron(ident, h_op) - np.kron(h_op.T, ident))

    for op_raw in jump_ops:
        op = _validate_square_operator(op_raw, "jump_op")
        if op.shape != h_op.shape:
            raise ValueError(f"jump_op shape {op.shape} does not match hamiltonian {h_op.shape}")
        n_op = op.conj().T @ op
        liouv = liouv + (
            np.kron(op.conj(), op)
            - 0.5 * (np.kron(ident, n_op) + np.kron(n_op.T, ident))
        )
    return liouv


def solve_lindblad_exact(
    rho0: np.ndarray,
    hamiltonian: np.ndarray,
    jump_ops: Sequence[np.ndarray],
    times: Sequence[float] | np.ndarray,
) -> dict[str, Any]:
    """Propagate an N-level density matrix with the exact CPTP channel exp(L t).

    Guaranteed trace-preserving and completely positive for any step size or damping rate.
    """
    rho_init = _validate_square_operator(rho0, "rho0").copy()
    dim = rho_init.shape[0]
    t_arr = np.asarray(times, dtype=np.float64)
    if t_arr.ndim != 1 or len(t_arr) == 0 or np.any(t_arr < 0.0):
        raise ValueError("times must be a non-empty 1D sequence of non-negative times")

    liouv = build_liouvillian_superoperator(hamiltonian, jump_ops)
    vec0 = rho_init.reshape((-1,), order="F")
    diag_init = np.real(np.diag(rho_init)).copy()

    rhos: list[np.ndarray] = []
    for t_val in t_arr:
        vec_t = expm(liouv * float(t_val)) @ vec0
        rhos.append(vec_t.reshape((dim, dim), order="F"))

    return _diagnostics_from_trajectory(rhos, t_arr.tolist(), diag_init)


def solve_lindblad_rk4(
    rho0: np.ndarray,
    hamiltonian: np.ndarray,
    jump_ops: Sequence[np.ndarray],
    dt: float = 0.005,
    n_steps: int = 800,
    sample_stride: int = 20,
) -> dict[str, Any]:
    """Integrate d rho/dt = -i [H, rho] + D[L](rho) using explicit 4th-order Runge-Kutta.

    Accurate when (||H|| + ||L||^2) * dt << 1; does not strictly enforce complete
    positivity at stiff time steps (use solve_lindblad_exact for exact CPTP maps).
    """
    if dt <= 0.0 or n_steps < 0:
        raise ValueError("dt must be positive and n_steps non-negative")
    rho = _validate_square_operator(rho0, "rho0").copy()
    h_op = _validate_square_operator(hamiltonian, "hamiltonian")
    jumps = [_validate_square_operator(op, "jump_op") for op in jump_ops]
    jump_pairs = [(op, op.conj().T, op.conj().T @ op) for op in jumps]

    def _rhs(r: np.ndarray) -> np.ndarray:
        dr = -1j * (h_op @ r - r @ h_op)
        for op, op_dag, n_op in jump_pairs:
            dr = dr + (op @ r @ op_dag - 0.5 * (n_op @ r + r @ n_op))
        return dr

    diag_init = np.real(np.diag(rho)).copy()
    sampled_rhos: list[np.ndarray] = []
    sampled_times: list[float] = []

    for step in range(n_steps + 1):
        if sample_stride > 0 and (step % sample_stride == 0 or step == n_steps):
            sampled_rhos.append(rho.copy())
            sampled_times.append(round(step * dt, 6))
        if step < n_steps:
            k1 = _rhs(rho)
            k2 = _rhs(rho + 0.5 * dt * k1)
            k3 = _rhs(rho + 0.5 * dt * k2)
            k4 = _rhs(rho + dt * k3)
            rho = rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    return _diagnostics_from_trajectory(sampled_rhos, sampled_times, diag_init)


def run_pointer_dephasing_benchmark(
    p0: float = 0.70,
    omega: float = 2.0,
    gamma: float = 1.5,
    dt: float = 0.005,
    n_steps: int = 800,
    method: str = "exact",
) -> dict[str, Any]:
    """Verify unequal Born pointer-state conservation under Z-dephasing Lindblad dynamics."""
    if not (0.0 < p0 < 1.0):
        raise ValueError("p0 must lie strictly in (0, 1)")
    if gamma < 0.0:
        raise ValueError("gamma must be non-negative")
    p1 = 1.0 - p0
    psi0 = np.array([math.sqrt(p0), math.sqrt(p1)], dtype=np.complex128)
    rho0 = np.outer(psi0, psi0.conj())
    z_op = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    h_op = 0.5 * omega * z_op
    jump_ops = [math.sqrt(gamma) * z_op] if gamma > 0.0 else []

    method_key = method.lower()
    if method_key == "exact":
        times = np.linspace(0.0, dt * n_steps, max(2, n_steps // 20 + 1))
        sol = solve_lindblad_exact(rho0, h_op, jump_ops, times)
    elif method_key == "rk4":
        sol = solve_lindblad_rk4(rho0, h_op, jump_ops, dt=dt, n_steps=n_steps, sample_stride=20)
    else:
        raise ValueError(f"Unknown method {method!r}; expected 'exact' or 'rk4'")

    rho_end = sol["rho_final"]
    t_end = sol["T_final"]
    coh_0 = float(abs(rho0[0, 1]))
    coh_end = float(abs(rho_end[0, 1]))
    coh_analytic = math.sqrt(p0 * p1) * math.exp(-2.0 * gamma * t_end)
    coh_rel_err = abs(coh_end - coh_analytic) / max(coh_analytic, 1.0e-12)
    shannon_exact = float(-p0 * math.log(p0) - p1 * math.log(p1))
    svn_hist = sol["S_vN_t"]
    svn_end = svn_hist[-1]

    return {
        "method": method_key,
        "gamma": float(gamma),
        "p0": float(p0),
        "p1": float(p1),
        "T_final": t_end,
        "max_trace_err": sol["max_trace_err"],
        "max_hermiticity_err": sol["max_hermiticity_err"],
        "max_born_weight_drift": sol["max_diag_drift"],
        "min_eigenvalue": sol["min_eigenvalue"],
        "purity_final": sol["purity_final"],
        "coherence_0": coh_0,
        "coherence_final": coh_end,
        "coherence_analytic_final": coh_analytic,
        "coherence_rel_err": float(coh_rel_err),
        "S_vN_final": float(svn_end),
        "Shannon_exact": shannon_exact,
        "S_vN_vs_Shannon_err": float(abs(svn_end - shannon_exact)),
        "monotone_entropy": all(svn_hist[i + 1] >= svn_hist[i] - 1.0e-12 for i in range(len(svn_hist) - 1)),
    }


def build_detailed_balance_2d_generator(p_eq: np.ndarray, dx: float, diffusion_d: float) -> csc_matrix:
    """Construct a mass-conserving 2D finite-volume Fokker-Planck generator with steady state p_eq."""
    if dx <= 0.0 or diffusion_d < 0.0:
        raise ValueError("dx must be positive and diffusion_d non-negative")
    nx, ny = p_eq.shape
    n = nx * ny
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    diag = np.zeros(n, dtype=np.float64)
    inv_dx2 = diffusion_d / (dx * dx)

    def _add_edge(a: int, b: int, pa: float, pb: float) -> None:
        w = inv_dx2 * math.sqrt(pa * pb)
        r_ab = w / pb
        r_ba = w / pa
        rows.extend([a, b])
        cols.extend([b, a])
        vals.extend([r_ab, r_ba])
        diag[a] -= r_ba
        diag[b] -= r_ab

    for ix in range(nx):
        for iy in range(ny):
            a = ix * ny + iy
            pa = float(p_eq[ix, iy])
            if ix + 1 < nx:
                _add_edge(a, (ix + 1) * ny + iy, pa, float(p_eq[ix + 1, iy]))
            if iy + 1 < ny:
                _add_edge(a, ix * ny + (iy + 1), pa, float(p_eq[ix, iy + 1]))

    rows.extend(range(n))
    cols.extend(range(n))
    vals.extend(diag.tolist())
    return csc_matrix((vals, (rows, cols)), shape=(n, n))


def make_double_slit_vortex_target(
    grid_n: int = 41,
    half_width: float = 4.0,
) -> tuple[np.ndarray, float, np.ndarray, np.ndarray]:
    """Build a 2D double-slit + phase-vortex Born density p_eq and an unstructured initial rho_0."""
    x1d = np.linspace(-half_width, half_width, grid_n)
    dx = float(x1d[1] - x1d[0])
    cell_area = dx * dx
    X, Y = np.meshgrid(x1d, x1d, indexing="ij")

    sig_s = 1.15
    k0 = 2.6
    slit_plus = np.exp(-((X - 1.1) ** 2 + Y ** 2) / (2.0 * sig_s ** 2) + 1j * k0 * X)
    slit_minus = np.exp(-((X + 1.1) ** 2 + Y ** 2) / (2.0 * sig_s ** 2) - 1j * k0 * X)
    vortex_factor = (X - 0.15) + 1j * (Y - 0.15) + 0.25
    psi = (slit_plus + slit_minus) * vortex_factor
    psi_sq = np.abs(psi) ** 2
    p_raw = psi_sq + 1.0e-6 * float(np.max(psi_sq))
    p_eq = p_raw / (float(np.sum(p_raw)) * cell_area)

    rho0_raw = np.exp(-((X - 1.4) ** 2 + (Y + 1.2) ** 2) / (2.0 * 0.85 ** 2)) + 1.0e-6
    rho_0 = rho0_raw / (float(np.sum(rho0_raw)) * cell_area)
    return x1d, dx, p_eq, rho_0


def solve_2d_fokker_planck(
    p_eq: np.ndarray,
    rho_0: np.ndarray,
    dx: float,
    diffusion_d: float = 1.0,
    dt: float = 0.125,
    n_steps: int = 120,
) -> dict[str, Any]:
    """Solve 2D detailed-balance Fokker-Planck relaxation by Crank-Nicolson with sparse LU."""
    if dx <= 0.0 or dt <= 0.0 or diffusion_d < 0.0 or n_steps < 0:
        raise ValueError("Invalid integration parameter for solve_2d_fokker_planck")
    nx, ny = p_eq.shape
    n = nx * ny
    cell_area = dx * dx
    p_flat = p_eq.ravel()
    rho = rho_0.ravel().copy()

    def _metrics(r_vec: np.ndarray) -> tuple[float, float, float, float]:
        mass = float(np.sum(r_vec) * cell_area)
        ratio = np.maximum(r_vec, 1.0e-30) / p_flat
        kl = float(np.sum(r_vec * np.log(ratio)) * cell_area)
        l1 = float(np.sum(np.abs(r_vec - p_flat)) * cell_area)
        corr = float(np.corrcoef(r_vec, p_flat)[0, 1])
        return mass, kl, l1, corr

    m0, f0, l10, c0 = _metrics(rho)
    t_hist = [0.0]
    f_hist = [f0]
    l1_hist = [l10]
    corr_hist = [c0]
    mass_err_max = abs(m0 - 1.0)

    if diffusion_d > 0.0:
        gen = build_detailed_balance_2d_generator(p_eq, dx, diffusion_d)
        ident = sp_eye(n, format="csc")
        lhs_lu = splu(ident - 0.5 * dt * gen)
        rhs_mat = ident + 0.5 * dt * gen
        for step in range(1, n_steps + 1):
            rho = lhs_lu.solve(rhs_mat @ rho)
            mass, kl, l1, corr = _metrics(rho)
            mass_err_max = max(mass_err_max, abs(mass - 1.0))
            t_hist.append(round(step * dt, 5))
            f_hist.append(kl)
            l1_hist.append(l1)
            corr_hist.append(corr)
    else:
        for step in range(1, n_steps + 1):
            t_hist.append(round(step * dt, 5))
            f_hist.append(f0)
            l1_hist.append(l10)
            corr_hist.append(c0)

    return {
        "D": float(diffusion_d),
        "F0": float(f0),
        "F_final": float(f_hist[-1]),
        "L1_0": float(l10),
        "L1_final": float(l1_hist[-1]),
        "corr_0": float(c0),
        "corr_final": float(corr_hist[-1]),
        "mass_err_max": float(mass_err_max),
        "monotone_kl": all(f_hist[i + 1] <= f_hist[i] + 1.0e-12 for i in range(len(f_hist) - 1)),
        "monotone_l1": all(l1_hist[i + 1] <= l1_hist[i] + 1.0e-12 for i in range(len(l1_hist) - 1)),
        "t_grid": t_hist,
        "F_t": f_hist,
        "L1_t": l1_hist,
        "corr_t": corr_hist,
        "rho_final": rho.reshape(nx, ny),
    }


def analyze_wavefunction_uncertainty(x: np.ndarray, psi_raw: np.ndarray) -> dict[str, float]:
    """Compute Heisenberg, BBM entropic uncertainty S_x + S_p, and Fisher Cramer-Rao metrics."""
    dx = float(x[1] - x[0])
    norm = math.sqrt(float(_TRAPZ(np.abs(psi_raw) ** 2, x)))
    psi = psi_raw / norm
    rho_x = np.abs(psi) ** 2

    mean_x = float(_TRAPZ(x * rho_x, x))
    var_x = float(_TRAPZ(((x - mean_x) ** 2) * rho_x, x))
    delta_x = math.sqrt(max(0.0, var_x))

    n_pts = len(x)
    k = np.fft.fftshift(np.fft.fftfreq(n_pts, d=dx)) * 2.0 * math.pi
    dk = float(k[1] - k[0])
    psi_k = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(psi))) * dx / math.sqrt(2.0 * math.pi)
    rho_k = np.abs(psi_k) ** 2
    rho_k = rho_k / float(np.sum(rho_k) * dk)

    mean_k = float(np.sum(k * rho_k) * dk)
    var_k = float(np.sum(((k - mean_k) ** 2) * rho_k) * dk)
    delta_p = math.sqrt(max(0.0, var_k))

    mask_x = rho_x > 1.0e-30
    s_x = float(-np.sum(rho_x[mask_x] * np.log(rho_x[mask_x])) * dx)
    mask_k = rho_k > 1.0e-30
    s_p = float(-np.sum(rho_k[mask_k] * np.log(rho_k[mask_k])) * dk)

    fish_x = 4.0 * var_k
    cramer_rao = var_x * fish_x

    return {
        "Delta_x": float(delta_x),
        "Delta_p": float(delta_p),
        "Heisenberg_dx_dp": float(delta_x * delta_p),
        "S_x": s_x,
        "S_p": s_p,
        "BBM_sum_Sx_Sp": float(s_x + s_p),
        "BBM_excess": float((s_x + s_p) - BBM_LOWER_BOUND),
        "Fisher_I_F": float(fish_x),
        "Cramer_Rao_varx_IF": float(cramer_rao),
    }


def gup_minimum_length_fm(beta: float, scale_mev: float) -> float:
    """Minimum spatial localization dx_min [fm] for bounded-gradient GUP scale Lambda."""
    if beta <= 0.0 or scale_mev <= 0.0:
        return 0.0
    return float((HBAR_C_MEV_FM / scale_mev) * math.sqrt(beta))


def mandelstam_tamm_qsl_s(delta_e_gev: float) -> float:
    """Mandelstam-Tamm orthogonalization Quantum Speed Limit tau_QSL = pi * hbar / (2 * Delta E) [s]."""
    if delta_e_gev <= 0.0:
        raise ValueError("delta_e_gev must be positive")
    return float((math.pi * HBAR_GEV_S) / (2.0 * delta_e_gev))
