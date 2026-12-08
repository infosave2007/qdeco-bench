"""Five-channel environmental decoherence budgets and gravitational collapse floors.

Provides deterministic analytical models for:
  1. Residual kinetic gas scattering
  2. Blackbody Rayleigh scattering and internal thermal photon emission
  3. Optical tweezer photon recoil
  4. Thermal magnetic Johnson wall noise (with optional superconducting shielding)
  5. Seismic/mechanical trap-gradient displacement noise
alongside extended-sphere Diosi-Penrose (DP) gravitational self-energy rates,
Continuous Spontaneous Localization (CSL) bounds, and hardware T2 ceilings.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

HBAR = 1.054571817e-34
C_LIGHT = 299792458.0
K_B = 1.380649e-23
G_NEWTON = 6.67430e-11
MU_0 = 4.0 * math.pi * 1.0e-7
AMU_KG = 1.66053906660e-27
M_NUCLEON_KG = 1.67262192369e-27


def diosi_penrose_self_energy_j(
    mass_kg: float,
    radius_m: float,
    dx_m: float,
    g_newton: float = G_NEWTON,
) -> float:
    """Exact Penrose/Diosi self-energy difference Delta E_G(m, R, dx) in Joules.

    Evaluates the exact overlap integral for two uniform homogeneous spheres
    of radius R displaced by separation dx, smoothly continuous at dx = 2R.
    """
    if g_newton <= 0.0 or mass_kg <= 0.0 or radius_m <= 0.0 or dx_m <= 0.0:
        return 0.0
    u = dx_m / radius_m
    pref = (g_newton * mass_kg * mass_kg) / radius_m
    if u < 2.0:
        factor = 0.5 * (u ** 2) - (3.0 / 16.0) * (u ** 3) + (1.0 / 160.0) * (u ** 5)
    else:
        factor = 6.0 / 5.0 - 1.0 / u
    return float(pref * factor)


def diosi_penrose_rate_hz(
    mass_kg: float,
    radius_m: float,
    dx_m: float,
    g_newton: float = G_NEWTON,
) -> float:
    """Diosi-Penrose gravitational dephasing rate Gamma_DP = Delta E_G / hbar [Hz]."""
    return float(diosi_penrose_self_energy_j(mass_kg, radius_m, dx_m, g_newton=g_newton) / HBAR)


def csl_rate_hz(
    mass_kg: float,
    radius_m: float,
    dx_m: float,
    lam_s: float = 1.0e-16,
    r_c: float = 1.0e-7,
) -> float:
    """Continuous Spontaneous Localization (CSL) collapse rate [Hz] for a uniform sphere.

    Uses the standard GRW parameter default (lambda = 1e-16 s^-1, r_c = 100 nm);
    pass lam_s = 1e-8 for the enhanced Adler benchmark.
    """
    if mass_kg <= 0.0 or radius_m <= 0.0 or dx_m <= 0.0 or lam_s <= 0.0:
        return 0.0
    n_nucl = mass_kg / M_NUCLEON_KG
    alpha_r = radius_m / r_c
    if alpha_r < 1.0e-2:
        coherence_n2 = n_nucl ** 2
    else:
        coherence_n2 = (n_nucl ** 2) * min(1.0, (3.0 / (2.0 * alpha_r * alpha_r)) ** 1.5)
    spatial = 1.0 - math.exp(-(dx_m * dx_m) / (4.0 * r_c * r_c))
    return float(lam_s * coherence_n2 * spatial)


def gas_decoherence_rate_hz(
    pressure_mbar: float,
    t_gas_k: float,
    radius_m: float,
    dx_m: float,
    m_gas_amu: float = 4.0,
) -> float:
    """Short-wavelength kinetic residual gas scattering localization rate [Hz]."""
    if pressure_mbar <= 0.0 or t_gas_k <= 0.0 or dx_m <= 0.0:
        return 0.0
    p_pa = pressure_mbar * 100.0
    m_g = m_gas_amu * AMU_KG
    n_gas = p_pa / (K_B * t_gas_k)
    v_th = math.sqrt(8.0 * K_B * t_gas_k / (math.pi * m_g))
    lam_th = math.sqrt(2.0 * math.pi) * HBAR / math.sqrt(m_g * K_B * t_gas_k)
    gamma_total = n_gas * v_th * math.pi * ((radius_m + 1.5e-10) ** 2)
    f_loc = 1.0 - math.exp(-0.5 * ((math.pi * dx_m / lam_th) ** 2))
    return float(gamma_total * f_loc)


def blackbody_decoherence_rate_hz(
    t_env_k: float,
    t_int_k: float,
    radius_m: float,
    dx_m: float,
    eps_re: float = 2.1,
    eps_im: float = 1.0e-3,
) -> tuple[float, float]:
    """Blackbody photon Rayleigh scattering and internal thermal emission rates [Hz]."""
    if (t_env_k <= 0.0 and t_int_k <= 0.0) or dx_m <= 0.0:
        return 0.0, 0.0
    vol = (4.0 / 3.0) * math.pi * (radius_m ** 3)
    polariz = abs((eps_re - 1.0) / (eps_re + 2.0)) ** 2
    gamma_sc = 0.0
    if t_env_k > 0.0:
        kt_hc = (K_B * t_env_k) / (HBAR * C_LIGHT)
        lambda_sc = (
            (40320.0 * 8.0 * 1.002008 * C_LIGHT / (9.0 * math.pi))
            * (radius_m ** 6)
            * polariz
            * (kt_hc ** 9)
        )
        gamma_sc = lambda_sc * (dx_m ** 2)
    gamma_em = 0.0
    if t_int_k > 0.0:
        im_term = 3.0 * eps_im / ((eps_re + 2.0) ** 2 + eps_im ** 2)
        kt_hc_i = (K_B * t_int_k) / (HBAR * C_LIGHT)
        lambda_em = (16.0 * (math.pi ** 5) / 189.0) * C_LIGHT * vol * im_term * (kt_hc_i ** 6)
        gamma_em = lambda_em * (dx_m ** 2)
    return float(gamma_sc), float(gamma_em)


def optical_tweezer_recoil_hz(
    intensity_w_m2: float,
    radius_m: float,
    dx_m: float,
    eps_re: float = 5.8,
    wavelength_m: float = 1064.0e-9,
) -> float:
    """Photon-recoil localization rate [Hz] inside an optical tweezer beam."""
    if intensity_w_m2 <= 0.0 or dx_m <= 0.0:
        return 0.0
    k_l = 2.0 * math.pi / wavelength_m
    omega_l = k_l * C_LIGHT
    alpha_vol = 4.0 * math.pi * (radius_m ** 3) * ((eps_re - 1.0) / (eps_re + 2.0))
    sigma_ray = ((k_l ** 4) * (alpha_vol ** 2)) / (6.0 * math.pi)
    sigma_eff = min(sigma_ray, 2.0 * math.pi * (radius_m ** 2))
    rate_scatt = (intensity_w_m2 * sigma_eff) / (HBAR * omega_l)
    f_loc = 1.0 - math.exp(-0.5 * ((k_l * dx_m) ** 2))
    return float(rate_scatt * f_loc)


def magnetic_johnson_noise_hz(
    sigma_cond_s_m: float,
    t_shield_k: float,
    d_wall_m: float,
    radius_m: float,
    b_hold_t: float,
    chi_mag: float,
    dx_m: float,
    shielded_by_sc: bool = False,
) -> float:
    """Casimir-Polder / thermal magnetic Johnson gradient noise rate [Hz] near conducting wall."""
    if sigma_cond_s_m <= 0.0 or t_shield_k <= 0.0 or d_wall_m <= 0.0 or dx_m <= 0.0:
        return 0.0
    vol = (4.0 / 3.0) * math.pi * (radius_m ** 3)
    mu_moment = abs(chi_mag) * vol * b_hold_t / MU_0
    gamma_normal = (
        ((mu_moment / HBAR) ** 2)
        * (3.0 * (MU_0 ** 2) * K_B * t_shield_k * sigma_cond_s_m / (8.0 * math.pi * (d_wall_m ** 4)))
        * (dx_m ** 2)
    )
    if shielded_by_sc:
        return float(gamma_normal * 1.0e-8)
    return float(gamma_normal)


def seismic_trap_decoherence_hz(
    mass_kg: float,
    omega_trap_rad_s: float,
    s_x_m2_hz: float,
    dx_m: float,
) -> float:
    """Gradient-force seismic/vibration trap localization rate [Hz]."""
    if mass_kg <= 0.0 or omega_trap_rad_s <= 0.0 or s_x_m2_hz <= 0.0 or dx_m <= 0.0:
        return 0.0
    grad_k = mass_kg * (omega_trap_rad_s ** 2)
    return float(((grad_k / HBAR) ** 2) * s_x_m2_hz * (dx_m ** 2))


@dataclass(frozen=True)
class PlatformConfig:
    """Physical and environmental parameters for a spatial superposition experiment."""

    name: str
    mode: str
    radius_m: float
    rho_kg_m3: float
    dx_m: float
    p_mbar: float
    t_env_k: float
    t_int_k: float
    eps_re: float
    eps_im: float
    i0_w_m2: float = 0.0
    sigma_cond_s_m: float = 0.0
    d_wall_m: float = 5.0e-3
    b_resid_t: float = 0.0
    chi_mag: float = -1.0e-5
    shielded_by_sc: bool = False
    omega_trap_rad_s: float = 0.0
    s_x_m2_hz: float = 0.0


DEFAULT_OPTOMECHANICAL_PLATFORMS: tuple[PlatformConfig, ...] = (
    PlatformConfig(
        name="Vienna_Optical_SiO2_200nm_Trap",
        mode="Optical tweezer trap",
        radius_m=200.0e-9,
        rho_kg_m3=2200.0,
        dx_m=100.0e-9,
        p_mbar=1.0e-10,
        t_env_k=4.0,
        t_int_k=100.0,
        eps_re=2.1,
        eps_im=1.0e-3,
        i0_w_m2=1.0e9,
        sigma_cond_s_m=6.0e7,
        d_wall_m=5.0e-3,
        b_resid_t=0.0,
        chi_mag=-1.0e-5,
        shielded_by_sc=False,
        omega_trap_rad_s=2.0 * math.pi * 1.0e5,
        s_x_m2_hz=1.0e-36,
    ),
    PlatformConfig(
        name="Ground_Laserless_Diamond_1um_FreeFall_NbShield",
        mode="Cryo free-fall (Nb shield)",
        radius_m=1.0e-6,
        rho_kg_m3=3515.0,
        dx_m=1.0e-6,
        p_mbar=1.0e-14,
        t_env_k=4.0,
        t_int_k=0.02,
        eps_re=5.8,
        eps_im=1.0e-4,
        i0_w_m2=0.0,
        sigma_cond_s_m=6.0e7,
        d_wall_m=5.0e-3,
        b_resid_t=1.0e-4,
        chi_mag=-2.1e-5,
        shielded_by_sc=True,
    ),
    PlatformConfig(
        name="Ground_Meissner_Nb_1um_FreeFall_NbShield",
        mode="Meissner free-fall (Nb shield)",
        radius_m=1.0e-6,
        rho_kg_m3=8570.0,
        dx_m=1.0e-6,
        p_mbar=1.0e-14,
        t_env_k=4.0,
        t_int_k=0.02,
        eps_re=2.1,
        eps_im=1.0e-5,
        i0_w_m2=0.0,
        sigma_cond_s_m=6.0e7,
        d_wall_m=5.0e-3,
        b_resid_t=1.0e-4,
        chi_mag=-1.0,
        shielded_by_sc=True,
    ),
    PlatformConfig(
        name="Space_MAQRO_Diamond_500nm_1e16mbar",
        mode="Space XHV free-fall (20 mK shield, 500 nm)",
        radius_m=500.0e-9,
        rho_kg_m3=3515.0,
        dx_m=150.0e-9,
        p_mbar=1.0e-16,
        t_env_k=0.02,
        t_int_k=0.02,
        eps_re=5.8,
        eps_im=1.0e-4,
        i0_w_m2=0.0,
        sigma_cond_s_m=0.0,
        d_wall_m=0.10,
        b_resid_t=0.0,
        chi_mag=-2.1e-5,
        shielded_by_sc=True,
    ),
    PlatformConfig(
        name="Space_MAQRO_Diamond_1um_1e16mbar",
        mode="Space XHV free-fall (20 mK shield, 1 um)",
        radius_m=1.0e-6,
        rho_kg_m3=3515.0,
        dx_m=1.0e-6,
        p_mbar=1.0e-16,
        t_env_k=0.02,
        t_int_k=0.02,
        eps_re=5.8,
        eps_im=1.0e-4,
        i0_w_m2=0.0,
        sigma_cond_s_m=0.0,
        d_wall_m=0.10,
        b_resid_t=0.0,
        chi_mag=-2.1e-5,
        shielded_by_sc=True,
    ),
)


def evaluate_platform_budget(cfg: PlatformConfig) -> dict[str, Any]:
    """Compute the full 5-channel environmental budget and DP/CSL SNR for a platform."""
    mass = (4.0 / 3.0) * math.pi * (cfg.radius_m ** 3) * cfg.rho_kg_m3
    gamma_dp = diosi_penrose_rate_hz(mass, cfg.radius_m, cfg.dx_m)
    gamma_csl_grw = csl_rate_hz(mass, cfg.radius_m, cfg.dx_m, lam_s=1.0e-16)
    gamma_csl_adler = csl_rate_hz(mass, cfg.radius_m, cfg.dx_m, lam_s=1.0e-8)

    t_gas = max(cfg.t_env_k, 4.0)
    g_gas = gas_decoherence_rate_hz(cfg.p_mbar, t_gas, cfg.radius_m, cfg.dx_m, m_gas_amu=4.0)
    bb_sc, bb_em = blackbody_decoherence_rate_hz(
        cfg.t_env_k, cfg.t_int_k, cfg.radius_m, cfg.dx_m, eps_re=cfg.eps_re, eps_im=cfg.eps_im
    )
    g_bb = bb_sc + bb_em
    g_opt = optical_tweezer_recoil_hz(cfg.i0_w_m2, cfg.radius_m, cfg.dx_m, eps_re=cfg.eps_re)
    g_mag = magnetic_johnson_noise_hz(
        cfg.sigma_cond_s_m,
        max(cfg.t_env_k, 4.0),
        cfg.d_wall_m,
        cfg.radius_m,
        cfg.b_resid_t,
        cfg.chi_mag,
        cfg.dx_m,
        shielded_by_sc=cfg.shielded_by_sc,
    )
    g_seis = seismic_trap_decoherence_hz(mass, cfg.omega_trap_rad_s, cfg.s_x_m2_hz, cfg.dx_m)

    channels = {
        "gas_Hz": float(g_gas),
        "blackbody_Hz": float(g_bb),
        "optical_recoil_Hz": float(g_opt),
        "magnetic_johnson_Hz": float(g_mag),
        "seismic_trap_Hz": float(g_seis),
    }
    dom_chan = max(channels, key=lambda k: channels[k])
    g_env = sum(channels.values())
    g_non_gas = g_env - g_gas
    snr_dp = gamma_dp / g_env if g_env > 0.0 else float("inf")
    target_gas_for_snr3 = (gamma_dp / 3.0) - g_non_gas
    if target_gas_for_snr3 <= 0.0 or g_gas <= 0.0:
        p_max_mbar = 0.0
    else:
        p_max_mbar = cfg.p_mbar * (target_gas_for_snr3 / g_gas)

    return {
        "name": cfg.name,
        "mode": cfg.mode,
        "mass_kg": float(mass),
        "P_mbar": cfg.p_mbar,
        "Gamma_DP_Hz": float(gamma_dp),
        "Gamma_CSL_GRW_Hz": float(gamma_csl_grw),
        "Gamma_CSL_Adler_Hz": float(gamma_csl_adler),
        "channels_5source": channels,
        "Gamma_env_total_Hz": float(g_env),
        "dominant_bottleneck_channel": dom_chan,
        "SNR_DP": float(snr_dp),
        "P_max_mbar_for_SNR3": float(p_max_mbar),
    }


@dataclass(frozen=True)
class HardwarePlatformSpec:
    """Hardware coherence vs Diosi-Penrose T2_max bound specification."""

    platform: str
    mass_kg: float
    radius_m: float
    sep_m: float
    lab_t2_s: float


def evaluate_hardware_t2_floors() -> list[dict[str, Any]]:
    """Compare fundamental gravitational T2_DP = 1 / Gamma_DP limits across real hardware."""
    nb_cfg = next(
        p for p in DEFAULT_OPTOMECHANICAL_PLATFORMS if p.name == "Ground_Meissner_Nb_1um_FreeFall_NbShield"
    )
    nb_budget = evaluate_platform_budget(nb_cfg)

    specs = (
        HardwarePlatformSpec("Superconducting_Transmon_Qubit", 1.0e-19, 1.0e-6, 1.0e-9, 5.0e-4),
        HardwarePlatformSpec("Trapped_171Yb_Ion", 2.84e-25, 1.0e-14, 1.0e-6, 10.0),
        HardwarePlatformSpec("Optical_SiO2_100nm_Sphere", 9.2e-18, 5.0e-8, 1.0e-7, 1.0e-2),
        HardwarePlatformSpec(
            "Cryo_Meissner_Nb_1um_Sphere",
            nb_budget["mass_kg"],
            nb_cfg.radius_m,
            nb_cfg.dx_m,
            0.10,
        ),
        HardwarePlatformSpec("Cryo_10um_Nb_Membrane", 8.57e-12, 1.0e-5, 1.0e-7, 1.0e-3),
    )

    rows: list[dict[str, Any]] = []
    for sp in specs:
        gam = diosi_penrose_rate_hz(sp.mass_kg, sp.radius_m, sp.sep_m)
        t2_dp = 1.0 / gam if gam > 0.0 else float("inf")
        rows.append(
            {
                "platform": sp.platform,
                "Gamma_DP_Hz": float(gam),
                "T2_DP_limit_s": float(t2_dp),
                "lab_T2_s": float(sp.lab_t2_s),
                "DP_dominant_over_lab": bool(t2_dp < sp.lab_t2_s),
            }
        )
    return rows
