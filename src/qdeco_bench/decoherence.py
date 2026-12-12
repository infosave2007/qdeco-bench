"""Five-channel environmental decoherence budgets and gravitational collapse floors.

Provides dimensionally audited analytical models for:
  1. Residual kinetic gas scattering (Joos-Zeh/Hornberger interpolation)
  2. Blackbody Rayleigh scattering, internal thermal emission, and background absorption
  3. Optical tweezer photon recoil (Mie-capped Rayleigh cross section)
  4. Thermal magnetic Johnson wall noise from Biot-Savart / Henkel-Potting PSD
  5. Seismic / mechanical trap-gradient noise (one-sided displacement PSD convention)
alongside exact extended-sphere Diosi-Penrose (DP) self-energy rates,
exact 3D k-space uniform-sphere Continuous Spontaneous Localization (CSL), and
hardware T2 ceilings.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import math
from typing import Any, Optional, Sequence

from scipy.integrate import quad

HBAR = 1.054571817e-34
C_LIGHT = 299792458.0
K_B = 1.380649e-23
G_NEWTON = 6.67430e-11
MU_0 = 4.0 * math.pi * 1.0e-7
AMU_KG = 1.66053906660e-27
M_NUCLEON_KG = 1.67262192369e-27


def _require_non_negative(name: str, value: float) -> None:
    if not math.isfinite(value) or value < 0.0:
        raise ValueError(f"{name} must be finite and non-negative, got {value!r}")


def _require_positive(name: str, value: float) -> None:
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be finite and strictly positive, got {value!r}")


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
    _require_non_negative("mass_kg", mass_kg)
    _require_non_negative("radius_m", radius_m)
    _require_non_negative("dx_m", dx_m)
    _require_non_negative("g_newton", g_newton)
    if g_newton == 0.0 or mass_kg == 0.0 or radius_m == 0.0 or dx_m == 0.0:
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


def _sphere_form_factor(x: float) -> float:
    """Spherical Bessel form factor 3 * (sin(x) - x cos(x)) / x^3 with small-x stability."""
    if x < 1.0e-3:
        x2 = x * x
        return 1.0 - x2 / 10.0 + (x2 * x2) / 280.0 - (x2 * x2 * x2) / 15120.0
    return 3.0 * (math.sin(x) - x * math.cos(x)) / (x * x * x)


def csl_rate_hz(
    mass_kg: float,
    radius_m: float,
    dx_m: float,
    lam_s: float = 1.0e-16,
    r_c: float = 1.0e-7,
) -> float:
    """Exact uniform-sphere Continuous Spontaneous Localization (CSL) rate [Hz].

    Evaluates the full 3D k-space CSL overlap integral over the spherical
    ball form factor and orientation-averaged spatial factor (1 - sin(k dx)/(k dx)),
    with analytic small-displacement factorization for numerical stability when dx << r_c.

    Uses standard GRW defaults (lambda = 1e-16 s^-1, r_c = 100 nm);
    pass lam_s = 1e-8 for the enhanced Adler benchmark.
    """
    _require_non_negative("mass_kg", mass_kg)
    _require_non_negative("radius_m", radius_m)
    _require_non_negative("dx_m", dx_m)
    _require_non_negative("lam_s", lam_s)
    _require_positive("r_c", r_c)
    if mass_kg == 0.0 or radius_m == 0.0 or dx_m == 0.0 or lam_s == 0.0:
        return 0.0

    n_nucl = mass_kg / M_NUCLEON_KG
    alpha = radius_m / r_c
    beta = dx_m / r_c
    pref = 4.0 / math.sqrt(math.pi)

    if alpha < 1.0e-4:
        # Exact point-like sphere limit
        return float(lam_s * (n_nucl ** 2) * (-math.expm1(-(beta * beta) / 4.0)))

    small_beta = beta < 1.0e-3

    def _integrand(u: float) -> float:
        form = _sphere_form_factor(u * alpha)
        y = u * beta
        if small_beta:
            # Factored out beta^2 analytically to prevent underflow/cancellation
            y2 = y * y
            sp_scaled = (u * u / 6.0) * (1.0 - y2 / 20.0 + (y2 * y2) / 840.0)
        elif y < 1.0e-3:
            y2 = y * y
            sp_scaled = (y2 / 6.0) * (1.0 - y2 / 20.0 + (y2 * y2) / 840.0)
        else:
            sp_scaled = 1.0 - math.sin(y) / y
        return pref * (u * u) * math.exp(-(u * u)) * (form * form) * sp_scaled

    val, _ = quad(_integrand, 0.0, 9.0, limit=500, epsabs=0.0, epsrel=1.0e-9)
    if small_beta:
        val *= beta * beta
    return float(lam_s * (n_nucl ** 2) * val)


def gas_decoherence_rate_hz(
    pressure_mbar: float,
    t_gas_k: float,
    radius_m: float,
    dx_m: float,
    m_gas_amu: float = 4.0,
) -> float:
    """Kinetic residual gas scattering localization rate [Hz].

    Interpolates smoothly between the exact Joos-Zeh / Hornberger hard-sphere
    long-wavelength limit (8*sqrt(2*pi)/3 * P*R^2/hbar^2 * sqrt(m_g*k_B*T) * dx^2)
    and exact short-wavelength geometric saturation Gamma_total = n * v_th * pi * R_eff^2.
    """
    _require_non_negative("pressure_mbar", pressure_mbar)
    _require_non_negative("t_gas_k", t_gas_k)
    _require_non_negative("radius_m", radius_m)
    _require_non_negative("dx_m", dx_m)
    _require_positive("m_gas_amu", m_gas_amu)
    if pressure_mbar == 0.0 or t_gas_k == 0.0 or dx_m == 0.0:
        return 0.0
    p_pa = pressure_mbar * 100.0
    m_g = m_gas_amu * AMU_KG
    n_gas = p_pa / (K_B * t_gas_k)
    v_th = math.sqrt(8.0 * K_B * t_gas_k / (math.pi * m_g))
    lam_th = math.sqrt(2.0 * math.pi) * HBAR / math.sqrt(m_g * K_B * t_gas_k)
    gamma_total = n_gas * v_th * math.pi * ((radius_m + 1.5e-10) ** 2)
    f_loc = -math.expm1(-(8.0 * math.pi / 3.0) * ((dx_m / lam_th) ** 2))
    return float(gamma_total * f_loc)


def blackbody_decoherence_rate_hz(
    t_env_k: float,
    t_int_k: float,
    radius_m: float,
    dx_m: float,
    eps_re: float = 2.1,
    eps_im: float = 1.0e-3,
) -> tuple[float, float, float]:
    """Blackbody photon Rayleigh scattering, internal emission, and absorption rates [Hz].

    Follows Romero-Isart et al., Phys. Rev. A 84, 052121 (2011), Eq. (56)-(58):
    absorption and emission scale with R^3 (via alpha_pol ~ R^3 (eps-1)/(eps+2)),
    and satisfy detailed balance Gamma_emit == Gamma_absorb when t_int_k == t_env_k.
    Returns (gamma_scatter_hz, gamma_emit_hz, gamma_absorb_hz).
    """
    _require_non_negative("t_env_k", t_env_k)
    _require_non_negative("t_int_k", t_int_k)
    _require_non_negative("radius_m", radius_m)
    _require_non_negative("dx_m", dx_m)
    _require_non_negative("eps_im", eps_im)
    if (t_env_k == 0.0 and t_int_k == 0.0) or radius_m == 0.0 or dx_m == 0.0:
        return 0.0, 0.0, 0.0

    r3 = radius_m ** 3
    polariz = abs((eps_re - 1.0) / (eps_re + 2.0)) ** 2
    im_term = 3.0 * eps_im / ((eps_re + 2.0) ** 2 + eps_im ** 2)

    gamma_sc = 0.0
    gamma_ab = 0.0
    if t_env_k > 0.0:
        kt_hc_env = (K_B * t_env_k) / (HBAR * C_LIGHT)
        lambda_sc = (
            (40320.0 * 8.0 * 1.002008 * C_LIGHT / (9.0 * math.pi))
            * (radius_m ** 6)
            * polariz
            * (kt_hc_env ** 9)
        )
        gamma_sc = lambda_sc * (dx_m ** 2)
        lambda_ab = (16.0 * (math.pi ** 5) / 189.0) * C_LIGHT * r3 * im_term * (kt_hc_env ** 6)
        gamma_ab = lambda_ab * (dx_m ** 2)

    gamma_em = 0.0
    if t_int_k > 0.0:
        kt_hc_int = (K_B * t_int_k) / (HBAR * C_LIGHT)
        lambda_em = (16.0 * (math.pi ** 5) / 189.0) * C_LIGHT * r3 * im_term * (kt_hc_int ** 6)
        gamma_em = lambda_em * (dx_m ** 2)

    return float(gamma_sc), float(gamma_em), float(gamma_ab)


def optical_tweezer_recoil_hz(
    intensity_w_m2: float,
    radius_m: float,
    dx_m: float,
    eps_re: float = 5.8,
    wavelength_m: float = 1064.0e-9,
) -> float:
    """Photon-recoil localization rate [Hz] inside an optical tweezer beam."""
    _require_non_negative("intensity_w_m2", intensity_w_m2)
    _require_non_negative("radius_m", radius_m)
    _require_non_negative("dx_m", dx_m)
    _require_positive("wavelength_m", wavelength_m)
    if intensity_w_m2 == 0.0 or radius_m == 0.0 or dx_m == 0.0:
        return 0.0
    k_l = 2.0 * math.pi / wavelength_m
    omega_l = k_l * C_LIGHT
    alpha_vol = 4.0 * math.pi * (radius_m ** 3) * ((eps_re - 1.0) / (eps_re + 2.0))
    sigma_ray = ((k_l ** 4) * (alpha_vol ** 2)) / (6.0 * math.pi)
    sigma_eff = min(sigma_ray, 2.0 * math.pi * (radius_m ** 2))
    rate_scatt = (intensity_w_m2 * sigma_eff) / (HBAR * omega_l)
    f_loc = -math.expm1(-0.5 * ((k_l * dx_m) ** 2))
    return float(rate_scatt * f_loc)


def magnetic_johnson_noise_hz(
    sigma_cond_s_m: float,
    t_shield_k: float,
    d_wall_m: float,
    radius_m: float,
    b_hold_t: float,
    chi_mag: float,
    dx_m: float,
    t_wall_m: Optional[float] = None,
    shield_attenuation: float = 1.0,
    orientation: str = "parallel",
) -> float:
    """Thermal magnetic Johnson gradient noise rate [Hz] near a conducting wall or slab.

    Assumes the static bias field B_0 is normal to the conducting surface (along z),
    a homogeneous sphere with exact spherical demagnetization factor
    chi_eff = chi_mag / (1 + chi_mag / 3) (yielding chi_eff = -3/2 for a Meissner sphere
    with chi_mag = -1), and Biot-Savart / Henkel-Potting two-sided field-gradient PSD:
      - orientation="parallel" (superposition separation Delta x parallel to wall, d_x B_z):
          S_{d_x B_z}^{2-sided}(0) = (1 / (64 * pi)) * mu_0^2 * k_B * T * sigma * geom(d, t_wall)
      - orientation="normal" (superposition separation Delta z normal to wall, d_z B_z):
          S_{d_z B_z}^{2-sided}(0) = (1 / (32 * pi)) * mu_0^2 * k_B * T * sigma * geom(d, t_wall)
    where geom = 1/d^3 for a half-space (t_wall_m=None) and
    geom = 1/d^3 - 1/(d + t_wall)^3 -> 3 t_wall / d^4 for a finite slab of thickness t_wall_m.
    """
    _require_non_negative("sigma_cond_s_m", sigma_cond_s_m)
    _require_non_negative("t_shield_k", t_shield_k)
    _require_positive("d_wall_m", d_wall_m)
    _require_non_negative("radius_m", radius_m)
    _require_non_negative("dx_m", dx_m)
    _require_non_negative("shield_attenuation", shield_attenuation)
    if not math.isfinite(chi_mag) or chi_mag <= -3.0:
        raise ValueError(f"chi_mag must be finite and > -3 for a physical sphere, got {chi_mag!r}")
    if orientation == "parallel":
        coeff = 1.0 / (64.0 * math.pi)
    elif orientation == "normal":
        coeff = 1.0 / (32.0 * math.pi)
    else:
        raise ValueError(f"orientation must be 'parallel' or 'normal', got {orientation!r}")
    if t_wall_m is not None:
        _require_non_negative("t_wall_m", t_wall_m)
        if t_wall_m == 0.0:
            return 0.0
    if (
        sigma_cond_s_m == 0.0
        or t_shield_k == 0.0
        or radius_m == 0.0
        or b_hold_t == 0.0
        or chi_mag == 0.0
        or dx_m == 0.0
        or shield_attenuation == 0.0
    ):
        return 0.0

    vol = (4.0 / 3.0) * math.pi * (radius_m ** 3)
    chi_eff = chi_mag / (1.0 + chi_mag / 3.0)
    mu_moment = abs(chi_eff) * vol * abs(b_hold_t) / MU_0

    if t_wall_m is None:
        geom = 1.0 / (d_wall_m ** 3)
    elif t_wall_m < 1.0e-5 * d_wall_m:
        # Cancellation-free thin-slab series
        geom = (3.0 * t_wall_m) / (d_wall_m ** 4)
    else:
        geom = (1.0 / (d_wall_m ** 3)) - (1.0 / ((d_wall_m + t_wall_m) ** 3))

    s_grad_b_2sided = coeff * (MU_0 ** 2) * K_B * t_shield_k * sigma_cond_s_m * geom
    return float(0.5 * ((mu_moment / HBAR) ** 2) * s_grad_b_2sided * (dx_m ** 2) * shield_attenuation)


def seismic_trap_decoherence_hz(
    mass_kg: float,
    omega_trap_rad_s: float,
    s_x_m2_hz: float,
    dx_m: float,
) -> float:
    """Gradient-force seismic/vibration trap localization rate [Hz].

    Takes the standard engineering ONE-SIDED trap displacement PSD S_x [m^2/Hz];
    factor 1/4 combines exp(-<phi^2>/2) with S_x^{2-sided} = S_x^{1-sided}/2.
    """
    _require_non_negative("mass_kg", mass_kg)
    _require_non_negative("omega_trap_rad_s", omega_trap_rad_s)
    _require_non_negative("s_x_m2_hz", s_x_m2_hz)
    _require_non_negative("dx_m", dx_m)
    if mass_kg == 0.0 or omega_trap_rad_s == 0.0 or s_x_m2_hz == 0.0 or dx_m == 0.0:
        return 0.0
    grad_k = mass_kg * (omega_trap_rad_s ** 2)
    return float(0.25 * ((grad_k / HBAR) ** 2) * s_x_m2_hz * (dx_m ** 2))


@dataclass(frozen=True)
class PlatformConfig:
    """Explicit physical and environmental parameters for a superposition experiment."""

    name: str
    mode: str
    radius_m: float
    rho_kg_m3: float
    dx_m: float
    p_mbar: float
    t_gas_k: float
    t_env_k: float
    t_int_k: float
    eps_re: float
    eps_im: float
    i0_w_m2: float = 0.0
    sigma_cond_s_m: float = 0.0
    d_wall_m: float = 5.0e-3
    t_wall_m: Optional[float] = 1.0e-3
    b_resid_t: float = 0.0
    chi_mag: float = -1.0e-5
    shield_attenuation: float = 1.0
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
        t_gas_k=4.0,
        t_env_k=4.0,
        t_int_k=100.0,
        eps_re=2.1,
        eps_im=1.0e-3,
        i0_w_m2=1.0e9,
        sigma_cond_s_m=6.0e7,
        d_wall_m=5.0e-3,
        t_wall_m=1.0e-3,
        b_resid_t=0.0,
        chi_mag=-1.0e-5,
        shield_attenuation=1.0,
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
        t_gas_k=4.0,
        t_env_k=4.0,
        t_int_k=0.02,
        eps_re=5.8,
        eps_im=1.0e-4,
        i0_w_m2=0.0,
        sigma_cond_s_m=6.0e7,
        d_wall_m=5.0e-3,
        t_wall_m=1.0e-3,
        b_resid_t=1.0e-4,
        chi_mag=-2.1e-5,
        shield_attenuation=1.0e-8,
    ),
    PlatformConfig(
        name="Ground_Meissner_Nb_1um_FreeFall_NbShield",
        mode="Meissner free-fall (Nb shield)",
        radius_m=1.0e-6,
        rho_kg_m3=8570.0,
        dx_m=1.0e-6,
        p_mbar=1.0e-14,
        t_gas_k=4.0,
        t_env_k=4.0,
        t_int_k=0.02,
        eps_re=2.1,
        eps_im=1.0e-5,
        i0_w_m2=0.0,
        sigma_cond_s_m=6.0e7,
        d_wall_m=5.0e-3,
        t_wall_m=1.0e-3,
        b_resid_t=1.0e-4,
        chi_mag=-1.0,
        shield_attenuation=1.0e-8,
    ),
    PlatformConfig(
        name="Space_MAQRO_Diamond_500nm_1e16mbar",
        mode="Space XHV free-fall (20 mK shield, 4 K He gas)",
        radius_m=500.0e-9,
        rho_kg_m3=3515.0,
        dx_m=150.0e-9,
        p_mbar=1.0e-16,
        t_gas_k=4.0,
        t_env_k=0.02,
        t_int_k=0.02,
        eps_re=5.8,
        eps_im=1.0e-4,
        i0_w_m2=0.0,
        sigma_cond_s_m=0.0,
        d_wall_m=0.10,
        t_wall_m=1.0e-3,
        b_resid_t=0.0,
        chi_mag=-2.1e-5,
        shield_attenuation=1.0,
    ),
    PlatformConfig(
        name="Space_MAQRO_Diamond_1um_1e16mbar",
        mode="Space XHV free-fall (20 mK shield, 4 K He gas)",
        radius_m=1.0e-6,
        rho_kg_m3=3515.0,
        dx_m=1.0e-6,
        p_mbar=1.0e-16,
        t_gas_k=4.0,
        t_env_k=0.02,
        t_int_k=0.02,
        eps_re=5.8,
        eps_im=1.0e-4,
        i0_w_m2=0.0,
        sigma_cond_s_m=0.0,
        d_wall_m=0.10,
        t_wall_m=1.0e-3,
        b_resid_t=0.0,
        chi_mag=-2.1e-5,
        shield_attenuation=1.0,
    ),
)


def evaluate_platform_budget(cfg: PlatformConfig) -> dict[str, Any]:
    """Compute the full 5-channel environmental budget and DP/CSL SNR for a platform."""
    _require_positive("radius_m", cfg.radius_m)
    _require_positive("rho_kg_m3", cfg.rho_kg_m3)
    _require_non_negative("dx_m", cfg.dx_m)
    mass = (4.0 / 3.0) * math.pi * (cfg.radius_m ** 3) * cfg.rho_kg_m3
    gamma_dp = diosi_penrose_rate_hz(mass, cfg.radius_m, cfg.dx_m)
    gamma_csl_grw = csl_rate_hz(mass, cfg.radius_m, cfg.dx_m, lam_s=1.0e-16)
    gamma_csl_adler = csl_rate_hz(mass, cfg.radius_m, cfg.dx_m, lam_s=1.0e-8)

    g_gas = gas_decoherence_rate_hz(cfg.p_mbar, cfg.t_gas_k, cfg.radius_m, cfg.dx_m, m_gas_amu=4.0)
    bb_sc, bb_em, bb_ab = blackbody_decoherence_rate_hz(
        cfg.t_env_k, cfg.t_int_k, cfg.radius_m, cfg.dx_m, eps_re=cfg.eps_re, eps_im=cfg.eps_im
    )
    g_bb = bb_sc + bb_em + bb_ab
    g_opt = optical_tweezer_recoil_hz(cfg.i0_w_m2, cfg.radius_m, cfg.dx_m, eps_re=cfg.eps_re)
    g_mag = magnetic_johnson_noise_hz(
        cfg.sigma_cond_s_m,
        cfg.t_env_k,
        cfg.d_wall_m,
        cfg.radius_m,
        cfg.b_resid_t,
        cfg.chi_mag,
        cfg.dx_m,
        t_wall_m=cfg.t_wall_m,
        shield_attenuation=cfg.shield_attenuation,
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
        "T_gas_K": cfg.t_gas_k,
        "Gamma_DP_Hz": float(gamma_dp),
        "Gamma_CSL_GRW_Hz": float(gamma_csl_grw),
        "Gamma_CSL_Adler_Hz": float(gamma_csl_adler),
        "channels_5source": channels,
        "Gamma_env_total_Hz": float(g_env),
        "dominant_bottleneck_channel": dom_chan,
        "SNR_DP": float(snr_dp),
        "P_max_mbar_for_SNR3": float(p_max_mbar),
    }


_SWEEPABLE_FIELDS = frozenset(
    {
        "radius_m",
        "rho_kg_m3",
        "dx_m",
        "p_mbar",
        "t_gas_k",
        "t_env_k",
        "t_int_k",
        "i0_w_m2",
        "d_wall_m",
        "b_resid_t",
        "shield_attenuation",
        "s_x_m2_hz",
    }
)


def sweep_platform_parameter(
    cfg: PlatformConfig,
    param: str,
    values: Sequence[float],
) -> list[dict[str, Any]]:
    """Sweep one physical parameter of a `PlatformConfig` across a sequence of values."""
    if param not in _SWEEPABLE_FIELDS:
        raise ValueError(
            f"Unsupported sweep parameter {param!r}; choose from {sorted(_SWEEPABLE_FIELDS)}"
        )
    rows: list[dict[str, Any]] = []
    for val in values:
        fval = float(val)
        mod_cfg = replace(cfg, **{param: fval})
        res = evaluate_platform_budget(mod_cfg)
        rows.append(
            {
                "param": param,
                "value": fval,
                "Gamma_DP_Hz": res["Gamma_DP_Hz"],
                "Gamma_CSL_GRW_Hz": res["Gamma_CSL_GRW_Hz"],
                "Gamma_env_total_Hz": res["Gamma_env_total_Hz"],
                "SNR_DP": res["SNR_DP"],
                "dominant_bottleneck_channel": res["dominant_bottleneck_channel"],
                "P_max_mbar_for_SNR3": res["P_max_mbar_for_SNR3"],
            }
        )
    return rows


@dataclass(frozen=True)
class HardwarePlatformSpec:
    """Hardware coherence vs Diosi-Penrose T2_max bound specification."""

    platform: str
    mass_kg: float
    radius_m: float
    sep_m: float
    lab_t2_s: float
    citation: str = ""


def evaluate_hardware_t2_floors() -> list[dict[str, Any]]:
    """Compare fundamental gravitational T2_DP = 1 / Gamma_DP limits across real hardware."""
    nb_cfg = next(
        p for p in DEFAULT_OPTOMECHANICAL_PLATFORMS if p.name == "Ground_Meissner_Nb_1um_FreeFall_NbShield"
    )
    nb_budget = evaluate_platform_budget(nb_cfg)

    specs = (
        HardwarePlatformSpec(
            "Superconducting_Transmon_Qubit",
            1.0e-19,
            1.0e-6,
            1.0e-9,
            5.0e-4,
            "Place et al., Nat. Commun. 12, 1779 (2021)",
        ),
        HardwarePlatformSpec(
            "Superconducting_Fluxonium_Qubit",
            2.0e-19,
            2.0e-6,
            5.0e-9,
            1.5e-3,
            "Somoroff et al., Phys. Rev. Lett. 130, 267001 (2023)",
        ),
        HardwarePlatformSpec(
            "Trapped_171Yb_Ion",
            2.84e-25,
            1.0e-14,
            1.0e-6,
            10.0,
            "Wang et al., Nat. Photonics 15, 290 (2021)",
        ),
        HardwarePlatformSpec(
            "Diamond_NV_Center_Spin",
            1.99e-26,
            1.5e-10,
            1.0e-10,
            1.5,
            "Abobeih et al., Nat. Commun. 9, 2552 (2018)",
        ),
        HardwarePlatformSpec(
            "Optical_87Sr_Lattice_Clock",
            1.44e-25,
            2.0e-10,
            5.0e-7,
            30.0,
            "Bothwell et al., Nature 602, 420 (2022)",
        ),
        HardwarePlatformSpec(
            "Optical_SiO2_100nm_Sphere",
            9.2e-18,
            5.0e-8,
            1.0e-7,
            1.0e-2,
            "Delic et al., Science 367, 892 (2020)",
        ),
        HardwarePlatformSpec(
            "Cryo_Meissner_Nb_1um_Sphere",
            nb_budget["mass_kg"],
            nb_cfg.radius_m,
            nb_cfg.dx_m,
            0.10,
            "Cryogenic Meissner free-fall benchmark",
        ),
        HardwarePlatformSpec(
            "Cryo_10um_Nb_Membrane",
            8.57e-12,
            1.0e-5,
            1.0e-7,
            1.0e-3,
            "Cryogenic nanomechanical drum benchmark",
        ),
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
                "citation": sp.citation,
            }
        )
    return rows
