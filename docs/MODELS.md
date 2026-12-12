# Physical Models, Equations, and Validity Boundaries

This reference documents every analytical and numerical model implemented in `qdeco-bench` (`v0.3.2`), along with exact SI units, literature sources, and regimes of validity.

---

## 1. Environmental Decoherence Channels (`qdeco_bench.decoherence`)

### 1.1 Residual Kinetic Gas Scattering (`gas_decoherence_rate_hz`)
We model collisional spatial localization by residual thermal gas molecules of mass $m_g$, pressure $P$ (mbar $\to 100\,P\,\mathrm{Pa}$), and explicit temperature $T_{\mathrm{gas}}$ over superposition separation $\Delta x$ for a sphere of radius $R_{\mathrm{eff}} = R + 1.5\times 10^{-10}\,\mathrm{m}$:
$$\Gamma_{\mathrm{sat}} = n_{\mathrm{gas}} v_{\mathrm{th}} \pi R_{\mathrm{eff}}^2, \qquad n_{\mathrm{gas}} = \frac{P}{k_B T_{\mathrm{gas}}}, \qquad v_{\mathrm{th}} = \sqrt{\frac{8 k_B T_{\mathrm{gas}}}{\pi m_g}}, \qquad \lambda_{\mathrm{th}} = \frac{\sqrt{2\pi}\,\hbar}{\sqrt{m_g k_B T_{\mathrm{gas}}}}.$$
The localization curve smoothly bridges the long-wavelength Joos–Zeh / Hornberger hard-sphere limit ($\Delta x \ll \lambda_{\mathrm{th}}$) and short-wavelength geometric saturation ($\Delta x \gg \lambda_{\mathrm{th}}$):
$$\Gamma_{\mathrm{gas}} = \Gamma_{\mathrm{sat}}\left[1 - \exp\!\left(-\frac{8\pi}{3}\left(\frac{\Delta x}{\lambda_{\mathrm{th}}}\right)^2\right)\right].$$
- **Regime check ($\Delta x \ll \lambda_{\mathrm{th}}$):** $\Gamma_{\mathrm{gas}} \to \frac{8\sqrt{2\pi}}{3} \frac{P R_{\mathrm{eff}}^2}{\hbar^2}\sqrt{m_g k_B T_{\mathrm{gas}}}\,\Delta x^2$.
- **Validity:** Ideal-gas kinetic regime ($K_n \gg 1$), hard-sphere geometric cross section without long-range van der Waals forward-scattering enhancement.

### 1.2 Blackbody Scattering, Emission, and Absorption (`blackbody_decoherence_rate_hz`)
Following Romero-Isart *et al.*, *Phys. Rev. A* **84**, 052121 (2011), Eqs. (56)–(58), for a sub-wavelength dielectric sphere ($R \ll \lambda_{\mathrm{th}}$) with static relative permittivity $\varepsilon = \varepsilon' + i \varepsilon''$:
$$\Gamma_{\mathrm{bb,sc}} = \frac{8!\,8\zeta(9) c}{9\pi} R^6 \left|\frac{\varepsilon' - 1}{\varepsilon' + 2}\right|^2 \left(\frac{k_B T_{\mathrm{env}}}{\hbar c}\right)^9 \Delta x^2,$$
$$\Gamma_{\mathrm{bb,em/ab}}(T) = \frac{16\pi^5}{189} c R^3 \operatorname{Im}\!\left[\frac{\varepsilon - 1}{\varepsilon + 2}\right]\left(\frac{k_B T}{\hbar c}\right)^6 \Delta x^2, \qquad \operatorname{Im}\!\left[\frac{\varepsilon - 1}{\varepsilon + 2}\right] = \frac{3\varepsilon''}{(\varepsilon'+2)^2 + (\varepsilon'')^2}.$$
Returns `(gamma_scatter_hz, gamma_emit_hz, gamma_absorb_hz)` evaluated at `(T_env, T_int)`. When $T_{\mathrm{int}} = T_{\mathrm{env}}$, detailed balance $\Gamma_{\mathrm{em}} = \Gamma_{\mathrm{ab}}$ holds identically.
- **Validity:** Rayleigh/dipole limit ($k_{\mathrm{th}} R \ll 1$) and dipole localization ($\Delta x \ll \lambda_{\mathrm{th}}$). Assumes frequency-independent $\varepsilon(\omega_{\mathrm{th}})$ in the thermal band (for the cryogenic metallic `Ground_Meissner_Nb` preset, the dielectric blackbody values are merely a negligible placeholder at $20\,\mathrm{mK}$ / $4\,\mathrm{K}$, where residual gas scattering dominates by orders of magnitude).

### 1.3 Optical Tweezer Photon Recoil (`optical_tweezer_recoil_hz`)
For a laser beam of intensity $I_0$ ($\mathrm{W/m^2}$) and wavenumber $k_L = 2\pi/\lambda_L$:
$$\sigma_{\mathrm{eff}} = \min\!\left(\frac{k_L^4 \alpha_{\mathrm{vol}}^2}{6\pi},\, 2\pi R^2\right), \qquad \alpha_{\mathrm{vol}} = 4\pi R^3 \frac{\varepsilon' - 1}{\varepsilon' + 2},$$
$$\Gamma_{\mathrm{opt}} = \frac{I_0 \sigma_{\mathrm{eff}}}{\hbar \omega_L}\left[1 - \exp\!\left(-\frac{1}{2}(k_L \Delta x)^2\right)\right].$$

### 1.4 Magnetic Johnson Wall Noise (`magnetic_johnson_noise_hz`)
Following Varpula & Poutanen (1984) and Henkel & Pötting (1999) via exact 3D Biot–Savart integration over current fluctuations in a conductor of conductivity $\sigma$ and temperature $T_{\mathrm{shield}}$ at wall distance $d$ and optional slab thickness $t_{\mathrm{wall}}$, for static bias $\mathbf{B}_0 \parallel \hat{z}$ normal to the conducting wall:
$$S_{\nabla B}^{\mathrm{2\text{-}sided}}(0) = c_{\mathrm{orient}}\,\mu_0^2 k_B T_{\mathrm{shield}} \sigma \cdot \mathrm{geom}(d, t_{\mathrm{wall}}) \quad [\mathrm{T^2\,s\,m^{-2}}], \qquad c_{\mathrm{orient}} = \begin{cases} \frac{1}{64\pi}, & \text{parallel } (\partial_x B_z), \\ \frac{1}{32\pi}, & \text{normal } (\partial_z B_z), \end{cases}$$
$$\mathrm{geom}(d, t_{\mathrm{wall}}) = \begin{cases} d^{-3}, & t_{\mathrm{wall}} = \infty \ (\text{half-space}), \\ d^{-3} - (d + t_{\mathrm{wall}})^{-3}, & \text{finite slab of thickness } t_{\mathrm{wall}}, \end{cases}$$
$$\Gamma_{\mathrm{mag}} = \frac{1}{2}\left(\frac{\mu_{\mathrm{ind}}}{\hbar}\right)^2 S_{\nabla B}^{\mathrm{2\text{-}sided}}(0)\,\Delta x^2 \cdot \eta_{\mathrm{shield}} \quad [\mathrm{Hz}], \qquad \mu_{\mathrm{ind}} = \frac{|\chi_{\mathrm{eff}}| V B_{\mathrm{hold}}}{\mu_0}, \qquad \chi_{\mathrm{eff}} = \frac{\chi_{\mathrm{mag}}}{1 + \chi_{\mathrm{mag}}/3}.$$
The spherical demagnetization factor gives $\chi_{\mathrm{eff}} = -3/2$ (a $2.25\times$ enhancement in $\mu_{\mathrm{ind}}^2$) for an ideal Meissner sphere ($\chi_{\mathrm{mag}} = -1$). Here `shield_attenuation` ($\eta_{\mathrm{shield}} \in [0, 1]$) is an explicit dimensionless parameter (e.g., $1.0$ for unshielded normal walls, $10^{-8}$ when modeling a superconducting Nb shield well below $T_c$).
- **Validity:** Quasi-static ohmic limit ($\omega \tau_e \ll 1$, skin depth $\delta \gg d$ or $t_{\mathrm{wall}}$). Note that for thick normal conductors below $\sim 1\,\mathrm{kHz}$ skin depth $\delta(\omega)$ softens the low-frequency white-noise plateau; this expression provides an upper-bound thermal gradient noise estimate.

### 1.5 Seismic / Mechanical Trap-Gradient Noise (`seismic_trap_decoherence_hz`)
Using the standard engineering **one-sided** trap displacement power spectral density $S_x(f)$ [$\mathrm{m^2/Hz}$] ($S_x^{\mathrm{2\text{-}sided}} = \frac{1}{2}S_x^{\mathrm{1\text{-}sided}}$) and spring gradient $k = m \omega_{\mathrm{trap}}^2$:
$$\Gamma_{\mathrm{seis}} = \frac{1}{4}\left(\frac{m\omega_{\mathrm{trap}}^2}{\hbar}\right)^2 S_x \Delta x^2 \quad [\mathrm{Hz}].$$

---

## 2. Collapse & Coherence Floor Benchmarks

### 2.1 Diósi–Penrose Gravitational Self-Energy (`diosi_penrose_rate_hz`)
For two uniform spheres of mass $m$ and radius $R$ displaced by $\Delta x$, with $u = \Delta x / R$:
$$\Delta E_G = \frac{G m^2}{R}\begin{cases}\frac{1}{2}u^2 - \frac{3}{16}u^3 + \frac{1}{160}u^5, & u < 2,\\ \frac{6}{5} - \frac{1}{u}, & u \ge 2,\end{cases} \qquad \Gamma_{\mathrm{DP}} = \frac{\Delta E_G}{\hbar}.$$

### 2.2 Uniform-Sphere CSL (`csl_rate_hz`)
Exact 3D Fourier-space integral for a homogeneous sphere ($\alpha = R/r_c$, $\beta = \Delta x/r_c$, $N = m/m_{\mathrm{nucleon}}$):
$$\Gamma_{\mathrm{CSL}} = \lambda N^2 \frac{4}{\sqrt{\pi}} \int_0^\infty u^2 e^{-u^2} \left[\frac{3(\sin(u\alpha) - u\alpha\cos(u\alpha))}{(u\alpha)^3}\right]^2 \left[1 - \frac{\sin(u\beta)}{u\beta}\right] du.$$
For $\beta < 10^{-3}$, $\beta^2$ is factored out analytically before quadrature so $\Delta x \to 0$ preserves quadratic scaling without rounding loss.

---

## 3. Open-Quantum & Chaos Benchmarks (`open_quantum.py`, `chaos.py`)

- **Exact CPTP Lindblad (`solve_lindblad_exact`):** Exponentiates the $d^2\times d^2$ column-vectorized Liouvillian $\exp(\mathcal{L} t)$ via `scipy.linalg.expm`, guaranteeing complete positivity and trace conservation for arbitrary step sizes and damping rates. (`solve_lindblad_rk4` provides a lightweight explicit integrator for comparison at small step size $\gamma\,\Delta t \ll 1$.)
- **2D Fokker–Planck (`solve_2d_fokker_planck`):** Detailed-balance finite-volume generator solved by Crank–Nicolson sparse LU (`splu`), conserving discrete probability mass to $< 10^{-12}$.
- **Quantum Chaos (`spacing_ratio_stats`, `spectral_form_factor`):** Computes $\langle r \rangle \pm \mathrm{SE}(\langle r \rangle)$ against Atas *et al.* (2013) Wigner surmises (`Poisson: 0.3863`, `GOE: 0.5307`, `GUE: 0.5996`), and Gaussian-filtered SFF $K(\tau) = |\sum_n w_n e^{-i 2\pi \tau \tilde{e}_n}|^2$.
