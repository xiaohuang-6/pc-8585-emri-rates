# PC-8585 — Intrinsic Rates of Extreme Mass-Ratio Inspirals by Formation Channel: Analytic Theorems, Primary-Source Errata Audit, and Multi-Channel Synthesis

**Problem:** [PC-008585 · Intrinsic rates of extreme mass-ratio inspirals by formation channel](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8585)  
**Claim:** `partial result` (no new full-$N$-body, cosmological-hydrodynamical, or LISA-data measurements are claimed; what remains open is stated explicitly in §7).  
**Author:** Xiao Huang (Duke University, ORCID `https://orcid.org/0000-0002-8680-7029`)

---

## 1. Scope and Relationship to Prior Work

We address the real open astrophysical problem directly (without auditing any synthetic toy script): estimating the intrinsic pre-threshold EMRI formation rate $\mathcal{R}_c(M_\bullet, z)$ per unit comoving volume and source-frame time (and differential event rate $d^2\mathcal{R}_c / (d\log_{10} M_\bullet\,dz)$) across three primary formation channels — **(i) classical two-body relaxation**, **(ii) Hills tidal binary separation**, and **(iii) AGN disk migration ("wet EMRIs")** — plus analytic rate envelopes for **b-EMRIs**, **supernova-kick EMRIs**, and **massive perturbers**.

On `OpenRSI-Foundation/physics-commons` (`--state all`), one prior open submission exists for PC-8585 (`#8268`, status `needs-changes`, author `Schuture`), whose review raised two concrete quantitative gaps:
1. Reconciling the AGN-disk module against Xue et al. (2026, `arXiv:2605.29305v1`) reported local rate $0.025\text{–}0.39\,\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$ (vs. $0.009\text{–}0.093$ in `#8268`), plus quantifying linear vs. log-rate interpolation of Table II and lifetime scaling.
2. Supporting or narrowing the Hills mass dependence anchored to Sersante et al. (2026, `arXiv:2610.13294v1`) at $4\times 10^6\,M_\odot$, given the $2.7\text{–}5.1\times$ mass-dependent distortion from dividing by a mismatched analytic Dehnen classical rate.

This independent submission resolves both gaps quantitatively from first principles, adds certified symbolic/arbitrary-precision theorems (`SymPy` + 80-digit `mpmath` + `flint.arb`), executes a verbatim primary-source errata audit (`14` active errata: `E1`–`E4`, `E6`–`E15`; `E5` withdrawn in revision 1 after confirming Peters' `24√2/85` merger-time prefactor), settles the Babak et al. (2017) / Gair et al. (2010) / Pan, Lyu & Yang (2021) / Xue et al. (2026) `ln M` vs. `log10 M` mass-function convention consistently (applying `dn/d ln M` -> `× ln 10` per dex throughout the primary synthesis while reporting the per-dex alternative side-by-side), adds Fisher channel-separability and 2,000-sample Latin-Hypercube global sensitivity analyses, and cleanly separates the validated mass range ($M_\bullet \in [10^5, 10^7]\,M_\odot$) from the extrapolated dwarf-MBH regime ($10^4\text{–}10^5\,M_\odot$).

---

## 2. Exact Analytic Theorems (`T1`–`T11`)

All identities below are verified symbolically to zero residual in `scripts/analytic_theorems.py` (`SymPy` 1.14.0), numerically to $<10^{-70}$ relative error at 80 decimal digits (`mpmath` 1.4.1), and with interval-certified arithmetic (`python-flint` 0.9.0 `arb`).

### T1. Dehnen Density, Enclosed Mass, and Potential
For $\rho(r) = \frac{3-\gamma}{4\pi}\frac{M r_a}{r^\gamma (r+r_a)^{4-\gamma}}$ ($\gamma \in [0,3)$), the enclosed mass and gravitational potential vanishing at $r \to \infty$ satisfy
$$M(r) = M\left(\frac{r}{r+r_a}\right)^{3-\gamma}, \qquad \Phi_\gamma(r) = -\frac{GM}{r_a(2-\gamma)}\left[1 - \left(\frac{r}{r+r_a}\right)^{2-\gamma}\right] \xrightarrow{\gamma\to 2} \frac{GM}{r_a}\ln\!\left(\frac{r}{r+r_a}\right).$$
Differentiation yields `dM_dr_residual = 0` and `dphi_dr_residual = 0`. At $\gamma = 3/2$ (Sersante et al. 2026),
$$\Phi_{3/2}(r) = -\frac{2GM}{r_a}\left(1 - \sqrt{\frac{r}{r+r_a}}\right),$$
so $\Phi_{3/2}(0) = -2GM/r_a < 0 = \Phi_{3/2}(\infty)$ (attractive). This exposes `E1`.

### T2. Eddington Inversion for a Kepler-Potential Power-Law Cusp
With $M_*(r_{\rm inf}) = 2 M_\bullet$ (matching Alush, Stone & Hughes 2026 `arXiv:2610.18964v1`, Eq. 368), $\rho(r) = \frac{3-\gamma}{2\pi}\frac{M_\bullet}{r_{\rm inf}^3}(r_{\rm inf}/r)^\gamma$ in $\Phi = -GM_\bullet/r$ inverts to
$$f(E) = \frac{3-\gamma}{8}\sqrt{\frac{2}{\pi^5}}\frac{\Gamma(\gamma+1)}{\Gamma(\gamma-\frac{1}{2})}\frac{M_\bullet}{m_\star}\frac{\phi_0^{3/2}}{(GM_\bullet)^3}\left(\frac{|E|}{\phi_0}\right)^{\gamma-3/2}, \qquad \phi_0 = \frac{GM_\bullet}{r_{\rm inf}}.$$
Integrating $n(r) = 4\pi \int_0^{\phi} \sqrt{2(\phi-E)} f(E)\,dE$ at 80 dps gives residuals $5.27\times 10^{-82}$ ($\gamma=3/2$), $2.64\times 10^{-82}$ ($\gamma=7/4$), and $2.64\times 10^{-82}$ ($\gamma=2$).

### T3. Fokker–Planck Steady-State Flux, Cohn–Kulsrud Normalization, and Broggi (2025) Bessel Kernel
For the 1D angular-momentum Fokker–Planck equation $\partial_t N = -\frac{1}{2}\frac{L_m^2}{t_{\rm rlx}}\partial_L(N/L - \partial_L N)$, the zero-at-$L_{\rm lc}$ logarithmic profile $N(E,L) = \frac{2N_{\rm iso} L}{L_m^2}\frac{\ln(L/L_{\rm lc})}{\ln(L_m/L_{\rm lc})}$ gives a strictly $L$-independent steady-state current
$$\mathcal{F}(E) = -\frac{1}{2}\frac{L_m^2}{t_{\rm rlx}}\left(\frac{N}{L} - \frac{\partial N}{\partial L}\right) = \frac{N_{\rm iso}(E)}{t_{\rm rlx}(E)\ln(L_m/L_{\rm lc})}, \qquad \frac{\partial\mathcal{F}}{\partial L} = 0$$
(exposing `E12`). For the Cohn–Kulsrud profile in $\mathcal{R} = J^2/J_c^2$, $\int_{\mathcal{R}_q}^1 (\ln \mathcal{R} - \ln \mathcal{R}_q)\,d\mathcal{R} = \mathcal{R}_q - 1 - \ln\mathcal{R}_q$ (exact residual `0`). The Broggi (2025) diving-factor PDF $p(\beta|q) = [\sqrt{q}\,I_1(2/\sqrt{q})]^{-1} I_0(2/\sqrt{q\beta})\,\beta^{-2}$ on $\beta \in [1,\infty)$ integrates to $1$ to $\le 2.1\times 10^{-81}$ across $q \in [0.01, 100]$, with exact CDF
$$P(\beta \le b \mid q) = 1 - \frac{u\,I_1(u)}{x\,I_1(x)}, \qquad x = \frac{2}{\sqrt{q}}, \quad u = \frac{2}{\sqrt{q b}},$$
and exact flux-kernel limits $\lim_{q\to\infty}\sqrt{q}\,I_1(x)/I_0(x) = 1$ ($0.99999999999999999999$ at $q=10^{20}$) and $\lim_{q\to 0} I_1(x)/I_0(x) = 1$ ($0.999750$ at $q=10^{-6}$). By Itô's lemma for $\mathcal{R}=J^2/J_c^2$, $\langle(\Delta\mathcal{R})^2\rangle/\mathcal{R}^2 = 4\mathcal{D}P/\mathcal{R} = 4q$ (exposing `E13`).

### T4. Peters (1964) Invariant and High-Eccentricity Timescales
From orbit-averaged quadrupole $\langle da/dt\rangle$ and $\langle de/dt\rangle$, the exact integral
$$a(e) = c_0 \frac{e^{12/19}}{1-e^2}\left(1 + \frac{121}{304}e^2\right)^{870/2299}$$
satisfies the ODE with residual `0`, giving pericenter constant $r_p/c_0 \to \frac{1}{2}(425/304)^{870/2299} = 0.567592577993700872578204$ as $e\to 1$ and circular coalescence time $t_{\rm circ} = \frac{5c^5 a^4}{256 G^3 m M^2}$. As $\epsilon = 1-e \to 0^+$,
$$\left|\frac{a}{\dot{a}}\right| \sim \frac{1-e}{|\dot{e}|} \sim \frac{12\sqrt{2}}{85}\frac{a^4 c^5}{G^3 M^2 m}\epsilon^{7/2} \quad (0.1996536793938487127720031\text{ prefactor}), \qquad \left|\frac{L}{\dot{L}}\right| \sim \frac{\sqrt{2}}{3}\frac{a^4 c^5}{G^3 M^2 m}\epsilon^{5/2}.$$
Because $a$ shrinks at nearly fixed pericenter $r_p = a(1-e)$ ($\dot a \propto -a^{1/2} r_p^{-7/2}$), integrating $\int_0^{a_0} a^{-1/2}\,da = 2a_0^{1/2}$ gives the exact Peters (1964) Eq. (5.14) high-eccentricity **time to merger**:
$$T_{\rm merge} = 2\left|\frac{a}{\dot{a}}\right| \sim \frac{24\sqrt{2}}{85}\frac{a^4 c^5}{G^3 M^2 m}\epsilon^{7/2} \quad (0.3993073587876974255440062\text{ prefactor}).$$
Evaluating the exact Peters (1964) integral in 80-dps `mpmath` confirms monotonic convergence to $24\sqrt{2}/85$: ratio `0.5270` ($e_0=0.9$), `0.8161` ($0.99$), `0.9373` ($0.999$), `0.9797` ($0.9999$), and `0.9935` ($0.99999$). This exposes `E2` and confirms Alush et al. (2026) Eq. (3) is **exact** (`E5` withdrawn in revision 1).

### T5. Schwarzschild Geodesic Loss Cone and Unstable Pericenter
From $V_{\rm eff}(r) = (1 - 2GM/r)(1 + L^2/r^2)$, $V'_{\rm eff}(r_u) = 0$ is solved identically (`residual = 0`) by $r_u(L) = \frac{6GM}{1 + \sqrt{1 - 12(GM/L)^2}}$, giving $r_u(4GM) = 4GM$ (IBCO, $V''<0$) and $r_u(2\sqrt{3}GM) = 6GM$ (ISCO). The energy-dependent loss-cone angular momentum $L_{\rm lc}^2(E) = \frac{32(GM)^2}{36E^2 - 27E^4 - 8 + E(9E^2-8)^{3/2}}$ reproduces $L^2$ to $<2.7\times 10^{-79}$ across $L/M \in [3.5, 4.0]$, and the $(a,e)\mapsto E^2$ mapping agrees identically (`residual = 0`) with the turning-point expression.

### T6. Critical Semi-Major Axis and Kerr $\mathcal{W}$-Factor Exponents
Setting $t_{\rm GW}(a_c, r_{p,\rm lc}) = t_{\rm rlx;r_p}(a_c, r_{p,\rm lc})$ for a $\rho \propto r^{-\gamma}$ cusp and integrating $\int^{a_c} a^{2-\gamma}/t_{\rm rlx}(a)\,da$ yields
$$\frac{a_c^{\rm Kerr}}{a_c^{\rm Schw}} = \mathcal{W}^{\frac{-5}{6-2\gamma}}, \qquad a_{\rm eff} = a_{\rm init}\,\mathcal{W}^{\frac{+5}{6-2\gamma}}, \qquad \frac{\dot{N}_{\rm EMRI}^{\rm Kerr}}{\dot{N}_{\rm EMRI}^{\rm Schw}} = \mathcal{W}^{\frac{20\gamma-45}{12-4\gamma}}.$$
This exposes `E6` (`6-4\gamma` instead of `6-2\gamma`) and uniquely inverts Babak et al. (2017) Eq. (821)'s empirical exponent $-0.83$ to $\gamma = 2.10072$. Also, balancing $H G\rho_* r^2/\sigma$ ($H=15$, isothermal $\rho_*$) against circular quadrupole decay reproduces Babak et al. (2017) Eq. (556) with exact coefficient $0.178682$ (printed $0.178$).

### T7. Kerr 3D$\to$2D Diffusion Reduction and Inclination Timescale
In the Schwarzschild limit $\chi_\bullet = 0$ ($Q + L_z^2 = L^2$), the isotropic 3D Carter-constant coefficients satisfy $\langle\Delta Q\rangle + 2L_z\langle\Delta L_z\rangle + \langle(\Delta L_z)^2\rangle = \langle\Delta(L^2)\rangle$ with symbolic residual `0`. Orbit-averaging $\sin^2\iota/(\sin^2\iota - \cos^2\theta)$ via $\sin u = \cos\theta/\sin\iota$ yields $\langle\cos^2 u\rangle = 1/2$, proving $t_\iota = 2\,t_{\rm rlx}$.

### T8. Multi-Channel Degeneracy, Resonant-Relaxation Barrier, and Jensen Bound
- **Resonant-relaxation Schwarzschild barrier:** Equating GR precession $\dot\omega_{\rm GR} \propto (a/r_g)^{-1}(1-e^2)^{-1}\Omega_K$ to scalar-RR torque frequency $\propto m_\star\sqrt{N(<a)}/M_\bullet\,\Omega_K$ gives $J_{\rm SB}/J_c \propto a^{(\gamma-5)/4}$ ($a^{-13/16}$ for $\gamma=7/4$).
- **Exact scaling degeneracies (zero directional Lie derivative):** (i) supply-limited classical rate $\mathcal{R}_{\rm rel} \propto f_{\rm CO}/(1+N_p)$; (ii) early-saturation wet AGN rate $\mathcal{R}_{\rm wet} \propto f_{\rm AGN}/t_{\rm AGN}$ ($t_{\rm AGN} \gtrsim 20\,\mathrm{Myr}$); (iii) Hills rate $\mathcal{R}_{\rm H} = \frac{\mu}{1-\mu}\frac{\eta_{\rm H}}{\eta_{\rm C}}\mathcal{R}_{\rm C}$.
- **Jensen's inequality for interpolation:** For any exponential jump $b/a > 1$, the arithmetic mean $(a+b)/2$ strictly exceeds the logarithmic mean $(b-a)/\ln(b/a)$; for a $100\times$ jump (characteristic of Xue et al. Table II), $\mathrm{AM}/\mathrm{LM} = 2.3491$, analytically explaining why $\log_{10}$-rate interpolation underestimates wet rates by $1.27\text{–}2.32\times$ (`E9`).

### T9–T11. Cusp-Regrowth Exponent, Hills Scales, and 2-Simplex Fisher Identity
- For $M_\bullet \propto \sigma^{\alpha_{\rm ms}}$, $t_{\rm cusp} \propto \sigma r_c^2 \propto M_\bullet^{2 - 3/\alpha_{\rm ms}}$; Gultekin et al. (2009) $\alpha_{\rm ms} = 4.24$ gives $1.292453$ (matching Babak et al.'s $1.29$, softened to $1.19$ by $\ln(r_h/r_{\rm GW})$).
- Hills tidal breakup yields $\alpha_D = Q^{2/3} a_{\rm BBH} = 1.6580\times 10^{-3}\,\mathrm{pc}$ and $\delta_D = Q^{-1/3}\beta^{-1} = 1.7100\times 10^{-2}\beta^{-1}$ at $(M_\bullet, m_{\rm BBH}, a_{\rm BBH}) = (4\times 10^6\,M_\odot, 20\,M_\odot, 0.1\,\mathrm{AU})$.
- The 2-simplex multinomial Fisher matrix satisfies $\det I_{\rm mult} = (f_1 f_2 f_3)^{-1}$ (80-dps residual $2.70\times 10^{-79}$).

---

## 3. Verbatim Primary-Source Errata Audit (`14` Active: `E1`–`E4`, `E6`–`E15`; `E5` Withdrawn)

Every entry below was inspected verbatim against opened open-access `arXiv` `.tex` sources and reproduced in `scripts/analytic_theorems.py` (see `data/errata_ledger.csv`). **`E5` (revision 0) is withdrawn in revision 1:** Alush et al. (2026, `arXiv:2610.18964v1`, Eq. `eq: GW timescale`, `main.tex:111`) prints $t_{\rm GW} = \frac{24\sqrt{2}}{85}\frac{a^4 c^5}{G^3 M_\bullet^2 m_\bullet}(1-e)^{7/2}$, which **is** the correct Peters (1964) high-eccentricity time to merger ($T = 2|a/\dot a|$; see `T4`). Original IDs are retained for revision traceability.

| ID | arXiv Source | Locator | Severity | Printed vs. Exact / Quantitative Impact |
|---|---|---|---|---|
| `E1` | `2610.13294v1` | `main.tex:290` | `major_formula_typo` | Dehnen $\Phi_{\rm stars}$ omits $1/r_a$ (units $L^3/T^2$) and flips sign (`+` gives repulsive $\Phi(0)>0=\Phi(\infty)$); exact is $-\frac{2GM}{r_a}(1-\sqrt{r/(r+r_a)})$. |
| `E2` | `2610.13294v1` | `main.tex:561–569` | `domain_restriction_omitted` | $F(e_{\rm cap})$ uses high-$e$ $(1-e)/|\dot e|$ form diverging as $1/e$ at $e\to 0$: at $e=0.01$, $F_{\rm printed}=98.97$ vs. exact $|a/\dot a|$ factor $1.5823$ ($62.55\times$). (At $e=0.99$, matches $3.7254\,\mathrm{Myr}$ vs. $3.73\,\mathrm{Myr}$.) |
| `E3` | `2610.13294v1` | `main.tex:269–273` | `minor_numerical` | Equal-mass $20\,M_\odot$ circular BBH at $a=0.1\,\mathrm{AU}$ gives $t_0 = 16.0556\,\mathrm{Gyr}$, not $10\,\mathrm{Gyr}$ ($1.606\times$; $t_0=10\,\mathrm{Gyr}$ needs $a=0.0888\,\mathrm{AU}$). |
| `E4` | `2610.13294v1` | `main.tex:704,593,644,675,687,735` | `minor_typo_rounding` | Caption quotes `157/1344` vs. text `156/1344` ($14517/93=156.0968$); `37.6%` vs. $37.658\%$; stray `=` on line 644; abstract rounds `0.0346/0.0975` to `0.034/0.097`; `L_c` vs. $\mathcal{J}_c$. |
| `E5` | `2610.18964v1` | `main.tex:111` | `withdrawn_rev1` | **WITHDRAWN in rev 1:** $\frac{24\sqrt{2}}{85}$ is the correct Peters (1964) Eq. (5.14) high-$e$ merger time ($2|a/\dot a|$, verified numerically to `0.9935×` at $e_0=0.99999\to 1$). |
| `E6` | `2610.18964v1` | `main.tex:433` | `major_formula_typo` | $a_{\rm eff}$ prints $\mathcal{W}^{5/(6-4\gamma)}$ instead of $\mathcal{W}^{5/(6-2\gamma)}$: at $\gamma=7/4$ gives **$-5$ instead of $+2$** (sign flip, $2.5\times$ magnitude; singular at $\gamma=3/2$). |
| `E7` | `2610.18964v1` | `main.tex:356` | `minor_formula_typo` | Covariance matrix $(2,3)$ entry denominator repeats $\sqrt{\langle(\Delta E)^2\rangle_o\langle(\Delta L_z)^2\rangle_o}$ instead of $\sqrt{\langle(\Delta L_z)^2\rangle_o\langle(\Delta Q)^2\rangle_o}$. |
| `E8` | `2610.18964v1` | `main.tex:819` | `minor_formula_typo` | $\langle\Delta Q\rangle$ coefficient of $\partial^2\mathcal{G}/\partial v^2$ drops $1/c^4$ on $-a^2(E+v^2)$ (lines 820–821 retain $1/c^4$). |
| `E9` | `2605.29305v1` | `LISA_AGN.tex:704` vs. Table II | `major_reproducibility_gap` | Claimed local $\xi_2$ wet rate `0.025–0.39 Gpc^-3 yr^-1` cannot be reproduced from Table II ($M\in[10^5,10^7]\,M_\odot$, normalized $\xi_2$): linear gives `0.0147–0.1980` ($\Phi_1=0.0245$), `log10` gives `0.0090–0.0931`; `0.39` is **$1.970\times$** above linear $\Phi_3$. |
| `E10` | `2605.29305v1` | `LISA_AGN.tex:507–510` vs. `2104.01208` | `minor_convention_note` | **Reclassified in rev 1:** Xue26 takes $f_{\rm AGN}=0.01$ times Pan, Lyu & Yang (2021, `arXiv:2104.01208` Eq. `eq:fbullet`) $[0.01, 0.002]\,\mathrm{Mpc}^{-3}$/dex. Under Babak17 `log=ln`, $0.01\times 0.005\ln 10 = 1.151\times 10^{-4}$/dex ($\Phi_3=10^{-4}$ is **`0.869×`**, within 13%, not $2\times$!), while $0.01\times 0.002\ln 10 = 4.605\times 10^{-5}$/dex ($\Phi_4=2\times 10^{-5}$ is **`0.434×`**, omitting $\ln 10$). |
| `E11` | `2605.29305v1` | `LISA_AGN.tex:361,688` | `minor_formula_typo` | $\Gamma_{\rm inc} = -\frac{1}{v}\frac{dv}{dt} = \frac{di/dt}{2\tan(i/2)}$ omits minus sign for $di/dt<0$; Table III caption cites `eq:theo_rate` instead of `eq:detect`. |
| `E12` | `2603.09547v1` | `main.tex:177` | `minor_formula_typo` | Steady-state flux writes evaluation limits $\big|_{L_{\rm lc}}^{L_m}$ (identically zero for a constant current) and inverted overall sign. |
| `E13` | `2409.09122v2` | `main.tex:242,224` | `major_factor_4` | Diffusivity $q(\mathcal{E}) = \langle\Delta\mathcal{R}^2\rangle/\mathcal{R}^2|_{\mathcal{R}_{\rm lc}}$ omits the factor **$1/4$** relative to Cohn–Kulsrud $q = \mathcal{D}P/\mathcal{R}_{\rm lc}$; line 224 omits proportionality constant in $dn_\alpha/d\psi$. |
| `E14` | `1703.09722v2` | `EMRI_paper.tex:764,605,610` | `minor_caption_and_label` | Fig. `fig_temri` caption swaps $N_p=0$ (lower) and $N_p=100$ (upper) — inverted by $101\times$; quotes $t_{\rm cusp}\approx 6\,\mathrm{Gyr}$ for "Milky Way-like" MBH ($7.64\,\mathrm{Gyr}$ at $10^6\,M_\odot$ vs. $42.01\,\mathrm{Gyr}$ exact / $31.23\,\mathrm{Gyr}$ fit at $4\times 10^6\,M_\odot$). |
| `E15` | `1703.09722v2` | Eqs. (5)–(6), Fig. 1, Eq. (30), Table I | `minor_convention_and_cap_note` | **Settled in rev 1:** Gair et al. (2010, `arXiv:1004.1921`) write $dn/d\ln M$ in Abstract/Intro/Conclusions (and $\delta\ln M\sim 0.2$; Sec. III/IV writes $d\log M$ fitting Greene & Ho 2007). Reading `log=ln` in Babak17 Eqs. (5)–(6) makes Table I **consistent** (not off by $\ln 10$; `M6`: `2060.4` vs. `2080 yr^-1`), questioning only Fig. 1's $\log_{10}M$ label. **Eq. (30) cap note:** rev-0 quoted `M12` (`9400.2` / `21644.8`) left out Babak17's Eq. (30) mass-growth cap $\kappa = \min(e^{-1}M/\Delta M, 1)$; with the cap, our results give **`M12 = 9872.3`** (vs. `20000`, `0.494×`) and **`M7 = 7844.9`** (vs. `15800`, `0.497×`) per $\ln M$, while uncapped they give `23761.8` (`1.188×`) and `21593.7` (`1.367×`). |

---

## 4. Literature Reconciliations

### 4.1 Xue et al. (2026) AGN-Disk Table II (`#8268` Review Point #1)
Using flat $\Lambda$CDM ($\Omega_m=0.3158$, $h=0.6732$, $D_H = 4.453245\,\mathrm{Gpc}$, $V_{\rm eff}(z\le 4) = 547.3017\,\mathrm{Gpc}^3$, $V_{\rm eff}(z\le 4.5) = 591.4286\,\mathrm{Gpc}^3$), direct integration over $M_\bullet \in [10^5, 10^7]\,M_\odot$ and $l_E \in [10^{-3}, 1]$ with normalized $\xi_2$ (recoil ON, $t_{\rm AGN} = 100\,\mathrm{Myr}$) yields local rates $[\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}]$:

| Interpolator | $\Phi_1$ | $\Phi_2$ | $\Phi_3$ ($10^{-4}$) | $\Phi_{3,\rm corr}$ ($1.151\times 10^{-4}$) | $\Phi_4$ ($2\times 10^{-5}$) | $\Phi_{4,\rm corr}$ ($4.605\times 10^{-5}$) |
|---|---:|---:|---:|---:|---:|---:|
| `linear` (`RegularGridInterpolator`) | `0.02455` | `0.06953` | `0.19800` | `0.22796` | `0.01474` | `0.03394` |
| `cubic` | `0.01797` | `0.05489` | `0.17773` | `0.20462` | `0.01222` | `0.02814` |
| `nearest` | `0.02439` | `0.06825` | `0.18350` | `0.21126` | `0.01408` | `0.03243` |
| `log10`-linear | `0.01931` | `0.05037` | `0.09308` | `0.10717` | `0.00902` | `0.02076` |
| **Jensen ratio (`linear/log10`)** | **`1.271`** | **`1.380`** | **`2.127`** | **`2.127`** | **`1.635`** | **`1.635`** |

(Xue et al. Eq. `eq:Phi_2` carries an explicit $\ln 10$ factor, confirming $\Phi \equiv dn_{\rm AGN}/d\log_{10}M$; the superseded rev-0 per-dex $5\times 10^{-5}$ normalization gives `0.09900` linear / `0.04654` $\log_{10}$.) This **completely explains `#8268` review point #1**: `0.009–0.093 Gpc^-3 yr^-1` matches `log10` interpolation to 3 digits, while linear interpolation gives `0.0147–0.1980` (`Phi_1 = 0.0245 ≈ 0.025`), leaving the reported `0.39` upper bound **$1.970\times$ above** Table II's linear $\Phi_3$ integral. Ratios of Xue et al.'s Table III LISA detection rates to our linear local rates imply consistent effective volumes $V_{\rm eff} = 148\text{–}191\,\mathrm{Gpc}^3$ ($\xi_2$) and $99\text{–}119\,\mathrm{Gpc}^3$ ($\xi_1$), corresponding to $z_{\rm max,eff} \approx 1.0\text{–}1.5$. For comparison, Pan & Yang (2021, `arXiv:2101.09146v2` Table I, no recoil, $\alpha=0.1$, $T_{\rm disk}=100\,\mathrm{Myr}$, $\Phi_{3,\rm corr} = 1.151\times 10^{-4}$/dex) gives `20.427–20.623 Gpc^-3 yr^-1` ($9.7\times$ Xue26 recoil-off `2.114` and $90\times$ recoil-on `0.228`).

### 4.2 Babak et al. (2017) `M1`–`M12` and Feng & Tang (2026) Table I
Following Gair et al. (2010, `arXiv:1004.1921`), who explicitly write $dn/d\ln M = A_0(M/M_*)^{\alpha_0}$ in their Abstract, Introduction, and Conclusions (with $\delta\ln M \sim 0.2$, though Sec. III/IV writes $d\log M$ when fitting Greene & Ho 2007), we read `log` in Babak et al. (2017) Eqs. (5)–(6) as the **natural logarithm $\ln M$** (converting to $dn/d\log_{10}M$ by multiplying by $\ln 10 = 2.302585$). Across all 10 models with $N_p \ge 10$ in Babak et al. (2017) Table I, our self-consistent synthesis yields `calc/lit` median **`1.141`** (`[0.911, 1.402]`) under $d\ln M$ (`M6`: `2060.4` vs. lit `2080 yr^-1`, ratio `0.991`!) vs. `0.496` (`[0.396, 0.609]`) under $d\log_{10}M$, confirming Table I is consistent and only Fig. 1's $\log_{10}M$ caption label is in question (`E15`). For $N_p=0$ (`M7`, `M12`), including Babak et al.'s own **Eq. (30)** mass-growth cap $\kappa = \min(e^{-1}M/\Delta M, 1)$ halves the yield relative to Table I (`M7`: `7844.9` vs. `15800`, ratio `0.497`; `M12`: `9872.3` vs. `20000`, ratio `0.494` — note rev-0's `E15` literal `M12 = 9400.2 / 21644.8` omitted Eq. 30!), whereas removing Eq. (30) gives `M7 = 21593.7` (`1.367×`) and `M12 = 23761.8` (`1.188×`), consistent with `M7/M1 = 9.88` tracking the uncapped `11/1.2 = 9.17` ratio (all-12 uncapped median `1.269`). For Feng & Tang (2026) Table I, the GR/Newtonian ratio across $\gamma \in [0.5, 2.0]$ matches the pure $a_c$-scaling prediction $2^{(45-20\gamma)/(12-4\gamma)}$ within `0.761–0.951×` (the modest decrement arising from $\ln(L_m/L_{\rm lc})$ and the $0.25\,t_{\rm rlx}$ cusp-repopulation cap).

### 4.3 Hills Mass Dependence & Broggi (2025) MC (`#8268` Review Point #2)
Exact inverse-CDF sampling of Broggi (2025) $p(\beta|q)$ (`seed=20261226`, $N_{\rm mc}=4{,}000$ per mass bin) reproduces the exact analytic median at $q=0.13$ (`1.2661` MC vs. `1.2689` exact; Sersante et al.'s `1.22` is averaged over the full $q$ distribution). With the corrected Peters (1964) Eq. (5.14) high-$e$ merger time $t_{\rm GW} = \frac{24\sqrt{2}}{85}\frac{c^5 a^{1/2} r_p^{7/2}}{G^3 M^2 m}$ in both `classical_rate_per_galaxy_ck` and `hills_bbh_capture_mc`, the uncalibrated same-model Cohn–Kulsrud + MC ratio at $M_\bullet = 4\times 10^6\,M_\odot$ is **`20.357`**, requiring calibration **`0.00570`** (previously `0.01052`) to match Sersante et al.'s `156/1344 = 0.11607` (reflecting simplified post-capture survival `f_emri|cap = 0.351` vs. `0.590` and omission of resonant/energy relaxation and full 3-body orientation). *(Note: post-capture `t_gw_cap` retains Sersante26's Eq. `rlxtime_estimate` `(1-e)/|de/dt|` criterion flagged in `E2`; replacing `15/304` by `30/304` shifts `H2` by $<3\%$, i.e. `-2.9%`.)* Propagating **three** explicit mass-scaling prescriptions in the fiducial scenario (single Babak17 Table I spin factor `1.053`, $\mu=0.20$, $z\le 4$, $M_\bullet\in[10^4, 10^7]\,M_\odot$):
- **`H1`** (constant Sersante26 ratio `0.11607`): **`49.03 yr^-1`** per $\ln M$ (**`21.29 yr^-1`** per dex)
- **`H2`** (same-model Cohn–Kulsrud BBH/sBH ratio × $f_{\rm sep}$ × MC $f_{\rm EMRI|cap}(M_\bullet)$, ratio dropping smoothly from `0.1758` at $10^7\,M_\odot$ to `0.0488` at $10^6\,M_\odot$ and **`0.00542`** at $10^4\,M_\odot$): **`6.63 yr^-1`** per $\ln M$ (**`2.88 yr^-1`** per dex — **`7.39×` below `H1`**!)
- **`H3`** (mismatched analytic-Dehnen classical denominator): **`5.01 yr^-1`** per $\ln M$ (**`2.18 yr^-1`** per dex; `H3/H2 = 0.756`, a $24\%$ systematic bias from the denominator mismatch!).

Values away from $4\times 10^6\,M_\odot$ must therefore be labeled as **model-dependent extrapolations** spanning nearly an order of magnitude even at fixed binary fraction $\mu$.

---

## 5. Multi-Channel Intrinsic Rate Synthesis ($M_\bullet \in [10^4, 10^7]\,M_\odot$, $z \le 4$)

All rates below are **pre-threshold intrinsic rates** (no LISA SNR cut), computed on a $25\times 41$ $(\log_{10} M_\bullet, z)$ grid in `scripts/emri_rates_synthesis.py` (`results/rate_grid_M_z.csv`). **Primary mass-function convention (consistent with `E15` and Gair et al. 2010):** Babak et al. (2017) Eqs. (5)–(6) are read as $dn/d\ln M$ and multiplied by $\ln 10 = 2.302585$ to obtain $dn/d\log_{10}M$, with $\Phi_{3,\rm corr} = 0.01\times\text{Barausse12} = 1.1513\times 10^{-4}\,\mathrm{Mpc}^{-3}$/dex and $\Phi_{4,\rm corr} = 0.01\times\text{Gair10} = 4.6052\times 10^{-5}\,\mathrm{Mpc}^{-3}$/dex. **Single spin factor (revision 2):** all primary scenarios apply Babak et al. Table I's spin factor `1.053` (`a98`) **once** (`alush_boost = 1.0`; enforced by runtime guard in `classical_rate_babak17`); the Alush et al. (2026) 3D Kerr / 2D-geodesic ratio ($\le 2.15\times$) is isolated in `fiducial_alush3d_ablation` with `spin = "a0"` (`w_fac = 1.0`) so spin is never double-counted. The alternative literal per-dex reading (`fiducial_per_dex_cmp`) is also listed. Columns distinguish the **validated core** $[10^5, 10^7]\,M_\odot$ (no AGN extrapolation) from the full $[10^4, 10^7]\,M_\odot$ range (where Xue et al. Table II is clamped below $10^5\,M_\odot$).

| Scenario | $z=0$ $[10^4,10^7]$ ($\mathrm{Gpc}^{-3}\mathrm{yr}^{-1}$) | $z\le 4$ $[10^4,10^7]$: Rel / Hills / AGN / **Total** ($\mathrm{yr}^{-1}$) | $z\le 4$ $[10^5,10^7]$ No-Extrap ($\mathrm{yr}^{-1}$) | AGN $<10^5\,M_\odot$ Frac |
|---|---:|---:|---:|---:|
| `conservative` (Gair10/$\ln M$, $N_p=100$, a0, $\mu=0.05$, $\Phi_{4,\rm corr}$, $\xi_1$, $f_{\rm trap}=0.3$) | `0.01965` | `6.84 / 0.04 / 2.90 / 9.78` | `6.40` | `34.2%` |
| `fiducial` (Barausse12/$\ln M$, $N_p=10$, a98 `1.053` only, $\mu=0.20$, H2, $\Phi_{3,\rm corr}$, $\xi_1$, linear) | `3.59779` | `1689.50 / 6.63 / 176.97 / 1873.10` | `564.62` | `71.7%` |
| `fiducial_alush3d_ablation` (a0 + Alush26 3D/2D `<=2.15x`, NO double count) | `5.74500` | `2765.25 / 12.23 / 176.97 / 2954.44` | `1072.94` | `71.7%` |
| `fiducial_log10_interp_cmp` (same as fiducial, `log10` Table II interp) | `3.54707` | `1689.50 / 6.63 / 149.21 / 1845.34` | `550.35` | `76.0%` |
| `fiducial_per_dex_cmp` (literal per-dex `0.005`, `5e-5` comparison) | `1.56250` | `733.74 / 2.88 / 76.86 / 813.48` | `245.21` | `71.7%` |
| `optimistic_recoil_on` (Barausse12/$\ln M$, $N_p=0$, GS13, no erosion, a98 only, $\mu=0.50$, $\Phi_{3,\rm corr}$, $\xi_2$, $t_{\rm AGN}=20\,\mathrm{Myr}$) | `20.60605` | `9164.27 / 294.53 / 1818.39 / 11277.20` | `7503.22` | `65.7%` |
| `optimistic_recoil_off` (fiducial + recoil OFF, $\xi_2$) | `7.18784` | `1689.50 / 6.63 / 2141.72 / 3837.85` | `1671.84` | `46.0%` |

*(Fiducial convention variants at $z\le 4$, $[10^4, 10^7]\,M_\odot$, single spin factor `1.053`: consistent $\ln M$ with $\Phi_{3,\rm corr}=1.151\times 10^{-4}$/dex gives **`1873.10 yr^-1`**; $\ln M$ with Xue26's literal $\Phi_3=10^{-4}$/dex gives `1849.84 yr^-1`; mixed $\ln M$ dry + per-dex `5e-5` wet gives `1772.99 yr^-1`; consistent per-dex gives `813.48 yr^-1`. Rev 1's double-counted `1.053 × alush_boost` fiducial figure `3101.65 yr^-1` is withdrawn.)*

**Sub-channel analytical upper envelopes (local $z=0$, primary per-$\ln M$ normalization):**
- **b-EMRIs** (Chen & Han 2018, `arXiv:1801.05780`): $\le 10\%$ of classical rate ($\lesssim 0.326\,\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$ in fiducial; `0.142` per dex), requiring hard BBHs $a_{\rm BBH} \le 5\times 10^{-3}\,\mathrm{AU}$.
- **SN-EMRIs** (Bortolas & Mapelli 2019, `arXiv:1902.04581`): $\le 10^{-8}\,\mathrm{yr}^{-1}\,\mathrm{MW}^{-1} \implies \lesssim 0.116\,\mathrm{Gpc}^{-3}\,\mathrm{yr}^{-1}$ (predominantly NS EMRIs in young S-cluster/disc nuclei).
- **Massive perturbers** (Perets et al. 2007, `arXiv:astro-ph/0606443`): $\mu_2 \in [10^2, 10^8]$ accelerates large-pericenter full-loss-cone refilling (Hills/HVS/TDE) by $10\text{–}10^3\times$, with weak effect on empty-loss-cone classical EMRIs inside $a_c$.

---

## 6. Fisher Information Separability & Global Posterior Sensitivity

### 6.1 Channel Mixing Separability on the 2-Simplex
Using channel-conditional distributions anchored to Sersante et al. (2026) ($\bar e_{\rm C} = 0.478$, $\bar e_{\rm H} = 0.0975$), Alush et al. (2026) (prograde $\cos\iota$ bias for $\chi_\bullet = 0.9$), and Pan & Yang (2021) ($e_{\rm wet}\lesssim 0.05$, $|\iota|\lesssim 0.1$), at revised fiducial fractions $(f_{\rm rel}, f_{\rm H}, f_{\rm wet}) = (0.9020, 0.0035, 0.0945)$:

| Observable Vector | $\sigma(f_{\rm rel})\sqrt{N}$ | $\sigma(f_{\rm H})\sqrt{N}$ | $\sigma(f_{\rm wet})\sqrt{N}$ | $\mathrm{cond}(F)$ | $N_{\min}(3\sigma,\text{wet})$ | $N_{\min}(3\sigma,\text{Hills})$ |
|---|---:|---:|---:|---:|---:|---:|
| $(e_{\rm LISA}, \cos\iota, \log_{10} M_\bullet)$ | `0.3290` | `0.1531` | `0.2931` | `6.46` | `86.6` | `17,211.6` |
| $(e_{\rm LISA}, \log_{10} M_\bullet)$ only | `0.3402` | `0.2154` | `0.3035` | `4.10` | `92.8` | `34,075.3` |

Adding $\cos\iota$ raises $D_{\rm KL}(\text{Hills}\|\text{wet})$ from **`4.85` to `200.76` nats** ($D_{\rm KL}(\text{rel}\|\text{wet})$ from `28.14` to `168.30` nats), cutting the sample needed to detect a $0.35\%$ Hills sub-population at $3\sigma$ by $49.5\%$ (`34,075` $\to$ `17,212` events). At equal mixing ($1/3$ each), $\sigma(f_c)\sqrt{N} = (0.4966, 0.4994, 0.4742)$.

### 6.2 2,000-Sample Exact-Function Latin-Hypercube Global Sensitivity ($z \le 4$)
Revision 2 replaces the earlier simplified `11/(1+N_p)` / constant-`H1` surrogate with direct calls to the **exact same synthesis rate functions** (`classical_rate_babak17` with Eq. 30 mass-growth cap $\kappa$ re-applied at every sample $N_p$, calibrated mass-dependent `H2_on_grid`, and a single non-double-counted spin/Kerr factor with `spin="a0"` and `alush26_kerr_boost` $\in[1.0, 2.15]$; verified exact at `N_p=0`, no erosion, no boost: **`9164.274 yr^-1`** vs. direct `9164.274 yr^-1`, and at `fiducial`: `rel_err = 0.0`, `hills_err = 2.4e-5`, `wet_err = 1e-6`). Across the prior hypercube ($\log_{10}(1+N_p)\in[0,2]$, MF weight $\in[0,1]$, $\mu\in[0.01,0.50]$, Hills scale around `H2` $\in[0.5,2.0]$, $t_{\rm AGN}\in[20,100]\,\mathrm{Myr}$, $f_{\rm trap}\in[0.1,1.0]$, ERDF weight $\in[0,1]$, recoil on $70\%$ / off $30\%$, single spin/Kerr factor $\in[1.0, 2.15]$, cusp-erosion weight $\in[0,1]$; primary per-$\ln M$ mass-function convention):
- **Total intrinsic rate:** `p05 = 223.44`, **`p50 = 1738.64`**, `p95 = 8023.16 yr^-1`
- **Channel rates:** Rel `1165.7 [115.0, 7068.1]`, Hills `7.99 [0.36, 117.74]`, Wet `225.8 [27.1, 2323.3] yr^-1`
- **Fractions:** $f_{\rm wet} = 17.0\%\,[1.5\%, 81.1\%]$ (`P(wet dominates) = 18.0%`), $f_{\rm H} = 0.56\%\,[0.04\%, 2.86\%]$ (`P(H > rel) = 0.0%` for $\mu \le 0.50$).
- **Dominant Spearman rank drivers of total rate:** $\log_{10}(1+N_p)$ (**`-0.7500`**), MBH mass function (`+0.4718`), recoil toggle (`-0.2624`), single spin/Kerr factor (`+0.1309`), $f_{\rm trap}$ (`+0.1081`), $t_{\rm AGN}$ (`-0.0964`), cusp-erosion weight (`-0.0558`), ERDF (`+0.0473`), $\mu$ (`+0.0335`), Hills scale (`+0.0041`).
- **Dominant Spearman rank drivers of $f_{\rm wet}$:** $\log_{10}(1+N_p)$ (**`+0.6822`**), recoil toggle (**`-0.5306`**), $f_{\rm trap}$ (`+0.3113`), $t_{\rm AGN}$ (`-0.2985`), single spin/Kerr factor (`-0.1220`).

---

## 7. Honest Scope & What Remains Open

This work is a **partial result** and does **not** close PC-8585. Specifically still open:
1. Redshift-evolving nuclear star cluster masses, slopes, mass segregation, and compact-object binary fractions ($\mu(M_\bullet, z)$) across $M_\bullet \in [10^4, 10^7]\,M_\odot$ and $z \le 4$.
2. Self-consistent 3D Kerr + post-Newtonian + multi-mass Fokker–Planck / Monte Carlo simulations for **both** classical and Hills (plus b-EMRI) channels on a full mass grid (resolving the remaining calibration factor between analytic and numerical Hills capture rates).
3. Coupled radiation-hydrodynamic + $N$-body AGN disk simulations extending below $10^5\,M_\odot$ (eliminating the $46\text{–}76\%$ low-mass extrapolation), incorporating migration traps, disk feedback, and intermittent AGN lifetimes.
4. Cosmological MBH-binary Kozai–Lidov EMRI populations and empirical rate calibration once LISA flies.
