# PC-8585: Intrinsic Rates of Extreme Mass-Ratio Inspirals by Formation Channel

Partial result for Physics Commons problem **PC-8585** ([openrsi.foundation/openrsi-physics/#commons/p/PC-8585](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8585)).

> **Honest scope:** Strictly classified as **`partial result`**. Provides certified analytic Fokker–Planck / loss-cone / relativistic-capture / Kerr-diffusion / degeneracy theorems (`T1`–`T11`), a verbatim primary-source errata audit (`14` active errata: `E1`–`E4`, `E6`–`E15`; `E5` withdrawn in revision 1), direct quantitative reconciliations of Xue et al. (2026), Sersante et al. (2026), Babak et al. (2017), Gair et al. (2010), Pan, Lyu & Yang (2021), Feng & Tang (2026), and Pan & Yang (2021), a self-contained multi-channel $(M_\bullet, z)$ rate synthesis explicitly separating validated ($[10^5, 10^7]\,M_\odot$) from extrapolated ($[10^4, 10^5]\,M_\odot$) regimes under a consistent `dn/d ln M` mass-function convention (with per-dex comparison), Fisher channel-separability bounds, and a 2,000-sample Latin-Hypercube global sensitivity study.

## Key Results

- **Exact theorems (`SymPy` + 80-dps `mpmath` + `flint.arb`):** All 11 theorem bundles (`T1`–`T11`) pass with zero symbolic residual or $<10^{-70}$ 80-dps error, covering Dehnen potentials, Eddington Kepler-cusp inversion, Cohn–Kulsrud + Broggi (2025) Bessel loss-cone kernels, Peters (1964) invariants (explicitly verifying $|a/\dot a| = 12\sqrt{2}/85$ vs. merger time $T_{\rm merge} = 2|a/\dot a| = 24\sqrt{2}/85$, converging to `0.9935×` at $e_0=0.99999$), Schwarzschild geodesic capture, Kerr $\mathcal{W}$-factor scaling, 3D$\to$2D Carter-constant diffusion & $t_\iota = 2 t_{\rm rlx}$, multi-channel degeneracy ridges, resonant-relaxation barriers, and Jensen's inequality.
- **14 active primary-source errata (`E1`–`E4`, `E6`–`E15`; `E5` withdrawn in rev 1):**
  - **`E5` (`arXiv:2610.18964v1`, withdrawn in rev 1):** Alush et al. Eq. (3) `24√2/85` **is** the exact Peters (1964) high-$e$ time to merger (`T = 2|a/adot|`).
  - **`E15` (`arXiv:1703.09722v2`, settled in rev 1):** Following Gair et al. (2010, `arXiv:1004.1921`, who write `dn/d ln M` in Abstract/Intro/Conclusions), reading `log = ln` in Babak17 Eqs. (5)–(6) makes Table I consistent (`M6`: `2060.4` vs. lit `2080 yr^-1`, median `1.141`), leaving only Fig. 1's `log10 M` caption label in question; with Babak17 Eq. (30)'s mass-growth cap, `M12 = 9872.3` (vs. `20000`) and `M7 = 7844.9` (vs. `15800`) per `ln M` (uncapped: `23761.8` and `21593.7`).
  - **`E9`–`E10` (`arXiv:2605.29305v1`, resolves `#8268` review point #1):** Direct Table II integration (recoil ON, normalized $\xi_2$) gives `0.0147–0.1980 Gpc^-3 yr^-1` (linear, $\Phi_1=0.0245$) vs. `0.0090–0.0931` (`log10`-linear, Jensen ratio `1.27–2.13×`), leaving the paper's `0.39` bound `1.970×` above linear $\Phi_3$. Reclassified `E10`: Xue26 sources $\Phi_3=10^{-4}$ and $\Phi_4=2\times 10^{-5}$ from `0.01×` Pan, Lyu & Yang (2021, `arXiv:2104.01208` Eq. `eq:fbullet`) `[0.01, 0.002]`/dex; under Babak17 `log = ln`, $0.01\times 0.005\ln 10 = 1.151\times 10^{-4}$/dex ($\Phi_3$ is `0.869×`) and $0.01\times 0.002\ln 10 = 4.605\times 10^{-5}$/dex ($\Phi_4$ is `0.434×`).
  - **`E1`–`E2` (`arXiv:2610.13294v1`):** Dehnen potential misses $1/r_a$ and flips sign; $F(e_{\rm cap})$ diverges as $1/e$ at low $e$ (`62.55×` at $e=0.01$).
  - **`E6` (`arXiv:2610.18964v1`):** $a_{\rm eff}$ prints `5/(6-4γ)` instead of `5/(6-2γ)` (`-5` vs. `+2` at $\gamma=7/4$).
  - **`E13` (`arXiv:2409.09122v2`):** Diffusivity $q$ omits factor `1/4` relative to $\mathcal{D}P/\mathcal{R}_{\rm lc}$.
- **Hills mass-scaling resolution (`#8268` review point #2, Peters `24√2/85`, single spin factor):** Same-model Cohn–Kulsrud + exact Broggi (2025) $\beta$-sampling MC (`H2`, calibration `0.00570`, $r(10^4\,M_\odot)=0.00542$) reduces the fiducial Hills $z\le 4$ rate from `49.03 yr^-1` (`H1` constant anchor, `21.29` per dex) to **`6.63 yr^-1`** per `ln M` (**`2.88 yr^-1`** per dex); a mismatched analytic denominator (`H3`) shifts it to `5.01 yr^-1` (`2.18` per dex, `0.756×`).
- **Multi-channel intrinsic synthesis ($z\le 4$, $M_\bullet\in[10^4, 10^7]\,M_\odot$, consistent per-`ln M` convention, single spin factor `1.053`):** `conservative = 9.78 yr^-1`, **`fiducial = 1873.10 yr^-1`** (`rel=1689.50, H=6.63, AGN=176.97`; `564.62 yr^-1` without AGN $<10^5\,M_\odot$ extrapolation; `fiducial_alush3d_ablation = 2954.44 yr^-1` replacing `1.053` with Alush26 3D/2D `<=2.15x` at `spin=a0`; `fiducial_per_dex_cmp = 813.48 yr^-1`), `optimistic (recoil on) = 11277.20 yr^-1`, `optimistic (recoil off) = 3837.85 yr^-1`, exact-function **`LHS p50 = 1738.64 [223.44, 8023.16] yr^-1`** (`H2`, Eq. 30 cap `N_p=0 -> 9164.3 yr^-1`, single spin factor, $f_{\rm wet}=17.0\%\,[1.5\%, 81.1\%]$, `P(wet dominates) = 18.0%`, $f_{\rm H}=0.56\%\,[0.04\%, 2.86\%]$, top driver $\log_{10}(1+N_p)$ with $\rho_S = -0.750$).
- **Fisher separability:** Adding $\cos\iota$ to $(e_{\rm LISA}, \log_{10} M_\bullet)$ boosts $D_{\rm KL}(\text{Hills}\|\text{wet})$ from `4.85` to `200.76 nats` and cuts $N_{\min}(3\sigma, \text{Hills})$ from `34,075` to `17,212` events (`N_min(3σ, wet) = 86.6`).

## Reproducibility

```bash
RUN_TAMPER_TESTS=1 ./verify.sh
```

Executes `scripts/verify_all.py`, checks SHA-256 `manifest.json`, runs all `23/23` isolated adversarial tamper tests (`scripts/tamper_tests.py`, including `T21` double-counted spin, `T22` bypassed Eq. 30 cap in LHS, `T23` constant `H1` in LHS), and enforces `PYC_COUNT=0`. Dependencies: Python 3.13, `numpy`, `scipy`, `sympy`, `mpmath`, `python-flint`.

## Layout

- `proof.md` — Complete theorems (`T1`–`T11`), errata audit (`14` active: `E1`–`E4`, `E6`–`E15`; `E5` withdrawn), reconciliations, rate tables, Fisher & sensitivity results
- `log.md` — Chronological research, bug-catch, and verification log
- `data/` — Compact primary-derived numeric CSV tables (zero third-party `.tex`/PDFs redistributed)
- `scripts/` — `analytic_theorems.py`, `emri_rates_synthesis.py`, `verify_all.py`, `tamper_tests.py`, `make_manifest.py`
- `results/` — Deterministic `summary.json`, `rate_grid_M_z.csv`, and `check_output.txt`
- `trace/` — Redacted `pc-trace/1` trajectory (`events.jsonl`, `manifest.json`)
- `manifest.json` — SHA-256 digest map over all tracked repository files

## Licensing

- Code (`scripts/`, `verify.sh`): Apache-2.0
- Prose, proofs, logs, derived data, and results: CC BY 4.0
