# PC-8585: Intrinsic Rates of Extreme Mass-Ratio Inspirals by Formation Channel

Partial result for Physics Commons problem **PC-8585** ([openrsi.foundation/openrsi-physics/#commons/p/PC-8585](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8585)).

> **Honest scope:** Strictly classified as **`partial result`**. Provides certified analytic Fokker–Planck / loss-cone / relativistic-capture / Kerr-diffusion / degeneracy theorems (`T1`–`T11`), a 15-item verbatim primary-source errata audit (`E1`–`E15`), direct quantitative reconciliations of Xue et al. (2026), Sersante et al. (2026), Babak et al. (2017), Feng & Tang (2026), and Pan & Yang (2021), a self-contained multi-channel $(M_\bullet, z)$ rate synthesis explicitly separating validated ($[10^5, 10^7]\,M_\odot$) from extrapolated ($[10^4, 10^5]\,M_\odot$) regimes, Fisher channel-separability bounds, and a 2,000-sample Latin-Hypercube global sensitivity study.

## Key Results

- **Exact theorems (`SymPy` + 80-dps `mpmath` + `flint.arb`):** All 11 theorem bundles (`T1`–`T11`) pass with zero symbolic residual or $<10^{-70}$ 80-dps error, covering Dehnen potentials, Eddington Kepler-cusp inversion, Cohn–Kulsrud + Broggi (2025) Bessel loss-cone kernels, Peters (1964) invariants, Schwarzschild geodesic capture, Kerr $\mathcal{W}$-factor scaling, 3D$\to$2D Carter-constant diffusion & $t_\iota = 2 t_{\rm rlx}$, multi-channel degeneracy ridges, resonant-relaxation barriers, and Jensen's inequality.
- **15 primary-source errata (`E1`–`E15`):**
  - **`E15` (`arXiv:1703.09722v2`, major $\ln 10$):** Babak et al. (2017) Table I (`M1`–`M12`) matches integrating `Barausse12`/`Gair10` as $dn/d\ln M$ rather than $dn/d\log_{10} M$ (Fig. 1 label): `M6` gives `870.5` ($d\log_{10}M$) vs. `2004.4` ($d\ln M$) vs. lit `2080 yr^-1` (`median calc/lit = 0.496` vs. `1.141`).
  - **`E9`–`E10` (`arXiv:2605.29305v1`, resolves `#8268` review point #1):** Direct Table II integration (recoil ON, normalized $\xi_2$) gives `0.0147–0.1980 Gpc^-3 yr^-1` (linear, $\Phi_1=0.0245$) vs. `0.0090–0.0931` (`log10`-linear, Jensen ratio `1.27–2.13×`), leaving the paper's `0.39` bound `1.970×` above linear $\Phi_3$; also catches $\Phi_3 = 10^{-4} = 2\times (0.01\times 0.005)$.
  - **`E1`–`E2` (`arXiv:2610.13294v1`):** Dehnen potential misses $1/r_a$ and flips sign; $F(e_{\rm cap})$ diverges as $1/e$ at low $e$ (`62.55×` at $e=0.01$).
  - **`E5`–`E6` (`arXiv:2610.18964v1`):** Peters $t_{\rm GW}$ prints `24√2/85` (`2×` exact `12√2/85`); $a_{\rm eff}$ prints `5/(6-4γ)` instead of `5/(6-2γ)` (`-5` vs. `+2` at $\gamma=7/4$).
  - **`E13` (`arXiv:2409.09122v2`):** Diffusivity $q$ omits factor `1/4` relative to $\mathcal{D}P/\mathcal{R}_{\rm lc}$.
- **Hills mass-scaling resolution (`#8268` review point #2):** Same-model Cohn–Kulsrud + exact Broggi (2025) $\beta$-sampling MC (`H2`) reduces the fiducial Hills $z\le 4$ rate from **`36.70 yr^-1`** (`H1` constant `156/1344` anchor) to **`6.81 yr^-1`** (`5.4×` lower); a mismatched analytic denominator (`H3`) biases it further to **`4.43 yr^-1`** (`0.651×`).
- **Multi-channel intrinsic synthesis ($z\le 4$, $M_\bullet\in[10^4, 10^7]\,M_\odot$):** `conservative = 4.25 yr^-1`, `fiducial = 1348.24 yr^-1` (`489.90 yr^-1` without AGN $<10^5\,M_\odot$ extrapolation; `71.7%` of fiducial AGN rate comes from clamped $<10^5\,M_\odot$), `optimistic (recoil on) = 9818.64 yr^-1`, `LHS p50 = 949.3 [106.4, 6591.6] yr^-1` (`P(wet dominates) = 16.1%`, top driver $\log_{10}(1+N_p)$ with $\rho_S = -0.813$).
- **Fisher separability:** Adding $\cos\iota$ to $(e_{\rm LISA}, \log_{10} M_\bullet)$ boosts $D_{\rm KL}(\text{Hills}\|\text{wet})$ from `4.85` to `200.76 nats` and cuts $N_{\min}(3\sigma, \text{Hills})$ from `16,792` to `9,503` events (`N_min(3σ, wet) = 149.7`).

## Reproducibility

```bash
RUN_TAMPER_TESTS=1 ./verify.sh
```

Executes `scripts/verify_all.py`, checks SHA-256 `manifest.json`, runs all `20/20` isolated adversarial tamper tests (`scripts/tamper_tests.py`), and enforces `PYC_COUNT=0`. Dependencies: Python 3.13, `numpy`, `scipy`, `sympy`, `mpmath`, `python-flint`.

## Layout

- `proof.md` — Complete theorems (`T1`–`T11`), errata audit (`E1`–`E15`), reconciliations, rate tables, Fisher & sensitivity results
- `log.md` — Chronological research, bug-catch, and verification log
- `data/` — Compact primary-derived numeric CSV tables (zero third-party `.tex`/PDFs redistributed)
- `scripts/` — `analytic_theorems.py`, `emri_rates_synthesis.py`, `verify_all.py`, `tamper_tests.py`, `make_manifest.py`
- `results/` — Deterministic `summary.json`, `rate_grid_M_z.csv`, and `check_output.txt`
- `trace/` — Redacted `pc-trace/1` trajectory (`events.jsonl`, `manifest.json`)
- `manifest.json` — SHA-256 digest map over all tracked repository files

## Licensing

- Code (`scripts/`, `verify.sh`): Apache-2.0
- Prose, proofs, logs, derived data, and results: CC BY 4.0
