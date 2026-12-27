# Research, Verification, and Bug-Catch Log — PC-8585

Chronological summary of real-physics research, primary-source verification, analytic proofs, resolved issues, and errata discoveries for **PC-8585** ("Intrinsic rates of extreme mass-ratio inspirals by formation channel").

## 1. Problem Scoping & Prior-Submission Audit

- Read official problem metadata (`PC-008585`, status `partially_resolved`, evidence `E3`, field `astrophysics / galaxies-and-black-holes`). Solved the real open physics problem directly without inspecting or auditing any synthetic script or restricted directory.
- Queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-8585`, `EMRI`, and `extreme mass-ratio`. Found one prior open submission (`#8268`, status `needs-changes`, author `Schuture`), with two specific review requests:
  1. Reconcile the AGN-disk module against Xue et al. (2026, `arXiv:2605.29305v1`) local rate `0.025–0.39 Gpc^-3 yr^-1` (reviewer noted `stage3_results.json` yielded `0.009–0.093`) and quantify linear vs. log-rate interpolation of Table II plus lifetime-scaling assumptions.
  2. Support or narrow the Hills mass dependence relative to Sersante et al. (2026, `arXiv:2610.13294v1`), noting that dividing by a mismatched analytic Dehnen classical rate introduced a `2.7–5.1×` mass-dependent bias.

## 2. Primary Open-Access Literature Harvest (Temporary Scratch Only)

Downloaded and opened primary `arXiv` `.tex` sources in a temporary scratch directory (deleted before commit; zero copyrighted manuscripts redistributed):
- `2110.10175` (Volonteri et al. 2021) — MBH origins & occupation fractions
- `1703.09722v2` (Babak et al. 2017, PRD 95, 103012) — 12-model classical EMRI synthesis, cusp erosion, `M1`–`M12`
- `2101.09146v2` (Pan & Yang 2021, PRD 103, 103018) — AGN disk-assisted EMRI Fokker–Planck rates (Table I)
- `2605.29305v1` (Xue, Haiman, Tagawa & Bartos 2026) — recoil-regulated wet EMRIs in AGN disks (Tables I–III)
- `2610.13294v1` (Sersante et al. 2026) — self-consistent Hills-mechanism EMRIs & eccentricity distributions
- `2409.09122v2` (Mancieri, Broggi, Bonetti & Sesana 2025) — post-Newtonian local-relaxation Monte Carlo & cliffhangers
- `2610.18964v1` (Alush, Stone & Hughes 2026) — 3D Kerr geodesic diffusion coefficients & inclination diffusion
- `2603.09547v1` (Feng & Tang 2026) — Schwarzschild relativistic loss-cone corrections (Table I)
- `2203.06016` (LISA Astrophysics Living Review, EMRI chapter Sec. 3.6 `still_open_source`)
- `2205.06277` (Broggi et al. 2022) — time-dependent two-population Fokker–Planck
- `1508.01390` (Bar-Or & Alexander 2016) — steady-state relativistic dynamics & resonant relaxation quenching
- `1801.05780` (Chen & Han 2018) — binary EMRIs (b-EMRIs)
- `1902.04581` (Bortolas & Mapelli 2019) — supernova-kick EMRIs (initial fetch of `1704.05850` caught as Bortolas, Mapelli & Spera 2017, replaced immediately!)
- `astro-ph/0606443` (Perets, Hopman & Alexander 2007) — massive perturbers
- `astro-ph/0503672`, `astro-ph/0603324`, `1205.5240`, `1201.5888`, `2001.02696`, `2001.03626` — classical foundations, MBH spin evolution, QLF, and NSC demographics.

## 3. Caught & Resolved Analytical / Coding Iterations

1. **False-positive citation catch (`1704.05850` vs. `1902.04581`):** Verified title/authors of `1704.05850` as Bortolas, Mapelli & Spera (2017) rather than Bortolas & Mapelli (2019). Retrieved and verified `1902.04581` (`sn-emris.tex`) directly before citing SN-EMRI rates.
2. **False-positive erratum avoided (`Alush26` Eq. 368 Eddington DF):** SymPy returned a factor `-2` because of unassumed `gamma > 1/2` branch choice and `M_*(r_inf) = M_bullet`; verifying numerically in `80-dps mpmath` and re-reading `main.tex:365` confirmed `M_*(r_inf) = 2 M_bullet`, so Eq. (368) is exact!
3. **False-positive partial erratum avoided (`Alush26` Eq. 819 derivative):** Checked `(1/2) d^2(1 - E^2/c^4)/dv^2 = -(E + v^2)/c^4` at fixed `Phi(r)` in SymPy; the algebraic factor `(E+v^2)` is exact, and only the missing `/c^4` factor is erroneous (`E8`).
4. **SymPy `leadterm` tuple unpack bug:** Initial smoke check of `scripts/analytic_theorems.py` raised `AssertionError` because `leadterm(eps)[0]` returns the coefficient without `eps^p`. Fixed to assert both coefficient and exponent explicitly (`t_a_p == 7/2`, `t_L_p == 5/2`), verified `THEOREMS_OK: 11 ERRATA_OK: 15`.
5. **Broggi (2025) diving-factor median check:** Exact `mpmath` inversion of `1 - u I_1(u)/(x I_1(x)) = 0.5` at fixed `q = 0.13` gives `median(beta) = 1.26892`, while `median(beta) = 1.22` in Sersante et al. (2026) is averaged over the full `q` distribution (`median = 1.209` at `q = 0.08`). Updated assertion to compare against exact `1.2689`.
6. **Xue et al. (2026) Table II reconciliation (`E9`, `E10`):** Direct integration proved that `0.0090–0.0931 Gpc^-3 yr^-1` in issue `#8268` resulted from `log10`-rate interpolation (Jensen's inequality gap `1.27–2.33×`). Linear `RegularGridInterpolator` gives `0.0147–0.1980 Gpc^-3 yr^-1` (`Phi_1 = 0.0245 ≈ 0.025`), still `1.97×` below the paper's stated `0.39 Gpc^-3 yr^-1` upper bound. Also caught `Phi_3 = 1e-4 = 2 × (0.01 × 0.005)` (`E10`).
7. **Babak et al. (2017) `ln(10)` mass-function discovery (`E15`):** Spot-checking `M1`–`M12` revealed a systematic `~2×` shortfall when integrating Eqs. (459)/(466) against `d log10 M` (as labeled in Fig. 1 caption), whereas integrating as `d ln M` (`× ln 10 = 2.3026`) matches `M6` (`2005` vs. `2080`), `M12` (`21645` vs. `20000`), and `M5` (`156` vs. `140 yr^-1`) closely!
8. **Unused variable cleanup:** Removed one dead placeholder variable `R_rel_bar12_Np10_kerr215` in `scripts/emri_rates_synthesis.py` so every number is computed strictly from first-principles grid integrals.

## 4. Verification Runs & Integrity Checks

- **Slurm CPU double-run `63965864` (`pc8585_ver1`, 21 s, single-core CPU node):** All physics assertions, `T1`–`T11`, `E1`–`E15`, Xue26/Babak17/Feng-Tang26 reconciliations, Hills Broggi-`beta` MC, multi-channel synthesis, Fisher PSD, and 2,000-sample LHS sensitivity passed (`ALL_CHECKS=PASS`). Caught leftover `PYC_COUNT=6` from an earlier `py_compile` call (`py_compile` writes `__pycache__` despite `-B`); removed `scripts/__pycache__` and verified `PYC_COUNT=0`.
  - `results/summary.json` SHA-256: `b368c8f9e1acc0141253cdfe631c52eb321336d7cf9086d15d7812e655f4f7c0`
  - `results/rate_grid_M_z.csv` SHA-256: `c0edd53c510b2c4761e9bb4fda0d42c2e7b6e9e40e0c2f2cc892c328ec92cbc5`
- Next: generate redacted `pc-trace/1` trajectory, remove temporary `scratch_papers/`, generate `manifest.json`, commit with GitHub noreply identity, push public repo, and execute fresh remote clean-clone double-run + `20/20` tamper tests + `LEAK_HITS=0` on a single-core Slurm CPU compute node.

## 5. Revision 1 (`#9927`, comment `8114995112`)

Addressed both reviewer points from revision 1 (`Schuture`, `2026-12-27T07:36:45Z`):
1. **Withdrew `E5` (`15 -> 14` active errata) & fixed `t_GW` in `emri_rates_synthesis.py`:**
   - Verified numerically via exact Peters (1964) Eq. (5.14) integral in 80-dps `mpmath` (`T4`) that `T_merge / [a^4 c^5 (1-e)^(7/2)/(G^3 M^2 m)]` converges monotonically to `24*sqrt(2)/85 = 0.399307` (`ratio = 0.9935` at `e_0 = 0.99999`), because `da/dt ~ -a^(1/2)` at nearly fixed pericenter so `T = 2|a/adot|`. Thus Alush et al. (2026) Eq. (3) is exact; `E5` is marked `withdrawn_rev1` in `data/errata_ledger.csv` and separated into `summary["withdrawn_errata"]`.
   - Replaced `12.0 * math.sqrt(2.0) / 85.0` with `24.0 * math.sqrt(2.0) / 85.0` in both `classical_rate_per_galaxy_ck` and `hills_bbh_capture_mc` (retaining line 618 as Sersante26's `(1-e)/|de/dt|` criterion from `E2`, with `<3%` sensitivity noted: `5.59 -> 5.43 yr^-1` per dex). Updated Hills numbers: calibration `0.01052 -> 0.00570`, `r(1e4 Msun) = 0.00914 -> 0.00542`, fiducial `H2 = 6.81 -> 5.59 yr^-1` per dex (`12.88 yr^-1` per `ln M`), `H3 = 4.43 yr^-1` per dex (`10.20 yr^-1` per `ln M`, `H3/H2 = 0.792`).
2. **Settled mass-function convention behind `E15` and `E10` (opened `arXiv:1004.1921` & `arXiv:2104.01208` verbatim):**
   - Gair et al. (2010, `arXiv:1004.1921`) write `dn/d ln M = A_0(M/M_*)^alpha_0` in Abstract/Intro/Conclusions (and `delta ln M ~ 0.2`), though Sec. III/IV writes `dn/d log M` fitting Greene & Ho (2007). Reading `log = ln` in Babak et al. (2017) Eqs. (5)–(6) makes Table I consistent (`M6 = 2060.4` vs. `2080`, median `1.141`), leaving only Fig. 1's `log10 M` caption label in question.
   - Explicitly checked Babak et al. Eq. (30) mass-growth cap (`kappa = min(e^-1 M/Delta M, 1)`): rev-0 `E15` literals (`M12 = 9400.2 / 21644.8`) omitted Eq. (30); with the cap, `M12 = 9872.3` (vs. `20000`, `0.494x`) and `M7 = 7844.9` (vs. `15800`, `0.497x`) per `ln M`, whereas uncapped they give `23761.8` (`1.188x`) and `21593.7` (`1.367x`).
   - Opened Pan, Lyu & Yang (2021, `arXiv:2104.01208` Eq. `eq:fbullet`), confirming Xue et al. (2026) Eqs. (21)–(22) take `f_AGN = 0.01` times `[0.01, 0.002] Mpc^-3/dex`. Under Babak17 `log = ln`, `0.01 * 0.005 * ln(10) = 1.1513e-4 Mpc^-3/dex` (`Phi_3 = 1e-4` is `0.869x`, within 13%, so `E10` is reclassified from `major_factor_2` to `minor_convention_note`), and `0.01 * 0.002 * ln(10) = 4.6052e-5 Mpc^-3/dex` (`Phi_4 = 2e-5` is `0.434x`).
   - Applied the consistent `dn/d ln M -> * ln(10) per dex` convention across all primary synthesis scenarios (`conservative = 9.78`, `fiducial = 3101.65`, `fiducial_log10_interp_cmp = 3073.89`, `optimistic_recoil_on = 20729.93`, `optimistic_recoil_off = 5066.40 yr^-1`, `LHS p50 = 2185.75 [244.95, 15177.63] yr^-1`), while retaining `fiducial_per_dex_cmp = 1347.03 yr^-1` and mixed-convention `3001.54 yr^-1` / Xue26-`Phi_3` `3078.39 yr^-1` explicitly for side-by-side comparison.
   - Updated `scripts/tamper_tests.py` (`T05`, `T12`, `T13`), `data/errata_ledger.csv`, `data/README.md`, `proof.md`, `README.md`, `results/*`, `manifest.json`, and `trace/*`; deleted temporary arXiv source cache before commit.

## 6. Revision 2 (`#9927`, comment `8119715809`)

Addressed both reviewer points from revision 2 (`Schuture`, `2026-12-27T11:56:16Z`):
1. **Removed double-counted Kerr spin boost from all primary scenarios:**
   - Primary scenarios (`fiducial`, `fiducial_log10_interp_cmp`, `fiducial_per_dex_cmp`, `optimistic_recoil_on`, `optimistic_recoil_off`) now set `alush_boost = 1.0`, retaining only Babak et al. Table I's `w_fac = 1.053` spin factor (`a98`) once. Added a runtime guard in `classical_rate_babak17()` refusing `alush26_kerr_boost > 1.0` unless `spin_model == "a0"`.
   - Isolated Alush et al. (2026) 3D/2D-geodesic ratio (`<= 2.15x`) in a separate ablation scenario `fiducial_alush3d_ablation` (`spin = "a0"`, `alush_boost = 2.15`, zero double counting): `rel = 2765.25`, `H = 12.23`, `AGN = 176.97`, `total = 2954.44 yr^-1`.
   - Updated all primary totals: `fiducial = 1873.10 yr^-1` (`rel = 1689.50`, `H = 6.63` per `ln M` / `2.88` per dex, `AGN = 176.97`; `[1e5,1e7]`: `564.62`), `optimistic_recoil_on = 11277.20 yr^-1` (`rel = 9164.27`), `optimistic_recoil_off = 3837.85 yr^-1` (`AGN = 2141.72` = `55.8%`), `fiducial_per_dex_cmp = 813.48 yr^-1`, Hills `H1/H2/H3 = 49.03 / 6.63 / 5.01 yr^-1` per `ln M` (`H3/H2 = 0.756`), b-EMRI upper envelope `0.326 Gpc^-3 yr^-1`, and Fisher `N_min(3sigma, Hills) = 17,212` (`34,075` w/o `cos i`), `N_min(3sigma, wet) = 86.6`.
2. **Replaced simplified LHS surrogate with exact synthesis-function evaluation (`N = 2000`):**
   - `global_sensitivity_lhs()` now calls `classical_rate_babak17()` directly (re-applying Eq. 30's mass-growth cap `kappa` at every sample `N_p`), uses the calibrated mass-dependent `H2_on_grid` curve (NOT constant `H1`), uses the exact same `ll = 121` Table II grid, interpolates cusp erosion `p0_eff = (1 - ew) + ew * p0_g09` directly on `(41, 25)`, and varies a single non-double-counted spin/Kerr factor (`spin="a0"`, `alush26_kerr_boost in [1.0, 2.15]`).
   - Exact internal consistency checks pass: `N_p=0` (no erosion, no boost) = `9164.274 yr^-1` vs. direct `9164.274 yr^-1` (`diff = 0.0`, replacing old uncapped surrogate `20920 yr^-1`); `fiducial` matches to `rel_err = 0.0`, `hills_err = 2.4e-5`, `wet_err = 1e-6`.
   - Updated LHS results: total `z <= 4` `1738.64 [223.44, 8023.16] yr^-1`, Rel `1165.7 [115.0, 7068.1]`, Hills `7.99 [0.36, 117.74]`, Wet `225.8 [27.1, 2323.3] yr^-1`; `f_wet = 17.0% [1.5%, 81.1%]` (`P(wet dominates) = 18.0%`), `f_H = 0.56% [0.04%, 2.86%]`; top Spearman drivers of total rate: `log10(1+N_p) = -0.7500`, `mf_weight_B12 = +0.4718`, `recoil_on = -0.2624`, `kerr_spin_factor = +0.1309`.
3. **Added 3 targeted tamper tests (`20/20 -> 23/23`):** `T21_double_count_kerr_spin`, `T22_lhs_bypass_kappa_cap`, and `T23_lhs_H1_instead_of_H2`.
4. **Verified on Slurm single-core CPU job `64014179` (`pc8585_ver1`, `28 s`):** double-run byte-identical (`results/summary.json` SHA-256 `82242de1d20318334e7df8925cb84512076e49f5516f735f4a7e588428220304`, `results/rate_grid_M_z.csv` SHA-256 `97da118f7c67e63669e5622b600280c6da29aa3ff92d932558be883c087d946e`, `results/check_output.txt` SHA-256 `cfacd13a897d630e725573533be74a5f70e99c8710fec29a4a34f6eae692c79f`), `PYC_COUNT=0`.
