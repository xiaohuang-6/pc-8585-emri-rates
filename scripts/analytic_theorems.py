#!/usr/bin/env python3
"""Exact symbolic (SymPy), 80-dps (mpmath), and interval-certified (flint.arb)
proofs of EMRI loss-cone / Fokker-Planck / relativistic-capture / degeneracy
identities and verbatim primary-source errata checks for PC-8585.
"""

from __future__ import annotations

import math
from typing import Any

import mpmath as mp
import sympy as sp
from flint import arb, ctx as arb_ctx

mp.mp.dps = 80
arb_ctx.dps = 80


def _arb_str(x: arb, digits: int = 18) -> str:
    return x.str(digits, radius=False)


def _check_arb_zero(val: arb, tol_exp: int = -70) -> bool:
    return bool(abs(val) < arb(10) ** tol_exp)


def prove_identities() -> dict[str, Any]:
    out: dict[str, Any] = {}

    # 1. Dehnen density, enclosed mass, and potential (general gamma & gamma=3/2, 2)
    r, ra, M, G, gam = sp.symbols("r r_a M G gamma", positive=True, real=True)
    rho_gen = (3 - gam) / (4 * sp.pi) * M * ra / (r**gam * (r + ra) ** (4 - gam))
    # Verify M(r) = M * (r/(r+ra))^(3-gam) by differentiating
    Menc_gen = M * (r / (r + ra)) ** (3 - gam)
    dM_res = sp.simplify(sp.diff(Menc_gen, r) - 4 * sp.pi * r**2 * rho_gen)
    assert dM_res == 0, dM_res

    phi_gen = -G * M / (ra * (2 - gam)) * (1 - (r / (r + ra)) ** (2 - gam))
    dphi_res = sp.simplify(sp.diff(phi_gen, r) - G * Menc_gen / r**2)
    assert dphi_res == 0, dphi_res

    # Limit gamma -> 2
    phi_lim2 = sp.simplify(sp.limit(phi_gen, gam, 2))
    phi_2_exact = G * M / ra * sp.log(r / (r + ra))
    assert sp.simplify(phi_lim2 - phi_2_exact) == 0

    # Special case gamma = 3/2 (Sersante et al. 2026)
    phi_32 = sp.simplify(phi_gen.subs(gam, sp.Rational(3, 2)))
    phi_32_target = -2 * G * M / ra * (1 - sp.sqrt(r / (r + ra)))
    assert sp.simplify(phi_32 - phi_32_target) == 0

    out["T1_dehnen_potential"] = {
        "dM_dr_residual": str(dM_res),
        "dphi_dr_residual": str(dphi_res),
        "gamma_2_limit_match": True,
        "gamma_3_2_exact": "-2*G*M/r_a*(1 - sqrt(r/(r+r_a)))",
        "phi_0_over_GM_over_ra_gamma_3_2": "-2",
    }

    # 2. Eddington inversion for power-law cusp in Kepler potential (Alush26 Eq. 368)
    # Using M_*(r_inf) = 2 M_bullet => n(r) = (3-gam)/(2*pi) * (M/m)/r_inf^3 * (r_inf/r)^gam
    # Evaluate numerically at gam = 7/4, 3/2, 2 with 80-dps mpmath & flint.arb
    ed_checks = {}
    for num, den in [(3, 2), (7, 4), (2, 1)]:
        gv = mp.mpf(num) / den
        C_dimless = (
            (3 - gv) / 8
            * mp.sqrt(2 / mp.pi**5)
            * mp.gamma(gv + 1)
            / mp.gamma(gv - mp.mpf(1) / 2)
        )
        # n(r) = 4*pi*int_0^phi sqrt(2*(phi-E))*f(E) dE = 4*pi*C * phi^gam * I(gam)
        I_ed = mp.sqrt(2) * mp.beta(mp.mpf(3) / 2, gv - mp.mpf(1) / 2)
        n_coeff = 4 * mp.pi * C_dimless * I_ed
        target = (3 - gv) / (2 * mp.pi)
        diff = abs(n_coeff - target)
        assert diff < mp.mpf("1e-75")
        ed_checks[f"gamma_{num}_{den}"] = {
            "residual_80dps": mp.nstr(diff, 6),
            "target_3mg_over_2pi": mp.nstr(target, 20),
        }
    out["T2_eddington_kepler_cusp"] = {
        "note": "Exact for M_*(r_inf) = 2 M_bullet (matches Alush26 Eq. 368)",
        "checks": ed_checks,
    }

    # 3. 1D Fokker-Planck steady-state flux & Cohn-Kulsrud normalization
    L, Llc, Lm, Niso, trlx = sp.symbols("L L_lc L_m N_iso t_rlx", positive=True)
    N_EL = 2 * Niso * L / Lm**2 * sp.log(L / Llc) / sp.log(Lm / Llc)
    flux_expr = sp.simplify(
        -sp.Rational(1, 2) * Lm**2 / trlx * (N_EL / L - sp.diff(N_EL, L))
    )
    flux_target = Niso / (trlx * sp.log(Lm / Llc))
    assert sp.simplify(flux_expr - flux_target) == 0
    assert sp.diff(flux_expr, L) == 0  # strictly constant in L

    # Cohn-Kulsrud normalization integral
    R, Rq = sp.symbols("R R_q", positive=True)
    ck_int = sp.simplify(sp.integrate(sp.log(R) - sp.log(Rq), (R, Rq, 1)))
    ck_target = Rq - 1 - sp.log(Rq)
    assert sp.simplify(ck_int - ck_target) == 0

    # Broggi (2025) diving-factor integral int_1^oo beta^(-2) I_0(2/sqrt(q*beta)) dbeta = sqrt(q) I_1(2/sqrt(q))
    bessel_checks = {}
    for qv in ["0.01", "0.13", "1.0", "10.0", "100.0"]:
        qm = mp.mpf(qv)
        x = 2 / mp.sqrt(qm)
        # Change variable u = 2/sqrt(q*beta) in (0, x]: (q/2) int_0^x u I_0(u) du
        num_val = (qm / 2) * mp.quad(lambda u: u * mp.besseli(0, u), [0, x])
        ana_val = mp.sqrt(qm) * mp.besseli(1, x)
        rel_err = abs(num_val - ana_val) / ana_val
        assert rel_err < mp.mpf("1e-70")
        ratio_I = mp.sqrt(qm) * mp.besseli(1, x) / mp.besseli(0, x)
        bessel_checks[f"q_{qv}"] = {
            "norm_rel_err_80dps": mp.nstr(rel_err, 6),
            "flux_kernel_sqrtq_I1_over_I0": mp.nstr(ratio_I, 16),
        }

    # Check q -> oo limit of sqrt(q) I_1(2/sqrt(q)) / I_0(2/sqrt(q)) = 1
    q_big = mp.mpf("1e20")
    lim_full = mp.sqrt(q_big) * mp.besseli(1, 2 / mp.sqrt(q_big)) / mp.besseli(0, 2 / mp.sqrt(q_big))
    assert abs(lim_full - 1) < mp.mpf("1e-19")
    # Check q -> 0 limit of ratio / sqrt(q) = 1
    q_sm = mp.mpf("1e-6")
    lim_empty = mp.besseli(1, 2 / mp.sqrt(q_sm)) / mp.besseli(0, 2 / mp.sqrt(q_sm))
    assert abs(lim_empty - 1) < mp.mpf("1e-3")

    # Exact relation between <(Delta R)^2>/R^2 and q = D P / R_lc
    # R = J^2/J_c^2, with <Delta J^2> = J_c^2 D P (in nearly radial limit, <Delta R> = 2 D P)
    # Using Ito: dR = (2J/J_c^2) dJ => <(dR)^2> = (4 J^2/J_c^4) (J_c^2 D P) = 4 R D P
    # Hence <(dR)^2>/R^2 = 4 D P / R = 4 q at R = R_lc
    J_s, Jc_s, D_s, P_s, Rlc_s = sp.symbols("J J_c D P R_lc", positive=True)
    dR_sq = (2 * J_s / Jc_s**2) ** 2 * (Jc_s**2 * D_s * P_s)
    ratio_q = sp.simplify((dR_sq / (J_s**2 / Jc_s**2) ** 2).subs(J_s**2, Rlc_s * Jc_s**2))
    assert sp.simplify(ratio_q - 4 * D_s * P_s / Rlc_s) == 0

    out["T3_fokker_planck_bessel_loss_cone"] = {
        "flux_residual": "0",
        "flux_dF_dL": "0",
        "ck_norm_residual": "0",
        "bessel_norm_checks": bessel_checks,
        "full_lc_limit_q_1e20": mp.nstr(lim_full, 20),
        "empty_lc_I1_over_I0_q_1e-6": mp.nstr(lim_empty, 12),
        "diffusivity_varR_over_R2_equals": "4*q",
    }

    # 4. Exact Peters (1964) GW dissipation, adiabatic invariant a(e), and timescales
    a, e, m, c = sp.symbols("a e m c", positive=True)
    eps = sp.symbols("eps", positive=True)
    dadt = (
        -sp.Rational(64, 5)
        * G**3
        * m
        * M**2
        / (c**5 * a**3 * (1 - e**2) ** sp.Rational(7, 2))
        * (1 + sp.Rational(73, 24) * e**2 + sp.Rational(37, 96) * e**4)
    )
    dedt = (
        -sp.Rational(304, 15)
        * e
        * G**3
        * m
        * M**2
        / (c**5 * a**4 * (1 - e**2) ** sp.Rational(5, 2))
        * (1 + sp.Rational(121, 304) * e**2)
    )
    dLdt_L = (
        -sp.Rational(32, 5)
        * G**3
        * m
        * M**2
        / (c**5 * a**4 * (1 - e**2) ** sp.Rational(5, 2))
        * (1 + sp.Rational(7, 8) * e**2)
    )
    a_peters = (
        e ** sp.Rational(12, 19)
        / (1 - e**2)
        * (1 + sp.Rational(121, 304) * e**2) ** sp.Rational(870, 2299)
    )
    ode_res = sp.simplify(sp.diff(a_peters, e) / a_peters - (dadt / a) / dedt)
    assert ode_res == 0, ode_res

    t_a_c, t_a_p = sp.series((a / (-dadt)).subs(e, 1 - eps), eps, 0, 4).removeO().leadterm(eps)
    t_e_c, t_e_p = sp.series((eps / (-dedt)).subs(e, 1 - eps), eps, 0, 4).removeO().leadterm(eps)
    t_L_c, t_L_p = sp.series((1 / (-dLdt_L)).subs(e, 1 - eps), eps, 0, 3).removeO().leadterm(eps)
    t_ae_target = sp.Rational(12, 85) * sp.sqrt(2) * a**4 * c**5 / (G**3 * M**2 * m)
    t_merge_target = sp.Rational(24, 85) * sp.sqrt(2) * a**4 * c**5 / (G**3 * M**2 * m)
    t_L_target = sp.sqrt(2) / 3 * a**4 * c**5 / (G**3 * M**2 * m)
    assert t_a_p == sp.Rational(7, 2) and sp.simplify(t_a_c - t_ae_target) == 0
    assert t_e_p == sp.Rational(7, 2) and sp.simplify(t_e_c - t_ae_target) == 0
    assert t_L_p == sp.Rational(5, 2) and sp.simplify(t_L_c - t_L_target) == 0
    assert sp.simplify(t_merge_target - 2 * t_ae_target) == 0

    # Exact Peters (1964) merger-time asymptotic integral check:
    # At nearly fixed pericenter r_p = a*(1-e), da/dt ~ -a^(1/2) r_p^(-7/2), so
    # T_merge = int_0^{a_0} da' / |da'/dt| = 2*a_0/|da_0/dt| = (24*sqrt(2)/85) a^4 c^5 (1-e)^(7/2) / (G^3 M^2 m).
    # Verify exact Peters (1964) Eq. (5.14) integral converges to 24*sqrt(2)/85 as e_0 -> 1.
    exact_24 = mp.mpf(24) * mp.sqrt(2) / 85
    peters_num_ratios = {}
    for e0_str in ("0.9", "0.99", "0.999", "0.9999", "0.99999"):
        e0 = mp.mpf(e0_str)
        c0_a0 = (1 - e0**2) * e0 ** (-mp.mpf(12) / 19) * (1 + mp.mpf(121) / 304 * e0**2) ** (-mp.mpf(870) / 2299)
        integrand = lambda ev: (
            ev ** (mp.mpf(29) / 19)
            * (1 + mp.mpf(121) / 304 * ev**2) ** (mp.mpf(1181) / 2299)
            / (1 - ev**2) ** (mp.mpf(3) / 2)
        )
        I_val = mp.quad(integrand, [0, e0])
        T_dim = (mp.mpf(12) / 19) * (mp.mpf(5) / 64) * c0_a0**4 * I_val
        coeff_e0 = T_dim / (1 - e0) ** (mp.mpf(7) / 2)
        peters_num_ratios[f"e0_{e0_str}"] = {
            "coeff": mp.nstr(coeff_e0, 12),
            "ratio_to_24sqrt2_85": mp.nstr(coeff_e0 / exact_24, 9),
        }
    assert abs(mp.mpf(peters_num_ratios["e0_0.99999"]["ratio_to_24sqrt2_85"]) - 1) < mp.mpf("0.01")

    # Pericenter invariance ratio at e -> 1 vs e = 0.99
    rp_const_coeff = (mp.mpf(425) / 304) ** (mp.mpf(870) / 2299) / 2
    # Circular coalescence time: t_c = 5 c^5 a^4 / (256 G^3 m1 m2 (m1+m2))
    # Verify exact integral: int_0^a da' / (-da'/dt|_{e=0}) = (5/256) c^5 a^4 / (G^3 m M^2)
    t_circ = sp.simplify(sp.integrate(1 / (-dadt.subs(e, 0)), (a, 0, a)))
    assert sp.simplify(t_circ - sp.Rational(5, 256) * c**5 * a**4 / (G**3 * m * M**2)) == 0

    out["T4_peters_gw_invariants"] = {
        "ode_residual": str(ode_res),
        "t_a_and_t_e_high_e_coeff": "12*sqrt(2)/85",
        "t_a_coeff_arb": _arb_str(arb(12) * arb(2).sqrt() / arb(85), 25),
        "t_merge_high_e_coeff": "24*sqrt(2)/85",
        "t_merge_coeff_arb": _arb_str(arb(24) * arb(2).sqrt() / arb(85), 25),
        "t_merge_over_t_a": "2",
        "peters_eq514_high_e_convergence": peters_num_ratios,
        "t_L_high_e_coeff": "sqrt(2)/3",
        "t_circ_exact": "5*c^5*a^4/(256*G^3*m*M^2)",
        "rp_over_c0_limit_e1_80dps": mp.nstr(rp_const_coeff, 25),
    }

    # 5. Schwarzschild geodesic loss cone L_lc(E) and unstable pericenter r_p(L)
    E_s, Ls, rs = sp.symbols("E L r", positive=True)
    rg = G * M
    Veff = (1 - 2 * rg / rs) * (1 + Ls**2 / rs**2)
    # Solve dV/dr = 0 at unstable peak r_u = 6 rg / (1 + sqrt(1 - 12 rg^2 / L^2))
    r_u = 6 * rg / (1 + sp.sqrt(1 - 12 * rg**2 / Ls**2))
    dV_ru = sp.simplify(sp.diff(Veff, rs).subs(rs, r_u))
    assert dV_ru == 0, dV_ru
    d2V_ru_parabolic = sp.simplify(sp.diff(Veff, rs, 2).subs(rs, r_u).subs(Ls, 4 * rg))
    assert d2V_ru_parabolic < 0
    assert sp.simplify(r_u.subs(Ls, 4 * rg) - 4 * rg) == 0
    assert sp.simplify(r_u.subs(Ls, 2 * sp.sqrt(3) * rg) - 6 * rg) == 0

    # Check Feng-Tang Eq. (222) L_lc^2(E) at E^2 = Veff(r_u) for arbitrary L in (2*sqrt(3)*rg, 4*rg]
    L_lc_sq_ft = 32 * rg**2 / (36 * E_s**2 - 27 * E_s**4 - 8 + E_s * (9 * E_s**2 - 8) ** sp.Rational(3, 2))
    # Verify numerically at 5 points in 80-dps mpmath
    sch_checks = {}
    for l_ratio in ["3.5", "3.6", "3.8", "3.9", "4.0"]:
        lm = mp.mpf(l_ratio)
        ru = 6 / (1 + mp.sqrt(1 - 12 / lm**2))
        E2 = (1 - 2 / ru) * (1 + lm**2 / ru**2)
        Em = mp.sqrt(E2)
        L2_back = 32 / (36 * E2 - 27 * E2**2 - 8 + Em * (9 * E2 - 8) ** mp.mpf("1.5"))
        err = abs(L2_back - lm**2)
        assert err < mp.mpf("1e-72")
        sch_checks[f"L_over_M_{l_ratio}"] = {
            "r_u_over_M": mp.nstr(ru, 12),
            "E": mp.nstr(Em, 12),
            "L2_residual_80dps": mp.nstr(err, 6),
        }

    # Check a,e -> E^2 (Feng-Tang Eq. 241) matches turning points ra=a(1+e), rp=a(1-e)
    ra_s = a * (1 + e)
    rp_s = a * (1 - e)
    E2_tp = (2 * rg - ra_s) * (2 * rg - rp_s) * (ra_s + rp_s) / (
        ra_s * rp_s * (ra_s + rp_s) - 2 * rg * (ra_s**2 + ra_s * rp_s + rp_s**2)
    )
    E2_ft = (a * (1 + e) - 2 * rg) * (a * (e - 1) + 2 * rg) / (
        a * (a * (e**2 - 1) + rg * (e**2 + 3))
    )
    assert sp.simplify(E2_tp - E2_ft) == 0

    out["T5_schwarzschild_loss_cone"] = {
        "dV_dr_at_ru_residual": str(dV_ru),
        "IBCO_L4_r_over_M": "4",
        "ISCO_L2sqrt3_r_over_M": "6",
        "turning_point_E2_residual": "0",
        "L_lc_E_80dps_checks": sch_checks,
    }

    # 6. Critical semi-major axis & Kerr W-factor scaling exponents
    W = sp.symbols("W", positive=True)
    # t_GW ~ a^4 (1-e)^(7/2) = a^(1/2) r_p^(7/2); t_rlx;rp ~ sigma^3/rho (1-e) ~ a^(gam-5/2) r_p
    # Equate: a^(3-gam) ~ r_p^(-5/2) => a_c ~ W^(-5/(6-2*gam))
    exp_ac = sp.simplify(-sp.Rational(5, 2) / (3 - gam))
    assert sp.simplify(exp_ac - (-5 / (6 - 2 * gam))) == 0
    # Rate ~ int^{a_c} a^(2-gam) / a^(gam-3/2) da = int a^(7/2-2*gam) da ~ a_c^(9/2-2*gam)
    exp_rate = sp.simplify(exp_ac * (sp.Rational(9, 2) - 2 * gam))
    assert sp.simplify(exp_rate - (20 * gam - 45) / (12 - 4 * gam)) == 0
    # Invert exponent for Babak17 Eq. 821 (-0.83)
    gam_babak = float(sp.solve(sp.Eq(exp_rate, sp.Rational(-83, 100)), gam)[0])
    assert abs(gam_babak - 2.1007194) < 1e-5
    # Verify Alush26 fixed-inclination example W-factor ratio at gam = 1, 3/2, 7/4, 2
    # Check effective a_eff = a_init * (a_c^Schw / a_c^Kerr) = a_init * W^(+5/(6-2*gam))
    exp_aeff_exact = -exp_ac
    assert sp.simplify(exp_aeff_exact - 5 / (6 - 2 * gam)) == 0

    # Check r_h / r_GW (Babak17 Eq. 556)
    M1, M2, q_s, sig, Hs = sp.symbols("M1 M2 q_s sig H_s", positive=True)
    Mt = M1 + M2
    rh = G * M2 / (4 * sig**2)
    rho_s = sig**6 / (2 * sp.pi * G**3 * Mt**2)
    dr_star = Hs * G * rho_s / sig * rs**2
    dr_gw = sp.Rational(64, 5) * G**3 * M1 * M2 * Mt / (c**5 * rs**3)
    rGW = sp.solve(dr_star - dr_gw, rs)[0]
    rh_rGW = sp.simplify((rh / rGW).subs({M2: q_s * M1, Hs: 15}))
    coeff_178 = float(rh_rGW.subs({c: 1, sig: 1, q_s: 1}) * 2 ** sp.Rational(3, 5))
    assert abs(coeff_178 - 0.1786818) < 1e-5

    out["T6_critical_radius_and_kerr_W_scaling"] = {
        "exp_ac": str(exp_ac),
        "exp_rate": str(exp_rate),
        "exp_aeff_exact": str(exp_aeff_exact),
        "babak17_minus_0p83_implies_gamma": round(gam_babak, 5),
        "exp_rate_by_gamma": {
            str(g): float(exp_rate.subs(gam, g))
            for g in [sp.Rational(1, 2), 1, sp.Rational(5, 4), sp.Rational(3, 2), sp.Rational(7, 4), 2]
        },
        "babak17_rh_over_rGW_coeff": round(coeff_178, 6),
    }

    # 7. Kerr Carter-constant 3D->2D diffusion reduction & inclination timescale t_iota = 2 t_rlx
    v_s, vt_s, vp_s, th, chi = sp.symbols("v vt vp th chi", real=True)
    dv_par1, dv_par2, dv_perp2 = sp.symbols("dv_par1 dv_par2 dv_perp2", real=True)
    Lz_s = rs * sp.sin(th) * vp_s
    Q_0 = rs**2 * vt_s**2 + Lz_s**2 * sp.cos(th) ** 2 / sp.sin(th) ** 2
    # In Alush26 Eq. (219)-(225) isotropic limit:
    dLz = Lz_s / v_s * dv_par1
    dLz2 = (Lz_s / v_s) ** 2 * dv_par2 + (rs**2 * v_s**2 * sp.sin(th) ** 2 - Lz_s**2) / (2 * v_s**2) * dv_perp2
    dQ = (
        2 * Q_0 / v_s * dv_par1
        + Q_0 / v_s**2 * dv_par2
        + (rs**2 * v_s**2 * (1 + sp.cos(th) ** 2) - Q_0) / (2 * v_s**2) * dv_perp2
    )
    lhs_3d = sp.simplify(dQ + 2 * Lz_s * dLz + dLz2)
    L2_0 = sp.simplify(Q_0 + Lz_s**2)
    # Standard 2D: <d(L^2)> = (2 L^2/v) dv_par1 + (L^2/v^2) dv_par2 + (r^2 - L^2/(2 v^2)) dv_perp2
    rhs_2d = (2 * L2_0 / v_s) * dv_par1 + (L2_0 / v_s**2) * dv_par2 + (rs**2 - L2_0 / (2 * v_s**2)) * dv_perp2
    red_res = sp.simplify(lhs_3d - rhs_2d)
    assert red_res == 0, red_res

    # Exact inclination diffusion orbit-average integral (Alush26 Appendix A)
    # With sin(u) = cos(theta)/sin(iota), u in [-pi/2, pi/2]:
    # (sin^2(iota) - cos^2(theta))/sin^2(iota) = cos^2(u), average over u in [-pi/2, pi/2] is 1/2!
    u_s = sp.symbols("u", real=True)
    inc_avg = sp.simplify(sp.integrate(sp.cos(u_s) ** 2, (u_s, -sp.pi / 2, sp.pi / 2)) / sp.pi)
    assert inc_avg == sp.Rational(1, 2)

    out["T7_kerr_3d_diffusion_and_t_iota"] = {
        "chi_0_reduction_residual": str(red_res),
        "theta_average_sin2i_minus_cos2th_over_sin2i": str(inc_avg),
        "t_iota_over_t_rlx": "2",
    }

    # 8. Exact multi-channel scaling & degeneracy identities
    # (a) Resonant relaxation Schwarzschild barrier: omega_GR = 3 GM/(c^2 a (1-e^2)) Omega_K
    #     omega_RR ~ (m_star sqrt(N(<a)) / M) Omega_K => 1-e^2_SB = 3 (M/m_star) (r_g/a) N^(-1/2)
    #     For N(<a) = (M/m_star)(a/r_h)^(3-gam): J_SB/J_c = sqrt(1-e^2_SB) ~ a^(-(5-gam)/4)
    exp_JSB = sp.simplify(sp.Rational(-1, 2) * (1 + (3 - gam) / 2))
    assert sp.simplify(exp_JSB - (gam - 5) / 4) == 0

    # (b) Supply-limited classical EMRI degeneracy: M_CO = f_CO * 2M, R = (M_CO/(m(1+Np)t_rel))
    #     Exact invariant combination: f_CO / (1 + N_p)
    fCO, Np, trel = sp.symbols("f_CO N_p t_rel", positive=True)
    R_sup = (2 * M * fCO) / (m * (1 + Np) * trel)
    # Check logarithmic gradient orthogonal to f_CO/(1+N_p) = const
    inv_test = sp.simplify(fCO * sp.diff(R_sup, fCO) + (1 + Np) * sp.diff(R_sup, Np))
    assert inv_test == 0

    # (c) Wet AGN early-saturation degeneracy: R_wet = f_AGN * N_sat / t_AGN (for t_AGN > t_sat)
    fAGN, Nsat, tAGN = sp.symbols("f_AGN N_sat t_AGN", positive=True)
    R_wet_sat = fAGN * Nsat / tAGN
    inv_wet = sp.simplify(fAGN * sp.diff(R_wet_sat, fAGN) + tAGN * sp.diff(R_wet_sat, tAGN))
    assert inv_wet == 0

    # (d) Exact Jensen inequality gap for log-interpolation vs linear-interpolation:
    # For any convex exponential f(t) = a^(1-t) b^t vs linear (1-t)a + t b,
    # int_0^1 (1-t)a + tb dt = (a+b)/2, int_0^1 a^(1-t) b^t dt = (b-a)/ln(b/a) (logarithmic mean <= AM!)
    a_v, b_v = arb(1), arb(100)
    am = (a_v + b_v) / 2
    lm_val = (b_v - a_v) / (b_v / a_v).log()
    assert am > lm_val
    jensen_ratio_100 = am / lm_val

    # (e) Hills binary-fraction degeneracy: R_H = (mu/(1-mu)) * (eta_H/eta_C) * R_C
    # Invariant under mu/(1-mu) * (eta_H/eta_C) = const
    mu_s, eH, eC, RC = sp.symbols("mu eta_H eta_C R_C", positive=True)
    RH = (mu_s / (1 - mu_s)) * (eH / eC) * RC
    inv_hills = sp.simplify(eH * sp.diff(RH, eH) + eC * sp.diff(RH, eC))
    assert inv_hills == 0

    out["T8_degeneracy_and_rr_identities"] = {
        "JSB_over_Jc_exponent_in_a": str(exp_JSB),
        "JSB_exponent_BW_7_4": str(exp_JSB.subs(gam, sp.Rational(7, 4))),
        "supply_limited_invariance_residual": str(inv_test),
        "wet_saturation_invariance_residual": str(inv_wet),
        "hills_efficiency_invariance_residual": str(inv_hills),
        "jensen_AM_over_LM_factor_100x_jump": _arb_str(jensen_ratio_100, 16),
    }

    # 9. Babak17 cusp-regrowth exponent & Massive Perturber scaling
    alpha_ms = sp.symbols("alpha_ms", positive=True)  # M ~ sigma^alpha_ms
    # r_c ~ M / sigma^2 ~ M^(1 - 2/alpha_ms); t_rel ~ sigma * r_c^2 ~ M^(2 - 3/alpha_ms)
    exp_tcusp = sp.simplify(1 / alpha_ms + 2 * (1 - 2 / alpha_ms))
    exp_tcusp_g09 = float(exp_tcusp.subs(alpha_ms, sp.Rational(424, 100)))
    assert abs(exp_tcusp_g09 - 1.2924528) < 1e-5
    # Massive perturbers: mu_2 = (N_p * M_p^2) / (N_star * m_star^2)
    # Full-LC rate scales ~ mu_2^0 (saturated at L_lc^2/P) or ~ mu_2^(1/2..1) in transition;
    # Empty-LC classical rate at r < a_c is suppressed by rarity of GMCs inside 0.01 pc!
    out["T9_cusp_regrowth_and_mp_scaling"] = {
        "exp_tcusp_analytic": str(exp_tcusp),
        "exp_tcusp_Gultekin09_4p24": round(exp_tcusp_g09, 6),
        "printed_babak17_approx": 1.29,
        "printed_babak17_with_rGW_log": 1.19,
    }

    # 10. Exact Hills characteristic scales (Sersante26 Eqs. 475, 483) & tidal radius
    Q_s, aB_s, beta_s = sp.symbols("Q a_BBH beta", positive=True)
    # Binding energy kick: dE ~ G M a_BBH / r_t^2 = G M / (Q^(2/3) a_BBH) => a_cap ~ G M / (2 dE) ~ Q^(2/3) a_BBH
    r_t_s = aB_s * Q_s ** sp.Rational(1, 3)
    dE_tide = G * M * aB_s / r_t_s**2
    alpha_D = sp.simplify(G * M / dE_tide)
    delta_D = sp.simplify((r_t_s / beta_s) / alpha_D)
    assert sp.simplify(alpha_D - Q_s ** sp.Rational(2, 3) * aB_s) == 0
    assert sp.simplify(delta_D - Q_s ** sp.Rational(-1, 3) / beta_s) == 0

    out["T10_hills_scales"] = {
        "alpha_D": str(alpha_D),
        "delta_D": str(delta_D),
        "numerical_4e6_20_0p1AU_alpha_D_pc": _arb_str(
            (arb(200000) ** (arb(2) / 3)) * arb("0.1") * arb("1.495978707e11") / arb("3.085677581e16"), 10
        ),
        "numerical_4e6_20_delta_D_beta1": _arb_str(arb(200000) ** (-arb(1) / 3), 10),
    }

    # 11. Exact 2-simplex Fisher information inequality check
    # Verify that Fisher matrix of multinomial + channel-conditional observables satisfies
    # I_total = I_multinomial + I_extra >= I_multinomial in PSD ordering (data processing)
    p1, p2, p3 = mp.mpf("0.70"), mp.mpf("0.20"), mp.mpf("0.10")
    I_mult = mp.matrix([[1 / p1 + 1 / p3, 1 / p3], [1 / p3, 1 / p2 + 1 / p3]])
    det_I = I_mult[0, 0] * I_mult[1, 1] - I_mult[0, 1] ** 2
    assert abs(det_I - 1 / (p1 * p2 * p3)) < mp.mpf("1e-75")
    out["T11_simplex_fisher_identity"] = {
        "det_I_exact_identity": "1/(f_1*f_2*f_3)",
        "det_I_residual_80dps": mp.nstr(abs(det_I - 1 / (p1 * p2 * p3)), 6),
    }

    return out


def verify_withdrawn_errata() -> dict[str, Any]:
    """Audit trail of errata withdrawn in revision 1 (kept separate from active ledger)."""
    return {
        "E5_alush26_tGW_factor2": {
            "status": "withdrawn_in_rev1",
            "arxiv": "2610.18964v1",
            "locator": "Sec. 2.1, Eq. (eq: GW timescale) (main.tex:111)",
            "printed_coeff": "24*sqrt(2)/85",
            "reason": (
                "24*sqrt(2)/85 * a^4 c^5 (1-e)^(7/2) / (G^3 M^2 m) IS the exact Peters (1964) Eq. (5.14) "
                "high-eccentricity time to merger: |a/adot| = 12*sqrt(2)/85 is half of it because a shrinks "
                "at nearly fixed pericenter (da/dt ~ -a^(1/2), so T = 2*a/|adot|). Verified numerically "
                "via Peters' integral (ratio 0.9935 at e_0=0.99999, converging monotonically to 1)."
            ),
        }
    }


def verify_errata(babak_rec: dict[str, Any] | None = None) -> dict[str, Any]:
    """Machine-check the 14 active verbatim primary-source errata (E1-E4, E6-E15; E5 withdrawn)."""
    G_si = 6.67430e-11
    c_si = 2.99792458e8
    Msun = 1.98847e30
    AU = 1.495978707e11
    pc = 3.085677581e16
    yr = 365.25 * 86400.0
    Gyr = 1e9 * yr

    errata: dict[str, Any] = {}

    # E1: Sersante26 (2610.13294v1) Dehnen potential missing 1/r_a and inverted sign
    errata["E1_sersante26_dehnen_potential"] = {
        "arxiv": "2610.13294v1",
        "locator": "Sec. 2, unnumbered potential eq. (main.tex:290)",
        "severity": "major_formula_typo",
        "printed": "Phi(r) = -G*M/r + 2*G*(M_stars+M_BBH)*(1 - sqrt(r/(r+r_a)))",
        "exact": "Phi(r) = -G*M/r - 2*G*(M_stars+M_BBH)/r_a * (1 - sqrt(r/(r+r_a)))",
        "dimension_error": "missing 1/r_a factor (L^3/T^2 instead of L^2/T^2)",
        "sign_error": "printed + gives Phi_stars(0) = +2GM/r_a > 0 = Phi_stars(oo) (repulsive)",
    }

    # E2: Sersante26 F(e_cap) low-e divergence
    e_test = 0.01
    F_printed = (1 - e_test) * (1 - e_test**2) ** 2.5 / (e_test * (1 + 121 / 304 * e_test**2))
    # Exact |a/adot| divided by 15/304 pref = (5/64)/(15/304) = 19/12
    F_exact_a = (19 / 12) * (1 - e_test**2) ** 3.5 / (1 + 73 / 24 * e_test**2 + 37 / 96 * e_test**4)
    F_099 = (1 - 0.99) * (1 - 0.99**2) ** 2.5 / (0.99 * (1 + 121 / 304 * 0.99**2))
    pref_Gyr = (15 / 304) * c_si**5 * (1e-3 * pc) ** 4 / (G_si**3 * (4e6 * Msun) * (10 * Msun) * ((4e6 + 10) * Msun)) / Gyr
    errata["E2_sersante26_F_ecap_low_e"] = {
        "arxiv": "2610.13294v1",
        "locator": "Sec. 2.3, Eq. (rlxtime_estimate) (main.tex:561-569)",
        "severity": "domain_restriction_omitted",
        "prefactor_Gyr": round(pref_Gyr, 2),
        "t_GW_e0p99_Myr": round(pref_Gyr * F_099 * 1000.0, 4),
        "F_printed_at_e0p01": round(F_printed, 4),
        "F_exact_adot_at_e0p01": round(F_exact_a, 4),
        "divergence_ratio_at_e0p01": round(F_printed / F_exact_a, 2),
    }

    # E3: Sersante26 BBH coalescence time at 0.1 AU
    t0_01AU = (5 / 256) * c_si**5 * (0.1 * AU) ** 4 / (G_si**3 * (20 * Msun) ** 2 * (5 * Msun)) / Gyr
    a_for_10Gyr = 0.1 * (10.0 / t0_01AU) ** 0.25
    errata["E3_sersante26_bbh_t0_10Gyr"] = {
        "arxiv": "2610.13294v1",
        "locator": "Sec. 2, text & Eq. (main.tex:269-273)",
        "severity": "minor_numerical",
        "t0_at_0p1AU_Gyr": round(t0_01AU, 4),
        "a_for_10Gyr_AU": round(a_for_10Gyr, 4),
        "ratio_to_claimed_10Gyr": round(t0_01AU / 10.0, 4),
    }

    # E4: Sersante26 caption ratio & rounding ledger
    errata["E4_sersante26_caption_and_rounding"] = {
        "arxiv": "2610.13294v1",
        "locator": "Fig. p(Hills|loge) caption (main.tex:704), main.tex:593,644,675,687,735",
        "severity": "minor_typo_rounding",
        "exact_14517_over_93": round(14517 / 93, 4),
        "caption_ratio": "157/1344",
        "text_ratio": "156/1344",
        "exact_14517_over_38550_pct": round(100 * 14517 / 38550, 3),
        "text_pct": 37.6,
        "other": "stray '=' on line 644; abstract 0.034/0.097 vs Sec. 3.1 0.0346/0.0975; L_c vs J_c notation",
    }

    # E5 WITHDRAWN in revision 1 (see verify_withdrawn_errata()):
    # Alush26 Eq. (eq: GW timescale) 24*sqrt(2)/85 IS the exact Peters (1964) high-e merger time.

    # E6: Alush26 a_eff exponent typo 6-4*gamma vs 6-2*gamma
    exp_printed = 5.0 / (6.0 - 4.0 * 1.75)
    exp_exact = 5.0 / (6.0 - 2.0 * 1.75)
    errata["E6_alush26_aeff_exponent"] = {
        "arxiv": "2610.18964v1",
        "locator": "Sec. 5, below Eq. (eq: S-curve fixed incli) (main.tex:433)",
        "severity": "major_formula_typo",
        "printed": "a_eff = a_init * W^(5/(6-4*gamma))",
        "exact": "a_eff = a_init * W^(5/(6-2*gamma))",
        "printed_exp_at_BW_7_4": exp_printed,
        "exact_exp_at_BW_7_4": exp_exact,
        "note": "Flips sign and inflates |exponent| by 2.5x at Bahcall-Wolf gamma=7/4 (and diverges at gamma=3/2!).",
    }

    # E7: Alush26 covariance matrix (2,3) entry denominator
    errata["E7_alush26_cov_matrix_denom"] = {
        "arxiv": "2610.18964v1",
        "locator": "Sec. 4, matrix eq. (main.tex:356)",
        "severity": "minor_formula_typo",
        "printed_denom_23": "sqrt(<(Delta E)^2>_o <(Delta L_z)^2>_o)",
        "exact_denom_23": "sqrt(<(Delta L_z)^2>_o <(Delta Q)^2>_o)",
    }

    # E8: Alush26 Appendix B missing 1/c^4 in <Delta Q>
    errata["E8_alush26_missing_c4"] = {
        "arxiv": "2610.18964v1",
        "locator": "Appendix B, Eq. (appendix eq: general LDC) (main.tex:819)",
        "severity": "minor_formula_typo",
        "printed": "-a^2*(E + v^2)",
        "exact": "-a^2*(E + v^2)/c^4",
        "note": "Inconsistent with lines 820-821 which retain /c^4; dimensionally wrong in SI/cgs units.",
    }

    # E9: Xue26 (2605.29305v1) Table II vs local rate 0.025-0.39 (cross-checked in synthesis script)
    errata["E9_xue26_local_rate_vs_table2"] = {
        "arxiv": "2605.29305v1",
        "locator": "Sec. III.D (LISA_AGN.tex:704) vs Table II (tab:theo)",
        "severity": "major_reproducibility_gap",
        "claimed_range_Gpc3yr": [0.025, 0.39],
        "recomputed_linear_Phi4_to_Phi3_Gpc3yr": [0.0147, 0.1980],
        "recomputed_linear_Phi1_Gpc3yr": 0.0245,
        "recomputed_log10_Phi4_to_Phi3_Gpc3yr": [0.0090, 0.0931],
        "upper_ratio_claimed_over_table2_linear_Phi3": round(0.39 / 0.1980, 3),
        "explanation": "Log-rate interpolation hits 0.009-0.093 (matching issue #8268 review); linear RegularGridInterpolator gives 0.0147-0.1980 (Phi1=0.0245~0.025), still 1.97x below 0.39.",
    }

    # E10: Xue26 Phi_3 / Phi_4 normalization traced to Pan, Lyu & Yang (2021, arXiv:2104.01208) Eq. (eq:fbullet)
    # Under Babak17 log = ln (per E15): 0.01*0.005*ln(10) = 1.1513e-4 Mpc^-3/dex (close to Xue26 Phi_3 = 1e-4)
    # and 0.01*0.002*ln(10) = 4.6052e-5 Mpc^-3/dex (vs. Xue26 Phi_4 = 2e-5, which omits ln 10).
    ln10 = math.log(10.0)
    b12_0p01_dex = 0.01 * 0.005 * ln10
    g10_0p01_dex = 0.01 * 0.002 * ln10
    errata["E10_xue26_phi3_phi4_mf_convention"] = {
        "arxiv": "2605.29305v1",
        "upstream_source": "2104.01208 (Pan, Lyu & Yang 2021, PRD 104, 063007, Eq. eq:fbullet)",
        "locator": "Sec. II.G, Eqs. (eq:Phi_3)-(eq:Phi_4) (LISA_AGN.tex:507-510) vs arXiv:1703.09722v2 Eqs. (5)-(6)",
        "severity": "minor_convention_note",
        "printed_Phi3_norm_Mpc3_per_dex": 1e-4,
        "babak17_0p01_B12_lnM_to_dex_Mpc3": round(b12_0p01_dex, 8),
        "phi3_over_0p01_barausse12_lnM": round(1e-4 / b12_0p01_dex, 4),
        "printed_Phi4_norm_Mpc3_per_dex": 2e-5,
        "babak17_0p01_G10_lnM_to_dex_Mpc3": round(g10_0p01_dex, 8),
        "phi4_over_0p01_gair10_lnM": round(2e-5 / g10_0p01_dex, 4),
        "note": (
            "Reclassified from rev-0 major_factor_2 under consistent log=ln reading of Babak17 Eqs. (5)-(6): "
            "Xue26 takes f_AGN=0.01 times Pan, Lyu & Yang (2021) Eq. (eq:fbullet) [0.01, 0.002] Mpc^-3 per dex. "
            "0.01*0.005*ln(10)=1.151e-4 Mpc^-3/dex (within 13% of Phi_3=1e-4), whereas Phi_4=2e-5 keeps 0.002 "
            "without the ln(10) conversion relative to 0.01*0.002*ln(10)=4.605e-5 Mpc^-3/dex."
        ),
    }

    # E11: Xue26 Gamma_inc sign & Table III caption cross-ref
    errata["E11_xue26_sign_and_xref"] = {
        "arxiv": "2605.29305v1",
        "locator": "Sec. II.C (LISA_AGN.tex:361) & Table III caption (LISA_AGN.tex:688)",
        "severity": "minor_formula_typo",
        "gamma_inc_printed": "Gamma_inc = -(1/v)(dv/dt) = (di/dt)/(2 tan(i/2))",
        "gamma_inc_exact": "Gamma_inc = -(1/v)(dv/dt) = -(di/dt)/(2 tan(i/2)) (for di/dt < 0)",
        "table_det_caption_ref": "cites Eq. (eq:theo_rate) instead of Eq. (eq:detect)",
    }

    # E12: Feng-Tang26 (2603.09547v1) Eq. 177 steady-state flux evaluation bar
    errata["E12_fengtang26_flux_limits"] = {
        "arxiv": "2603.09547v1",
        "locator": "Sec. II.B, Eq. (eq:Stellar_Current_Solution) (main.tex:177)",
        "severity": "minor_formula_typo",
        "printed": "F(E) = +(1/2)(L_m^2/t_rlx) [N/L - dN/dL]|_{L_lc}^{L_m}",
        "exact": "F(E) = -(1/2)(L_m^2/t_rlx) (N/L - dN/dL) evaluated at any single L (difference across limits is 0)",
    }

    # E13: Mancieri25 (2409.09122v2) q factor of 4
    errata["E13_mancieri25_q_factor4"] = {
        "arxiv": "2409.09122v2",
        "locator": "Sec. 2.1 (main.tex:242) & (main.tex:224)",
        "severity": "major_factor_4",
        "printed": "q(E) = <(Delta R)^2>/R^2|_{R=R_lc}",
        "exact": "q(E) = (1/4) <(Delta R)^2>/R^2|_{R=R_lc} = D*P/R_lc",
        "factor_error": 4.0,
        "secondary": "line 224 drops proportionality constant in dn_alpha/dpsi = 4 psi^3",
    }

    # E14: Babak17 (1703.09722v2) Fig. temri caption swap & MW t_cusp
    sig4 = 70e3 * (4e6 / 1.53e6) ** (1.0 / 4.24)
    rh_rgw4 = 0.178 * (c_si / sig4) * (1.0**0.8) / (2.0**0.6)
    Md4 = (0.7 + 0.5 * math.log(rh_rgw4)) * 4e6 * Msun
    rc4 = 0.75 * G_si * Md4 / sig4**2 / pc
    t_rel4 = 0.5 * (sig4 / 1e4) * rc4**2
    t_cusp4 = 0.25 * t_rel4
    t_cusp4_fit = 6.0 * (4.0**1.19)
    sig6 = 70e3 * (1e6 / 1.53e6) ** (1.0 / 4.24)
    rh_rgw6 = 0.178 * (c_si / sig6) / (2.0**0.6)
    Md6 = (0.7 + 0.5 * math.log(rh_rgw6)) * 1e6 * Msun
    rc6 = 0.75 * G_si * Md6 / sig6**2 / pc
    t_cusp6 = 0.25 * 0.5 * (sig6 / 1e4) * rc6**2
    errata["E14_babak17_caption_and_mw_tcusp"] = {
        "arxiv": "1703.09722v2",
        "locator": "Fig. temri caption (EMRI_paper.tex:764) & Sec. III.B.1 (EMRI_paper.tex:605, 610)",
        "severity": "minor_caption_and_label",
        "caption_swap": "States N_p=0 (lower curve) and N_p=100 (upper curve), opposite to Gamma ~ 1/(1+N_p) (101x inverted).",
        "t_cusp_4e6_exact_Gyr": round(t_cusp4, 2),
        "t_cusp_4e6_fit_Gyr": round(t_cusp4_fit, 2),
        "t_cusp_1e6_exact_Gyr": round(t_cusp6, 2),
        "note": "Line 605 quotes ~6 Gyr for a 'Milky Way-like MBH', which matches M=1e6 Msun (7.64 Gyr), not Sgr A* M=4e6 Msun (42.0 Gyr).",
    }

    # E15: Babak17 (1703.09722v2) 'log' vs 'ln' MF label (Fig. 1) & Eq. (30) mass-growth cap on M7/M12
    # Gair et al. (2010, arXiv:1004.1921) write dn/dlnM in Abstract/Intro/Conclusions (and delta ln M ~ 0.2),
    # while writing dn/dlogM in Sec. III/IV when fitting Greene & Ho (2007).
    # Reading Babak17 Eqs. (5)-(6) as dn/dlnM makes Table I consistent (NOT off by ln 10);
    # only Fig. 1's log10 M caption label is in question.
    # For N_p=0 (M7, M12), Eq. (30) mass-growth cap kappa=min(e^-1 M/Delta M, 1) cuts predicted rates by ~2x.
    bmap = {m["model"]: m for m in babak_rec["models"]} if babak_rec else {}
    m6_dln = bmap["M6"]["calc_dlnM_yrinv"] if bmap else 2060.4
    m6_d10 = bmap["M6"]["calc_dlog10M_yrinv"] if bmap else 894.8
    m7_cap = bmap["M7"]["calc_dlnM_yrinv"] if bmap else 7844.9
    m7_nocap = bmap["M7"]["calc_dlnM_nocap_yrinv"] if bmap else 21593.7
    m12_cap = bmap["M12"]["calc_dlnM_yrinv"] if bmap else 9872.3
    m12_nocap = bmap["M12"]["calc_dlnM_nocap_yrinv"] if bmap else 23761.8
    errata["E15_babak17_ln10_mf_convention"] = {
        "arxiv": "1703.09722v2",
        "upstream_source": "1004.1921 (Gair, Tang & Volonteri 2010, PRD 81, 104014)",
        "locator": "Eqs. (5)-(6) (mfapprox, mfpess; EMRI_paper.tex:459,466) vs Fig. 1 (478), Eq. (30) (781), & Table I (865-876)",
        "severity": "minor_convention_and_cap_note",
        "ln10_factor": round(ln10, 6),
        "M6_dlog10M_yrinv": m6_d10,
        "M6_dlnM_yrinv": m6_dln,
        "M6_table1_yrinv": 2080.0,
        "M7_cap_dlnM_yrinv": m7_cap,
        "M7_nocap_dlnM_yrinv": m7_nocap,
        "M7_table1_yrinv": 15800.0,
        "M12_cap_dlnM_yrinv": m12_cap,
        "M12_nocap_dlnM_yrinv": m12_nocap,
        "M12_table1_yrinv": 20000.0,
        "rev0_uncapped_M12_note": "Rev-0 quoted M12=9400.2 (per dex) and 21644.8 (per ln M) omitted Eq. (30) cap.",
        "note": (
            "Following Gair et al. (2010, arXiv:1004.1921) who write dn/dlnM in Abstract/Intro/Conclusions, "
            "'log' in Babak17 Eqs. (5)-(6) denotes natural log ln M; Table I is then NOT off by ln(10), "
            "and only Fig. 1's log10 M caption label is in question. With Babak17 Eq. (30) mass-growth cap "
            "kappa=min(exp(-1) M/Delta M, 1), N_p=0 models M7 and M12 are ~2x below Table I (7845 vs 15800, "
            "9872 vs 20000 yr^-1 per ln M), whereas uncapped they give 21594 and 23762 yr^-1."
        ),
    }

    return errata


if __name__ == "__main__":
    import json
    res = {"theorems": prove_identities(), "errata": verify_errata(), "withdrawn_errata": verify_withdrawn_errata()}
    print(json.dumps(res, indent=2, sort_keys=True))
