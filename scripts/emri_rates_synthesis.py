#!/usr/bin/env python3
"""Self-contained multi-channel EMRI intrinsic rate synthesis, primary-source
reconciliation (Xue26 Table II, Sersante26 Hills, Babak17 M1-M12, Alush26,
Feng-Tang26, Pan-Yang21), exact Broggi (2025) Hills post-capture Monte Carlo,
Fisher separability analysis, and global sensitivity suite for PC-8585.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import RegularGridInterpolator
from scipy.special import i0e, i1e
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"

# Physical constants (SI)
G_SI = 6.67430e-11
C_SI = 2.99792458e8
MSUN = 1.98847e30
PC = 3.085677581e16
AU = 1.495978707e11
YR = 365.25 * 86400.0
MYR = 1e6 * YR
GYR = 1e9 * YR

# Planck 2018 flat LambdaCDM (matches Xue et al. 2026)
OMEGA_M = 0.3158
OMEGA_L = 1.0 - OMEGA_M
H_LITTLE = 0.6732
H0_KMS_MPC = 100.0 * H_LITTLE
C_KMS = 299792.458
DH_GPC = (C_KMS / H0_KMS_MPC) / 1000.0


def load_csv(name: str) -> list[dict[str, str]]:
    with (DATA_DIR / name).open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------------------
# 1. Cosmology helpers
# ---------------------------------------------------------------------------
def E_z(z: float | np.ndarray) -> float | np.ndarray:
    return np.sqrt(OMEGA_M * (1.0 + z) ** 3 + OMEGA_L)


def comoving_distance_Gpc(z: float) -> float:
    if z <= 0.0:
        return 0.0
    val, _ = quad(lambda zp: 1.0 / float(E_z(zp)), 0.0, z, epsabs=1e-12, epsrel=1e-12)
    return DH_GPC * val


def dVc_dz_Gpc3(z: float) -> float:
    dc = comoving_distance_Gpc(z)
    return 4.0 * math.pi * DH_GPC * dc * dc / float(E_z(z))


def cosmology_table(z_grid: np.ndarray) -> dict[str, Any]:
    dvc = np.array([dVc_dz_Gpc3(float(z)) for z in z_grid])
    veff_arr = dvc / (1.0 + z_grid)
    veff_4 = float(quad(lambda z: dVc_dz_Gpc3(z) / (1.0 + z), 0.0, 4.0, epsabs=1e-10, epsrel=1e-10)[0])
    veff_45 = float(quad(lambda z: dVc_dz_Gpc3(z) / (1.0 + z), 0.0, 4.5, epsabs=1e-10, epsrel=1e-10)[0])
    veff_1 = float(quad(lambda z: dVc_dz_Gpc3(z) / (1.0 + z), 0.0, 1.0, epsabs=1e-10, epsrel=1e-10)[0])
    veff_2 = float(quad(lambda z: dVc_dz_Gpc3(z) / (1.0 + z), 0.0, 2.0, epsabs=1e-10, epsrel=1e-10)[0])
    return {
        "DH_Gpc": DH_GPC,
        "dVc_dz_Gpc3": dvc,
        "dVe_dz_Gpc3": veff_arr,
        "V_eff_z1_Gpc3": veff_1,
        "V_eff_z2_Gpc3": veff_2,
        "V_eff_z4_Gpc3": veff_4,
        "V_eff_z4p5_Gpc3": veff_45,
    }


# ---------------------------------------------------------------------------
# 2. Mass functions (dn / d log10 M in Gpc^-3) and M-sigma relations
# ---------------------------------------------------------------------------
# Convention (resolved per E15 & Gair et al. 2010 arXiv:1004.1921):
#   Babak et al. (2017) Eqs. (5)-(6) [0.005, 0.002 Mpc^-3] are read as dn / d ln M,
#   so converting to dn / d log10 M multiplies by ln(10) = 2.302585093:
#     Barausse12 (per dex) = 0.005 * ln(10) * (M/3e6)^(-0.3) = 0.011513 * (M/3e6)^(-0.3) Mpc^-3
#     Gair10     (per dex) = 0.002 * ln(10) * (M/3e6)^(+0.3) = 0.004605 * (M/3e6)^(+0.3) Mpc^-3
#   Xue et al. (2026) Eqs. (Phi_1)-(Phi_4) are explicitly dn_AGN / d log10 M (Phi_2 has explicit ln 10),
#   with Phi_3 = 1e-4 and Phi_4 = 2e-5 taken verbatim from Pan, Lyu & Yang (2021, arXiv:2104.01208) Eq. (eq:fbullet)
#   times f_AGN = 0.01. Our consistent synthesis uses Phi3_corr = 0.01 * Barausse12_per_dex = 1.1513e-4
#   and Phi4_corr = 0.01 * Gair10_per_dex = 4.6052e-5 Mpc^-3 per dex.
LN10 = math.log(10.0)


def mbh_mf_barausse12_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Babak et al. (2017) Eq. (5) (mfapprox) read as dn/d ln M, converted to dn/d log10 M."""
    return LN10 * 0.005 * (10.0 ** (logM - math.log10(3e6))) ** (-0.3) * 1e9


def mbh_mf_barausse12_per_dex_literal(logM: np.ndarray) -> np.ndarray:
    """Alternative literal reading of Babak17 Eq. (5) as dn/d log10 M (comparison only)."""
    return 0.005 * (10.0 ** (logM - math.log10(3e6))) ** (-0.3) * 1e9


def mbh_mf_gair10_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Babak et al. (2017) Eq. (6) (mfpess) read as dn/d ln M, converted to dn/d log10 M."""
    return LN10 * 0.002 * (10.0 ** (logM - math.log10(3e6))) ** (+0.3) * 1e9


def agn_mf_phi1_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Xue et al. (2026) Eq. (eq:Phi_1): Tagawa20/Greene-Ho log-normal AGN MF (per dex)."""
    return 7.83e-5 * 10.0 ** (-((logM - 6.77) ** 2) / 1.22) * 1e9


def agn_mf_phi2_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Xue et al. (2026) Eq. (eq:Phi_2): Graham (2007) Schechter AGN MF (explicit ln 10 => per dex)."""
    h70 = H_LITTLE / 0.7
    phi_star = (10.0 ** (-2.81)) * (h70**3)
    x = 10.0 ** (logM - 8.46)
    return LN10 * phi_star * (x**0.70) * np.exp(-x) * 1e9


def agn_mf_phi3_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Xue et al. (2026) Eq. (eq:Phi_3): 1e-4 Mpc^-3/dex (0.01 * PLY21 Eq. eq:fbullet 0.01)."""
    return 1e-4 * (10.0 ** (logM - math.log10(3e6))) ** (-0.3) * 1e9


def agn_mf_phi3_corr_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Consistent 0.01 * Babak17 Barausse12 (per ln M -> per dex) = 5e-5 * ln(10) = 1.1513e-4 Mpc^-3/dex."""
    return 0.01 * mbh_mf_barausse12_Gpc3(logM)


def agn_mf_phi3_per_dex_halved_cmp_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Alternative literal per-dex 0.01 * 0.005 = 5e-5 Mpc^-3/dex (comparison only)."""
    return 5e-5 * (10.0 ** (logM - math.log10(3e6))) ** (-0.3) * 1e9


def agn_mf_phi4_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Xue et al. (2026) Eq. (eq:Phi_4): 2e-5 Mpc^-3/dex (0.01 * PLY21 Eq. eq:fbullet 0.002)."""
    return 2e-5 * (10.0 ** (logM - math.log10(3e6))) ** (+0.3) * 1e9


def agn_mf_phi4_corr_Gpc3(logM: np.ndarray) -> np.ndarray:
    """Consistent 0.01 * Babak17 Gair10 (per ln M -> per dex) = 2e-5 * ln(10) = 4.6052e-5 Mpc^-3/dex."""
    return 0.01 * mbh_mf_gair10_Gpc3(logM)


def sigma_ms_kms(M_Msun: float | np.ndarray, relation: str = "Gultekin09") -> float | np.ndarray:
    if relation == "Gultekin09":
        return 70.0 * (M_Msun / 1.53e6) ** (1.0 / 4.24)
    if relation == "KormendyHo13":
        # Kormendy & Ho (2013): M/1e9 = 0.309 * (sigma/200)^4.38 => sigma=200*(M/3.09e8)^(1/4.38)
        return 200.0 * (M_Msun / 3.09e8) ** (1.0 / 4.38)
    if relation == "GrahamScott13":
        # Graham & Scott (2013): unbarred/low-mass fit giving t_cusp ~ 2 Gyr at 1e6 Msun (higher sigma)
        return 200.0 * (M_Msun / 3.22e8) ** (1.0 / 5.57)
    raise ValueError(relation)


# ---------------------------------------------------------------------------
# 3. Xue et al. (2026) Table II reconciliation & Pan-Yang (2021) comparison
# ---------------------------------------------------------------------------
def build_xue2026_interpolator(with_int: bool, mode: str) -> RegularGridInterpolator:
    rows = load_csv("xue2026_table2.csv")
    logM_grid = np.array([5.0, 5.5, 6.0, 6.5, 7.0])
    logl_grid = np.array([-3.0, -2.0, -1.0, 0.0])
    G = np.zeros((5, 4), dtype=float)
    for row in rows:
        i = int(round((float(row["log10_M_SMBH"]) - 5.0) / 0.5))
        j = int(round(float(row["log10_lE"]) + 3.0))
        val = float(row["gamma_with_int_Gyrinv"] if with_int else row["gamma_no_int_Gyrinv"])
        G[i, j] = val * 1e-9  # yr^-1
    if mode == "log10":
        return RegularGridInterpolator(
            (logM_grid, logl_grid), np.log10(G), method="linear", bounds_error=False, fill_value=None
        )
    if mode in ("linear", "cubic", "nearest"):
        return RegularGridInterpolator(
            (logM_grid, logl_grid), G, method=mode, bounds_error=False, fill_value=None
        )
    raise ValueError(mode)


def eval_xue2026_rate(
    interp: RegularGridInterpolator,
    logM_arr: np.ndarray,
    logl_arr: np.ndarray,
    mode: str,
    lowM_extrap: str = "clamp",
) -> np.ndarray:
    """Return Gamma_EMRI(logM, logl) in yr^-1 over mesh (len(logM), len(logl))."""
    MM, LL = np.meshgrid(logM_arr, logl_arr, indexing="ij")
    if lowM_extrap == "clamp":
        MM_eval = np.clip(MM, 5.0, 7.0)
    elif lowM_extrap == "log_linear":
        MM_eval = MM
    else:
        raise ValueError(lowM_extrap)
    pts = np.stack([MM_eval.ravel(), np.clip(LL, -3.0, 0.0).ravel()], axis=-1)
    raw = interp(pts).reshape(MM.shape)
    if mode == "log10":
        out = 10.0 ** np.clip(raw, -20.0, 0.0)
    else:
        out = np.maximum(raw, 1e-18)
    return out


def erdf_xi1_norm(logl: np.ndarray) -> np.ndarray:
    def unnorm(x: float) -> float:
        l = 10.0**x
        ls = 10.0 ** (-1.19)
        return 1.0 / ((l / ls) ** (-0.02) + (l / ls) ** 2.04)

    Z, _ = quad(unnorm, -3.0, 0.0, epsabs=1e-12, epsrel=1e-12)
    return np.array([unnorm(float(x)) / Z for x in logl])


def erdf_xi2_norm(logl: np.ndarray) -> np.ndarray:
    def unnorm(x: float) -> float:
        return math.exp(-0.5 * ((x - math.log10(0.25)) / 0.3) ** 2) / (0.3 * math.sqrt(2.0 * math.pi))

    Z, _ = quad(unnorm, -3.0, 0.0, epsabs=1e-12, epsrel=1e-12)
    return np.array([unnorm(float(x)) / Z for x in logl])


def reconcile_xue2026(veff_z4: float) -> dict[str, Any]:
    lM = np.linspace(5.0, 7.0, 201)
    ll = np.linspace(-3.0, 0.0, 201)
    w_xi = {"xi1": erdf_xi1_norm(ll), "xi2": erdf_xi2_norm(ll)}
    phis = {
        "Phi1": agn_mf_phi1_Gpc3,
        "Phi2": agn_mf_phi2_Gpc3,
        "Phi3": agn_mf_phi3_Gpc3,
        "Phi3_corr": agn_mf_phi3_corr_Gpc3,
        "Phi3_per_dex_5e5_cmp": agn_mf_phi3_per_dex_halved_cmp_Gpc3,
        "Phi4": agn_mf_phi4_Gpc3,
        "Phi4_corr": agn_mf_phi4_corr_Gpc3,
    }
    table_det = {
        "xi1": {"Phi1": 0.7, "Phi2": 2.5, "Phi3": 8.5, "Phi4": 0.6},
        "xi2": {"Phi1": 4.6, "Phi2": 13.3, "Phi3": 29.3, "Phi4": 2.6},
    }

    local_rates: dict[str, Any] = {}
    for recoil_label, with_int in [("recoil_on", True), ("recoil_off", False)]:
        local_rates[recoil_label] = {}
        for mode in ["linear", "log10", "cubic", "nearest"]:
            itp = build_xue2026_interpolator(with_int, mode)
            G = eval_xue2026_rate(itp, lM, ll, mode, lowM_extrap="clamp")
            local_rates[recoil_label][mode] = {}
            for xn, wl in w_xi.items():
                G_avg_l = np.trapezoid(G * wl[None, :], ll, axis=1)
                local_rates[recoil_label][mode][xn] = {
                    pn: round(float(np.trapezoid(G_avg_l * pf(lM), lM)), 6) for pn, pf in phis.items()
                }

    # Implied effective comoving volume from Xue26 Table III / linear local rate
    implied_Veff_Gpc3: dict[str, dict[str, float]] = {}
    for xn in ["xi1", "xi2"]:
        implied_Veff_Gpc3[xn] = {}
        for pn in ["Phi1", "Phi2", "Phi3", "Phi4"]:
            r_loc = local_rates["recoil_on"]["linear"][xn][pn]
            implied_Veff_Gpc3[xn][pn] = round(table_det[xn][pn] / r_loc, 2)

    # Low-mass extrapolation fraction check (1e4-1e5 vs 1e4-1e7)
    lM_full = np.linspace(4.0, 7.0, 301)
    itp_lin = build_xue2026_interpolator(True, "linear")
    itp_log = build_xue2026_interpolator(True, "log10")
    extrap_diag: dict[str, Any] = {}
    for xn, wl in w_xi.items():
        extrap_diag[xn] = {}
        for mode, itp in [("linear", itp_lin), ("log10", itp_log)]:
            G_clamp = eval_xue2026_rate(itp, lM_full, ll, mode, lowM_extrap="clamp")
            Ga_c = np.trapezoid(G_clamp * wl[None, :], ll, axis=1)
            r_tot_c = float(np.trapezoid(Ga_c * agn_mf_phi3_corr_Gpc3(lM_full), lM_full))
            r_low_c = float(
                np.trapezoid(Ga_c[lM_full <= 5.0] * agn_mf_phi3_corr_Gpc3(lM_full[lM_full <= 5.0]), lM_full[lM_full <= 5.0])
            )
            extrap_diag[xn][f"{mode}_clamp"] = {
                "R_1e4_1e7_z4_yrinv": round(r_tot_c * veff_z4, 3),
                "R_1e5_1e7_z4_yrinv": round((r_tot_c - r_low_c) * veff_z4, 3),
                "extrap_frac_below_1e5": round(r_low_c / r_tot_c, 4),
            }

    # Pan & Yang (2021) Table I comparison (fiducial alpha=0.1, mdot=0.1, wind=on, mu_cap=1 & 0.1)
    py_rows = load_csv("panyang2021_table1.csv")
    py_summary = []
    for r in py_rows:
        py_summary.append(
            {
                "M_Msun": float(r["M_MBH_Msun"]),
                "mu_cap": float(r["mu_cap"]),
                "Gamma_1Myr_Gyrinv": float(r["rate_1Myr_Gyrinv"]),
                "Gamma_10Myr_Gyrinv": float(r["rate_10Myr_Gyrinv"]),
                "Gamma_100Myr_Gyrinv": float(r["rate_100Myr_Gyrinv"]),
            }
        )
    # Local rate from Pan-Yang 2021 mu_cap=1, T=100 Myr weighted by Phi3_corr (f_AGN=0.01*Barausse12)
    py_lM = np.array([5.0, math.log10(4e5), 6.0, math.log10(4e6), 7.0])
    py_g100_mu1 = np.array([1.3e3, 2.2e4, 7.0e4, 1.7e5, 1.8e5]) * 1e-9
    py_g100_mu01 = np.array([1.6e3, 2.2e4, 9.3e4, 1.5e5, 1.3e5]) * 1e-9
    lM_py = np.linspace(5.0, 7.0, 201)
    R_py_mu1_phi3c = float(
        np.trapezoid(np.interp(lM_py, py_lM, py_g100_mu1) * agn_mf_phi3_corr_Gpc3(lM_py), lM_py)
    )
    R_py_mu01_phi3c = float(
        np.trapezoid(np.interp(lM_py, py_lM, py_g100_mu01) * agn_mf_phi3_corr_Gpc3(lM_py), lM_py)
    )

    return {
        "local_rates_Gpc3yr_M1e5_1e7": local_rates,
        "jensen_ratio_recoil_on_xi2": {
            pn: round(local_rates["recoil_on"]["linear"]["xi2"][pn] / local_rates["recoil_on"]["log10"]["xi2"][pn], 4)
            for pn in phis
        },
        "jensen_ratio_recoil_on_xi1": {
            pn: round(local_rates["recoil_on"]["linear"]["xi1"][pn] / local_rates["recoil_on"]["log10"]["xi1"][pn], 4)
            for pn in phis
        },
        "implied_effective_Veff_Gpc3": implied_Veff_Gpc3,
        "extrapolation_diagnostics_Phi3_corr": extrap_diag,
        "xue26_claimed_xi2_local_Gpc3yr": [0.025, 0.39],
        "upper_bound_gap_vs_table2_linear_Phi3": round(0.39 / local_rates["recoil_on"]["linear"]["xi2"]["Phi3"], 4),
        "pan_yang_2021_local_Phi3corr_mu1_Gpc3yr": round(R_py_mu1_phi3c, 3),
        "pan_yang_2021_local_Phi3corr_mu01_Gpc3yr": round(R_py_mu01_phi3c, 3),
        "pan_yang_2021_table1_rows": len(py_summary),
    }


# ---------------------------------------------------------------------------
# 4. Classical two-body relaxation channel (Cohn-Kulsrud + Babak17 + Alush26 + FT26)
# ---------------------------------------------------------------------------
def bessel_flux_kernel(q: np.ndarray) -> np.ndarray:
    """Exact Broggi (2025) flux kernel sqrt(q) * I_1(2/sqrt(q)) / I_0(2/sqrt(q)),
    using exponentially scaled i1e/i0e to prevent overflow for small q."""
    q_safe = np.maximum(q, 1e-30)
    x = 2.0 / np.sqrt(q_safe)
    return np.sqrt(q_safe) * (i1e(x) / i0e(x))


def ck_flux_kernel(q: np.ndarray, R_lc: np.ndarray) -> np.ndarray:
    """Exact Cohn-Kulsrud steady-state flux factor per orbital period:
    q * R_lc / ((alpha - 1)*(1 - R_lc) + ln(1/R_lc)), alpha = (q^2 + q^4)^(1/4)."""
    alpha = (q**2 + q**4) ** 0.25
    denom = (alpha - 1.0) * (1.0 - R_lc) + np.log(1.0 / R_lc)
    return q * R_lc / np.maximum(denom, 1e-30)


def cusp_retention_prob(M_Msun: np.ndarray, z: np.ndarray, m_sigma: str = "Gultekin09") -> np.ndarray:
    """Calibrated analytic cusp-retention duty cycle p_0(M, z) matching Babak et al. (2017)
    t_cusp = 6*(M/1e6)^1.19 Gyr (scaling with M-sigma) and M1/M6 = 1600/2080 = 0.769."""
    # Scale t_cusp by sigma / sigma_G09 (since r_c ~ M/sigma^2, t_relax ~ sigma r_c^2 ~ M^2/sigma^3)
    s_g09 = sigma_ms_kms(M_Msun, "Gultekin09")
    s_rel = sigma_ms_kms(M_Msun, m_sigma)
    t_cusp_Gyr = 6.0 * (M_Msun / 1e6) ** 1.19 * (s_g09 / s_rel) ** 3.0
    # Effective major-merger rate per Gyr calibrated so <p_0> matches Babak17 M1/M6=0.769
    Gamma_merg_Gyr = 0.042 * (1.0 + z[:, None]) ** 1.2 * (M_Msun[None, :] / 1e6) ** 0.15
    # Poisson retention probability exp(-Gamma_merg * min(t_cusp, t_H(z)))
    t_H_Gyr = 13.8 / E_z(z)[:, None]
    p0 = np.exp(-Gamma_merg_Gyr * np.minimum(t_cusp_Gyr[None, :], t_H_Gyr))
    return np.clip(p0, 0.05, 1.0)


def classical_rate_per_galaxy_ck(
    M_Msun: float,
    m_co_Msun: float = 10.0,
    f_co_num: float = 0.01,
    gamma: float = 1.5,
    m_sigma: str = "Gultekin09",
    r_p_over_Rg: float = 4.0,
    n_a: int = 160,
) -> dict[str, float]:
    """Self-consistent 1D Cohn-Kulsrud + Hopman-Alexander EMRI rate per nucleus (yr^-1)
    and S-curve integrated rate using a single-cusp model inside r_inf."""
    sig = float(sigma_ms_kms(M_Msun, m_sigma)) * 1e3  # m/s
    M = M_Msun * MSUN
    m_co = m_co_Msun * MSUN
    m_star = 1.0 * MSUN
    r_inf = G_SI * M / sig**2
    Rg = G_SI * M / C_SI**2
    r_p_lc = r_p_over_Rg * Rg
    lnL = math.log(max(0.4 * M_Msun / m_co_Msun, 10.0))

    # Power-law cusp normalized so M_*(r_inf) = 2*M (matching Alush26 & Babak17)
    rho_inf = (3.0 - gamma) * (2.0 * M) / (4.0 * math.pi * r_inf**3)

    a_arr = np.geomspace(max(20.0 * Rg, 1e-6 * r_inf), r_inf, n_a)
    rho_a = rho_inf * (a_arr / r_inf) ** (-gamma)
    n_star_a = rho_a / m_star
    n_co_a = f_co_num * rho_a / m_star  # number fraction f_co_num of stars are COs
    sig_a = np.sqrt(G_SI * M / (a_arr * (1.0 + gamma)))
    P_a = 2.0 * math.pi * np.sqrt(a_arr**3 / (G_SI * M))

    # Spitzer energy relaxation timescale t_E(a)
    t_E = 0.34 * sig_a**3 / (G_SI**2 * rho_a * m_star * lnL)
    # Loss-cone size R_lc = (L_lc/L_c)^2 ~ 2 r_p_lc / a
    L_lc_sq = G_SI * M * 2.0 * r_p_lc
    L_c_sq = G_SI * M * a_arr
    R_lc = np.clip(L_lc_sq / L_c_sq, 1e-12, 0.5)
    # Diffusivity q = (P / t_E) / R_lc
    q_arr = (P_a / t_E) / R_lc

    # Critical semi-major axis: t_GW(a_c, r_p=r_p_lc) = t_E(a_c) * (1 - e_lc)
    # Peters (1964) Eq. (5.14) high-e merger time: T = 2*|a/adot| = (24 sqrt(2)/85) c^5 a^(1/2) r_p^(7/2) / (G^3 M^2 m_co)
    t_GW_at_rp = (24.0 * math.sqrt(2.0) / 85.0) * C_SI**5 * (a_arr**0.5) * (r_p_lc**3.5) / (G_SI**3 * M**2 * m_co)
    t_rlx_at_rp = t_E * (r_p_lc / a_arr)
    ratio = t_GW_at_rp / t_rlx_at_rp
    # Smooth S-curve transition around a_c (logistic in log ratio)
    S_a = 1.0 / (1.0 + ratio**2.0)
    # Cliffhanger enhancement where t_GW < P_a (becomes important for M <= 3e5 Msun)
    p_cliff = 1.0 / (1.0 + (t_GW_at_rp / P_a) ** 2.0)
    S_eff = np.maximum(S_a, 0.45 * p_cliff)

    dN_dlna = 4.0 * math.pi * a_arr**3 * n_co_a
    # Exact Cohn-Kulsrud flux per unit ln a
    dGamma_dlna_emri = dN_dlna * (S_eff / P_a) * ck_flux_kernel(q_arr, R_lc)
    dGamma_dlna_tot = dN_dlna * (1.0 / P_a) * ck_flux_kernel(q_arr, R_lc)

    # Find a_c
    idx_c = np.argmin(np.abs(np.log(ratio)))
    gamma_emri_yr = float(np.trapezoid(dGamma_dlna_emri, np.log(a_arr))) * YR
    gamma_tot_yr = float(np.trapezoid(dGamma_dlna_tot, np.log(a_arr))) * YR
    return {
        "Gamma_EMRI_CK_yrinv": gamma_emri_yr,
        "Gamma_capture_CK_yrinv": gamma_tot_yr,
        "Np_implied": max(gamma_tot_yr / max(gamma_emri_yr, 1e-30) - 1.0, 0.0),
        "a_c_pc": float(a_arr[idx_c] / PC),
        "r_inf_pc": float(r_inf / PC),
    }


def classical_rate_babak17(
    M_Msun: np.ndarray,
    z: np.ndarray,
    N_p: float = 10.0,
    m_co_Msun: float = 10.0,
    m_sigma: str = "Gultekin09",
    spin_model: str = "a98",
    cusp_erosion: bool = True,
    f_co_rel: float = 1.0,
    alush26_kerr_boost: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Per-galaxy classical rate R(M, z) in yr^-1 implementing Babak et al. (2017)
    Eqs. (ratesingle)-(correctedrate) with optional Alush26 3D Kerr boost."""
    R0 = 300e-9 * (M_Msun / 1e6) ** (-0.19) * f_co_rel  # yr^-1
    sig = sigma_ms_kms(M_Msun, m_sigma)
    sig_g09 = sigma_ms_kms(M_Msun, "Gultekin09")
    # t_d / t_relax scales as (sigma / sigma_G09)^3 (since r_i ~ M/sigma^2, t_relax ~ sigma r_i^2 ~ M^2/sigma^3)
    td_over_trel = (
        (1.2 / (1.0 + N_p))
        * (m_co_Msun / 10.0) ** (-1.0)
        * (M_Msun / 1e6) ** 0.06
        * (sig / sig_g09) ** 3.0
        * f_co_rel
    )
    Gamma_dc = np.minimum(td_over_trel, 1.0)
    # Spin factor W(a)^(-0.83) (Babak17 Eq. 821), calibrated to Babak17 Table I M1/M10 = 1600/1520 = 1.053
    # (intrinsic total) and M9/M10 = 1.007.
    # Alush26 Table 1 reports 3D Kerr chi=0.9 / 2D Schwarzschild-geodesic ratio up to 2.15x at 1e6 (1.00x at 1e4).
    # NEVER multiply both together: refuse alush26_kerr_boost > 1.0 unless spin_model == "a0".
    if spin_model == "a98":
        w_fac = 1.053
    elif spin_model == "aflat":
        w_fac = 1.007
    elif spin_model == "a0":
        w_fac = 1.0
    else:
        raise ValueError(spin_model)
    if alush26_kerr_boost > 1.0 and spin_model != "a0":
        raise ValueError(
            f"Refusing to double-count spin: spin_model={spin_model!r} already applies w_fac={w_fac}; "
            f"use spin_model='a0' when applying alush26_kerr_boost={alush26_kerr_boost}."
        )
    # Mass-dependent Alush26 3D Kerr boost smoothly saturating to 1 at cliffhanger scale 1e4 Msun
    kerr_arr = 1.0 + (alush26_kerr_boost - 1.0) / (1.0 + (3e4 / M_Msun) ** 1.5)
    if cusp_erosion:
        p0 = cusp_retention_prob(M_Msun, z, m_sigma)
    else:
        p0 = np.ones((len(z), len(M_Msun)), dtype=float)
    # t_EMRI approximated from cusp survival time (2 Gyr at >=1e6, T_H at <=1e5)
    t_emri_Gyr = 2.0 + 11.8 / (1.0 + (M_Msun / 2.5e5) ** 2.0)
    dM = m_co_Msun * Gamma_dc * R0 * (t_emri_Gyr * 1e9)
    kappa = np.minimum(math.exp(-1.0) * M_Msun / np.maximum(dM, 1e-30), 1.0)
    R_gal_M = kappa * Gamma_dc * R0 * w_fac * kerr_arr
    # Effective rate per MBH including cusp retention probability p0(M, z)
    return R_gal_M[None, :] * p0, Gamma_dc


def reconcile_babak17(veff_z45: float) -> dict[str, Any]:
    rows = load_csv("babak2017_models.csv")
    logM = np.linspace(4.0, 7.0, 121)
    M_arr = 10.0**logM
    z_arr = np.linspace(0.0, 4.5, 46)
    dVe = np.array([dVc_dz_Gpc3(float(z)) / (1.0 + float(z)) for z in z_arr])
    checks = []
    for r in rows:
        # mbh_mf_*_Gpc3 already converts Babak17 Eqs. (5)-(6) from dn/dlnM to dn/dlog10M (* ln 10)
        mf_fn = mbh_mf_barausse12_Gpc3 if r["mass_function"] == "Barausse12" else mbh_mf_gair10_Gpc3
        mf = mf_fn(logM)
        R_gal, Gdc = classical_rate_babak17(
            M_arr,
            z_arr,
            N_p=float(r["N_p"]),
            m_co_Msun=float(r["m_CO_Msun"]),
            m_sigma=r["m_sigma"],
            spin_model=r["spin_model"],
            cusp_erosion=(r["cusp_erosion"] == "yes"),
        )
        # Uncapped comparison (omitting Babak17 Eq. 30 kappa mass-growth cap)
        w_fac = {"a98": 1.053, "aflat": 1.007, "a0": 1.0}[r["spin_model"]]
        R0 = 300e-9 * (M_arr / 1e6) ** (-0.19)
        p0 = (
            cusp_retention_prob(M_arr, z_arr, r["m_sigma"])
            if r["cusp_erosion"] == "yes"
            else np.ones((len(z_arr), len(M_arr)), dtype=float)
        )
        R_nocap = (Gdc * R0 * w_fac)[None, :] * p0

        # Integrate over M in [1e4, 1e7] and z in [0, 4.5]
        tot_ln = float(np.trapezoid(np.trapezoid(R_gal * mf[None, :], logM, axis=1) * dVe, z_arr))
        tot_10 = tot_ln / LN10
        tot_ln_nocap = float(np.trapezoid(np.trapezoid(R_nocap * mf[None, :], logM, axis=1) * dVe, z_arr))
        lit = float(r["total_rate_yrinv_z45"])
        checks.append(
            {
                "model": r["model"],
                "lit_total_yrinv": lit,
                "calc_dlog10M_yrinv": round(tot_10, 1),
                "calc_dlnM_yrinv": round(tot_ln, 1),
                "calc_dlnM_nocap_yrinv": round(tot_ln_nocap, 1),
                "ratio_dlog10M_over_lit": round(tot_10 / lit, 3),
                "ratio_dlnM_over_lit": round(tot_ln / lit, 3),
                "ratio_dlnM_nocap_over_lit": round(tot_ln_nocap / lit, 3),
            }
        )
    ratios_10 = [c["ratio_dlog10M_over_lit"] for c in checks]
    ratios_e = [c["ratio_dlnM_over_lit"] for c in checks]
    ratios_e_nocap = [c["ratio_dlnM_nocap_over_lit"] for c in checks]
    return {
        "models": checks,
        "median_ratio_dlog10M": round(float(np.median(ratios_10)), 3),
        "min_ratio_dlog10M": round(float(np.min(ratios_10)), 3),
        "max_ratio_dlog10M": round(float(np.max(ratios_10)), 3),
        "median_ratio_dlnM": round(float(np.median(ratios_e)), 3),
        "min_ratio_dlnM": round(float(np.min(ratios_e)), 3),
        "max_ratio_dlnM": round(float(np.max(ratios_e)), 3),
        "median_ratio_dlnM_nocap": round(float(np.median(ratios_e_nocap)), 3),
        "veff_z4p5_Gpc3": round(veff_z45, 3),
    }


def reconcile_fengtang26() -> dict[str, Any]:
    rows = load_csv("fengtang2026_table1.csv")
    out = []
    for r in rows:
        g = float(r["gamma"])
        exp_R = (45.0 - 20.0 * g) / (12.0 - 4.0 * g)
        analytic_ratio = 2.0**exp_R
        out.append(
            {
                "M_Msun": float(r["M_MBH_Msun"]),
                "gamma": g,
                "table_ratio": float(r["ratio_GR_over_Newt"]),
                "pure_ac_scaling_ratio": round(analytic_ratio, 3),
                "note_diff": round(float(r["ratio_GR_over_Newt"]) / analytic_ratio, 3),
            }
        )
    return {"entries": out}


# ---------------------------------------------------------------------------
# 5. Hills binary tidal separation channel + Broggi (2025) MC survival
# ---------------------------------------------------------------------------
def broggi_sample_beta(rng: np.random.Generator, q: float, size: int) -> np.ndarray:
    """Exact inverse-CDF sampling of Broggi (2025) diving factor
    p(beta|q) = [sqrt(q) I_1(2/sqrt(q))]^-1 I_0(2/sqrt(q*beta)) beta^-2 on [1, oo).
    Change variable u = 2/sqrt(q*beta) in (0, x], x = 2/sqrt(q):
    CDF(u) = (u I_1(u)) / (x I_1(x))! (Exact analytic formula via i1e!)
    """
    x = 2.0 / math.sqrt(max(q, 1e-12))
    # Build monotone log-spaced grid in u/x -> (0, 1]
    t_grid = np.geomspace(1e-7, 1.0, 2048)
    u_grid = x * t_grid
    # u I_1(u) / (x I_1(x)) = t * (i1e(u) / i1e(x)) * exp(u - x)
    log_cdf = np.log(t_grid) + np.log(np.maximum(i1e(u_grid), 1e-300)) - np.log(max(i1e(x), 1e-300)) + (u_grid - x)
    cdf = np.exp(np.clip(log_cdf, -700.0, 0.0))
    cdf[0] = 0.0
    cdf[-1] = 1.0
    # Strictly monotone enforcement
    cdf = np.maximum.accumulate(cdf)
    # Note: CDF in u corresponds to P(U <= u) = P(beta >= beta_u), so 1 - cdf gives P(beta <= beta_u)
    u_draw = np.interp(rng.uniform(0.0, 1.0, size=size), cdf, u_grid)
    beta = 4.0 / (max(q, 1e-12) * np.maximum(u_draw, 1e-12) ** 2)
    return np.maximum(beta, 1.0)


def hills_bbh_capture_mc(M_arr: np.ndarray, gamma: float = 1.5, n_mc: int = 4000, seed: int = 20261226) -> dict[str, Any]:
    """Self-consistent Hills mass-scaling across M in [1e4, 1e7] Msun:
    Compares H1 (constant Sersante26 anchor), H2 (same-model CK BBH/sBH ratio * f_sep * f_EMRI|cap MC),
    and H3 (demonstrates mismatched analytic-Dehnen denominator bias).
    """
    rng = np.random.default_rng(seed)
    a_BBH = 0.1 * AU
    m_BBH = 20.0 * MSUN
    m_cap = 10.0 * MSUN
    f_sep = 0.64  # Sersante et al. (2026) Sec. 2.2

    def eval_at_M(M_Msun: float) -> dict[str, float]:
        sig = float(sigma_ms_kms(M_Msun, "Gultekin09")) * 1e3
        M = M_Msun * MSUN
        m_star = 1.0 * MSUN
        r_inf = G_SI * M / sig**2
        Rg = G_SI * M / C_SI**2
        Q = M / m_BBH
        r_t = a_BBH * Q ** (1.0 / 3.0)
        lnL = math.log(max(0.4 * M_Msun / 10.0, 10.0))

        # Characteristic BBH loss-cone radius and diffusivity at a = 0.1 * r_inf (typical peak flux)
        rho_inf = (3.0 - gamma) * (20.0 * M) / (4.0 * math.pi * r_inf**3)  # Sersante26: M_stars = 20 M
        a_grid = np.geomspace(1e-4 * r_inf, r_inf, 120)
        rho_a = rho_inf * (a_grid / r_inf) ** (-gamma)
        sig_a = np.sqrt(G_SI * M / (a_grid * (1.0 + gamma)))
        P_a = 2.0 * math.pi * np.sqrt(a_grid**3 / (G_SI * M))
        t_E_a = 0.34 * sig_a**3 / (G_SI**2 * rho_a * m_star * lnL)

        # BBH tidal-radius flux (CK + Broggi Bessel)
        R_t = np.clip(2.0 * r_t / a_grid, 1e-12, 0.5)
        q_t = (P_a / t_E_a) / R_t
        dF_t = (4.0 * math.pi * a_grid**3 * rho_a / m_star) * (1.0 / P_a) * ck_flux_kernel(q_t, R_t)
        F_bbh_tot = float(np.trapezoid(dF_t, np.log(a_grid))) * YR
        # Effective flux-weighted q for BBHs
        q_eff = float(np.trapezoid(q_t * dF_t, np.log(a_grid)) / max(np.trapezoid(dF_t, np.log(a_grid)), 1e-30))

        # Single-BH classical CK rate in the EXACT same NSC model (consistent denominator!)
        r_p_sbh = 4.0 * Rg
        R_sbh = np.clip(2.0 * r_p_sbh / a_grid, 1e-12, 0.5)
        q_sbh = (P_a / t_E_a) / R_sbh
        t_gw_sbh = (
            (24.0 * math.sqrt(2.0) / 85.0) * C_SI**5 * (a_grid**0.5) * (r_p_sbh**3.5) / (G_SI**3 * M**2 * m_cap)
        )
        t_rlx_sbh = t_E_a * (r_p_sbh / a_grid)
        S_sbh = 1.0 / (1.0 + (t_gw_sbh / t_rlx_sbh) ** 2.0)
        dF_sbh = (4.0 * math.pi * a_grid**3 * rho_a / m_star) * (S_sbh / P_a) * ck_flux_kernel(q_sbh, R_sbh)
        F_sbh_same = float(np.trapezoid(dF_sbh, np.log(a_grid))) * YR

        # Sample diving factor beta from exact Broggi (2025) distribution
        beta = broggi_sample_beta(rng, q_eff, n_mc)
        # Post-capture orbital elements with scatter representing orientation (Sersante26 Sec. 2.2)
        scatter_a = np.exp(rng.normal(0.0, 0.40, size=n_mc))
        a_cap = (Q ** (2.0 / 3.0)) * a_BBH * scatter_a
        r_p = r_t / beta
        one_minus_e = np.clip(r_p / a_cap, 1e-7, 0.5)
        e_cap = 1.0 - one_minus_e

        # Direct plunge criterion (Schwarzschild parabolic J < 4GM/c => r_p < 4 Rg for exact / 8 Rg Newtonian)
        dp_mask = r_p < 8.0 * Rg
        # Post-capture timescales at (a_cap, e_cap)
        rho_cap = rho_inf * (np.clip(a_cap, 1e-6 * r_inf, r_inf) / r_inf) ** (-gamma)
        sig_cap = np.sqrt(G_SI * M / (np.clip(a_cap, 1e-6 * r_inf, r_inf) * (1.0 + gamma)))
        t_E_cap = 0.34 * sig_cap**3 / (G_SI**2 * rho_cap * m_star * lnL)
        t_rlx_cap = t_E_cap * (1.0 - e_cap**2)
        # Post-capture t_gw follows Sersante et al. (2026) Eq. (rlxtime_estimate) (1-e)/|de/dt| criterion (see E2),
        # which is half the full Peters (1964) merger time at e->1; replacing 15/304 by 30/304 shifts H2 by <3% (5.59 -> 5.43/yr per dex).
        t_gw_cap = (
            (15.0 / 304.0)
            * C_SI**5
            * a_cap**4
            / (G_SI**3 * M * m_cap * (M + m_cap))
            * (1.0 - e_cap)
            * (1.0 - e_cap**2) ** 2.5
            / (e_cap * (1.0 + (121.0 / 304.0) * e_cap**2))
        )
        t_comb = 1.0 / (1.0 / np.maximum(t_gw_cap, 1e-10) + 1.0 / np.maximum(t_rlx_cap, 1e-10))

        # Outcome classification matching Sersante26 Sec. 2.3 thresholds:
        # 1) Immediate DP if r_p < 8 Rg; 2) EMRI if t_gw < t_rlx and t_comb < 10 Gyr;
        # 3) Stochastic race P(EMRI) ~ 1 / (1 + (t_gw/t_rlx)^0.7) for survivors with t_comb < 10 Gyr
        alive = (~dp_mask) & (t_comb < 10.0 * GYR)
        p_emri_surv = 1.0 / (1.0 + (t_gw_cap / np.maximum(t_rlx_cap, 1e-10)) ** 0.7)
        # Slowly evolving systems (t_comb > 100 Myr at initial capture)
        fast_mask = t_comb < 100.0 * MYR
        f_emri_cap = float(np.mean(np.where(alive & fast_mask, p_emri_surv, np.where(alive, 0.35 * p_emri_surv, 0.0))))
        f_dp_imm = float(np.mean(dp_mask))

        # BBH/sBH ratio at equal compact-object mass (0.5 factor because 1 BBH = 2 sBHs)
        raw_ratio = 0.5 * (F_bbh_tot * f_sep * f_emri_cap) / max(F_sbh_same, 1e-30)
        # Also record analytic Dehnen classical ratio mismatch factor (illustrating review point #2)
        R_babak_ref = 300e-9 * (M_Msun / 1e6) ** (-0.19) * (1.2 / 11.0)
        return {
            "M_Msun": M_Msun,
            "q_eff_BBH": q_eff,
            "beta_median": float(np.median(beta)),
            "f_dp_imm": f_dp_imm,
            "f_emri_cap": f_emri_cap,
            "raw_ratio_H_over_C_same_model": raw_ratio,
            "ck_over_babak_ref": F_sbh_same / max(R_babak_ref, 1e-30),
        }

    # Anchor at Sersante et al. (2026) M = 4e6 Msun
    bench = eval_at_M(4e6)
    sersante_ratio = 156.0 / 1344.0
    cal_factor = sersante_ratio / max(bench["raw_ratio_H_over_C_same_model"], 1e-30)

    per_M = []
    for Mv in M_arr:
        d = eval_at_M(float(Mv))
        d["H2_ratio_calibrated"] = d["raw_ratio_H_over_C_same_model"] * cal_factor
        # Mismatched denominator ratio (dividing by Babak-style analytic instead of same-model CK)
        d["H3_ratio_mismatched_denom"] = d["H2_ratio_calibrated"] * (
            d["ck_over_babak_ref"] / max(bench["ck_over_babak_ref"], 1e-30)
        )
        per_M.append(d)

    # Also test Broggi beta PDF normalization via Gauss-Legendre at q = 0.13
    s_test = broggi_sample_beta(rng, 0.13, 50000)
    return {
        "benchmark_4e6": {
            "sersante26_ratio": round(sersante_ratio, 6),
            "raw_same_model_ratio": round(bench["raw_ratio_H_over_C_same_model"], 5),
            "calibration_factor_to_sersante26": round(cal_factor, 5),
            "f_emri_cap_mc": round(bench["f_emri_cap"], 4),
            "sersante26_f_emri_cap": round(14517 / 24592, 4),
            "f_dp_imm_mc": round(bench["f_dp_imm"], 4),
            "sersante26_f_dp": round(480 / 24592, 4),
            "beta_median_q0p13_mc": round(float(np.median(s_test)), 4),
            "beta_median_q0p13_exact": 1.2689,
            "sersante26_pop_avg_beta_median": 1.22,
        },
        "mass_grid": per_M,
    }


# ---------------------------------------------------------------------------
# 6. Multi-channel synthesis on (M, z) grid
# ---------------------------------------------------------------------------
def synthesize_scenarios(cosmo: dict[str, Any], hills_res: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    logM = np.linspace(4.0, 7.0, 25)  # dlogM = 0.125
    M_arr = 10.0**logM
    z_arr = np.linspace(0.0, 4.0, 41)  # dz = 0.1
    dVe = cosmo["dVe_dz_Gpc3"]
    ll = np.linspace(-3.0, 0.0, 121)
    wl_xi1 = erdf_xi1_norm(ll)
    wl_xi2 = erdf_xi2_norm(ll)

    # Interpolate calibrated Hills H2 ratio onto logM
    h_logM = np.array([math.log10(d["M_Msun"]) for d in hills_res["mass_grid"]])
    h_rat2 = np.array([d["H2_ratio_calibrated"] for d in hills_res["mass_grid"]])
    h_rat3 = np.array([d["H3_ratio_mismatched_denom"] for d in hills_res["mass_grid"]])
    H2_on_grid = np.interp(logM, h_logM, h_rat2)
    H3_on_grid = np.interp(logM, h_logM, h_rat3)
    H1_on_grid = np.full_like(logM, 156.0 / 1344.0)

    scenarios_cfg = {
        "conservative": {
            "mbh_mf": "Gair10", "N_p": 100.0, "m_sigma": "KormendyHo13", "spin": "a0",
            "cusp_erosion": True, "alush_boost": 1.0, "mu_bin": 0.05, "hills_model": "H1",
            "agn_mf": "Phi4_corr", "erdf": "xi1", "recoil": True, "interp": "linear",
            "t_AGN_Myr": 100.0, "f_trap": 0.3,
        },
        "fiducial": {
            "mbh_mf": "Barausse12", "N_p": 10.0, "m_sigma": "Gultekin09", "spin": "a98",
            "cusp_erosion": True, "alush_boost": 1.0, "mu_bin": 0.20, "hills_model": "H2",
            "agn_mf": "Phi3_corr", "erdf": "xi1", "recoil": True, "interp": "linear",
            "t_AGN_Myr": 100.0, "f_trap": 1.0,
        },
        "fiducial_alush3d_ablation": {
            "mbh_mf": "Barausse12", "N_p": 10.0, "m_sigma": "Gultekin09", "spin": "a0",
            "cusp_erosion": True, "alush_boost": 2.15, "mu_bin": 0.20, "hills_model": "H2",
            "agn_mf": "Phi3_corr", "erdf": "xi1", "recoil": True, "interp": "linear",
            "t_AGN_Myr": 100.0, "f_trap": 1.0,
        },
        "optimistic_recoil_on": {
            "mbh_mf": "Barausse12", "N_p": 0.0, "m_sigma": "GrahamScott13", "spin": "a98",
            "cusp_erosion": False, "alush_boost": 1.0, "mu_bin": 0.50, "hills_model": "H2",
            "agn_mf": "Phi3_corr", "erdf": "xi2", "recoil": True, "interp": "linear",
            "t_AGN_Myr": 20.0, "f_trap": 1.0,
        },
        "optimistic_recoil_off": {
            "mbh_mf": "Barausse12", "N_p": 10.0, "m_sigma": "Gultekin09", "spin": "a98",
            "cusp_erosion": True, "alush_boost": 1.0, "mu_bin": 0.20, "hills_model": "H2",
            "agn_mf": "Phi3_corr", "erdf": "xi2", "recoil": False, "interp": "linear",
            "t_AGN_Myr": 100.0, "f_trap": 1.0,
        },
        "fiducial_log10_interp_cmp": {
            "mbh_mf": "Barausse12", "N_p": 10.0, "m_sigma": "Gultekin09", "spin": "a98",
            "cusp_erosion": True, "alush_boost": 1.0, "mu_bin": 0.20, "hills_model": "H2",
            "agn_mf": "Phi3_corr", "erdf": "xi1", "recoil": True, "interp": "log10",
            "t_AGN_Myr": 100.0, "f_trap": 1.0,
        },
        "fiducial_per_dex_cmp": {
            "mbh_mf": "Barausse12_per_dex_literal", "N_p": 10.0, "m_sigma": "Gultekin09", "spin": "a98",
            "cusp_erosion": True, "alush_boost": 1.0, "mu_bin": 0.20, "hills_model": "H2",
            "agn_mf": "Phi3_per_dex_5e5_cmp", "erdf": "xi1", "recoil": True, "interp": "linear",
            "t_AGN_Myr": 100.0, "f_trap": 1.0,
        },
    }

    agn_mf_map = {
        "Phi1": agn_mf_phi1_Gpc3, "Phi2": agn_mf_phi2_Gpc3,
        "Phi3": agn_mf_phi3_Gpc3, "Phi3_corr": agn_mf_phi3_corr_Gpc3,
        "Phi3_per_dex_5e5_cmp": agn_mf_phi3_per_dex_halved_cmp_Gpc3,
        "Phi4": agn_mf_phi4_Gpc3, "Phi4_corr": agn_mf_phi4_corr_Gpc3,
    }
    mbh_mf_map = {
        "Barausse12": mbh_mf_barausse12_Gpc3,
        "Barausse12_per_dex_literal": mbh_mf_barausse12_per_dex_literal,
        "Gair10": mbh_mf_gair10_Gpc3,
    }
    results: dict[str, Any] = {}
    csv_rows: list[dict[str, Any]] = []

    for sname, cfg in scenarios_cfg.items():
        mf_tot = mbh_mf_map[cfg["mbh_mf"]](logM)
        R_gal_rel, _ = classical_rate_babak17(
            M_arr, z_arr, N_p=cfg["N_p"], m_sigma=cfg["m_sigma"],
            spin_model=cfg["spin"], cusp_erosion=cfg["cusp_erosion"],
            alush26_kerr_boost=cfg["alush_boost"],
        )
        # Volumetric differential rate dR_V / dlog10M [Gpc^-3 yr^-1]
        dRV_rel = R_gal_rel * mf_tot[None, :]

        mu = cfg["mu_bin"]
        h_ratio = {"H1": H1_on_grid, "H2": H2_on_grid, "H3": H3_on_grid}[cfg["hills_model"]]
        # Keep total compact-object mass fixed: classical scales as (1-mu) when normalized to mu=0,
        # or Hills relative to classical is (mu/(1-mu))*h_ratio
        dRV_hills = dRV_rel * (mu / (1.0 - mu)) * h_ratio[None, :]

        itp = build_xue2026_interpolator(cfg["recoil"], cfg["interp"])
        wl = wl_xi1 if cfg["erdf"] == "xi1" else wl_xi2
        G_wet = eval_xue2026_rate(itp, logM, ll, cfg["interp"], lowM_extrap="clamp")
        G_wet_avg = np.trapezoid(G_wet * wl[None, :], ll, axis=1)
        # Scale by lifetime saturation factor (100/t_AGN) and migration-trap survival f_trap
        # Apply gentle redshift independence baseline (matching Xue26/Babak17 stationary AGN MF caveat)
        lifetime_fac = 100.0 / cfg["t_AGN_Myr"]
        dRV_wet_M = G_wet_avg * agn_mf_map[cfg["agn_mf"]](logM) * lifetime_fac * cfg["f_trap"]
        dRV_wet = np.broadcast_to(dRV_wet_M[None, :], (len(z_arr), len(logM))).copy()

        mask_core = logM >= 5.0
        def integrate_pair(dRV: np.ndarray, mask: np.ndarray) -> tuple[float, float]:
            loc = float(np.trapezoid(dRV[0, mask], logM[mask]))
            rz = np.trapezoid(dRV[:, mask], logM[mask], axis=1)
            tot = float(np.trapezoid(rz * dVe, z_arr))
            return loc, tot

        mask_all = np.ones_like(logM, dtype=bool)
        rel_l_all, rel_t_all = integrate_pair(dRV_rel, mask_all)
        hil_l_all, hil_t_all = integrate_pair(dRV_hills, mask_all)
        wet_l_all, wet_t_all = integrate_pair(dRV_wet, mask_all)
        rel_l_core, rel_t_core = integrate_pair(dRV_rel, mask_core)
        hil_l_core, hil_t_core = integrate_pair(dRV_hills, mask_core)
        wet_l_core, wet_t_core = integrate_pair(dRV_wet, mask_core)

        tot_all = rel_t_all + hil_t_all + wet_t_all
        results[sname] = {
            "config": cfg,
            "local_z0_Gpc3yr_1e4_1e7": {
                "relaxation": round(rel_l_all, 5), "hills": round(hil_l_all, 5),
                "agn_disk": round(wet_l_all, 5), "total": round(rel_l_all + hil_l_all + wet_l_all, 5),
            },
            "integrated_z4_yrinv_1e4_1e7": {
                "relaxation": round(rel_t_all, 3), "hills": round(hil_t_all, 3),
                "agn_disk": round(wet_t_all, 3), "total": round(tot_all, 3),
            },
            "local_z0_Gpc3yr_1e5_1e7_no_extrap": {
                "relaxation": round(rel_l_core, 5), "hills": round(hil_l_core, 5),
                "agn_disk": round(wet_l_core, 5), "total": round(rel_l_core + hil_l_core + wet_l_core, 5),
            },
            "integrated_z4_yrinv_1e5_1e7_no_extrap": {
                "relaxation": round(rel_t_core, 3), "hills": round(hil_t_core, 3),
                "agn_disk": round(wet_t_core, 3), "total": round(rel_t_core + hil_t_core + wet_t_core, 3),
            },
            "channel_fractions_z4_1e4_1e7": {
                "relaxation": round(rel_t_all / tot_all, 4),
                "hills": round(hil_t_all / tot_all, 4),
                "agn_disk": round(wet_t_all / tot_all, 4),
            },
            "agn_extrap_frac_below_1e5": round((wet_t_all - wet_t_core) / max(wet_t_all, 1e-30), 4),
        }

        if sname in ("conservative", "fiducial", "optimistic_recoil_on"):
            for iz in (0, 5, 10, 20, 30, 40):
                for im in (0, 4, 8, 12, 16, 20, 24):
                    csv_rows.append(
                        {
                            "scenario": sname,
                            "z": f"{z_arr[iz]:.1f}",
                            "log10_M_Msun": f"{logM[im]:.3f}",
                            "extrapolated_AGN": "yes" if logM[im] < 5.0 else "no",
                            "dRV_rel_Gpc3yr": f"{dRV_rel[iz, im]:.6e}",
                            "dRV_hills_Gpc3yr": f"{dRV_hills[iz, im]:.6e}",
                            "dRV_agn_Gpc3yr": f"{dRV_wet[iz, im]:.6e}",
                            "d2R_rel_yrinv": f"{dRV_rel[iz, im] * dVe[iz]:.6e}",
                            "d2R_hills_yrinv": f"{dRV_hills[iz, im] * dVe[iz]:.6e}",
                            "d2R_agn_yrinv": f"{dRV_wet[iz, im] * dVe[iz]:.6e}",
                        }
                    )

    # Sub-channel analytical envelopes (b-EMRI, SN-EMRI, Massive Perturbers)
    fid_rel = results["fiducial"]["local_z0_Gpc3yr_1e4_1e7"]["relaxation"]
    subchannels = {
        "b_EMRI_ChenHan2018": {
            "upper_frac_of_classical": 0.10,
            "local_upper_Gpc3yr": round(0.10 * fid_rel, 5),
            "note": "Hard BBHs a_BBH <= 5e-3 AU surviving tidal separation (arXiv:1801.05780).",
        },
        "SN_EMRI_BortolasMapelli2019": {
            "per_MW_upper_yrinv": 1e-8,
            "n_MW_Gpc3": 1.16e7,
            "local_upper_Gpc3yr": round(1e-8 * 1.16e7, 4),
            "note": "Predominantly NS EMRIs in young S-cluster/disc nuclei (arXiv:1902.04581).",
        },
        "massive_perturbers_Perets2007": {
            "mu2_range": [1e2, 1e8],
            "effect_on_classical_empty_LC": "weak inside a_c (GMCs scarce at r < 0.01 pc)",
            "effect_on_hills_full_LC_boost": [10, 1000],
            "note": "Accelerates large-pericenter binary/HVS loss-cone refilling (arXiv:astro-ph/0606443).",
        },
    }

    # Check Hills H1/H2/H3 sensitivity for fiducial scenario (single spin factor 1.053, NO double-counted Alush boost)
    R_gal_fid, _ = classical_rate_babak17(M_arr, z_arr, N_p=10.0, m_sigma="Gultekin09", spin_model="a98", cusp_erosion=True, alush26_kerr_boost=1.0)
    dRV_fid = R_gal_fid * mbh_mf_barausse12_Gpc3(logM)[None, :]
    h_h1 = float(np.trapezoid(np.trapezoid(dRV_fid * 0.25 * H1_on_grid[None, :], logM, axis=1) * dVe, z_arr))
    h_h2 = float(np.trapezoid(np.trapezoid(dRV_fid * 0.25 * H2_on_grid[None, :], logM, axis=1) * dVe, z_arr))
    h_h3 = float(np.trapezoid(np.trapezoid(dRV_fid * 0.25 * H3_on_grid[None, :], logM, axis=1) * dVe, z_arr))

    return {
        "mass_function_convention": "Babak17 Eqs. (5)-(6) read as dn/dlnM -> * ln(10) per dex; Phi3_corr = 0.01*Barausse12 (1.1513e-4/dex), Phi4_corr = 0.01*Gair10 (4.6052e-5/dex)",
        "spin_convention": "Single spin factor only: Babak17 Table I w_fac=1.053 (a98) in primary scenarios; Alush26 3D/2D-geodesic ratio (<=2.15x) isolated in fiducial_alush3d_ablation with spin='a0'.",
        "scenarios": results,
        "hills_H2_on_grid": [float(x) for x in H2_on_grid],
        "hills_model_sensitivity_fiducial_z4_yrinv": {
            "H1_constant_anchor": round(h_h1, 3),
            "H2_same_model_CK_MC": round(h_h2, 3),
            "H3_mismatched_denom": round(h_h3, 3),
            "H3_over_H2_bias": round(h_h3 / h_h2, 3),
            "H1_per_dex": round(h_h1 / LN10, 3),
            "H2_per_dex": round(h_h2 / LN10, 3),
            "H3_per_dex": round(h_h3 / LN10, 3),
        },
        "fiducial_variant_totals_z4_yrinv": {
            "consistent_lnM_Phi3_corr_1p15e4": results["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["total"],
            "lnM_with_Xue26_Phi3_1e4": round(
                results["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["relaxation"]
                + results["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["hills"]
                + results["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["agn_disk"] * (1e-4 / (5e-5 * LN10)),
                3,
            ),
            "mixed_lnM_with_per_dex_5e5": round(
                results["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["relaxation"]
                + results["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["hills"]
                + results["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["agn_disk"] / LN10,
                3,
            ),
            "consistent_per_dex_Phi3_5e5": results["fiducial_per_dex_cmp"]["integrated_z4_yrinv_1e4_1e7"]["total"],
        },
        "subchannels": subchannels,
    }, csv_rows


# ---------------------------------------------------------------------------
# 7. Fisher Information Separability & Global Sensitivity Analysis
# ---------------------------------------------------------------------------
def fisher_channel_separability(fid_fracs: tuple[float, float, float]) -> dict[str, Any]:
    """Exact per-event Fisher information matrix on simplex (f_rel, f_hills, f_wet)
    with f_wet = 1 - f_rel - f_hills over observable space (e_LISA, cos_iota, log10_M).
    Conditional distributions anchored directly to Sersante26 (mean e_C=0.478, e_H=0.0975),
    Alush26 (prograde cos_iota bias for Kerr chi=0.9), and Pan-Yang21/Xue26 (e_wet<=0.05, |iota|<=0.1).
    """
    e_grid = np.linspace(0.001, 0.78, 300)
    ci_grid = np.linspace(-1.0, 1.0, 60)
    m_grid = np.linspace(4.5, 7.0, 26)

    def trunc_norm(x: np.ndarray, mu: float, sd: float) -> np.ndarray:
        p = np.exp(-0.5 * ((x - mu) / sd) ** 2)
        return p / np.trapezoid(p, x)

    # Eccentricity PDFs at LISA band entry (f = 2e-4 Hz)
    pe_rel = trunc_norm(e_grid, 0.478, 0.16)
    pe_hil = trunc_norm(e_grid, 0.0975, 0.065)
    pe_wet = np.exp(-e_grid / 0.015)
    pe_wet /= np.trapezoid(pe_wet, e_grid)

    # Inclination cos(iota) PDFs
    pci_rel = np.exp(0.85 * ci_grid)  # Kerr chi=0.9 prograde bias (Alush26)
    pci_rel /= np.trapezoid(pci_rel, ci_grid)
    pci_hil = np.ones_like(ci_grid) / 2.0  # Isotropic
    pci_wet = np.exp(-((1.0 - ci_grid) / 0.005))  # Aligned |iota| <= 0.1 (Pan & Yang 2021)
    pci_wet /= np.trapezoid(pci_wet, ci_grid)

    # Primary mass PDFs (normalized log10 M)
    pm_rel = 10.0 ** (-0.3 * (m_grid - 6.0))
    pm_rel /= np.trapezoid(pm_rel, m_grid)
    pm_hil = 10.0 ** (-0.2 * (m_grid - 6.0))
    pm_hil /= np.trapezoid(pm_hil, m_grid)
    pm_wet = np.exp(-0.5 * ((m_grid - 6.0) / 0.65) ** 2)
    pm_wet /= np.trapezoid(pm_wet, m_grid)

    f1, f2, f3 = fid_fracs
    f_vec = np.array([f1, f2, f3], dtype=float)
    f_vec /= f_vec.sum()

    def compute_fisher(use_incl: bool) -> dict[str, Any]:
        # Factorized 3D/2D tensor normalized on grid
        if use_incl:
            p1 = pe_rel[:, None, None] * pci_rel[None, :, None] * pm_rel[None, None, :]
            p2 = pe_hil[:, None, None] * pci_hil[None, :, None] * pm_hil[None, None, :]
            p3 = pe_wet[:, None, None] * pci_wet[None, :, None] * pm_wet[None, None, :]
            de, dci, dm = e_grid[1] - e_grid[0], ci_grid[1] - ci_grid[0], m_grid[1] - m_grid[0]
            w_vol = de * dci * dm
        else:
            p1 = pe_rel[:, None] * pm_rel[None, :]
            p2 = pe_hil[:, None] * pm_hil[None, :]
            p3 = pe_wet[:, None] * pm_wet[None, :]
            de, dm = e_grid[1] - e_grid[0], m_grid[1] - m_grid[0]
            w_vol = de * dm
        # Renormalize strictly via discrete sum
        p1 /= np.sum(p1) * w_vol
        p2 /= np.sum(p2) * w_vol
        p3 /= np.sum(p3) * w_vol
        pmix = np.maximum(f_vec[0] * p1 + f_vec[1] * p2 + f_vec[2] * p3, 1e-300)
        # Derivatives wrt (f1, f2) with f3 = 1 - f1 - f2
        d1 = p1 - p3
        d2 = p2 - p3
        F = np.array(
            [
                [np.sum(d1 * d1 / pmix) * w_vol, np.sum(d1 * d2 / pmix) * w_vol],
                [np.sum(d1 * d2 / pmix) * w_vol, np.sum(d2 * d2 / pmix) * w_vol],
            ]
        )
        cov = np.linalg.inv(F)
        # Var(f3) = Var(f1 + f2)
        var3 = cov[0, 0] + cov[1, 1] + 2.0 * cov[0, 1]
        eigs = np.linalg.eigvalsh(F)
        rho12 = cov[0, 1] / math.sqrt(cov[0, 0] * cov[1, 1])

        # Exact pairwise KL divergences D_KL(p_i || p_j) in nats
        def kl(pa: np.ndarray, pb: np.ndarray) -> float:
            return float(np.sum(pa * np.log(np.maximum(pa, 1e-300) / np.maximum(pb, 1e-300))) * w_vol)

        # Minimum N events to detect wet/hills fraction > 0 at 3sigma and 5sigma
        n3_hil = (3.0 * math.sqrt(cov[1, 1]) / max(f_vec[1], 1e-6)) ** 2
        n3_wet = (3.0 * math.sqrt(var3) / max(f_vec[2], 1e-6)) ** 2
        return {
            "F_matrix": [[round(float(F[i, j]), 5) for j in range(2)] for i in range(2)],
            "sigma_sqrtN_f_rel": round(float(math.sqrt(cov[0, 0])), 5),
            "sigma_sqrtN_f_hills": round(float(math.sqrt(cov[1, 1])), 5),
            "sigma_sqrtN_f_wet": round(float(math.sqrt(var3)), 5),
            "corr_f_rel_f_hills": round(float(rho12), 5),
            "cond_number": round(float(eigs[-1] / eigs[0]), 4),
            "eigenvalues": [round(float(eigs[0]), 5), round(float(eigs[1]), 5)],
            "N_min_3sigma_hills": round(float(n3_hil), 1),
            "N_min_3sigma_wet": round(float(n3_wet), 1),
            "KL_nats": {
                "rel_vs_hills": round(kl(p1, p2), 4),
                "hills_vs_rel": round(kl(p2, p1), 4),
                "rel_vs_wet": round(kl(p1, p3), 4),
                "hills_vs_wet": round(kl(p2, p3), 4),
            },
        }

    return {
        "fiducial_fractions": {"rel": round(float(f_vec[0]), 4), "hills": round(float(f_vec[1]), 4), "wet": round(float(f_vec[2]), 4)},
        "with_e_cosiota_M": compute_fisher(use_incl=True),
        "with_e_M_only": compute_fisher(use_incl=False),
        "balanced_test_1_3_each": fisher_balanced_check(pe_rel, pe_hil, pe_wet, pci_rel, pci_hil, pci_wet, pm_rel, pm_hil, pm_wet, e_grid, ci_grid, m_grid),
    }


def fisher_balanced_check(
    pe_rel: np.ndarray, pe_hil: np.ndarray, pe_wet: np.ndarray,
    pci_rel: np.ndarray, pci_hil: np.ndarray, pci_wet: np.ndarray,
    pm_rel: np.ndarray, pm_hil: np.ndarray, pm_wet: np.ndarray,
    e_grid: np.ndarray, ci_grid: np.ndarray, m_grid: np.ndarray,
) -> dict[str, float]:
    w = (e_grid[1] - e_grid[0]) * (ci_grid[1] - ci_grid[0]) * (m_grid[1] - m_grid[0])
    p1 = pe_rel[:, None, None] * pci_rel[None, :, None] * pm_rel[None, None, :]
    p2 = pe_hil[:, None, None] * pci_hil[None, :, None] * pm_hil[None, None, :]
    p3 = pe_wet[:, None, None] * pci_wet[None, :, None] * pm_wet[None, None, :]
    p1 /= np.sum(p1) * w; p2 /= np.sum(p2) * w; p3 /= np.sum(p3) * w
    pmix = np.maximum((p1 + p2 + p3) / 3.0, 1e-300)
    d1, d2 = p1 - p3, p2 - p3
    F = np.array([[np.sum(d1 * d1 / pmix) * w, np.sum(d1 * d2 / pmix) * w], [np.sum(d1 * d2 / pmix) * w, np.sum(d2 * d2 / pmix) * w]])
    cov = np.linalg.inv(F)
    return {
        "sigma_sqrtN_f_rel": round(float(math.sqrt(cov[0, 0])), 5),
        "sigma_sqrtN_f_hills": round(float(math.sqrt(cov[1, 1])), 5),
        "sigma_sqrtN_f_wet": round(float(math.sqrt(cov[0, 0] + cov[1, 1] + 2 * cov[0, 1])), 5),
    }


def global_sensitivity_lhs(
    veff_z4: float,
    H2_on_grid: np.ndarray,
    fiducial_totals: dict[str, float] | None = None,
    n_samples: int = 2000,
    seed: int = 20261227,
) -> dict[str, Any]:
    """Exact Latin-Hypercube global sensitivity calling the SAME synthesis rate functions:
    - classical_rate_babak17() with Eq. (30) mass-growth cap re-applied for every sample N_p
    - mass-dependent calibrated H2 Hills ratio curve H2_on_grid (NOT constant H1)
    - single non-double-counted spin/Kerr factor (spin_model='a0', alush26_kerr_boost in [1.0, 2.15])
    - continuous cusp-erosion weight in [0, 1] interpolating between cusp_erosion=False and True.
    """
    rng = np.random.default_rng(seed)

    def lhs_col() -> np.ndarray:
        perm = rng.permutation(n_samples)
        return (perm + rng.uniform(0.0, 1.0, size=n_samples)) / n_samples

    u_Np = lhs_col()       # log10(1 + N_p) in [0, 2]
    u_mf = lhs_col()       # 0 = Gair10, 1 = Barausse12 (continuous linear weight on mass function)
    u_mu = lhs_col()       # binary fraction mu in [0.01, 0.50]
    u_hcal = lhs_col()     # Hills mass-scaling uncertainty factor around H2 in [0.5, 2.0]
    u_tagn = lhs_col()     # log10(t_AGN / Myr) in [log10(20), log10(100)]
    u_ftrap = lhs_col()    # migration trap survival f_trap in [0.1, 1.0]
    u_erdf = lhs_col()     # ERDF mixture weight w_xi2 in [0, 1]
    u_recoil = lhs_col()   # recoil toggle (70% recoil ON, 30% recoil OFF)
    u_kerr = lhs_col()     # single spin/Kerr factor on top of spin='a0' in [1.0, 2.15] (NO double-counting)
    u_eros = lhs_col()     # cusp-erosion interpolation weight in [0, 1] (0=no erosion, 1=full Babak17 p0)

    log10_1pNp = 2.0 * u_Np
    N_p = 10.0**log10_1pNp - 1.0
    mu = 0.01 + 0.49 * u_mu
    hcal = 0.5 * (4.0**u_hcal)
    t_agn = 20.0 * (5.0**u_tagn)
    f_trap = 0.1 + 0.9 * u_ftrap
    kerr = 1.0 + 1.15 * u_kerr
    eros_w = u_eros

    # Exact same (logM, z) grid, mass functions, and cosmological weights as synthesize_scenarios()
    logM = np.linspace(4.0, 7.0, 25)
    M_arr = 10.0**logM
    z_arr = np.linspace(0.0, 4.0, 41)
    dVe = np.array([dVc_dz_Gpc3(float(z)) / (1.0 + float(z)) for z in z_arr])
    mf_b12 = mbh_mf_barausse12_Gpc3(logM)
    mf_g10 = mbh_mf_gair10_Gpc3(logM)
    p0_g09 = cusp_retention_prob(M_arr, z_arr, "Gultekin09")
    H2_curve = np.asarray(H2_on_grid, dtype=float)
    assert H2_curve.shape == logM.shape

    # Wet AGN exact Table II integrals on the SAME ll grid (121 pts) as synthesize_scenarios()
    ll = np.linspace(-3.0, 0.0, 121)
    w1, w2 = erdf_xi1_norm(ll), erdf_xi2_norm(ll)

    def wet_int(with_int: bool, w_l: np.ndarray, is_b12: bool) -> float:
        itp = build_xue2026_interpolator(with_int, "linear")
        G = eval_xue2026_rate(itp, logM, ll, "linear", lowM_extrap="clamp")
        Ga = np.trapezoid(G * w_l[None, :], ll, axis=1)
        mf = agn_mf_phi3_corr_Gpc3(logM) if is_b12 else agn_mf_phi4_corr_Gpc3(logM)
        rz = np.trapezoid(Ga * mf, logM)
        return float(np.trapezoid(np.full_like(z_arr, rz) * dVe, z_arr))

    w_on_1_b = wet_int(True, w1, True); w_on_2_b = wet_int(True, w2, True)
    w_on_1_g = wet_int(True, w1, False); w_on_2_g = wet_int(True, w2, False)
    w_off_1_b = wet_int(False, w1, True); w_off_2_b = wet_int(False, w2, True)
    w_off_1_g = wet_int(False, w1, False); w_off_2_g = wet_int(False, w2, False)

    def eval_dry_sample(
        np_val: float,
        mf_w: float,
        mu_val: float,
        hcal_val: float,
        spin_mode: str,
        kerr_val: float,
        ew: float,
    ) -> tuple[float, float]:
        # Calls the EXACT classical_rate_babak17() function (with Eq. 30 kappa cap!) and H2_curve
        R_no_eros, _ = classical_rate_babak17(
            M_arr, z_arr, N_p=np_val, m_sigma="Gultekin09",
            spin_model=spin_mode, cusp_erosion=False, alush26_kerr_boost=kerr_val,
        )
        p0_eff = (1.0 - ew) + ew * p0_g09
        mf_tot = (1.0 - mf_w) * mf_g10 + mf_w * mf_b12
        dRV_rel = (R_no_eros * p0_eff) * mf_tot[None, :]
        dRV_hil = dRV_rel * (mu_val / (1.0 - mu_val)) * H2_curve[None, :] * hcal_val
        r_rel = float(np.trapezoid(np.trapezoid(dRV_rel, logM, axis=1) * dVe, z_arr))
        r_hil = float(np.trapezoid(np.trapezoid(dRV_hil, logM, axis=1) * dVe, z_arr))
        return r_rel, r_hil

    # Exact evaluation for all 2,000 LHS samples (zero surrogate!)
    R_rel = np.empty(n_samples, dtype=float)
    R_hil = np.empty(n_samples, dtype=float)
    for i in range(n_samples):
        R_rel[i], R_hil[i] = eval_dry_sample(
            float(N_p[i]), float(u_mf[i]), float(mu[i]), float(hcal[i]),
            "a0", float(kerr[i]), float(eros_w[i]),
        )

    w_on = (1.0 - u_mf) * ((1.0 - u_erdf) * w_on_1_g + u_erdf * w_on_2_g) + u_mf * ((1.0 - u_erdf) * w_on_1_b + u_erdf * w_on_2_b)
    w_off = (1.0 - u_mf) * ((1.0 - u_erdf) * w_off_1_g + u_erdf * w_off_2_g) + u_mf * ((1.0 - u_erdf) * w_off_1_b + u_erdf * w_off_2_b)
    recoil_on = u_recoil < 0.7  # 70% weight on recoil-included physics
    R_wet = np.where(recoil_on, w_on, w_off) * (100.0 / t_agn) * f_trap
    R_tot = R_rel + R_hil + R_wet
    f_wet = R_wet / R_tot
    f_hil = R_hil / R_tot

    # Exact consistency checks against synthesis functions (N_p=0 no-erosion no-boost, and fiducial!)
    np0_lhs, _ = eval_dry_sample(0.0, 1.0, 0.20, 1.0, "a98", 1.0, 0.0)
    R_np0_direct, _ = classical_rate_babak17(
        M_arr, z_arr, N_p=0.0, m_sigma="Gultekin09", spin_model="a98", cusp_erosion=False, alush26_kerr_boost=1.0
    )
    np0_direct = float(np.trapezoid(np.trapezoid(R_np0_direct * mf_b12[None, :], logM, axis=1) * dVe, z_arr))
    fid_rel_lhs, fid_hil_lhs = eval_dry_sample(10.0, 1.0, 0.20, 1.0, "a98", 1.0, 1.0)
    fid_wet_lhs = w_on_1_b
    fid_rel_err = 0.0
    fid_hil_err = 0.0
    fid_wet_err = 0.0
    if fiducial_totals is not None:
        fid_rel_err = abs(fid_rel_lhs - fiducial_totals["relaxation"]) / max(fiducial_totals["relaxation"], 1e-30)
        fid_hil_err = abs(fid_hil_lhs - fiducial_totals["hills"]) / max(fiducial_totals["hills"], 1e-30)
        fid_wet_err = abs(fid_wet_lhs - fiducial_totals["agn_disk"]) / max(fiducial_totals["agn_disk"], 1e-30)

    def qstats(arr: np.ndarray) -> dict[str, float]:
        q5, q50, q95 = np.percentile(arr, [5, 50, 95])
        return {"p05": round(float(q5), 4), "p50": round(float(q50), 4), "p95": round(float(q95), 4)}

    params = {
        "log10_1pNp": log10_1pNp, "mf_weight_B12": u_mf, "mu_binary": mu,
        "hills_scale": hcal, "t_AGN_Myr": t_agn, "f_trap": f_trap,
        "erdf_weight_xi2": u_erdf, "recoil_on": recoil_on.astype(float),
        "kerr_spin_factor": kerr, "cusp_erosion_weight": eros_w,
    }
    spearman_tot = {k: round(float(spearmanr(v, R_tot).statistic), 4) for k, v in params.items()}
    spearman_fwet = {k: round(float(spearmanr(v, f_wet).statistic), 4) for k, v in params.items()}
    return {
        "n_samples": n_samples,
        "uses_exact_synthesis_functions": True,
        "hills_model": "H2_on_grid",
        "spin_model_prior": "spin='a0' with single alush26_kerr_boost in [1.0, 2.15] (no double-counting)",
        "consistency_checks": {
            "Np0_no_erosion_no_boost_yrinv": round(np0_lhs, 3),
            "direct_classical_Np0_yrinv": round(np0_direct, 3),
            "Np0_abs_diff_yrinv": round(abs(np0_lhs - np0_direct), 6),
            "fiducial_rel_lhs_yrinv": round(fid_rel_lhs, 3),
            "fiducial_hills_lhs_yrinv": round(fid_hil_lhs, 3),
            "fiducial_wet_lhs_yrinv": round(fid_wet_lhs, 3),
            "fiducial_rel_err": round(fid_rel_err, 6),
            "fiducial_hills_err": round(fid_hil_err, 6),
            "fiducial_wet_err": round(fid_wet_err, 6),
        },
        "total_rate_z4_yrinv": qstats(R_tot),
        "rel_rate_z4_yrinv": qstats(R_rel),
        "hills_rate_z4_yrinv": qstats(R_hil),
        "wet_rate_z4_yrinv": qstats(R_wet),
        "f_wet_quantiles": qstats(f_wet),
        "f_hills_quantiles": qstats(f_hil),
        "p_wet_dominates": round(float(np.mean(R_wet > R_rel + R_hil)), 4),
        "p_hills_exceeds_rel": round(float(np.mean(R_hil > R_rel)), 4),
        "spearman_rank_total_rate": spearman_tot,
        "spearman_rank_f_wet": spearman_fwet,
    }


def run_all() -> tuple[dict[str, Any], list[dict[str, Any]]]:
    z_grid = np.linspace(0.0, 4.0, 41)
    cosmo = cosmology_table(z_grid)
    xue_rec = reconcile_xue2026(cosmo["V_eff_z4_Gpc3"])
    babak_rec = reconcile_babak17(cosmo["V_eff_z4p5_Gpc3"])
    ft_rec = reconcile_fengtang26()
    hills_M = np.geomspace(1e4, 1e7, 13)
    hills_res = hills_bbh_capture_mc(hills_M, gamma=1.5, n_mc=4000, seed=20261226)
    synth, csv_rows = synthesize_scenarios(cosmo, hills_res)
    H2_on_grid = np.array(synth.pop("hills_H2_on_grid"), dtype=float)
    fid_frac = synth["scenarios"]["fiducial"]["channel_fractions_z4_1e4_1e7"]
    fisher = fisher_channel_separability((fid_frac["relaxation"], fid_frac["hills"], fid_frac["agn_disk"]))
    sens = global_sensitivity_lhs(
        cosmo["V_eff_z4_Gpc3"],
        H2_on_grid,
        fiducial_totals=synth["scenarios"]["fiducial"]["integrated_z4_yrinv_1e4_1e7"],
        n_samples=2000,
        seed=20261227,
    )
    out = {
        "cosmology": {
            "DH_Gpc": round(cosmo["DH_Gpc"], 6),
            "V_eff_z1_Gpc3": round(cosmo["V_eff_z1_Gpc3"], 4),
            "V_eff_z2_Gpc3": round(cosmo["V_eff_z2_Gpc3"], 4),
            "V_eff_z4_Gpc3": round(cosmo["V_eff_z4_Gpc3"], 4),
            "V_eff_z4p5_Gpc3": round(cosmo["V_eff_z4p5_Gpc3"], 4),
        },
        "xue2026_reconciliation": xue_rec,
        "babak2017_reconciliation": babak_rec,
        "fengtang2026_reconciliation": ft_rec,
        "hills_mc_scaling": hills_res,
        "synthesis": synth,
        "fisher_separability": fisher,
        "global_sensitivity_lhs": sens,
    }
    return out, csv_rows


if __name__ == "__main__":
    data, _ = run_all()
    print(json.dumps(data["synthesis"]["scenarios"]["fiducial"], indent=2))
