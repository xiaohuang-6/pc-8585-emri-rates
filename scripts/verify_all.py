#!/usr/bin/env python3
"""End-to-end deterministic verification driver for PC-8585.

Runs:
  1. analytic_theorems.py  (SymPy + 80-dps mpmath + flint.arb exact proofs & 14 active errata; E5 withdrawn)
  2. emri_rates_synthesis.py (multi-channel rates, reconciliations, Hills MC, Fisher, LHS)
  3. Strict internal assertion suite (physics invariants, bounds, CSV cross-checks)
  4. Writes deterministic results/summary.json, results/rate_grid_M_z.csv, results/check_output.txt
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPTS_DIR.parent
RESULTS_DIR = REPO_ROOT / "results"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import analytic_theorems as at  # noqa: E402
import emri_rates_synthesis as ers  # noqa: E402


def verify_assertions(theorems: dict, errata: dict, withdrawn_errata: dict, synth_out: dict) -> list[str]:
    checks: list[str] = []

    # 1. Exact theorems
    assert theorems["T1_dehnen_potential"]["dM_dr_residual"] == "0"
    assert theorems["T1_dehnen_potential"]["dphi_dr_residual"] == "0"
    assert theorems["T1_dehnen_potential"]["gamma_2_limit_match"] is True
    checks.append("PASS T1 Dehnen potential & gamma->2 limit (SymPy residual = 0)")

    for k, v in theorems["T2_eddington_kepler_cusp"]["checks"].items():
        assert float(v["residual_80dps"]) < 1e-70
    checks.append("PASS T2 Eddington Kepler-cusp inversion (80-dps residual < 1e-70)")

    assert theorems["T3_fokker_planck_bessel_loss_cone"]["flux_residual"] == "0"
    assert theorems["T3_fokker_planck_bessel_loss_cone"]["flux_dF_dL"] == "0"
    assert theorems["T3_fokker_planck_bessel_loss_cone"]["ck_norm_residual"] == "0"
    assert theorems["T3_fokker_planck_bessel_loss_cone"]["diffusivity_varR_over_R2_equals"] == "4*q"
    checks.append("PASS T3 Fokker-Planck flux, CK normalization, Broggi Bessel integral (80-dps)")

    assert theorems["T4_peters_gw_invariants"]["ode_residual"] == "0"
    assert theorems["T4_peters_gw_invariants"]["t_a_and_t_e_high_e_coeff"] == "12*sqrt(2)/85"
    assert theorems["T4_peters_gw_invariants"]["t_merge_high_e_coeff"] == "24*sqrt(2)/85"
    assert float(theorems["T4_peters_gw_invariants"]["peters_eq514_high_e_convergence"]["e0_0.99999"]["ratio_to_24sqrt2_85"]) > 0.99
    checks.append("PASS T4 Peters (1964) ODE invariant, |a/adot|=12*sqrt(2)/85 & merger T=24*sqrt(2)/85")

    assert theorems["T5_schwarzschild_loss_cone"]["dV_dr_at_ru_residual"] == "0"
    assert theorems["T5_schwarzschild_loss_cone"]["turning_point_E2_residual"] == "0"
    checks.append("PASS T5 Schwarzschild geodesic L_lc(E) & unstable pericenter (80-dps)")

    assert abs(theorems["T6_critical_radius_and_kerr_W_scaling"]["babak17_minus_0p83_implies_gamma"] - 2.10072) < 1e-4
    checks.append("PASS T6 Critical radius & Kerr W-factor exponents (Babak17 -0.83 => gamma=2.1007)")

    assert theorems["T7_kerr_3d_diffusion_and_t_iota"]["chi_0_reduction_residual"] == "0"
    assert theorems["T7_kerr_3d_diffusion_and_t_iota"]["theta_average_sin2i_minus_cos2th_over_sin2i"] == "1/2"
    checks.append("PASS T7 Kerr 3D->2D diffusion reduction & t_iota = 2 t_rlx")

    assert theorems["T8_degeneracy_and_rr_identities"]["supply_limited_invariance_residual"] == "0"
    assert theorems["T8_degeneracy_and_rr_identities"]["wet_saturation_invariance_residual"] == "0"
    assert theorems["T8_degeneracy_and_rr_identities"]["hills_efficiency_invariance_residual"] == "0"
    assert float(theorems["T8_degeneracy_and_rr_identities"]["jensen_AM_over_LM_factor_100x_jump"]) > 1.0
    checks.append("PASS T8 Multi-channel degeneracy, RR barrier, and Jensen inequality identities")

    assert abs(theorems["T9_cusp_regrowth_and_mp_scaling"]["exp_tcusp_Gultekin09_4p24"] - 1.292453) < 1e-4
    assert theorems["T10_hills_scales"]["alpha_D"] == "Q**(2/3)*a_BBH"
    assert float(theorems["T11_simplex_fisher_identity"]["det_I_residual_80dps"]) < 1e-70
    checks.append("PASS T9-T11 Cusp-regrowth exponent, Hills scales, & 2-simplex Fisher identity")

    # 2. Errata ledger: 14 active (E1-E4, E6-E15); E5 withdrawn in revision 1
    assert len(errata) == 14
    assert "E5_alush26_tGW_factor2" not in errata
    assert len(withdrawn_errata) == 1 and withdrawn_errata["E5_alush26_tGW_factor2"]["status"] == "withdrawn_in_rev1"
    assert errata["E6_alush26_aeff_exponent"]["printed_exp_at_BW_7_4"] == -5.0
    assert errata["E6_alush26_aeff_exponent"]["exact_exp_at_BW_7_4"] == 2.0
    assert 0.86 < errata["E10_xue26_phi3_phi4_mf_convention"]["phi3_over_0p01_barausse12_lnM"] < 0.88
    assert errata["E13_mancieri25_q_factor4"]["factor_error"] == 4.0
    assert errata["E15_babak17_ln10_mf_convention"]["M6_table1_yrinv"] == 2080.0
    assert 9800.0 < errata["E15_babak17_ln10_mf_convention"]["M12_cap_dlnM_yrinv"] < 9950.0
    assert 7750.0 < errata["E15_babak17_ln10_mf_convention"]["M7_cap_dlnM_yrinv"] < 7950.0
    assert errata["E2_sersante26_F_ecap_low_e"]["t_GW_e0p99_Myr"] > 3.7 and errata["E2_sersante26_F_ecap_low_e"]["t_GW_e0p99_Myr"] < 3.75
    checks.append("PASS Errata ledger: 14 active (E1-E4, E6-E15) + E5 withdrawn in rev 1 verified verbatim")

    # 3. Xue26 Table II reconciliation
    xue = synth_out["xue2026_reconciliation"]
    lin_xi2 = xue["local_rates_Gpc3yr_M1e5_1e7"]["recoil_on"]["linear"]["xi2"]
    log_xi2 = xue["local_rates_Gpc3yr_M1e5_1e7"]["recoil_on"]["log10"]["xi2"]
    assert 0.024 < lin_xi2["Phi1"] < 0.025
    assert 0.19 < lin_xi2["Phi3"] < 0.21
    assert 0.008 < log_xi2["Phi4"] < 0.010
    assert 0.090 < log_xi2["Phi3"] < 0.096
    for pn in ("Phi1", "Phi2", "Phi3", "Phi4"):
        assert lin_xi2[pn] > log_xi2[pn], f"Jensen violated for {pn}"
    assert xue["upper_bound_gap_vs_table2_linear_Phi3"] > 1.9
    checks.append(
        f"PASS Xue26 Table II reconciliation: linear xi2=[{lin_xi2['Phi4']:.4f}, {lin_xi2['Phi3']:.4f}] vs "
        f"log10=[{log_xi2['Phi4']:.4f}, {log_xi2['Phi3']:.4f}] Gpc^-3 yr^-1 (Jensen confirmed)"
    )

    # 4. Babak17 reconciliation (including E15 ln(10) convention check)
    b17 = synth_out["babak2017_reconciliation"]
    assert len(b17["models"]) == 12
    assert 0.40 < b17["median_ratio_dlog10M"] < 0.60
    assert 0.95 < b17["median_ratio_dlnM"] < 1.30
    checks.append(
        f"PASS Babak17 M1-M12 scaling check: median calc/lit dlog10M={b17['median_ratio_dlog10M']:.3f}, "
        f"dlnM={b17['median_ratio_dlnM']:.3f} (E15 ln(10) factor confirmed)"
    )

    # 5. Hills MC benchmark & Broggi beta check (with Peters merger time 24*sqrt(2)/85)
    hmc = synth_out["hills_mc_scaling"]["benchmark_4e6"]
    assert abs(hmc["beta_median_q0p13_mc"] - 1.2689) < 0.02
    assert abs(hmc["sersante26_ratio"] - 156.0 / 1344.0) < 1e-6
    assert abs(hmc["calibration_factor_to_sersante26"] - 0.0057) < 0.0002
    h_1e4 = synth_out["hills_mc_scaling"]["mass_grid"][0]["H2_ratio_calibrated"]
    assert abs(h_1e4 - 0.0054) < 0.0003
    hsens = synth_out["synthesis"]["hills_model_sensitivity_fiducial_z4_yrinv"]
    assert hsens["H1_constant_anchor"] > hsens["H2_same_model_CK_MC"] > 0
    assert hsens["H3_mismatched_denom"] > 0
    checks.append(
        f"PASS Hills Broggi-beta MC (24sqrt2/85): cal={hmc['calibration_factor_to_sersante26']:.5f}, "
        f"r(1e4)={h_1e4:.5f}, median(beta|q=0.13)={hmc['beta_median_q0p13_mc']:.4f}; "
        f"fiducial per-lnM H1={hsens['H1_constant_anchor']:.2f}, H2={hsens['H2_same_model_CK_MC']:.2f}, H3={hsens['H3_mismatched_denom']:.2f} "
        f"(per-dex H2={hsens['H2_per_dex']:.2f}) yr^-1"
    )

    # 6. Multi-channel scenarios (NO double-counted spin!) & Fisher PSD check
    scen = synth_out["synthesis"]["scenarios"]
    for sname, sc in scen.items():
        cfg = sc["config"]
        if cfg["alush_boost"] > 1.0:
            assert cfg["spin"] == "a0", f"Double-counted spin in {sname}"
    assert scen["fiducial"]["config"]["alush_boost"] == 1.0
    assert scen["fiducial_alush3d_ablation"]["config"]["spin"] == "a0"
    assert scen["fiducial_alush3d_ablation"]["config"]["alush_boost"] == 2.15
    assert scen["conservative"]["integrated_z4_yrinv_1e4_1e7"]["total"] < scen["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["total"]
    assert scen["fiducial_per_dex_cmp"]["integrated_z4_yrinv_1e4_1e7"]["total"] < scen["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["total"]
    assert scen["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["total"] < scen["fiducial_alush3d_ablation"]["integrated_z4_yrinv_1e4_1e7"]["total"]
    assert scen["fiducial"]["integrated_z4_yrinv_1e4_1e7"]["total"] < scen["optimistic_recoil_on"]["integrated_z4_yrinv_1e4_1e7"]["total"]
    fish_full = synth_out["fisher_separability"]["with_e_cosiota_M"]
    fish_no_i = synth_out["fisher_separability"]["with_e_M_only"]
    assert fish_full["eigenvalues"][0] > 0.0
    assert fish_full["sigma_sqrtN_f_wet"] <= fish_no_i["sigma_sqrtN_f_wet"]
    checks.append(
        f"PASS Multi-channel synthesis (per ln M, single spin factor) & Fisher PSD: cons={scen['conservative']['integrated_z4_yrinv_1e4_1e7']['total']:.2f}, "
        f"fid={scen['fiducial']['integrated_z4_yrinv_1e4_1e7']['total']:.2f} (ablation={scen['fiducial_alush3d_ablation']['integrated_z4_yrinv_1e4_1e7']['total']:.2f}, "
        f"per-dex cmp={scen['fiducial_per_dex_cmp']['integrated_z4_yrinv_1e4_1e7']['total']:.2f}), "
        f"opt_on={scen['optimistic_recoil_on']['integrated_z4_yrinv_1e4_1e7']['total']:.2f} yr^-1; "
        f"sigma(f_wet)*sqrt(N)={fish_full['sigma_sqrtN_f_wet']:.4f} (w/ cos i) vs {fish_no_i['sigma_sqrtN_f_wet']:.4f} (w/o)"
    )

    # 7. Exact LHS global sensitivity consistency check (same rate functions + Eq. 30 cap + H2!)
    lhs = synth_out["global_sensitivity_lhs"]
    cc = lhs["consistency_checks"]
    assert lhs["uses_exact_synthesis_functions"] is True
    assert lhs["hills_model"] == "H2_on_grid"
    assert cc["Np0_abs_diff_yrinv"] < 1e-3, f"LHS N_p=0 mismatch: {cc}"
    assert cc["Np0_no_erosion_no_boost_yrinv"] < 12000.0, f"Eq. (30) cap missing in LHS: {cc}"
    assert cc["fiducial_rel_err"] < 1e-3 and cc["fiducial_hills_err"] < 1e-3 and cc["fiducial_wet_err"] < 1e-3, f"LHS fiducial mismatch: {cc}"
    assert lhs["total_rate_z4_yrinv"]["p05"] < lhs["total_rate_z4_yrinv"]["p50"] < lhs["total_rate_z4_yrinv"]["p95"]
    checks.append(
        f"PASS LHS exact-function sensitivity (N={lhs['n_samples']}, H2, Eq.30 cap, single spin): "
        f"N_p=0={cc['Np0_no_erosion_no_boost_yrinv']:.1f} yr^-1, total z<=4 [p05,p50,p95]="
        f"[{lhs['total_rate_z4_yrinv']['p05']:.2f}, {lhs['total_rate_z4_yrinv']['p50']:.2f}, {lhs['total_rate_z4_yrinv']['p95']:.2f}] yr^-1"
    )

    return checks


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    theorems = at.prove_identities()
    synth_out, csv_rows = ers.run_all()
    errata = at.verify_errata(synth_out["babak2017_reconciliation"])
    withdrawn_errata = at.verify_withdrawn_errata()
    checks = verify_assertions(theorems, errata, withdrawn_errata, synth_out)

    summary = {
        "problem": "PC-8585",
        "title": "Intrinsic rates of extreme mass-ratio inspirals by formation channel",
        "claim": "partial result",
        "theorems": theorems,
        "errata": errata,
        "withdrawn_errata": withdrawn_errata,
        "synthesis_bundle": synth_out,
        "checks": checks,
    }

    summary_path = RESULTS_DIR / "summary.json"
    summary_text = json.dumps(summary, indent=2, sort_keys=True) + "\n"
    summary_path.write_text(summary_text, encoding="utf-8")

    csv_path = RESULTS_DIR / "rate_grid_M_z.csv"
    fieldnames = [
        "scenario", "z", "log10_M_Msun", "extrapolated_AGN",
        "dRV_rel_Gpc3yr", "dRV_hills_Gpc3yr", "dRV_agn_Gpc3yr",
        "d2R_rel_yrinv", "d2R_hills_yrinv", "d2R_agn_yrinv",
    ]
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, lineterminator="\n")
        w.writeheader()
        w.writerows(csv_rows)

    s_sha = hashlib.sha256(summary_text.encode("utf-8")).hexdigest()
    c_sha = hashlib.sha256(csv_path.read_bytes()).hexdigest()

    lines = [
        "PC-8585 VERIFICATION REPORT (deterministic single-core CPU)",
        "=" * 64,
        *checks,
        "-" * 64,
        f"COSMOLOGY: DH={synth_out['cosmology']['DH_Gpc']:.6f} Gpc, V_eff(z<=4)={synth_out['cosmology']['V_eff_z4_Gpc3']:.4f} Gpc^3, V_eff(z<=4.5)={synth_out['cosmology']['V_eff_z4p5_Gpc3']:.4f} Gpc^3",
        "SCENARIO TOTALS (z <= 4, intrinsic, yr^-1):",
    ]
    for sname in ("conservative", "fiducial", "fiducial_alush3d_ablation", "fiducial_log10_interp_cmp", "fiducial_per_dex_cmp", "optimistic_recoil_on", "optimistic_recoil_off"):
        sc = synth_out["synthesis"]["scenarios"][sname]
        t_all = sc["integrated_z4_yrinv_1e4_1e7"]
        t_core = sc["integrated_z4_yrinv_1e5_1e7_no_extrap"]
        loc_all = sc["local_z0_Gpc3yr_1e4_1e7"]
        lines.append(
            f"  {sname:26s} | z=0[1e4-1e7]: {loc_all['total']:7.4f} (rel={loc_all['relaxation']:.4f}, H={loc_all['hills']:.4f}, AGN={loc_all['agn_disk']:.4f}) Gpc^-3yr^-1"
            f" | z<=4[1e4-1e7]: {t_all['total']:8.2f} (rel={t_all['relaxation']:.2f}, H={t_all['hills']:.2f}, AGN={t_all['agn_disk']:.2f}) yr^-1"
            f" | z<=4[1e5-1e7]: {t_core['total']:8.2f} yr^-1"
        )
    lines.extend([
        "-" * 64,
        f"SUMMARY_JSON_SHA256={s_sha}",
        f"RATE_GRID_CSV_SHA256={c_sha}",
        "ALL_CHECKS=PASS",
    ])
    out_text = "\n".join(lines) + "\n"
    (RESULTS_DIR / "check_output.txt").write_text(out_text, encoding="utf-8")
    print(out_text, end="")


if __name__ == "__main__":
    main()
