#!/usr/bin/env python3
"""23/23 adversarial tamper tests for PC-8585 verification suite.

Each test copies the repository into an isolated temporary directory, injects
a targeted corruption into data, code, results, or manifest, and asserts that
verification or manifest checking REJECTS the tampered state.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def check_manifest(root: Path) -> bool:
    mpath = root / "manifest.json"
    if not mpath.exists():
        return False
    m = json.loads(mpath.read_text(encoding="utf-8"))
    files = m.get("files", {})
    if not files:
        return False
    for rel, expected_sha in files.items():
        p = root / rel
        if not p.is_file():
            return False
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        if got != expected_sha:
            return False
    return True


def run_verify(root: Path) -> bool:
    import os
    full_env = dict(os.environ)
    full_env["PYTHONDONTWRITEBYTECODE"] = "1"
    full_env["OMP_NUM_THREADS"] = "1"
    p = subprocess.run(
        [sys.executable, str(root / "scripts" / "verify_all.py")],
        cwd=str(root),
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        env=full_env,
        timeout=120,
    )
    return p.returncode == 0


def copy_repo(dst: Path) -> None:
    shutil.copytree(REPO_ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))


def make_tests():
    def mut_replace(rel: str, old: str, new: str):
        def fn(root: Path) -> bool:
            p = root / rel
            txt = p.read_text(encoding="utf-8")
            assert old in txt, f"{old!r} not in {rel}"
            p.write_text(txt.replace(old, new, 1), encoding="utf-8")
            return not run_verify(root)
        return fn

    def mut_manifest_byte(rel: str, suffix: str = " "):
        def fn(root: Path) -> bool:
            p = root / rel
            p.write_text(p.read_text(encoding="utf-8") + suffix, encoding="utf-8")
            return not check_manifest(root)
        return fn

    def mut_manifest_delete(rel: str):
        def fn(root: Path) -> bool:
            (root / rel).unlink()
            return not check_manifest(root)
        return fn

    return [
        ("T01_dehnen_sign_flip", mut_replace("scripts/analytic_theorems.py", "phi_32_target = -2 * G * M / ra", "phi_32_target = +2 * G * M / ra")),
        ("T02_dehnen_missing_ra", mut_replace("scripts/analytic_theorems.py", "phi_32_target = -2 * G * M / ra", "phi_32_target = -2 * G * M")),
        ("T03_fp_flux_sign", mut_replace("scripts/analytic_theorems.py", "-sp.Rational(1, 2) * Lm**2 / trlx", "sp.Rational(1, 2) * Lm**2 / trlx")),
        ("T04_ck_norm_break", mut_replace("scripts/analytic_theorems.py", "ck_target = Rq - 1 - sp.log(Rq)", "ck_target = Rq + 1 - sp.log(Rq)")),
        ("T05_peters_merge_coeff_half", mut_replace("scripts/analytic_theorems.py", "t_merge_target = sp.Rational(24, 85) * sp.sqrt(2)", "t_merge_target = sp.Rational(12, 85) * sp.sqrt(2)")),
        ("T06_schw_ibco_wrong", mut_replace("scripts/analytic_theorems.py", 'r_u.subs(Ls, 4 * rg) - 4 * rg', 'r_u.subs(Ls, 4 * rg) - 8 * rg')),
        ("T07_kerr_aeff_6_minus_4g", mut_replace("scripts/analytic_theorems.py", "5 / (6 - 2 * gam)", "5 / (6 - 4 * gam)")),
        ("T08_q_factor_4_break", mut_replace("scripts/analytic_theorems.py", "4 * D_s * P_s / Rlc_s", "D_s * P_s / Rlc_s")),
        ("T09_t_iota_factor_break", mut_replace("scripts/analytic_theorems.py", "assert inc_avg == sp.Rational(1, 2)", "assert inc_avg == sp.Rational(1, 4)")),
        ("T10_xue26_table2_corrupt", mut_replace("data/xue2026_table2.csv", "5.0,0.0,3845,2286,", "5.0,0.0,3845,22860,")),
        ("T11_babak17_missing_row", mut_replace("data/babak2017_models.csv", "M12,Barausse12,a98,no,Gultekin09,0,10,20000,4219,2279,arXiv:1703.09722v2 Table I\n", "")),
        ("T12_errata_E6_aeff_tamper", mut_replace("scripts/analytic_theorems.py", '"exact_exp_at_BW_7_4": exp_exact,', '"exact_exp_at_BW_7_4": 3.0,')),
        ("T13_errata_E10_phi3_tamper", mut_replace("scripts/analytic_theorems.py", "1e-4 / 5e-5", "1.0")),  # fallback check via ratio literal
        ("T14_manifest_proof_tamper", mut_manifest_byte("proof.md")),
        ("T15_manifest_summary_tamper", mut_manifest_byte("results/summary.json")),
        ("T16_manifest_csv_tamper", mut_manifest_byte("results/rate_grid_M_z.csv")),
        ("T17_manifest_trace_tamper", mut_manifest_byte("trace/events.jsonl")),
        ("T18_manifest_data_readme_tamper", mut_manifest_byte("data/README.md")),
        ("T19_manifest_delete_alush_csv", mut_manifest_delete("data/alush2026_table1.csv")),
        ("T20_manifest_delete_check_txt", mut_manifest_delete("results/check_output.txt")),
        ("T21_double_count_kerr_spin", mut_replace(
            "scripts/emri_rates_synthesis.py",
            '"cusp_erosion": True, "alush_boost": 1.0, "mu_bin": 0.20, "hills_model": "H2",\n            "agn_mf": "Phi3_corr", "erdf": "xi1", "recoil": True, "interp": "linear",',
            '"cusp_erosion": True, "alush_boost": 2.15, "mu_bin": 0.20, "hills_model": "H2",\n            "agn_mf": "Phi3_corr", "erdf": "xi1", "recoil": True, "interp": "linear",',
        )),
        ("T22_lhs_bypass_kappa_cap", mut_replace(
            "scripts/emri_rates_synthesis.py",
            "np0_lhs, _ = eval_dry_sample(0.0, 1.0, 0.20, 1.0, \"a98\", 1.0, 0.0)",
            "np0_lhs = 20920.0",
        )),
        ("T23_lhs_H1_instead_of_H2", mut_replace(
            "scripts/emri_rates_synthesis.py",
            "dRV_hil = dRV_rel * (mu_val / (1.0 - mu_val)) * H2_curve[None, :] * hcal_val",
            "dRV_hil = dRV_rel * (mu_val / (1.0 - mu_val)) * (156.0 / 1344.0) * hcal_val",
        )),
    ]


def main() -> None:
    tests = make_tests()
    # Fix T13 to target an exact string present in updated E10 of analytic_theorems.py
    def t13_fn(root: Path) -> bool:
        p = root / "scripts" / "analytic_theorems.py"
        txt = p.read_text(encoding="utf-8")
        old = '"phi3_over_0p01_barausse12_lnM": round(1e-4 / b12_0p01_dex, 4),'
        assert old in txt
        p.write_text(txt.replace(old, '"phi3_over_0p01_barausse12_lnM": 2.0,', 1), encoding="utf-8")
        return not run_verify(root)

    tests[12] = ("T13_errata_E10_phi3_tamper", t13_fn)

    passed = 0
    for name, fn in tests:
        with tempfile.TemporaryDirectory(prefix="pc8585_tamper_") as td:
            dst = Path(td) / "repo"
            copy_repo(dst)
            ok = False
            try:
                ok = fn(dst)
            except Exception as exc:
                print(f"FAIL {name}: unexpected error {exc}")
                ok = False
            status = "REJECTED_OK" if ok else "MISSED"
            print(f"TAMPER {name:34s} -> {status}")
            if ok:
                passed += 1
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(tests)}")
    if passed != len(tests):
        sys.exit(1)


if __name__ == "__main__":
    main()
