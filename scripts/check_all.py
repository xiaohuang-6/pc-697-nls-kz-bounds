#!/usr/bin/env python3
"""Master verification, C++17 cross-check, manifest check, hygiene check,
and 38-test adversarial tamper suite for PC-697.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if not __debug__ or sys.flags.optimize != 0:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is refused.\n")
    sys.exit(2)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest(root: str) -> int:
    mpath = os.path.join(root, "manifest.json")
    assert os.path.isfile(mpath), "manifest.json missing"
    m = json.load(open(mpath, "r", encoding="utf-8"))
    assert m["schema"] == "pc-manifest/1"
    assert m["problem"] == "PC-697"
    assert m["hash_algorithm"] == "sha256"
    expected = m["files"]
    actual: dict[str, str] = {}
    for dp, dns, fns in os.walk(root):
        dns[:] = sorted(d for d in dns if d not in {".git", "__pycache__", "work"})
        for fn in sorted(fns):
            if fn in {"manifest.json", "crosscheck_bin"} or fn.endswith((".pyc", ".pyo", ".o")):
                continue
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, root).replace(os.sep, "/")
            actual[rel] = sha256_file(full)
    if set(actual) != set(expected):
        missing = sorted(set(expected) - set(actual))
        extra = sorted(set(actual) - set(expected))
        raise AssertionError(f"Manifest file set mismatch: missing={missing}, extra={extra}")
    for rel, dig in expected.items():
        if actual[rel] != dig:
            raise AssertionError(f"Manifest SHA-256 mismatch for {rel}: {actual[rel]} != {dig}")
    assert m["file_count"] == len(expected)
    return len(expected)


def check_hygiene(root: str) -> tuple[int, int]:
    pyc_count = 0
    leak_hits = 0
    leak_patterns = [
        re.compile(r"/pscratch/"),
        re.compile(r"/global/homes/"),
        re.compile(r"private_sources"),
        re.compile(r"answer_keys"),
        re.compile(r"xhuang6@"),
        re.compile(r"ghp_[A-Za-z0-9]{20,}"),
        re.compile(r"OPENPHYSICS-BENCH CANARY"),
    ]
    for dp, dns, fns in os.walk(root):
        dns[:] = [d for d in dns if d != ".git"]
        for fn in fns:
            full = os.path.join(dp, fn)
            if fn.endswith((".pyc", ".pyo", ".pdf", ".tex")):
                pyc_count += 1
            if fn == "check_all.py":
                continue
            if fn.endswith((".md", ".py", ".cpp", ".sh", ".json", ".jsonl")):
                txt = open(full, "r", encoding="utf-8", errors="ignore").read()
                for pat in leak_patterns:
                    if pat.search(txt):
                        leak_hits += 1
                        print(f"LEAK HIT ({pat.pattern}) in {os.path.relpath(full, root)}", file=sys.stderr)
    return pyc_count, leak_hits


def check_markdown_math(path: str) -> None:
    txt = open(path, "r", encoding="utf-8").read()
    # Strip fenced code blocks before checking $ / $$
    stripped = re.sub(r"```.*?```", "", txt, flags=re.S)
    # Check no blockquote math fence
    assert "> ```math" not in txt, f"Forbidden blockquote math in {path}"
    dd_count = len(re.findall(r"\$\$", stripped))
    assert dd_count % 2 == 0, f"Unbalanced $$ in {path}: {dd_count}"
    no_dd = stripped.replace("$$", "")
    # Remove inline code spans before counting single $
    no_code = re.sub(r"`[^`\n]*`", "", no_dd)
    no_esc = no_code.replace(r"\$", "")
    d_count = no_esc.count("$")
    assert d_count % 2 == 0, f"Unbalanced $ in {path}: {d_count}"


def verify_t1_math(d: dict) -> None:
    assert d["symbolic_checks_passed"] is True
    assert abs(float(d["exact_constants"]["c_sharp_unit"]) - 0.5) < 1e-14
    c_weak = (3.0 - math.sqrt(5.0)) / 2.0
    assert abs(float(d["exact_constants"]["c_weak_unit_inv_phi2"]) - c_weak) < 1e-14
    assert float(d["max_quad_residual_arb"]) < 1e-70
    for row in d["z_table_unit_params"]:
        z = float(row["z_sigma3_over_nu"])
        e = float(row["eta_star_sharp"])
        ew = float(row["eta_weak_bound"])
        xi = float(row["xi_star_2_9"])
        assert e > ew > 0.0
        assert abs(e * e + 2.0 * e - z) <= 1e-12 * max(1.0, z)
        assert abs(xi - e * e / z) <= 1e-12 * max(1e-12, xi)


def verify_t2_math(d: dict) -> None:
    assert d["symbolic_checks_passed"] is True
    assert d["wke_scaling_all_d"]["shell_action_W_Q_exp"] == "+2/3"
    assert d["wke_scaling_all_d"]["s_star_true"] == "-1/3"
    assert d["wke_scaling_all_d"]["s_star_literal_typo"] == "+1/3"
    assert d["critical_hypoviscosity_alpha"] == "1/3"
    r = 2.0 ** (-2.0 / 3.0)
    ln2 = math.log(2.0)
    s0 = 1.0 / (1.0 - r)
    s1 = s0 + ln2 * r / (1.0 - r) ** 2
    s2 = s1 + ln2 * r / (1.0 - r) ** 2 + ln2 * ln2 * r * (1.0 + r) / (1.0 - r) ** 3
    assert abs(float(d["polylog_inverse_sums_S_beta"]["0"]) - s0) < 1e-13
    assert abs(float(d["polylog_inverse_sums_S_beta"]["1"]) - s1) < 1e-13
    assert abs(float(d["polylog_inverse_sums_S_beta"]["2"]) - s2) < 1e-13
    assert d["alpha_threshold_table_J200"][0]["status"] == "inconsistent_finite_sum"
    assert d["alpha_threshold_table_J200"][2]["status"] == "critical_log_divergent"
    assert d["alpha_threshold_table_J200"][4]["status"] == "consistent_supercritical"
    # Verify explicit sub-N_F condensate witness and H_IR scoping (repair of #14636 review)
    sc = d["scoping"]
    assert "H_IR" in sc["conj_1_1_plus_5_D_1mDelta_with_H_IR"]
    assert "not_inconsistent" in sc["conj_1_1_plus_5_D_1mDelta_without_H_IR"]
    assert "conditional on H_IR" in sc["N_F_rates_and_p_lt_alpha_plus_5_3"]
    w = d["sub_NF_condensate_witness"]
    assert w["satisfies_1_2_and_2_2_and_shell_bounds"] is True
    assert w["violates_6_2_at_s0"] is True
    assert float(w["balance_residual_k0"]) < 1e-70
    assert float(w["balance_residual_kIR"]) < 1e-70
    assert float(w["shell_D_weighted_sum_41"]) < float(w["shell_D_upper_5_S0"])
    f_sh = float(w["shell_wa_dissipation_fraction"])
    f_c = float(w["sub_NF_k0_wa_dissipation_fraction"])
    assert 0.0 < f_sh < 0.2 and abs(f_sh + f_c - 1.0) < 1e-13


def verify_t3_math(d: dict) -> None:
    assert d["symbolic_checks_passed"] is True
    assert d["dictionary"]["modulus_strictly_invariant"] is True
    t12 = d["theorem_1_2_analysis"]
    assert t12["covers_strong_driving_varrho_to_0"] is True
    assert t12["covers_balanced_varrho_O1"] is True
    assert t12["reaches_T_ge_Tfor_for_varrho_O1_or_to_0"] is False
    assert abs(float(t12["branch_checks_L_1e6_delta_0p05"]["min_Tkin_over_T_theorem_1_2"]) - 1e6 ** 0.1) < 1e-9
    w1 = t12["witness_varrho_eq_1"]
    w2 = t12["witness_varrho_to_0_strong_driving"]
    assert w1["satisfies_1_24_and_1_25"] is True and abs(float(w1["varrho_GH"]) - 1.0) < 1e-12
    assert float(w1["branch1_rel_resid"]) < 1e-70 and float(w1["T_over_Tfor"]) < 1e-2
    assert w2["satisfies_1_24_and_1_25"] is True and float(w2["varrho_GH"]) < 1e-3
    assert float(w2["branch1_rel_resid"]) < 1e-70 and float(w2["T_over_Tfor"]) < 1e-5
    t11 = d["theorem_1_1_ii_overlap"]
    assert t11["kappa_2_unbounded_above"] is True
    assert t11["p_range_eps0"] == "(2, 3)"
    p = float(d["double_check_points"]["sample_p"])
    p6 = float(d["double_check_points"]["sample_p_b6"])
    assert 2.0 < p < 3.0
    assert 2.25 < p6 < 3.0
    assert d["issue_2419_in_GH_window"]["inside_theorem_1_1"] is False
    assert d["issue_2419_in_GH_window"]["inside_theorem_1_2_finite_time"] is True


def verify_t4_math(d: dict) -> None:
    assert d["symbolic_checks_passed"] is True
    assert d["exponents"]["d3_mass_KZ_margin"] == "1/12"
    assert d["exponents"]["d3_energy_KZ_IR_excess"] == "1/4"
    assert d["exponents"]["d3_direct_log_exponent"] == "-1/3"
    ci = float(d["inverse_cascade_constants"]["Ci_hypergeometric_80dps"])
    assert abs(ci - 0.0757740446648) < 1e-11
    i32 = float(d["direct_cascade_boundary_layer"]["I_3_2_value"])
    izt32 = float(d["direct_cascade_boundary_layer"]["IZT_3_2_minus_value"])
    assert abs(i32 - (-4.0 * math.pi + 16.0 * math.log(2.0))) < 1e-13
    assert abs(izt32 - 3.0 * i32) < 1e-13
    assert float(d["direct_cascade_boundary_layer"]["boundary_layer_abs_err"]) < 1e-65
    assert float(d["inverse_cascade_constants"]["IZT_prime_rel_err_quad_vs_hyper"]) < 1e-10
    cd = float(d["direct_cascade_boundary_layer"]["Cd_from_IZT_32_minus_exact"])
    assert abs(cd - (-16.0 * math.pi**4 * izt32) ** (-1.0 / 3.0)) < 1e-14


def verify_t5_math(d: dict) -> None:
    assert d["symbolic_checks_passed"] is True
    assert d["gaussian_wick_kurtosis"]["sidon_4mode_exact_verified"] is True
    assert abs(float(d["continuous_shell_densities"]["d2_3_over_4pi"]) - 3.0 / (4.0 * math.pi)) < 1e-14
    assert abs(float(d["continuous_shell_densities"]["d3_7_over_6pi2"]) - 7.0 / (6.0 * math.pi**2)) < 1e-14
    # Monotone decrease in discretization error between smallest and largest M
    e2_lo = float(d["lattice_counts_2d"][0]["rel_err_vs_3_over_4pi"])
    e2_hi = float(d["lattice_counts_2d"][-1]["rel_err_vs_3_over_4pi"])
    e3_lo = float(d["lattice_counts_3d"][0]["rel_err_vs_7_over_6pi2"])
    e3_hi = float(d["lattice_counts_3d"][-1]["rel_err_vs_7_over_6pi2"])
    assert e2_hi < e2_lo / 10.0
    assert e3_hi < e3_lo / 10.0
    assert float(d["double_check_points"]["eps_max_5"]) > 0.0


def verify_audit(a: dict) -> None:
    cc = a["checked_by_calculation"]
    mm = a["manual_reading_only"]
    assert len(cc) >= 10 and len(mm) >= 8
    assert a["counts"]["checked_by_calculation"] == len(cc)
    assert a["counts"]["manual_reading_only"] == len(mm)
    nf = sum(1 for e in cc if e["status"] == "flagged")
    nm = sum(1 for e in cc if e["status"] == "matches")
    assert a["counts"]["flagged"] == nf and a["counts"]["matches"] == nm
    assert nf >= 5
    for e in cc:
        assert e["kind"] == "checked_by_calculation"
        assert e["status"] in {"flagged", "matches"}
        assert isinstance(e["discrepancy_metric"], (int, float))
    # Verify specific dynamic flags
    by_id = {e["id"]: e for e in cc}
    for fid in ["AUD-01", "AUD-02", "AUD-03", "AUD-04", "AUD-05", "AUD-08", "AUD-10"]:
        assert by_id[fid]["status"] == "flagged", f"{fid} should be flagged"
    for mid in ["AUD-06", "AUD-07", "AUD-09", "AUD-11"]:
        assert by_id[mid]["status"] == "matches", f"{mid} should match"


def run_cpp_crosscheck(t1: dict, t2: dict, t3: dict, t4: dict, t5: dict) -> dict:
    with tempfile.TemporaryDirectory() as td:
        bin_path = os.path.join(td, "crosscheck_bin")
        src_path = os.path.join(ROOT, "scripts", "crosscheck.cpp")
        subprocess.run(
            ["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", src_path, "-o", bin_path, "-lm"],
            check=True,
        )
        res = subprocess.run([bin_path], check=True, text=True, capture_output=True)
    cpp = json.loads(res.stdout)

    def max_rel(section: str, ref: dict) -> float:
        mx = 0.0
        for k, v_ref in ref.items():
            v_cpp = float(cpp[section][k])
            vr = float(v_ref)
            if isinstance(v_ref, int):
                assert int(cpp[section][k]) == v_ref, f"{section}.{k}: {cpp[section][k]} != {v_ref}"
            else:
                rel = abs(v_cpp - vr) / max(1e-30, abs(vr))
                mx = max(mx, rel)
        return mx

    e1 = max_rel("t1", t1["double_check_points"])
    e2 = max_rel("t2", t2["double_check_points"])
    e3 = max_rel("t3", t3["double_check_points"])
    e4 = max_rel("t4", t4["double_check_points"])
    e5 = max_rel("t5", t5["double_check_points"])
    assert e1 < 1e-14, f"C++ T1 err {e1}"
    assert e2 < 1e-14, f"C++ T2 err {e2}"
    assert e3 < 1e-14, f"C++ T3 err {e3}"
    assert e4 < 1e-9, f"C++ T4 err {e4}"  # 2D GL quadrature N=64 matches hypergeometric to <1e-10
    assert e5 < 1e-14, f"C++ T5 err {e5}"

    # Verify quadrature convergence N = 8 -> 16 -> 32 -> 64
    izt_ref = float(t4["double_check_points"]["IZT_prime_7_6"])
    err8 = abs(cpp["t4"]["IZT_prime_7_6_N8"] - izt_ref)
    err16 = abs(cpp["t4"]["IZT_prime_7_6_N16"] - izt_ref)
    err32 = abs(cpp["t4"]["IZT_prime_7_6_N32"] - izt_ref)
    err64 = abs(cpp["t4"]["IZT_prime_7_6_N64"] - izt_ref)
    assert err64 < err16 and err64 < err8 and err64 < 1e-9
    bl_ref = float(t4["double_check_points"]["IZT_3_2_minus"])
    bl16 = abs(cpp["t4"]["IZT_3_2_minus_N16"] - bl_ref)
    bl32 = abs(cpp["t4"]["IZT_3_2_minus_N32"] - bl_ref)
    bl64 = abs(cpp["t4"]["IZT_3_2_minus"] - bl_ref)
    assert bl64 <= bl32 + 1e-14 and bl64 <= bl16 + 1e-13 and bl64 < 1e-11

    return {
        "max_rel_err": {"T1": e1, "T2": e2, "T3": e3, "T4": e4, "T5": e5},
        "iztp_conv_abs_err": {"N8": err8, "N16": err16, "N32": err32, "N64": err64},
        "bl_conv_abs_err": {"N16": bl16, "N32": bl32, "N64": bl64},
    }


def run_tamper_suite(t1: dict, t2: dict, t3: dict, t4: dict, t5: dict, audit: dict) -> int:
    def must_fail(name: str, fn) -> None:
        failed = False
        try:
            fn()
        except (AssertionError, KeyError, ValueError, FileNotFoundError):
            failed = True
        assert failed, f"Tamper test FAILED to reject: {name}"

    import copy

    def mut(obj: dict, fn) -> dict:
        c = copy.deepcopy(obj)
        fn(c)
        return c

    tests: list[tuple[str, object]] = [
        # T1 tamper tests (6)
        ("T1_c_sharp_corrupt", lambda: verify_t1_math(mut(t1, lambda c: c["exact_constants"].__setitem__("c_sharp_unit", "0.49")))),
        ("T1_c_weak_corrupt", lambda: verify_t1_math(mut(t1, lambda c: c["exact_constants"].__setitem__("c_weak_unit_inv_phi2", "0.5")))),
        ("T1_eta_weak_beats_sharp", lambda: verify_t1_math(mut(t1, lambda c: c["z_table_unit_params"][0].__setitem__("eta_weak_bound", "1.0")))),
        ("T1_quad_resid_bad", lambda: verify_t1_math(mut(t1, lambda c: c.__setitem__("max_quad_residual_arb", "1e-50")))),
        ("T1_xi_mismatch", lambda: verify_t1_math(mut(t1, lambda c: c["z_table_unit_params"][5].__setitem__("xi_star_2_9", "0.99")))),
        ("T1_sym_false", lambda: verify_t1_math(mut(t1, lambda c: c.__setitem__("symbolic_checks_passed", False)))),
        # T2 tamper tests (6)
        ("T2_W_Q_sign_flip", lambda: verify_t2_math(mut(t2, lambda c: c["wke_scaling_all_d"].__setitem__("shell_action_W_Q_exp", "-2/3")))),
        ("T2_s_star_corrupt", lambda: verify_t2_math(mut(t2, lambda c: c["wke_scaling_all_d"].__setitem__("s_star_true", "+1/3")))),
        ("T2_alpha_crit_corrupt", lambda: verify_t2_math(mut(t2, lambda c: c.__setitem__("critical_hypoviscosity_alpha", "0")))),
        ("T2_S0_corrupt", lambda: verify_t2_math(mut(t2, lambda c: c["polylog_inverse_sums_S_beta"].__setitem__("0", "2.7")))),
        ("T2_S2_corrupt", lambda: verify_t2_math(mut(t2, lambda c: c["polylog_inverse_sums_S_beta"].__setitem__("2", "10.0")))),
        ("T2_alpha0_status_flip", lambda: verify_t2_math(mut(t2, lambda c: c["alpha_threshold_table_J200"][0].__setitem__("status", "consistent_supercritical")))),
        ("T2_sub_NF_witness_broken", lambda: verify_t2_math(mut(t2, lambda c: c["sub_NF_condensate_witness"].__setitem__("balance_residual_k0", "1e-5")))),
        ("T2_H_IR_scoping_stripped", lambda: verify_t2_math(mut(t2, lambda c: c["scoping"].__setitem__("N_F_rates_and_p_lt_alpha_plus_5_3", "unconditional")))),
        # T3 tamper tests (6)
        ("T3_modulus_inv_flip", lambda: verify_t3_math(mut(t3, lambda c: c["dictionary"].__setitem__("modulus_strictly_invariant", False)))),
        ("T3_T12_strong_flip", lambda: verify_t3_math(mut(t3, lambda c: c["theorem_1_2_analysis"].__setitem__("covers_strong_driving_varrho_to_0", False)))),
        ("T3_min_Tkin_over_T_corrupt", lambda: verify_t3_math(mut(t3, lambda c: c["theorem_1_2_analysis"]["branch_checks_L_1e6_delta_0p05"].__setitem__("min_Tkin_over_T_theorem_1_2", "1.0")))),
        ("T3_w1_varrho_corrupt", lambda: verify_t3_math(mut(t3, lambda c: c["theorem_1_2_analysis"]["witness_varrho_eq_1"].__setitem__("varrho_GH", "10.0")))),
        ("T3_kappa2_cap_readded", lambda: verify_t3_math(mut(t3, lambda c: c["theorem_1_1_ii_overlap"].__setitem__("kappa_2_unbounded_above", False)))),
        ("T3_sample_p_b6_out_of_band", lambda: verify_t3_math(mut(t3, lambda c: c["double_check_points"].__setitem__("sample_p_b6", "2.1")))),
        # T4 tamper tests (6)
        ("T4_margin_corrupt", lambda: verify_t4_math(mut(t4, lambda c: c["exponents"].__setitem__("d3_mass_KZ_margin", "1/6")))),
        ("T4_Ci_corrupt", lambda: verify_t4_math(mut(t4, lambda c: c["inverse_cascade_constants"].__setitem__("Ci_hypergeometric_80dps", "0.0758")))),
        ("T4_I32_corrupt", lambda: verify_t4_math(mut(t4, lambda c: c["direct_cascade_boundary_layer"].__setitem__("I_3_2_value", "-1.5")))),
        ("T4_ratio3_broken", lambda: verify_t4_math(mut(t4, lambda c: c["direct_cascade_boundary_layer"].__setitem__("IZT_3_2_minus_value", "-1.4760157254")))),
        ("T4_bl_err_large", lambda: verify_t4_math(mut(t4, lambda c: c["direct_cascade_boundary_layer"].__setitem__("boundary_layer_abs_err", "1e-10")))),
        ("T4_Cd_corrupt", lambda: verify_t4_math(mut(t4, lambda c: c["direct_cascade_boundary_layer"].__setitem__("Cd_from_IZT_32_minus_exact", "0.07575")))),
        # T5 tamper tests (5)
        ("T5_rho2d_corrupt", lambda: verify_t5_math(mut(t5, lambda c: c["continuous_shell_densities"].__setitem__("d2_3_over_4pi", "0.25")))),
        ("T5_rho3d_corrupt", lambda: verify_t5_math(mut(t5, lambda c: c["continuous_shell_densities"].__setitem__("d3_7_over_6pi2", "0.12")))),
        ("T5_2d_conv_broken", lambda: verify_t5_math(mut(t5, lambda c: c["lattice_counts_2d"][-1].__setitem__("rel_err_vs_3_over_4pi", "0.5")))),
        ("T5_sidon_false", lambda: verify_t5_math(mut(t5, lambda c: c["gaussian_wick_kurtosis"].__setitem__("sidon_4mode_exact_verified", False)))),
        ("T5_eps_max_zero", lambda: verify_t5_math(mut(t5, lambda c: c["double_check_points"].__setitem__("eps_max_5", "0")))),
        # Audit tamper tests (4)
        ("AUD_01_unflagged", lambda: verify_audit(mut(audit, lambda c: (c["checked_by_calculation"][0].__setitem__("status", "matches"), c["counts"].__setitem__("flagged", c["counts"]["flagged"] - 1), c["counts"].__setitem__("matches", c["counts"]["matches"] + 1))))),
        ("AUD_06_falsely_flagged", lambda: verify_audit(mut(audit, lambda c: (c["checked_by_calculation"][5].__setitem__("status", "flagged"), c["counts"].__setitem__("flagged", c["counts"]["flagged"] + 1), c["counts"].__setitem__("matches", c["counts"]["matches"] - 1))))),
        ("AUD_count_mismatch", lambda: verify_audit(mut(audit, lambda c: c["counts"].__setitem__("flagged", 99)))),
        ("AUD_08_unflagged", lambda: verify_audit(mut(audit, lambda c: (c["checked_by_calculation"][7].__setitem__("status", "matches"), c["counts"].__setitem__("flagged", c["counts"]["flagged"] - 1), c["counts"].__setitem__("matches", c["counts"]["matches"] + 1))))),
    ]

    for name, fn in tests:
        must_fail(name, fn)

    # Manifest SHA-256 tamper tests (3) in isolated temp copy
    with tempfile.TemporaryDirectory() as td:
        for rel in ["manifest.json", "LICENSE", "README.md", "proof.md", "verify.sh", "scripts", "data", "trace", "log.md"]:
            src = os.path.join(ROOT, rel)
            if not os.path.exists(src):
                continue
            dst = os.path.join(td, rel)
            if os.path.isdir(src):
                shutil.copytree(src, dst)
            else:
                shutil.copy2(src, dst)
        # 1. Corrupt byte in data/results_t1.json
        p_t1 = os.path.join(td, "data", "results_t1.json")
        orig = open(p_t1, "rb").read()
        open(p_t1, "wb").write(orig + b" ")
        must_fail("MANIFEST_byte_corrupt", lambda: verify_manifest(td))
        open(p_t1, "wb").write(orig)
        # 2. Extra unexpected file
        p_extra = os.path.join(td, "spoof.txt")
        open(p_extra, "w", encoding="utf-8").write("spoof")
        must_fail("MANIFEST_extra_file", lambda: verify_manifest(td))
        os.remove(p_extra)
        # 3. Missing tracked file
        os.remove(os.path.join(td, "LICENSE"))
        must_fail("MANIFEST_missing_file", lambda: verify_manifest(td))

    return len(tests) + 3


def check_opt_refusal() -> None:
    targets = [
        [sys.executable, "-O", "-B", os.path.join(ROOT, "scripts", "check_all.py")],
        [sys.executable, "-B", os.path.join(ROOT, "scripts", "check_all.py")],
        [sys.executable, "-O", "-B", os.path.join(ROOT, "scripts", "build_manifest.py")],
        ["bash", os.path.join(ROOT, "verify.sh")],
    ]
    for idx, cmd in enumerate(targets):
        env = os.environ.copy()
        if idx in (1, 3):
            env["PYTHONOPTIMIZE"] = "1"
        else:
            env.pop("PYTHONOPTIMIZE", None)
        res = subprocess.run(cmd, env=env, text=True, capture_output=True)
        assert res.returncode == 2, f"Refusal check {idx} returned {res.returncode}, expected literal 2: {res.stderr}"


def check_reproducibility(expected_json: dict[str, bytes]) -> None:
    # Re-run all 6 generators cleanly and verify byte-identical JSON output
    scripts = [
        ("prove_theorem_1.py", "data/results_t1.json"),
        ("prove_theorem_2.py", "data/results_t2.json"),
        ("prove_theorem_3.py", "data/results_t3.json"),
        ("prove_theorem_4.py", "data/results_t4.json"),
        ("prove_theorem_5.py", "data/results_t5.json"),
        ("audit_literature.py", "data/audit_report.json"),
    ]
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.pop("PYTHONOPTIMIZE", None)
    for sc, out_rel in scripts:
        subprocess.run([sys.executable, "-B", os.path.join(ROOT, "scripts", sc)], env=env, check=True, stdout=subprocess.DEVNULL)
        now = open(os.path.join(ROOT, out_rel), "rb").read()
        assert now == expected_json[out_rel], f"Non-deterministic output in {out_rel}"


def main() -> None:
    data_files = [
        "data/results_t1.json",
        "data/results_t2.json",
        "data/results_t3.json",
        "data/results_t4.json",
        "data/results_t5.json",
        "data/audit_report.json",
    ]
    expected_bytes = {rel: open(os.path.join(ROOT, rel), "rb").read() for rel in data_files}

    # 1. Re-run all theorem + audit generators and confirm byte-identical outputs
    check_reproducibility(expected_bytes)

    t1 = json.loads(expected_bytes["data/results_t1.json"])
    t2 = json.loads(expected_bytes["data/results_t2.json"])
    t3 = json.loads(expected_bytes["data/results_t3.json"])
    t4 = json.loads(expected_bytes["data/results_t4.json"])
    t5 = json.loads(expected_bytes["data/results_t5.json"])
    audit = json.loads(expected_bytes["data/audit_report.json"])

    # 2. Structural & mathematical checks
    verify_t1_math(t1)
    verify_t2_math(t2)
    verify_t3_math(t3)
    verify_t4_math(t4)
    verify_t5_math(t5)
    verify_audit(audit)

    # 3. Independent ISO C++17 cross-check & convergence
    cpp_res = run_cpp_crosscheck(t1, t2, t3, t4, t5)

    # 4. Adversarial tamper tests (38 total)
    n_tamper = run_tamper_suite(t1, t2, t3, t4, t5, audit)

    # 5. Refusal of -O and PYTHONOPTIMIZE=1 (literal exit code 2)
    check_opt_refusal()

    # 6. Manifest SHA-256 verification
    n_manifest = verify_manifest(ROOT)

    # 7. Hygiene & Markdown math checks
    pyc_count, leak_hits = check_hygiene(ROOT)
    assert pyc_count == 0, f"PYC/PDF/TEX leak count={pyc_count}"
    assert leak_hits == 0, f"LEAK_HITS={leak_hits}"
    for md in ["README.md", "proof.md", "log.md"]:
        p = os.path.join(ROOT, md)
        if os.path.isfile(p):
            check_markdown_math(p)

    errs = cpp_res["max_rel_err"]
    print(f"TAMPER={n_tamper}/{n_tamper} REJECTED")
    print(f"MANIFEST={n_manifest} FILES VERIFIED")
    print(f"PYC_COUNT={pyc_count} LEAK_HITS={leak_hits}")
    print("OPT_REFUSAL=EXIT_2")
    print(
        f"CPP17_MAX_REL_ERR: T1={errs['T1']:.2e} T2={errs['T2']:.2e} "
        f"T3={errs['T3']:.2e} T4={errs['T4']:.2e} T5={errs['T5']:.2e}"
    )
    print(
        f"T4_IZTP_CONV: N8={cpp_res['iztp_conv_abs_err']['N8']:.2e} "
        f"N16={cpp_res['iztp_conv_abs_err']['N16']:.2e} "
        f"N32={cpp_res['iztp_conv_abs_err']['N32']:.2e} "
        f"N64={cpp_res['iztp_conv_abs_err']['N64']:.2e}"
    )
    print(
        f"T4_BL_CONV: N16={cpp_res['bl_conv_abs_err']['N16']:.2e} "
        f"N32={cpp_res['bl_conv_abs_err']['N32']:.2e} "
        f"N64={cpp_res['bl_conv_abs_err']['N64']:.2e}"
    )
    print("CHECK_ALL=PASS")


if __name__ == "__main__":
    main()
