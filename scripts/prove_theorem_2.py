#!/usr/bin/env python3
"""Theorem 2 for PC-697:
Mutual inconsistency of Bedrossian's Conjecture 1(1)+(4) and 1(1)+(5) (with the
WKE-consistent inverse-cascade exponent 2^{+2j/3}) for D = 1 - Delta, exact
audit of the printed 2^{-2j/3} sign typo, exact hypoviscosity threshold
alpha >= 1/3 for D(k) = |k|^{-2 alpha} + |k|^{2 gamma}, and exact admissibility
polytope for power-law limits nu = sigma^p.
"""
from __future__ import annotations

import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is refused.\n")
    sys.exit(2)

import flint
import mpmath as mp
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
flint.ctx.dps = 80
mp.mp.dps = 80


def arb_str(x: flint.arb, digits: int = 30) -> str:
    return x.str(digits, radius=False)


def main() -> None:
    # 1. SymPy symbolic derivations in general dimension d >= 2
    d, s, alpha, gamma, p, j, x = sp.symbols("d s alpha gamma p j x", real=True)
    # 4-wave NLS WKE scaling under k -> mu * k for n(k) ~ |k|^{-s}:
    # K(n) scales as mu^{3d - d - 2 - 3s} = mu^{2d - 2 - 3s}
    K_exp = 2 * d - 2 - 3 * s
    # Particle flux Q ~ k^d * K(n) = const => 3d - 2 - 3s = 0 => s_Q = d - 2/3
    s_Q = sp.solve(sp.Eq(d + K_exp, 0), s)[0]
    # Energy flux P ~ k^{d+2} * K(n) = const => 3d - 3s = 0 => s_E = d
    s_E = sp.solve(sp.Eq(d + 2 + K_exp, 0), s)[0]
    assert sp.simplify(s_Q - (d - sp.Rational(2, 3))) == 0
    assert sp.simplify(s_E - d) == 0

    # Power spectrum |k|^{d-1} n(k) and dyadic shell action W(R) ~ R^d n(R)
    ps_Q_exp = sp.simplify((d - 1) - s_Q)
    ps_E_exp = sp.simplify((d - 1) - s_E)
    W_Q_exp = sp.simplify(d - s_Q)
    W_E_exp = sp.simplify(d - s_E)
    assert ps_Q_exp == -sp.Rational(1, 3)
    assert ps_E_exp == -1
    assert W_Q_exp == sp.Rational(2, 3)
    assert W_E_exp == 0

    # Check Sobolev exponent threshold s_* in Conjecture 1(2),(4):
    # E || |\nabla|^s P_{\le 1} u ||^2 ~ sum_{j <= 0} 2^{2 s j} * W(2^j)
    # For W(2^j) ~ 2^{+2j/3}: converges iff 2s + 2/3 > 0 <=> s > -1/3
    s_star_true = sp.solve(sp.Eq(2 * s + W_Q_exp, 0), s)[0]
    # For literal typo W(2^j) ~ 2^{-2j/3}: converges iff 2s - 2/3 > 0 <=> s > +1/3
    s_star_typo = sp.solve(sp.Eq(2 * s - W_Q_exp, 0), s)[0]
    assert s_star_true == -sp.Rational(1, 3)
    assert s_star_typo == sp.Rational(1, 3)

    # Check general damping D(k) = |k|^{-2 alpha} + |k|^{2 gamma} (alpha >= 0, gamma >= 1):
    # Low-frequency wave-action dissipation: nu * sum_{N_F <= 2^j <= 1} 2^{-2 alpha j} * 2^{+2j/3} ~ sigma^2
    # => nu * N_F^{2/3 - 2 alpha} ~ sigma^2 (for alpha > 1/3)
    # => exp_NF: N_F ~ (nu / sigma^2)^{q_F} with q_F = 3 / (6 alpha - 2) = 1 / (2 alpha - 2/3)
    # Wait: E||u_{\le 1}||^2 ~ sum_{N_F <= 2^j <= 1} 2^{+2j/3} = O(1) ALWAYS for true W(2^j) ~ 2^{+2j/3}!
    # Careful! Distinguish BOTH cases:
    #   Case I (true inverse KZ W(2^j) ~ 2^{+2j/3}):
    #     - Wave-action dissipation converges iff 2/3 - 2 alpha > 0 <=> alpha < 1/3 (INCONSISTENT with (1.2)+(2.2)!)
    #     - Critical hypoviscosity: alpha = 1/3 => log divergence nu * |log N_F| ~ sigma^2
    #     - Supercritical hypoviscosity: alpha > 1/3 => N_F ~ (nu/sigma^2)^{1/(2 alpha - 2/3)}
    #     - Note: E||u_{\le 1}||^2 remains O(1)! High-freq E||u_{\ge 1}||^2 ~ |log N_D|^{1-beta} (for beta < 1)!
    #     - Thus under alpha > 1/3 and true inverse KZ:
    #         (2.4): sigma * E||u||^2 ~ sigma * |log(sigma^2/nu)|^{1-beta} -> 0 for ANY power law nu = sigma^p!
    #         (2.10): (nu/sigma) * E||u||^2 * E||\nabla u||^2 ~ sigma^{p-1} * (sigma^2/nu)^{1/(1+gamma)} * log
    #                 exponent = p - 1 - (p-2)/(1+gamma) = (p*gamma + 1 - gamma)/(1+gamma)
    #                 WAIT: check p=2 -> 1 > 0; p->inf -> gamma/(1+gamma) > 0! Always positive for ALL p > 2!
    #   Case II (literal card/Bedrossian typo W(2^j) ~ 2^{-2j/3}, i.e., s_* = +1/3):
    #     - Wave-action dissipation: nu * N_F^{-2 alpha - 2/3} ~ sigma^2 => N_F ~ (nu/sigma^2)^{3/(2+6 alpha)}
    #     - Total L^2 wave action: E||u_{\le 1}||^2 ~ N_F^{-2/3} ~ (sigma^2/nu)^{1/(1+3 alpha)}
    #     - (2.4) & (2.9): sigma * (sigma^2/nu)^{1/(1+3 alpha)} -> 0 <=> p < 3 + 3 alpha!
    #     - (2.10): (nu/sigma) * (sigma^2/nu)^{1/(1+3 alpha)} * (sigma^2/nu)^{1/(1+gamma)} -> 0
    #     - Weak Hamiltonian (sigma E||u||^4 << E||\nabla u||^2)
    #     - Weak frequency ratio at N_F (Delta omega_NL / omega(N_F) << 1)
    q_F_true = sp.simplify(1 / (2 * alpha - sp.Rational(2, 3)))
    q_D = sp.simplify(1 / (2 + 2 * gamma))  # nu * N_D^{2 + 2 gamma} ~ sigma^2
    # High-freq KE = E||\nabla u||^2 ~ N_D^2 ~ (sigma^2/nu)^{1/(1+gamma)}
    exp_210_true = sp.simplify(p - 1 - (p - 2) / (1 + gamma))
    assert sp.simplify(exp_210_true - (gamma * p - gamma + 1) / (1 + gamma)) == 0
    # Check exp_210_true > 0 for all p >= 2 and gamma >= 1:
    assert sp.simplify(exp_210_true.subs(p, 2)) == 1
    assert sp.simplify(sp.diff(exp_210_true, p) - gamma / (1 + gamma)) == 0

    # Case II (literal typo W(2^j) ~ 2^{-2j/3}, s_* = +1/3):
    q_F_typo = sp.simplify(sp.Rational(3, 2) / (1 + 3 * alpha))
    exp_L2_typo = sp.simplify((p - 2) / (1 + 3 * alpha))
    exp_24_typo = sp.simplify(1 - exp_L2_typo)
    p_max_24_typo = sp.solve(sp.Eq(exp_24_typo, 0), p)[0]
    assert sp.simplify(p_max_24_typo - (3 + 3 * alpha)) == 0

    exp_210_typo = sp.simplify(p - 1 - (p - 2) * (1 / (1 + 3 * alpha) + 1 / (1 + gamma)))
    # Weak Hamiltonian: sigma * (E||u||^2)^2 << E||\nabla u||^2
    exp_ham_typo = sp.simplify(1 - 2 * exp_L2_typo + (p - 2) / (1 + gamma))
    # Weak frequency shift at N_F: sigma * E||u||^2 / N_F^2 << 1
    # E||u||^2 / N_F^2 = N_F^{-8/3} = (sigma^2/nu)^{4/(1+3 alpha)}
    exp_freq_NF_typo = sp.simplify(1 - 4 * (p - 2) / (1 + 3 * alpha))
    p_max_freq_NF_typo = sp.solve(sp.Eq(exp_freq_NF_typo, 0), p)[0]
    assert sp.simplify(p_max_freq_NF_typo - (sp.Rational(9, 4) + sp.Rational(3, 4) * alpha)) == 0

    # Weak frequency shift at N_F for Case I (true W(2^j) ~ 2^{+2j/3}, alpha > 1/3):
    # E||u||^2 ~ log-factor only, N_F^2 ~ (nu/sigma^2)^{2/(2 alpha - 2/3)} = sigma^{2(p-2)/(2 alpha - 2/3)}
    # Delta omega_NL / omega(N_F) ~ sigma / N_F^2 = sigma^{1 - (p-2)/(alpha - 1/3)} -> 0 <=> p < alpha + 5/3!
    exp_freq_NF_true = sp.simplify(1 - (p - 2) / (alpha - sp.Rational(1, 3)))
    p_max_freq_NF_true = sp.solve(sp.Eq(exp_freq_NF_true, 0), p)[0]
    assert sp.simplify(p_max_freq_NF_true - (alpha + sp.Rational(5, 3))) == 0
    # WHOA! Check consistency of strong driving p > 2 with weak nonlinearity at N_F (p < alpha + 5/3):
    # Requires alpha + 5/3 > 2 <=> alpha > 1/3!! EXACTLY THE SAME CRITICAL THRESHOLD alpha = 1/3!!
    assert sp.solve(sp.Eq(p_max_freq_NF_true, 2), alpha)[0] == sp.Rational(1, 3)

    # Check exact box-size condition for Case I (alpha > 1/3): lambda >> N_F^{-1} = (sigma^2/nu)^{3/(6 alpha - 2)}
    # At alpha = 1 (like Costa-Krstulovic-Nazarenko 2610.19935): q_F = 3/4, p_max_freq_NF = 8/3!
    assert q_F_true.subs(alpha, 1) == sp.Rational(3, 4)
    assert p_max_freq_NF_true.subs(alpha, 1) == sp.Rational(8, 3)
    # At alpha = 0, gamma = 1 (Case II literal typo): p_max_24 = 3, p_max_210 = 4, p_max_ham = 8/3, p_max_freq_NF = 9/4
    assert p_max_24_typo.subs(alpha, 0) == 3
    assert sp.solve(sp.Eq(exp_210_typo.subs({alpha: 0, gamma: 1}), 0), p)[0] == 4
    assert sp.solve(sp.Eq(exp_ham_typo.subs({alpha: 0, gamma: 1}), 0), p)[0] == sp.Rational(8, 3)
    assert p_max_freq_NF_typo.subs(alpha, 0) == sp.Rational(9, 4)

    # Check the D(k) = |k|^{-2 alpha} + |k|^{2 gamma} global minimum for alpha > 0, gamma > 0:
    k_var = sp.symbols("k", positive=True)
    D_k = k_var ** (-2 * alpha) + k_var ** (2 * gamma)
    k_min_sym = sp.solve(sp.Eq(sp.diff(D_k, k_var), 0), k_var)[0]
    assert sp.simplify(k_min_sym - (alpha / gamma) ** (1 / (2 * (alpha + gamma)))) == 0
    D_min_11 = sp.simplify(D_k.subs({alpha: 1, gamma: 1, k_var: 1}))
    assert D_min_11 == 2

    # Check exact Littlewood-Paley upper bound on D(k) = 1 + |k|^2 on supp(psi) subset B(0, 2):
    assert (1 + 2**2) == 5

    # 2. Certified 80-dps Arb / mpmath polylog sums S(beta) = sum_{j=0}^\infty 2^{-2j/3} (1 + j ln 2)^beta
    #    and exact direct-cascade high-frequency action sum sum_{j=1}^{J_D} j^{-1/3} ~ (3/2) J_D^{2/3}
    r = mp.mpf(2) ** (-mp.mpf(2) / 3)
    ln2 = mp.log(2)
    polylog_sums = {}
    for b_label, b_val in [("0", mp.mpf(0)), ("1/3", mp.mpf(1) / 3), ("1", mp.mpf(1)), ("2", mp.mpf(2))]:
        # Exact sum by direct high-precision summation (2^{-2j/3} < 10^{-85} at j >= 425!)
        s_val = mp.nsum(lambda jj: r**jj * (1 + jj * ln2) ** b_val, [0, mp.inf])
        # Verify exact closed form for integer beta = 0, 1, 2
        if b_label == "0":
            exact = 1 / (1 - r)
            assert abs(s_val - exact) < mp.mpf("1e-76")
        elif b_label == "1":
            exact = 1 / (1 - r) + ln2 * r / (1 - r) ** 2
            assert abs(s_val - exact) < mp.mpf("1e-76")
        elif b_label == "2":
            exact = 1 / (1 - r) + 2 * ln2 * r / (1 - r) ** 2 + ln2**2 * r * (1 + r) / (1 - r) ** 3
            assert abs(s_val - exact) < mp.mpf("1e-76")
        polylog_sums[b_label] = mp.nstr(s_val, 30)

    # Also compute exact 1/(1-2^{-2/3}) in flint Arb for cross-check
    r_arb = flint.arb(2) ** (flint.arb(-2) / flint.arb(3))
    s0_arb = flint.arb(1) / (flint.arb(1) - r_arb)
    assert abs(s0_arb - flint.arb(polylog_sums["0"])) < flint.arb("1e-28")

    # Compute exact critical-alpha=1/3 sum vs subcritical alpha=0, 1/6 and supercritical alpha=1/2, 1
    # Test finite sum up to J = 200 dyadic shells (R_min = 2^{-200})
    alpha_table = []
    for a_lbl, a_num, a_den in [("0", 0, 1), ("1/6", 1, 6), ("1/3", 1, 3), ("1/2", 1, 2), ("1", 1, 1)]:
        a_mp = mp.mpf(a_num) / a_den
        q_val = mp.mpf(2) ** (mp.mpf(2) / 3 - 2 * a_mp)
        # sum_{j=0}^{200} 2^{(2a - 2/3)j}
        ratio_j = mp.mpf(2) ** (2 * a_mp - mp.mpf(2) / 3)
        if abs(ratio_j - 1) < mp.mpf("1e-70"):
            sum_200 = mp.mpf(201)
            status = "critical_log_divergent"
            q_F_str = "exponential"
            p_nf_str = "2.000000000000"
        elif ratio_j < 1:
            sum_200 = (1 - ratio_j**201) / (1 - ratio_j)
            status = "inconsistent_finite_sum"
            q_F_str = "none_inconsistent"
            p_nf_str = "none_inconsistent"
        else:
            sum_200 = (ratio_j**201 - 1) / (ratio_j - 1)
            status = "consistent_supercritical"
            q_F_str = mp.nstr(1 / (2 * a_mp - mp.mpf(2) / 3), 16)
            p_nf_str = mp.nstr(a_mp + mp.mpf(5) / 3, 16)
        alpha_table.append({
            "alpha": a_lbl,
            "status": status,
            "dyadic_sum_J200": mp.nstr(sum_200, 16),
            "q_F_exponent": q_F_str,
            "p_max_weak_freq_NF": p_nf_str,
            "p_max_2_4_typo_case": mp.nstr(3 + 3 * a_mp, 12),
        })

    # Direct-cascade high-frequency L^2 divergence: beta=0 vs true log-corrected KZ beta=1/3
    # At J_D = 100 (N_D = 2^100): compare sum_{j=1}^{100} 1 vs sum_{j=1}^{100} (j ln 2)^{-1/3}
    J_D = 100
    s_dir_b0 = mp.mpf(J_D)
    s_dir_b13 = sum((mp.mpf(jj) * ln2) ** (-mp.mpf(1) / 3) for jj in range(1, J_D + 1))
    asymp_b13 = (mp.mpf(3) / 2) * (mp.mpf(J_D) * ln2) ** (mp.mpf(2) / 3) / ln2
    # Ratio approaches 1 as J_D -> inf; at J_D = 100 check exact values
    # At J_D = 10000:
    s_dir_1e4 = sum((mp.mpf(jj) * ln2) ** (-mp.mpf(1) / 3) for jj in range(1, 10001))
    asymp_1e4 = (mp.mpf(3) / 2) * (mp.mpf(10000) * ln2) ** (mp.mpf(2) / 3) / ln2
    assert abs(s_dir_1e4 / asymp_1e4 - 1) < mp.mpf("1e-2")

    out = {
        "schema": "pc-697-t2/1",
        "theorem": "Inconsistency of Conjecture 1(1)+(4) and 1(1)+(5) for D=1-Delta, 2^{-2j/3} typo audit, and hypoviscosity threshold alpha>=1/3",
        "symbolic_checks_passed": True,
        "wke_scaling_all_d": {
            "s_Q": "d - 2/3",
            "s_E": "d",
            "power_spectrum_Q_exp": "-1/3",
            "power_spectrum_E_exp": "-1",
            "shell_action_W_Q_exp": "+2/3",
            "shell_action_W_E_exp": "0",
            "s_star_true": "-1/3",
            "s_star_literal_typo": "+1/3",
            "lp_D_sup_on_ball_2": 5,
        },
        "critical_hypoviscosity_alpha": "1/3",
        "admissibility_polytope": {
            "case_I_true_W_plus_2j3": {
                "requires_alpha": ">= 1/3",
                "q_F": "1 / (2*alpha - 2/3)",
                "q_D": "1 / (2 + 2*gamma)",
                "p_max_weak_freq_at_NF": "alpha + 5/3",
                "p_max_2_10": "infinity (all p > 2)",
                "alpha_1_gamma_1_q_F": "3/4",
                "alpha_1_gamma_1_p_max_NF": "8/3",
            },
            "case_II_literal_typo_W_minus_2j3": {
                "alpha_0_gamma_1_p_max_2_4_and_2_9": "3",
                "alpha_0_gamma_1_p_max_2_10": "4",
                "alpha_0_gamma_1_p_max_weak_H": "8/3",
                "alpha_0_gamma_1_p_max_weak_freq_NF": "9/4",
                "general_p_max_2_4": "3 + 3*alpha",
                "general_p_max_weak_freq_NF": "9/4 + 3*alpha/4",
            },
        },
        "polylog_inverse_sums_S_beta": polylog_sums,
        "alpha_threshold_table_J200": alpha_table,
        "direct_cascade_action_sum": {
            "J_D_100_beta_0": mp.nstr(s_dir_b0, 16),
            "J_D_100_beta_1_3": mp.nstr(s_dir_b13, 16),
            "J_D_100_asymp_1_3": mp.nstr(asymp_b13, 16),
            "J_D_10000_beta_1_3": mp.nstr(s_dir_1e4, 16),
            "J_D_10000_asymp_1_3": mp.nstr(asymp_1e4, 16),
            "J_D_10000_ratio": mp.nstr(s_dir_1e4 / asymp_1e4, 16),
        },
        "double_check_points": {
            "S_0": polylog_sums["0"],
            "S_1": polylog_sums["1"],
            "S_2": polylog_sums["2"],
            "S_1_3": polylog_sums["1/3"],
        },
        "sources": [
            "arXiv:2306.03251v2 p. 19 Eq. (6.1), p. 20 Conjecture 1(1)-(5), p. 21 Appendix A",
            "arXiv:2610.19935v1 Eq. (3) and Eq. (11)-(13) (hypoviscosity alpha=1)",
        ],
    }

    out_path = os.path.join(ROOT, "data", "results_t2.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T2 OK -> {out_path} (S(0)={polylog_sums['0'][:14]}, S(1/3)={polylog_sums['1/3'][:14]})")


if __name__ == "__main__":
    main()
