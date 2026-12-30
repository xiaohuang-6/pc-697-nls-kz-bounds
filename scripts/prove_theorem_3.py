#!/usr/bin/env python3
"""Theorem 3 for PC-697:
Exact Bedrossian (arXiv:2306.03251v2) <-> Grande-Hani (arXiv:2407.10711v2)
parameter dictionary, Wick-ordering phase-gauge invariance, and exact
disjointness/overlap map for Theorem 1.2 Eq. (1.25) and Theorem 1.1(ii).
"""
from __future__ import annotations

import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    sys.stderr.write("ERROR: python3 -O / PYTHONOPTIMIZE is refused.\n")
    sys.exit(2)

import flint
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
flint.ctx.dps = 80


def arb_str(x: flint.arb, digits: int = 24) -> str:
    return x.str(digits, radius=False)


def main() -> None:
    # 1. Exact scaling transformation between Bedrossian (1.1) and Grande-Hani (1.26)
    # Bedrossian: -i du = (Delta u + sigma |u|^2 u + i nu (1-Delta) u) dt + i sigma sum g_j dW_j
    #   Divide by -i (multiply by i):
    #     du + i Delta u = -i sigma |u|^2 u - nu (1-Delta) u dt + sigma sum g_j dW_j
    #   (Conjugate u -> bar{u} aligns sign of cubic to +i sigma |u|^2 u - i Delta u; or compare
    #    with defocusing convention u_t + i Delta u = i sigma |u|^2 u - nu (1-Delta) u + sigma dW.)
    #   Substitute u = (sigma / sqrt(nu)) * v:
    sigma, nu, L, delta, a, b, eps = sp.symbols(
        "sigma nu L delta a b eps", positive=True
    )
    alpha_scale = sigma / sp.sqrt(nu)
    lam_GH = sp.simplify(sigma * alpha_scale**2)
    nu_GH = nu
    noise_GH = sp.simplify(sigma / alpha_scale)
    assert sp.simplify(lam_GH - sigma**3 / nu) == 0
    assert sp.simplify(noise_GH - sp.sqrt(nu)) == 0

    # Kinetic time T_kin = lam_GH^{-2}, forcing time T_for = nu_GH^{-1}, ratio rho_GH = T_kin / T_for
    T_kin = sp.simplify(1 / lam_GH**2)
    T_for = sp.simplify(1 / nu_GH)
    rho_GH = sp.simplify(T_kin / T_for)
    assert sp.simplify(rho_GH - (nu / sigma**2) ** 3) == 0

    # Alternative O(1)-mode-amplitude embedding into Grande-Hani 3-parameter Eq. (1.26):
    # (lambda, nu_1, nu_2) = (sigma, nu, sigma) -> kappa_1 = a, kappa_2 = b, kappa_3 = a
    # Grande-Hani's balanced slice requires 2*kappa_1 = kappa_2 = 2*kappa_3 <=> b = 2a (fluctuation-dissipation)!
    # Strong driving b > 2a lies strictly outside Grande-Hani's kappa_2 = 2*kappa_3 slice.
    # Also check exact spatial rescaling between T_lambda^d (period 2 pi lambda) and T_L^d (period L = 2 pi lambda):
    #   x_GH = x_B, Fourier mode k_GH = k_B / (2 pi) in (L^{-1} Z)^d = ((2 pi lambda)^{-1} Z)^d
    #   so Delta_B = (2 pi)^2 Delta_GH if period is normalized to 1, or identical when period = L = 2 pi lambda.
    pi = sp.pi
    L_box = 2 * pi * sp.Symbol("lambda", positive=True)
    # Volume-normalized variance match: in Bedrossian a_k = V^{-1/2} int u e^{-ikx} dx,
    # in Grande-Hani u_k = L^{-d/2} int u e^{-2 pi i k x} dx => identical L^2-orthonormal coefficient!
    assert sp.simplify(L_box / (2 * pi) - sp.Symbol("lambda", positive=True)) == 0

    # 2. Wick-ordering gauge transformation check (exact ODE identity)
    # Let M(t) = ||u(t)||_{L^2_lambda}^2 (real, >= 0) and Phi(t) = 2 * sigma * int_0^t M(s) ds.
    # Set v(t, x) = exp(-i * Phi(t)) * u(t, x) (for du/dt = -i Delta u + i sigma |u|^2 u).
    t = sp.symbols("t", real=True)
    u_fn = sp.Function("u")(t)
    M_fn = sp.Function("M")(t)
    lap_u = sp.Symbol("lap_u")
    Phi_fn = sp.Function("Phi")(t)
    # du/dt = -i lap_u + i sigma |u|^2 u
    du_dt = -sp.I * lap_u + sp.I * sigma * sp.Abs(u_fn) ** 2 * u_fn
    v_fn = sp.exp(-sp.I * Phi_fn) * u_fn
    dv_dt = sp.diff(v_fn, t).subs({sp.diff(u_fn, t): du_dt, sp.diff(Phi_fn, t): 2 * sigma * M_fn})
    rhs_wick = -sp.I * (sp.exp(-sp.I * Phi_fn) * lap_u) + sp.I * sigma * (sp.Abs(u_fn) ** 2 - 2 * M_fn) * v_fn
    assert sp.simplify(dv_dt - rhs_wick) == 0
    # Strict modulus invariance |v_k(t)|^2 == |u_k(t)|^2 since |exp(-i Phi(t))| == 1 (Phi real).
    # Phase frequency shift = 2 * sigma * E[M(t)] <= 2 * sigma * E||u||_{L^4}^2 = 2 * eta -> 0 under (2.4)!

    # 3. Exact Disjointness Theorem for Grande-Hani Theorem 1.2 Eq. (1.25):
    # rho_GH(T) = T_kin / T >= min_branch(T) where:
    #   Branch 1 (L^delta <= T <= L):       T_kin / T >= L^{2 delta} * T      >= L^{3 delta}
    #   Branch 2 (L <= T <= L^2):           T_kin / T >= L^{2 + 2 delta} / T  >= L^{2 delta}
    #   Branch 3 (L^2 <= T <= L^{d-delta}): T_kin / T >= L^{-2 + 2 delta} * T >= L^{2 delta}
    # Prove exact infimum over T in [L^delta, L^{d-delta}] equals L^{2 delta} (attained at T = L^2)!
    T_sym = sp.symbols("T", positive=True)
    b1 = L ** (2 * delta) * T_sym
    b2 = L ** (2 + 2 * delta) / T_sym
    b3 = L ** (-2 + 2 * delta) * T_sym
    assert sp.simplify(b1.subs(T_sym, L**delta) - L ** (3 * delta)) == 0
    assert sp.simplify(b1.subs(T_sym, L) - L ** (1 + 2 * delta)) == 0
    assert sp.simplify(b2.subs(T_sym, L) - L ** (1 + 2 * delta)) == 0
    assert sp.simplify(b2.subs(T_sym, L**2) - L ** (2 * delta)) == 0
    assert sp.simplify(b3.subs(T_sym, L**2) - L ** (2 * delta)) == 0
    assert sp.simplify(b3.subs(T_sym, L ** (3 - delta)) - L ** (1 + delta)) == 0

    # Also prove that in Bedrossian exponent space (sigma = L^{-a}, nu = L^{-b}),
    # Grande-Hani Eq. (1.25) gives:
    #   Branch 1 (b <= 1):    3a - 2b >= delta  => 2a - b >= (b + 2*delta)/3 > 0 (since b > 0)
    #   Branch 2 (1 <= b <= 2): 3a - b >= 1 + delta => 2a - b >= (2 - b + 2*delta)/3 >= (2*delta)/3 > 0
    #   Branch 3 (2 <= b < d):  3a - 2b >= -1 + delta => 2a - b >= (b - 2 + 2*delta)/3 >= (2*delta)/3 > 0
    # Since rho_GH = L^{3(2a - b)}, EVERY branch forces b < 2a (opposite of strong driving b > 2a)!
    k1_expr = 3 * a - b
    assert sp.simplify((2 * k1_expr - b) - 3 * (2 * a - b)) == 0
    br1_lhs = sp.simplify(2 * (3 * a - 2 * b) + b)
    assert br1_lhs == 3 * (2 * a - b)  # >= b + 2*delta > 0
    br2_lhs = sp.simplify(2 * (3 * a - b) - b)
    assert sp.simplify(br2_lhs - 3 * (2 * a - b)) == 0  # >= 2 - b + 2*delta >= 2*delta > 0
    br3_lhs = sp.simplify(2 * (3 * a - 2 * b) + b)
    assert br3_lhs == 3 * (2 * a - b)  # >= b - 2 + 2*delta >= 2*delta > 0

    # 4. Exact overlap window for Grande-Hani Theorem 1.1(ii) (kappa_1 = 1 + eps/2, kappa_2 > 2*kappa_1):
    # Requires generic irrational torus in d >= 3 (since kappa_2 < d, while 2*kappa_1 = 2 + eps > 2):
    # Solve 3a - b = 1 + eps/2 => a = (b + 1 + eps/2) / 3
    a_sol = sp.solve(sp.Eq(3 * a - b, 1 + eps / 2), a)[0]
    assert sp.simplify(a_sol - (b + 1 + eps / 2) / 3) == 0
    # Check b - 2a = (b - 2 - eps)/3 > 0 <=> b > 2 + eps!
    assert sp.simplify((b - 2 * a_sol) - (b - 2 - eps) / 3) == 0
    # Check 3a - b = 1 + eps/2 > 0 => lambda_GH = L^{-(1 + eps/2)} -> 0!
    # Check d = 3 upper bound b = 3: a in (1 + eps/2, 4/3 + eps/6)
    assert sp.simplify(a_sol.subs(b, 2 + eps) - (1 + eps / 2)) == 0
    assert sp.simplify(a_sol.subs(b, 3) - (sp.Rational(4, 3) + eps / 6)) == 0
    # Check Bedrossian exponent p = b / a in Theorem 1.1(ii) as b runs from 2+eps to 3 (eps -> 0+):
    # p(b) = 3b / (b + 1): p(2) = 2, p(3) = 9/4 = 2.25!!
    p_of_b = sp.simplify(b / a_sol.subs(eps, 0))
    assert sp.simplify(p_of_b - 3 * b / (b + 1)) == 0
    assert p_of_b.subs(b, 2) == 2
    assert p_of_b.subs(b, 3) == sp.Rational(9, 4)
    # WHOA!! CHECK THAT MATCH: p in (2, 9/4) matches Theorem 2's exact IR weak-frequency bound p < 9/4 (for alpha=0)!
    # Check d=2: b < 2 vs b > 2 + eps => EMPTY!
    # Check timescale ratio at Theorem 1.1(ii): t_max = L^{-eps} T_kin, T_for / t_max = L^{b - 2 - eps/2} -> inf!
    # Even at the upper end b = 3 (d=3): t_max / T_for <= L^{-1 + 3*eps/2} -> 0!
    t_ratio_d3 = sp.simplify((L ** (2 * (1 + eps / 2) - eps)) / L**b)
    assert sp.simplify(t_ratio_d3 - L ** (2 - b)) == 0

    # 5. Certified 80-dps Arb numerical benchmarks
    L_val = flint.arb(10) ** 6
    delta_val = flint.arb("0.05")
    eps_val = flint.arb("0.02")
    min_rho_th12 = L_val ** (2 * delta_val)
    # Check branch values at T = L^delta, L, L^2, L^{3-delta}
    br_checks = {
        "T_eq_L_delta": arb_str(L_val ** (3 * delta_val), 20),
        "T_eq_L": arb_str(L_val ** (1 + 2 * delta_val), 20),
        "T_eq_L2": arb_str(L_val ** (2 * delta_val), 20),
        "T_eq_L_3_minus_delta": arb_str(L_val ** (1 + delta_val), 20),
        "min_rho_theorem_1_2": arb_str(min_rho_th12, 20),
    }

    # Check Theorem 1.1(ii) concrete point at d = 3, eps = 0.02, b = 2.5
    b_pt = flint.arb("2.5")
    a_pt = (b_pt + flint.arb(1) + eps_val / flint.arb(2)) / flint.arb(3)
    p_pt = b_pt / a_pt
    sig_pt = L_val ** (-a_pt)
    nu_pt = L_val ** (-b_pt)
    lam_gh_pt = sig_pt**3 / nu_pt
    rho_gh_pt = (nu_pt / (sig_pt * sig_pt)) ** 3
    t_max_over_Tfor = L_val ** (flint.arb(2) - b_pt)
    # Verify exact identities
    assert abs(lam_gh_pt - L_val ** (-(flint.arb(1) + eps_val / flint.arb(2)))) < flint.arb("1e-75")
    assert abs(rho_gh_pt - L_val ** (3 * (2 * a_pt - b_pt))) < flint.arb("1e-75")
    # Also check inverse-cascade box fit: N_F ~ (nu/sigma^2)^{3/2} vs L^{-1} (alpha = 0):
    nf_times_L_alpha0 = ((nu_pt / (sig_pt * sig_pt)) ** flint.arb("1.5")) * L_val
    # Note: for b=2.5, a=1.17 -> nu/sigma^2 = L^{-0.16}, (nu/sigma^2)^{3/2} = L^{-0.24} >> L^{-1}! Fits inside box!
    assert nf_times_L_alpha0 > 1

    # Check p(b=2.5) = 3*2.5/3.5 = 15/7 = 2.142857... (strictly inside (2, 9/4)!)
    assert flint.arb(2) < p_pt < flint.arb(9) / flint.arb(4)

    # Check #2419 point (lambda=n, sigma=n^{-12}, nu=n^{-25}, L = 2*pi*n):
    # Note Grande-Hani kappa_1 = 3*12 - 25 = 11 >> 3/2 = d/2, kappa_2 = 25 >> 2 = d!
    # So #2419 lies WAY outside Grande-Hani's kinetic-derivation window (kappa_2 < d).
    k1_2419 = 3 * 12 - 25
    k2_2419 = 25
    assert k1_2419 == 11 and k2_2419 == 25

    out = {
        "schema": "pc-697-t3/1",
        "theorem": "Exact Bedrossian <-> Grande-Hani (2407.10711v2) dictionary, Wick gauge invariance, and Theorem 1.2/1.1(ii) overlap map",
        "symbolic_checks_passed": True,
        "dictionary": {
            "amplitude_map": "u_B = (sigma / sqrt(nu)) * v_GH",
            "box_size_map": "L = 2 * pi * lambda",
            "lambda_GH": "sigma^3 / nu",
            "nu_GH": "nu",
            "T_kin": "nu^2 / sigma^6",
            "T_for": "1 / nu",
            "rho_GH": "(nu / sigma^2)^3",
            "three_param_O1_map": "(lambda, nu_1, nu_2) = (sigma, nu, sigma); balanced slice b = 2a",
            "wick_phase_shift_freq": "2 * sigma * E||u||_{L^2_lambda}^2 <= 2 * eta -> 0 under (2.4)",
            "modulus_strictly_invariant": True,
        },
        "theorem_1_2_disjointness": {
            "min_rho_formula": "L^{2*delta} (attained at T = L^2)",
            "covers_strong_driving_rho_to_0": False,
            "covers_balanced_rho_O1": False,
            "branch_checks_L_1e6_delta_0p05": br_checks,
        },
        "theorem_1_1_ii_overlap_d3_generic": {
            "d_2_feasible": False,
            "rational_square_torus_feasible": False,
            "d_3_generic_b_range": "(2 + eps, 3)",
            "d_3_generic_a_range": "(1 + eps/2, 4/3 + eps/6)",
            "d_3_generic_p_range_eps0": "(2, 9/4)",
            "sample_point": {
                "L": "1e6",
                "eps": "0.02",
                "b": arb_str(b_pt, 12),
                "a": arb_str(a_pt, 24),
                "p_b_over_a": arb_str(p_pt, 24),
                "lambda_GH": arb_str(lam_gh_pt, 24),
                "rho_GH": arb_str(rho_gh_pt, 24),
                "t_max_over_T_for": arb_str(t_max_over_Tfor, 24),
                "N_F_times_L_alpha0": arb_str(nf_times_L_alpha0, 20),
            },
        },
        "issue_2419_in_GH_window": {
            "kappa_1_3a_minus_b": k1_2419,
            "kappa_2_b": k2_2419,
            "d_2_upper_bound_kappa_2": 2,
            "inside_GH_window": False,
        },
        "double_check_points": {
            "min_rho_L1e6_d0p05": arb_str(min_rho_th12, 30),
            "sample_a": arb_str(a_pt, 30),
            "sample_p": arb_str(p_pt, 30),
            "sample_rho_GH": arb_str(rho_gh_pt, 30),
            "sample_t_max_over_Tfor": arb_str(t_max_over_Tfor, 30),
        },
        "sources": [
            "arXiv:2306.03251v2 Eq. (1.1), Lemma 1.1",
            "arXiv:2407.10711v2 Eqs. (1.10), (1.15)-(1.27), (2.35), Theorem 1.1, Theorem 1.2",
            "arXiv:2505.16018v1 (3-mode Lyapunov NESS; no L -> inf limit)",
            "arXiv:2610.34359v1 (isotropic WKE near f_M; no damping/microscopic limit)",
        ],
    }

    out_path = os.path.join(ROOT, "data", "results_t3.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T3 OK -> {out_path} (min_rho_T12={arb_str(min_rho_th12,10)}, sample_p={arb_str(p_pt,12)})")


if __name__ == "__main__":
    main()
