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

    # 3. Exact analysis of Grande-Hani Theorem 1.2 Eqs. (1.24)-(1.25):
    # IMPORTANT: T is the observation time horizon (NOT T_for = 1/nu), and (1.24)-(1.25)
    # leave nu (hence varrho = T_kin / T_for = nu * lambda^{-2}) unrestricted except nu -> 0.
    # Equivalently, rho_comb(T) <= L^{-delta} * sqrt(T_kin) (Eq. (2.35)), giving:
    #   Branch 1 (L^delta <= T <= L):       T_kin / T >= L^{2 delta} * T      >= L^{3 delta}
    #   Branch 2 (L <= T <= L^2):           T_kin / T >= L^{2 + 2 delta} / T  >= L^{2 delta}
    #   Branch 3 (L^2 <= T <= L^{d-delta}): T_kin / T >= L^{-2 + 2 delta} * T >= L^{2 delta}
    # Exact infimum of T_kin / T over T in [L^delta, L^{d-delta}] equals L^{2 delta} (at T = L^2).
    # Hence (1.25) forces T / T_for = varrho * (T / T_kin) <= varrho * L^{-2 delta},
    # NOT varrho >= L^{2 delta}! Only if one additionally requires T >= T_for does
    # (1.25) imply varrho = T_kin / T_for >= T_kin / T >= L^{2 delta} -> +inf.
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

    # Verify in Bedrossian exponent space (sigma = L^{-a}, nu = L^{-b}, T = L^{tau}):
    #   T_kin = L^{2*(3a-b)}, T_for = L^b, varrho = L^{3*(2a-b)}.
    #   Branch 1 (tau <= 1):    3a - b >= tau + delta
    #   Branch 2 (1 <= tau <= 2): 3a - b >= 1 + delta
    #   Branch 3 (2 <= tau < d):  3a - b >= tau - 1 + delta
    # Only when tau >= b (i.e. T >= T_for) do these imply b < 2a (varrho >= L^{2*delta}):
    k1_expr = 3 * a - b
    assert sp.simplify((2 * k1_expr - b) - 3 * (2 * a - b)) == 0
    br1_lhs = sp.simplify(2 * (3 * a - 2 * b) + b)
    assert br1_lhs == 3 * (2 * a - b)  # >= b + 2*delta > 0 when tau = b <= 1
    br2_lhs = sp.simplify(2 * (3 * a - b) - b)
    assert sp.simplify(br2_lhs - 3 * (2 * a - b)) == 0  # >= 2 - b + 2*delta >= 2*delta > 0 when 1 <= tau = b <= 2
    br3_lhs = sp.simplify(2 * (3 * a - 2 * b) + b)
    assert br3_lhs == 3 * (2 * a - b)  # >= b - 2 + 2*delta >= 2*delta > 0 when 2 <= tau = b < d

    # Explicit symbolic witnesses showing (1.24)-(1.25) hold for varrho = 1 AND varrho -> 0:
    # Witness 1 (reviewer example): lambda = L^{-1/2}, nu = L^{-1}, T = L^{1/2 - delta}
    w1_lam = L ** (-sp.Rational(1, 2))
    w1_nu = L ** (-1)
    w1_Tkin = sp.simplify(1 / w1_lam**2)
    w1_Tfor = sp.simplify(1 / w1_nu)
    w1_T = L ** (sp.Rational(1, 2) - delta)
    assert sp.simplify(w1_Tkin / w1_Tfor - 1) == 0
    assert sp.simplify(w1_Tkin - L ** (2 * delta) * w1_T**2) == 0
    assert sp.simplify(w1_T / w1_Tfor - L ** (-sp.Rational(1, 2) - delta)) == 0

    # Witness 2 (Bedrossian strong driving, p = 12/5 in (2,3), varrho -> 0):
    # sigma = L^{-1/2}, nu = L^{-6/5} => lambda_GH = L^{-3/10}, T_kin = L^{3/5}, T_for = L^{6/5}
    w2_sig = L ** (-sp.Rational(1, 2))
    w2_nu = L ** (-sp.Rational(6, 5))
    w2_lam = sp.simplify(w2_sig**3 / w2_nu)
    w2_Tkin = sp.simplify(1 / w2_lam**2)
    w2_Tfor = sp.simplify(1 / w2_nu)
    w2_T = L ** (sp.Rational(3, 10) - delta)
    assert sp.simplify(w2_lam - L ** (-sp.Rational(3, 10))) == 0
    assert sp.simplify(w2_Tkin / w2_Tfor - L ** (-sp.Rational(3, 5))) == 0
    assert sp.simplify(w2_Tkin - L ** (2 * delta) * w2_T**2) == 0
    assert sp.simplify(w2_T / w2_Tfor - L ** (-sp.Rational(9, 10) - delta)) == 0

    # 4. Exact overlap map for Grande-Hani Theorem 1.1(ii) (p. 6):
    # Theorem 1.1 assumes d >= 2, r in (0,1], kappa_1 = 1 + eps/2 - (strictly below 1 + eps/2),
    # and ONLY kappa_2 > 0 (NO kappa_2 < d upper bound in Theorem 1.1 as stated!).
    # Write kappa_1 = 1 + eps/2 - eta0 (0 < 2*eta0 < eps):
    eta0 = sp.symbols("eta0", positive=True)
    k1_sym = 1 + eps / 2 - eta0
    a_sol = sp.solve(sp.Eq(3 * a - b, k1_sym), a)[0]
    assert sp.simplify(a_sol - (b + 1 + eps / 2 - eta0) / 3) == 0
    # Condition (ii) 2*kappa_1 - kappa_2 < 0 <=> b > 2*kappa_1 = 2 + eps - 2*eta0
    # is IDENTICAL to Bedrossian strong driving b - 2a > 0:
    assert sp.simplify((b - 2 * a_sol) - (b - 2 * k1_sym) / 3) == 0
    # Exponent ratio p(b) = b / a = 3*b / (b + k1):
    k1_pos = sp.symbols("k1", positive=True)
    p_of_b = sp.simplify(3 * b / (b + k1_pos))
    assert sp.simplify(p_of_b.subs(b, 2 * k1_pos) - 2) == 0
    assert sp.simplify(sp.limit(p_of_b, b, sp.oo) - 3) == 0
    assert sp.simplify(sp.diff(p_of_b, b) - 3 * k1_pos / (b + k1_pos) ** 2) == 0
    # Thus as b ranges over (2*kappa_1, +inf) with no upper bound on kappa_2,
    # p increases strictly from 2 to 3 (spanning the entire Bedrossian interval (2, 3)!).
    # Timescale ratio t_max / T_for = L^{-eps} * T_kin / L^b = L^{2*k1 - eps - b} = L^{2 - 2*eta0 - b} -> 0:
    t_ratio = sp.simplify(L ** (2 * k1_sym - eps) / L**b)
    assert sp.simplify(t_ratio - L ** (2 - 2 * eta0 - b)) == 0
    assert sp.simplify(t_ratio.subs(b, 2 * k1_sym) - L ** (-eps)) == 0

    # 5. Certified 80-dps Arb numerical benchmarks
    L_val = flint.arb(10) ** 6
    delta_val = flint.arb("0.05")
    min_tkin_over_t = L_val ** (2 * delta_val)
    br_checks = {
        "T_eq_L_delta": arb_str(L_val ** (3 * delta_val), 20),
        "T_eq_L": arb_str(L_val ** (1 + 2 * delta_val), 20),
        "T_eq_L2": arb_str(L_val ** (2 * delta_val), 20),
        "T_eq_L_3_minus_delta": arb_str(L_val ** (1 + delta_val), 20),
        "min_Tkin_over_T_theorem_1_2": arb_str(min_tkin_over_t, 20),
    }

    # Verify numerical Theorem 1.2 witnesses at L = 1e6, delta = 0.05
    w1_Tkin_v = L_val
    w1_Tfor_v = L_val
    w1_T_v = L_val ** (flint.arb("0.5") - delta_val)
    w1_resid = abs(w1_Tkin_v - (L_val ** (2 * delta_val)) * w1_T_v * w1_T_v) / w1_Tkin_v
    assert w1_resid < flint.arb("1e-75")
    assert L_val ** delta_val <= w1_T_v <= L_val ** (flint.arb(2) - delta_val)

    w2_sig_v = L_val ** (-flint.arb("0.5"))
    w2_nu_v = L_val ** (-flint.arb("1.2"))
    w2_lam_v = w2_sig_v**3 / w2_nu_v
    w2_Tkin_v = flint.arb(1) / (w2_lam_v * w2_lam_v)
    w2_Tfor_v = flint.arb(1) / w2_nu_v
    w2_T_v = L_val ** (flint.arb("0.3") - delta_val)
    w2_resid = abs(w2_Tkin_v - (L_val ** (2 * delta_val)) * w2_T_v * w2_T_v) / w2_Tkin_v
    assert w2_resid < flint.arb("1e-75")
    assert L_val ** delta_val <= w2_T_v <= L_val ** (flint.arb(2) - delta_val)
    assert abs(w2_Tkin_v / w2_Tfor_v - L_val ** (-flint.arb("0.6"))) < flint.arb("1e-75")

    # Verify Theorem 1.1(ii) concrete points with eps = 0.02, eta0 = 0.005 (kappa_1 = 1.005 < 1 + eps/2 = 1.01)
    eps_val = flint.arb("0.02")
    eta0_val = flint.arb("0.005")
    k1_pt = flint.arb(1) + eps_val / flint.arb(2) - eta0_val  # 1.005
    b_pt = flint.arb("2.5")
    a_pt = (b_pt + k1_pt) / flint.arb(3)
    p_pt = b_pt / a_pt
    sig_pt = L_val ** (-a_pt)
    nu_pt = L_val ** (-b_pt)
    lam_gh_pt = sig_pt**3 / nu_pt
    rho_gh_pt = (nu_pt / (sig_pt * sig_pt)) ** 3
    t_max_over_Tfor = L_val ** (flint.arb(2) * k1_pt - eps_val - b_pt)
    assert abs(lam_gh_pt - L_val ** (-k1_pt)) < flint.arb("1e-75")
    assert abs(rho_gh_pt - L_val ** (3 * (2 * a_pt - b_pt))) < flint.arb("1e-75")
    assert flint.arb(2) < p_pt < flint.arb(3)
    assert t_max_over_Tfor < L_val ** (-eps_val)

    # Second point b = 6.0 (> d = 3) explicitly demonstrating p > 9/4 within Theorem 1.1(ii):
    b6_pt = flint.arb("6.0")
    a6_pt = (b6_pt + k1_pt) / flint.arb(3)
    p6_pt = b6_pt / a6_pt
    t_max_over_Tfor_6 = L_val ** (flint.arb(2) * k1_pt - eps_val - b6_pt)
    assert flint.arb("2.25") < p6_pt < flint.arb(3)
    assert t_max_over_Tfor_6 < L_val ** (-eps_val)

    # Check #2419 point (lambda=n, sigma=n^{-12}, nu=n^{-25}, L = 2*pi*n, d = 2):
    # kappa_1 = 3*12 - 25 = 11, kappa_2 = 25.
    # Outside Theorem 1.1 because kappa_1 = 11 != 1 + eps/2 - (and above d/2 = 1), NOT because kappa_2 > 2!
    # Inside Theorem 1.2's finite-time window (T_kin = L^{22} >> L^{2+2*delta} for T in [L^delta, L^{2-delta}]),
    # with T / T_for <= L^{-23 - delta} -> 0 (far short of stationarity).
    k1_2419 = 3 * 12 - 25
    k2_2419 = 25
    assert k1_2419 == 11 and k2_2419 == 25
    assert 2 * k1_2419 > 2 + 0.1  # T_kin = L^{22} satisfies (1.25) for all T in [L^{0.05}, L^{1.95}]

    out = {
        "schema": "pc-697-t3/2",
        "theorem": "Exact Bedrossian <-> Grande-Hani (2407.10711v2) dictionary, Wick gauge invariance, Theorem 1.2 T_kin/T vs varrho analysis with explicit witnesses, and Theorem 1.1(ii) p in (2, 3) map",
        "symbolic_checks_passed": True,
        "dictionary": {
            "amplitude_map": "u_B = (sigma / sqrt(nu)) * v_GH",
            "box_size_map": "L = 2 * pi * lambda",
            "lambda_GH": "sigma^3 / nu",
            "nu_GH": "nu",
            "T_kin": "nu^2 / sigma^6",
            "T_for": "1 / nu",
            "varrho_GH": "(nu / sigma^2)^3",
            "three_param_O1_map": "(lambda, nu_1, nu_2) = (sigma, nu, sigma); balanced slice b = 2a",
            "wick_phase_shift_freq": "2 * sigma * E||u||_{L^2_lambda}^2 <= 2 * eta -> 0 under (2.4)",
            "modulus_strictly_invariant": True,
        },
        "theorem_1_2_analysis": {
            "min_Tkin_over_T_formula": "L^{2*delta} (attained at T = L^2; bounds observation time T, NOT T_for = 1/nu)",
            "T_over_Tfor_upper_bound": "varrho * L^{-2*delta}",
            "covers_balanced_varrho_O1": True,
            "covers_strong_driving_varrho_to_0": True,
            "reaches_T_ge_Tfor_for_varrho_O1_or_to_0": False,
            "note_if_T_ge_Tfor_imposed": "Imposing T >= T_for inside (1.25) forces varrho = T_kin/T_for >= T_kin/T >= L^{2*delta} -> +inf",
            "branch_checks_L_1e6_delta_0p05": br_checks,
            "witness_varrho_eq_1": {
                "lambda_GH": "L^(-1/2)",
                "nu_GH": "L^(-1)",
                "T": "L^(1/2 - delta)",
                "L": "1e6",
                "delta": "0.05",
                "varrho_GH": arb_str(w1_Tkin_v / w1_Tfor_v, 20),
                "Tkin_over_T": arb_str(w1_Tkin_v / w1_T_v, 20),
                "T_over_Tfor": arb_str(w1_T_v / w1_Tfor_v, 20),
                "branch1_rel_resid": arb_str(w1_resid, 12),
                "satisfies_1_24_and_1_25": True,
            },
            "witness_varrho_to_0_strong_driving": {
                "sigma": "L^(-1/2)",
                "nu": "L^(-6/5)",
                "p_b_over_a": "12/5",
                "lambda_GH": "L^(-3/10)",
                "T": "L^(3/10 - delta)",
                "L": "1e6",
                "delta": "0.05",
                "varrho_GH": arb_str(w2_Tkin_v / w2_Tfor_v, 20),
                "Tkin_over_T": arb_str(w2_Tkin_v / w2_T_v, 20),
                "T_over_Tfor": arb_str(w2_T_v / w2_Tfor_v, 20),
                "branch1_rel_resid": arb_str(w2_resid, 12),
                "satisfies_1_24_and_1_25": True,
            },
        },
        "theorem_1_1_ii_overlap": {
            "kappa_1_hypothesis": "1 + eps/2 - (written 1 + eps/2 - eta0, 0 < 2*eta0 < eps)",
            "kappa_2_hypothesis": "kappa_2 > 0 (NO kappa_2 < d upper bound in Theorem 1.1 as stated)",
            "kappa_2_unbounded_above": True,
            "b_range": "(2*kappa_1, +inf)",
            "a_range": "(kappa_1, +inf)",
            "p_formula": "3*b / (b + kappa_1)",
            "p_range_eps0": "(2, 3)",
            "t_max_over_Tfor_bound": "< L^{-eps} -> 0",
            "sample_point_b_2p5": {
                "L": "1e6",
                "eps": "0.02",
                "eta0": "0.005",
                "kappa_1": arb_str(k1_pt, 12),
                "b": arb_str(b_pt, 12),
                "a": arb_str(a_pt, 24),
                "p_b_over_a": arb_str(p_pt, 24),
                "lambda_GH": arb_str(lam_gh_pt, 24),
                "varrho_GH": arb_str(rho_gh_pt, 24),
                "t_max_over_T_for": arb_str(t_max_over_Tfor, 24),
            },
            "sample_point_b_6": {
                "L": "1e6",
                "eps": "0.02",
                "eta0": "0.005",
                "kappa_1": arb_str(k1_pt, 12),
                "b": arb_str(b6_pt, 12),
                "a": arb_str(a6_pt, 24),
                "p_b_over_a": arb_str(p6_pt, 24),
                "t_max_over_T_for": arb_str(t_max_over_Tfor_6, 24),
            },
        },
        "issue_2419_in_GH_window": {
            "kappa_1_3a_minus_b": k1_2419,
            "kappa_2_b": k2_2419,
            "optimal_kappa_1_d2_general_and_generic": "(0, 1)",
            "reason_outside_theorem_1_1": "kappa_1 = 11 != 1 + eps/2 - (NOT because kappa_2 = 25 > 2)",
            "inside_theorem_1_1": False,
            "inside_theorem_1_2_finite_time": True,
            "theorem_1_2_T_over_Tfor_upper": "L^{-23 - delta} -> 0",
        },
        "double_check_points": {
            "min_Tkin_over_T_L1e6_d0p05": arb_str(min_tkin_over_t, 30),
            "sample_a": arb_str(a_pt, 30),
            "sample_p": arb_str(p_pt, 30),
            "sample_p_b6": arb_str(p6_pt, 30),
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
    print(f"T3 OK -> {out_path} (min_Tkin/T={arb_str(min_tkin_over_t,10)}, sample_p={arb_str(p_pt,12)}, p_b6={arb_str(p6_pt,12)})")


if __name__ == "__main__":
    main()
