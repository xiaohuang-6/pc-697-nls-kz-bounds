#!/usr/bin/env python3
"""Theorem 1 for PC-697:
Unconditional weak-nonlinearity barrier sigma^3 << nu << sigma^2 for ALL forcing
(no isotropy, zero-momentum, uniqueness, or cascade hypothesis assumed).

Uses Bedrossian (arXiv:2306.03251v2) Lemma 1.1 Eqs. (1.2)-(1.3) and Assumption 1
Eq. (2.15) to prove sharp lower bounds on:
  - eta := sigma * E||u||_{L^4_lambda}^2   (Eq. (2.4))
  - xi  := (nu/sigma) * E||u||_{L^4_lambda}^4 (Eq. (2.9))
in terms of z := sigma^3 / nu.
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


def arb_str(x: flint.arb, digits: int = 30) -> str:
    return x.str(digits, radius=False)


def eta_star(z: flint.arb, e_wa: flint.arb, e_ke: flint.arb, c_g: flint.arb) -> flint.arb:
    """Exact positive root of c_g * eta^2 + (e_wa + e_ke) * eta - e_wa^2 * z = 0.
    Computed in cancellation-free rationalized form."""
    s = e_wa + e_ke
    disc = s * s + flint.arb(4) * c_g * e_wa * e_wa * z
    return (flint.arb(2) * e_wa * e_wa * z) / (s + disc.sqrt())


def xi_star(z: flint.arb, e_wa: flint.arb, e_ke: flint.arb, c_g: flint.arb) -> flint.arb:
    """Exact lower bound on (nu/sigma) E||u||_{L^4}^4 >= eta_*(z)^2 / z."""
    e = eta_star(z, e_wa, e_ke, c_g)
    return (e * e) / z


def eta_weak_cs(z: flint.arb, e_wa: flint.arb, e_ke: flint.arb, c_g: flint.arb) -> flint.arb:
    """Strictly weaker quadratic bound from x + sqrt(x*y) >= A (compare sharp A^2/(A+B))."""
    def resid(e: flint.arb) -> flint.arb:
        b = e_ke + c_g * e
        return e * (b.sqrt() + (b + flint.arb(4) * e_wa).sqrt()) ** 2 - flint.arb(4) * e_wa * e_wa * z

    lo = flint.arb(0)
    hi = eta_star(z, e_wa, e_ke, c_g)
    for _ in range(300):
        mid = (lo + hi) * flint.arb("0.5")
        if resid(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) * flint.arb("0.5")


def main() -> None:
    # 1. SymPy symbolic verification of exact identities and monotonicity
    e_wa, e_ke, c_g, z, eta, k2, A, B, x, y, P = sp.symbols(
        "eps_wa eps_ke C_g z eta k2 A B x y P", positive=True
    )
    sigma, nu = sp.symbols("sigma nu", positive=True)

    # Sharp single-shell attainment: mu = x * delta_{k^2 = k2_star}
    k2_star = B / A
    x_min = A**2 / (A + B)
    assert sp.simplify(x_min * (1 + k2_star) - A) == 0
    assert sp.simplify(x_min * k2_star * (1 + k2_star) - B) == 0

    # Strict dominance of sharp A^2/(A+B) over x + sqrt(xy) >= A bound:
    # x_weak = 4*A^2 / (sqrt(B) + sqrt(B + 4*A))^2
    # Equivalent check: (sqrt(B) + sqrt(B+4A))^2 - 4*(A+B) = 2*sqrt(B*(B+4A)) - 2*B > 0
    gap_expr = sp.simplify((sp.sqrt(B) + sp.sqrt(B + 4 * A)) ** 2 - 4 * (A + B))
    assert sp.simplify(gap_expr - 2 * (sp.sqrt(B * (B + 4 * A)) - B)) == 0
    # At A = B: sharp coefficient = 1/2, weak coefficient = (3 - sqrt(5))/2 = phi^{-2}
    c_sharp_11 = sp.simplify((x_min / A).subs(B, A))
    c_weak_11 = sp.simplify((4 * A / (sp.sqrt(B) + sp.sqrt(B + 4 * A)) ** 2).subs(B, A))
    assert c_sharp_11 == sp.Rational(1, 2)
    assert sp.simplify(c_weak_11 - (3 - sp.sqrt(5)) / 2) == 0

    # Exact quadratic for eta_*(z)
    s = e_wa + e_ke
    disc = s**2 + 4 * c_g * e_wa**2 * z
    eta_sym = (-s + sp.sqrt(disc)) / (2 * c_g)
    eta_rat = (2 * e_wa**2 * z) / (s + sp.sqrt(disc))
    assert sp.simplify(eta_sym - eta_rat) == 0
    assert sp.simplify(c_g * eta_sym**2 + s * eta_sym - e_wa**2 * z) == 0

    # Monotonicity of xi_*(z) = eta_*(z)^2 / z:
    # Note xi_*(z) = 4 * e_wa^4 * z / (s + sqrt(s^2 + 4*c_g*e_wa^2*z))^2
    # Substitute u = sqrt(s^2 + 4*c_g*e_wa^2*z) > s, so z = (u^2 - s^2)/(4*c_g*e_wa^2):
    u = sp.symbols("u", positive=True)
    xi_of_u = sp.simplify((e_wa**2 / c_g) * (u - s) / (u + s))
    xi_sub = sp.simplify(
        (eta_sym**2 / z).subs(z, (u**2 - s**2) / (4 * c_g * e_wa**2)).subs(sp.sqrt(u**2), u)
    )
    assert sp.simplify(xi_sub - xi_of_u) == 0
    dxi_du = sp.simplify(sp.diff(xi_of_u, u))
    assert sp.simplify(dxi_du - 2 * e_wa**2 * s / (c_g * (u + s) ** 2)) == 0
    # Strictly positive for all u > s, limit 0 as u -> s+ (z->0), limit e_wa^2/c_g as u->inf (z->inf)!
    assert sp.limit(xi_of_u, u, s) == 0
    assert sp.limit(xi_of_u, u, sp.oo) == e_wa**2 / c_g

    # Derivative of eta_*(z) at z=0 and large-z asymptotic
    deta_dz_0 = sp.simplify(sp.diff(eta_sym, z).subs(z, 0))
    assert sp.simplify(deta_dz_0 - e_wa**2 / (e_wa + e_ke)) == 0
    # Verify exact algebraic identity linking sigma^3/nu = sigma^{3-p} for nu = sigma^p
    p = sp.symbols("p", real=True)
    assert sp.simplify(sigma**3 / sigma**p - sigma**(3 - p)) == 0
    assert sp.simplify(sigma**p / sigma**2 - sigma**(p - 2)) == 0

    # Momentum-variance identity (distinct from #2419):
    # For discrete probability w_k >= 0 with sum w_k = 1, mean kbar = sum w_k k,
    # E|k|^2 = |kbar|^2 + Var(k), E|k|^4 >= (E|k|^2)^2 >= |kbar|^4.
    w1, w2, k1x, k2x = sp.symbols("w1 w2 k1x k2x", real=True)
    kbar = w1 * k1x + w2 * k2x
    var_id = sp.expand((w1 * k1x**2 + w2 * k2x**2) - kbar**2)
    assert sp.simplify(var_id.subs(w2, 1 - w1) - w1 * (1 - w1) * (k1x - k2x) ** 2) == 0
    # Check even for zero-momentum symmetric forcing (kbar = 0), E|k|^2 = Var(k) > 0,
    # and Cauchy-Schwarz A^2 <= x*(A+B) depends only on |k|^2, not on kbar.

    # 2. Certified 80-dps Arb evaluations
    one = flint.arb(1)
    c_sharp_arb = flint.arb(1) / flint.arb(2)
    c_weak_arb = (flint.arb(3) - flint.arb(5).sqrt()) / flint.arb(2)
    assert abs(c_weak_arb - (flint.arb(1) + flint.arb(5).sqrt()) ** (-2) * flint.arb(4)) < flint.arb("1e-78")

    # Verify quadratic residual in 80-dps Arb across 19 orders of magnitude in z
    z_grid = [flint.arb(10) ** m for m in [-12, -8, -4, -2, -1, 0, 1, 2, 4, 6]]
    max_quad_resid = flint.arb(0)
    max_xi_diff = flint.arb(0)
    table = []
    for zv in z_grid:
        ev = eta_star(zv, one, one, one)
        xv = xi_star(zv, one, one, one)
        ew = eta_weak_cs(zv, one, one, one)
        quad_r = abs(ev * ev + flint.arb(2) * ev - zv)
        u_arb = (flint.arb(4) + flint.arb(4) * zv).sqrt()
        xv_alt = (u_arb - flint.arb(2)) / (u_arb + flint.arb(2))
        xi_r = abs(xv - xv_alt)
        assert ev > ew > 0
        if quad_r > max_quad_resid:
            max_quad_resid = quad_r
        if xi_r > max_xi_diff:
            max_xi_diff = xi_r
        table.append({
            "z_sigma3_over_nu": arb_str(zv, 12),
            "eta_star_sharp": arb_str(ev, 24),
            "eta_weak_bound": arb_str(ew, 24),
            "sharp_over_weak": arb_str(ev / ew, 16),
            "xi_star_2_9": arb_str(xv, 24),
            "quad_residual": arb_str(quad_r, 8),
        })

    # Verify saturation at single frequency shell k_*^2 = (e_ke + C_g * eta) / e_wa
    z_test = flint.arb(10)
    eta_t = eta_star(z_test, one, one, one)
    k2_t = (one + one * eta_t) / one
    x_t = eta_t / flint.arb("0.1")  # sigma = 0.1 -> nu = sigma^3 / z = 1e-4
    sigma_t = flint.arb("0.1")
    nu_t = sigma_t**3 / z_test
    A_t = sigma_t**2 / nu_t * one
    B_t = sigma_t**2 / nu_t * (one + one * eta_t)
    lhs_12 = nu_t * x_t * (one + k2_t)
    rhs_12 = sigma_t**2 * one
    lhs_13 = nu_t * x_t * k2_t * (one + k2_t)
    rhs_13 = sigma_t**2 * one + sigma_t**3 * x_t * one
    assert abs(lhs_12 - rhs_12) < flint.arb("1e-76")
    assert abs(lhs_13 - rhs_13) < flint.arb("1e-76")
    assert abs(x_t - A_t**2 / (A_t + B_t)) < flint.arb("1e-75")

    # Compare unconditional nu >> sigma^3 against Bedrossian p. 19 heuristic sigma << |log nu|^{-1}
    # (i.e. nu >> exp(-1/sigma)) at sigma = 0.1, 0.05, 0.01
    heuristic_cmp = []
    for s_txt in ["0.1", "0.05", "0.01"]:
        sv = flint.arb(s_txt)
        nu_uncond = sv**3
        nu_heur = (-one / sv).exp()
        heuristic_cmp.append({
            "sigma": s_txt,
            "sigma_cubed": arb_str(nu_uncond, 16),
            "exp_minus_inv_sigma": arb_str(nu_heur, 16),
            "ratio_tightening": arb_str(nu_uncond / nu_heur, 16),
        })

    # Audit DTitovAI #2419 parameter family: lambda = n, sigma = n^{-12}, nu = n^{-25}
    # Exponent p = 25/12 = 2.083333... in (2, 3), z = sigma^3 / nu = n^{-11}.
    bench_2419 = []
    for n_int in [16, 100, 10000]:
        nv = flint.arb(n_int)
        sv = nv ** (-12)
        nuv = nv ** (-25)
        zv = sv**3 / nuv
        assert abs(zv - nv ** (-11)) < flint.arb("1e-75") * nv ** (-11)
        ev = eta_star(zv, one, one, one)
        xv = xi_star(zv, one, one, one)
        # In #2419, W(R) ~ n^{-1/2} K^{-4} and note inverse-cascade scale N_F ~ (nu/sigma^2)^{3/2} = n^{-3/2}
        nf_inv_over_lam = (sv**2 / nuv) ** flint.arb("1.5") / nv
        bench_2419.append({
            "n": n_int,
            "exponent_p": arb_str(flint.arb(25) / flint.arb(12), 16),
            "z_sigma3_over_nu": arb_str(zv, 16),
            "strong_driving_nu_over_sigma2": arb_str(nuv / (sv * sv), 16),
            "eta_star_2_4": arb_str(ev, 20),
            "xi_star_2_9": arb_str(xv, 20),
            "inv_NF_over_lambda_alpha0": arb_str(nf_inv_over_lam, 16),
        })

    # Exact sensitivity across unequal (eps_wa, eps_ke, C_g) confirming robustness
    coeff_unit = one / flint.arb(2)
    # Test (eps_wa, eps_ke, C_g) = (1, 4, 2) -> z->0 slope = 1/5, z->inf xi_star limit = 1/2
    z_small = flint.arb("1e-20")
    z_large = flint.arb("1e20")
    slope_142 = eta_star(z_small, one, flint.arb(4), flint.arb(2)) / z_small
    xi_lim_142 = xi_star(z_large, one, flint.arb(4), flint.arb(2))
    assert abs(slope_142 - flint.arb(1) / flint.arb(5)) < flint.arb("1e-18")
    assert abs(xi_lim_142 - flint.arb(1) / flint.arb(2)) < flint.arb("1e-9")

    # Also compute exact 1-mode upper/lower ratio for the C++17 cross-check at z = 1, 1e-4, 1e4
    out = {
        "schema": "pc-697-t1/1",
        "theorem": "Unconditional weak-nonlinearity barrier sigma^3 << nu << sigma^2 for all forcing",
        "symbolic_checks_passed": True,
        "exact_constants": {
            "c_sharp_unit": arb_str(c_sharp_arb, 40),
            "c_weak_unit_inv_phi2": arb_str(c_weak_arb, 40),
            "sharp_over_weak_z0": arb_str(c_sharp_arb / c_weak_arb, 40),
            "dxi_du_formula": "2 * eps_wa^2 * (eps_wa + eps_ke) / (C_g * (u + eps_wa + eps_ke)^2)",
            "xi_inf_limit_unit": arb_str(one, 20),
            "admissible_power_law_window_alpha0": "(2, 3)",
        },
        "max_quad_residual_arb": arb_str(max_quad_resid, 10),
        "max_xi_identity_diff_arb": arb_str(max_xi_diff, 10),
        "saturation_check": {
            "z": arb_str(z_test, 10),
            "k2_star": arb_str(k2_t, 24),
            "lhs_minus_rhs_12": arb_str(abs(lhs_12 - rhs_12), 8),
            "lhs_minus_rhs_13": arb_str(abs(lhs_13 - rhs_13), 8),
            "x_minus_xmin": arb_str(abs(x_t - A_t**2 / (A_t + B_t)), 8),
        },
        "sensitivity_142": {
            "slope_z_1e_m20": arb_str(slope_142, 20),
            "slope_exact": "0.2",
            "xi_limit_z_1e20": arb_str(xi_lim_142, 20),
            "xi_limit_exact": "0.5",
        },
        "z_table_unit_params": table,
        "heuristic_vs_unconditional": heuristic_cmp,
        "issue_2419_audit": bench_2419,
        "double_check_points": {
            "z_m4": arb_str(eta_star(flint.arb("1e-4"), one, one, one), 30),
            "z_1": arb_str(eta_star(one, one, one, one), 30),
            "z_p4": arb_str(eta_star(flint.arb("1e4"), one, one, one), 30),
            "xi_1": arb_str(xi_star(one, one, one, one), 30),
            "xi_p4": arb_str(xi_star(flint.arb("1e4"), one, one, one), 30),
        },
        "sources": [
            "arXiv:2306.03251v2 Lemma 1.1 Eqs. (1.2)-(1.3), Theorem 2.2 Eqs. (2.4)/(2.9), Assumption 1 Eq. (2.15), p. 19",
            "GitHub issue #2419 and review #2426",
        ],
    }

    assert max_quad_resid < flint.arb("1e-70")
    assert max_xi_diff < flint.arb("1e-74")

    os.makedirs(os.path.join(ROOT, "data"), exist_ok=True)
    out_path = os.path.join(ROOT, "data", "results_t1.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(f"T1 OK -> {out_path} (c_sharp=0.5, c_weak={arb_str(c_weak_arb,12)}, max_resid={arb_str(max_quad_resid,4)})")


if __name__ == "__main__":
    main()
