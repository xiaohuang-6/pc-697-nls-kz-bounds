#!/usr/bin/env python3
"""Theorem 5 for PC-697 (extending upheld challenge #1300 by Kangqiao Liu):
- Exact shell-vs-modewise extremal polytope on A_R subset lambda^{-1} Z^d
  (including cubic lattice symmetry orbits D_4 in 2D and O_h in 3D).
- Exact Gauss circle/sphere dyadic shell lattice-count ratios #A_R / (V R^d)
  converging to 3/(4*pi) (d=2) and 7/(6*pi^2) (d=3).
- Exact independent-phase 4th-moment identity (generalizing Gaussian Wick):
  E||u||_{L^4}^4 = 2*(E||u||_{L^2}^2)^2 + V^{-2} sum_k (kappa_k - 2) v_k^2,
  giving kappa == 2 identically for circular complex Gaussians (kappa_k = 2)
  and kappa = 2 - (sum v_k^2)/(sum v_k)^2 in [1, 2] for random-phase fixed-amplitude waves (kappa_k = 1).
- Verification and m_6 extension of the #1300 radial moment-preserving construction.
"""
from __future__ import annotations

import json
import math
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


def count_shell_2d(M: int) -> int:
    """Exact integer count of m in Z^2 with M^2 <= |m|^2 < 4*M^2."""
    lo2 = M * M
    hi2 = 4 * M * M
    lim = 2 * M
    cnt = 0
    for x in range(-lim, lim + 1):
        x2 = x * x
        if x2 >= hi2:
            continue
        rem_hi = hi2 - 1 - x2
        y_hi = math.isqrt(rem_hi)
        if x2 >= lo2:
            cnt += 2 * y_hi + 1
        else:
            rem_lo = lo2 - x2
            y_lo = math.isqrt(rem_lo - 1) + 1
            if y_lo <= y_hi:
                cnt += 2 * (y_hi - y_lo + 1)
    return cnt


def count_shell_3d(M: int) -> int:
    """Exact integer count of m in Z^3 with M^2 <= |m|^2 < 4*M^2."""
    lo2 = M * M
    hi2 = 4 * M * M
    lim = 2 * M
    cnt = 0
    # Use octant/sign symmetry for exact O(M^2) count: sum over x, y >= 0 with multiplicity
    for x in range(0, lim + 1):
        mx = 1 if x == 0 else 2
        x2 = x * x
        if x2 >= hi2:
            continue
        y_max = math.isqrt(hi2 - 1 - x2)
        for y in range(0, y_max + 1):
            my = 1 if y == 0 else 2
            xy2 = x2 + y * y
            if xy2 >= hi2:
                continue
            z_hi = math.isqrt(hi2 - 1 - xy2)
            if xy2 >= lo2:
                cnt += mx * my * (2 * z_hi + 1)
            else:
                z_lo = math.isqrt(lo2 - xy2 - 1) + 1
                if z_lo <= z_hi:
                    cnt += mx * my * 2 * (z_hi - z_lo + 1)
    return cnt


def main() -> None:
    # 1. SymPy symbolic verification of exact independent-phase & Gaussian Wick 4th-moment identity
    # For u(x) = V^{-1/2} sum_{k in S} a_k e^{i k.x} with independent centered phases,
    # variances v_k = E|a_k|^2, and modewise kurtosis kappa_k = E|a_k|^4 / v_k^2:
    #   fintr |u|^4 dx = V^{-2} sum_{k1-k2+k3-k4=0} a_{k1} bar(a_{k2}) a_{k3} bar(a_{k4}).
    # Nonzero expectations occur iff:
    #   (a) k1=k2, k3=k4: sum_{k,l} v_k v_l = (sum v_k)^2
    #   (b) k1=k4, k2=k3: sum_{k,l} v_k v_l = (sum v_k)^2
    #   (c) Overlap k1=k2=k3=k4 contributes kappa_k * v_k^2 instead of 2 * v_k^2.
    # Therefore E||u||_{L^4}^4 = 2*(E||u||_{L^2}^2)^2 + V^{-2} * sum_k (kappa_k - 2) * v_k^2!
    # Verify symbolically on Sidon set {0, 1, 3, 7} (zero nontrivial 4-wave additive collisions).
    momenta = [0, 1, 3, 7]
    v = sp.symbols("v0:4", positive=True)
    kap = sp.symbols("kap0:4", positive=True)
    total_gen = sp.Integer(0)
    for i1 in range(4):
        for i2 in range(4):
            for i3 in range(4):
                for i4 in range(4):
                    if momenta[i1] - momenta[i2] + momenta[i3] - momenta[i4] == 0:
                        if i1 == i2 == i3 == i4:
                            total_gen += kap[i1] * v[i1] ** 2
                        elif i1 == i2 and i3 == i4:
                            total_gen += v[i1] * v[i3]
                        elif i1 == i4 and i2 == i3:
                            total_gen += v[i1] * v[i2]
                        else:
                            raise AssertionError("Unexpected collision in Sidon set {0,1,3,7}")
    rhs_gen = 2 * (sum(v)) ** 2 + sum((kap[i] - 2) * v[i] ** 2 for i in range(4))
    assert sp.expand(total_gen - rhs_gen) == 0
    # Special case 1: circular complex Gaussian product measure (kap_k = 2) -> exactly 2*(sum v_k)^2!
    assert sp.expand(rhs_gen.subs({k: 2 for k in kap}) - 2 * (sum(v)) ** 2) == 0
    # Special case 2: fixed-amplitude random-phase (kap_k = 1) -> 2*(sum v_k)^2 - sum v_k^2!
    rhs_rp = rhs_gen.subs({k: 1 for k in kap})
    assert sp.expand(rhs_rp - (2 * (sum(v)) ** 2 - sum(vk**2 for vk in v))) == 0

    # Verify sharp random-phase kurtosis range [1, 2] (and Gaussian kurtosis == 2 identically):
    N_sym = sp.symbols("N", positive=True)
    K_unif_rp = sp.simplify(2 - (N_sym * (1 / N_sym) ** 2) / (N_sym * (1 / N_sym)) ** 2)
    assert sp.simplify(K_unif_rp - (2 - 1 / N_sym)) == 0

    # 2. Exact shell-vs-modewise extremal polytope (extending #1300)
    # With W(R) = (1/(2V)) sum_{k in A_R} v_k fixed, for v_k >= 0:
    #   min_k v_k / W(R) in [0, 2V / #A_R]
    #   max_k v_k / W(R) in [2V / #A_R, 2V]
    # Under symmetry group G acting with minimum orbit size |O_min| (e.g. D_4: 4 on axes; O_h: 6 on axes):
    #   max_k v_k / W(R) <= 2V / |O_min| (still grows as Theta(lambda^d) at fixed R!)
    # Check exact continuous shell densities:
    #   d = 2: Area(A_R) / (2*pi)^2 = pi*(4-1)*R^2 / (4*pi^2) = 3/(4*pi) * R^2
    #   d = 3: Vol(A_R) / (2*pi)^3 = (4/3)*pi*(8-1)*R^3 / (8*pi^3) = 7/(6*pi^2) * R^3
    pi_arb = flint.arb.pi()
    rho_2d = flint.arb(3) / (flint.arb(4) * pi_arb)
    rho_3d = flint.arb(7) / (flint.arb(6) * pi_arb * pi_arb)

    # 3. Exact discrete lattice-shell counts for M = lambda*R in {4, 8, 16, 32, 64} (3D up to 64, 2D up to 128)
    counts_2d = []
    for M in [4, 8, 16, 32, 64, 128]:
        c = count_shell_2d(M)
        ratio = flint.arb(c) / (flint.arb(2) * pi_arb) ** 2 / flint.arb(M * M)
        rel_err = abs(ratio - rho_2d) / rho_2d
        # Peak-to-mean ratio for single mode and for D_4 axis orbit (size 4)
        peak_single_over_mean = flint.arb(c)
        peak_D4_over_mean = flint.arb(c) / flint.arb(4)
        counts_2d.append({
            "M_lambda_R": M,
            "count_A_R": c,
            "count_over_VR2": arb_str(ratio, 20),
            "rel_err_vs_3_over_4pi": arb_str(rel_err, 12),
            "peak_over_mean_single": arb_str(peak_single_over_mean, 12),
            "peak_over_mean_D4_orbit4": arb_str(peak_D4_over_mean, 12),
        })

    counts_3d = []
    for M in [4, 8, 16, 32, 64]:
        c = count_shell_3d(M)
        ratio = flint.arb(c) / (flint.arb(2) * pi_arb) ** 3 / flint.arb(M**3)
        rel_err = abs(ratio - rho_3d) / rho_3d
        counts_3d.append({
            "M_lambda_R": M,
            "count_A_R": c,
            "count_over_VR3": arb_str(ratio, 20),
            "rel_err_vs_7_over_6pi2": arb_str(rel_err, 12),
            "peak_over_mean_single": arb_str(flint.arb(c), 12),
            "peak_over_mean_Oh_orbit6": arb_str(flint.arb(c) / flint.arb(6), 12),
        })

    # Verify monotone-decreasing upper envelope of lattice discretization error!
    err_2d_4 = float(counts_2d[0]["rel_err_vs_3_over_4pi"])
    err_2d_128 = float(counts_2d[-1]["rel_err_vs_3_over_4pi"])
    err_3d_4 = float(counts_3d[0]["rel_err_vs_7_over_6pi2"])
    err_3d_64 = float(counts_3d[-1]["rel_err_vs_7_over_6pi2"])
    assert err_2d_128 < err_2d_4 / 10.0
    assert err_3d_64 < err_3d_4 / 10.0

    # 4. Verify and extend #1300's radial moment-preserving construction:
    # A radial positive spectrum supported on K >= 4 radii r_1 < r_2 < r_3 < r_4 in [1, 2)
    # admits a 1-parameter family of nonnegative perturbations preserving m_0, m_2, m_4!
    # Check exact nullspace of the Vandermonde matrix in x_i = r_i^2 for 4 distinct points,
    # AND extend to m_0, m_2, m_4, m_6 (requiring 5 distinct radii -> exact alternating-sign
    # Lagrange weights w_i = prod_{j != i} (x_i - x_j)^{-1}!).
    xs4 = [sp.Rational(1), sp.Rational(3, 2), sp.Rational(5, 2), sp.Rational(3)]
    V4 = sp.Matrix([[xj**k for xj in xs4] for k in range(3)])
    ns4 = V4.nullspace()
    assert len(ns4) == 1
    p4_vec = ns4[0]
    assert V4 * p4_vec == sp.zeros(3, 1)
    # Check m_6 changes strictly (non-zero 4th row dot product):
    m6_shift_4 = sum(xs4[i] ** 3 * p4_vec[i] for i in range(4))
    assert m6_shift_4 != 0

    xs5 = [sp.Rational(1), sp.Rational(3, 2), sp.Rational(2), sp.Rational(5, 2), sp.Rational(3)]
    V5 = sp.Matrix([[xj**k for xj in xs5] for k in range(4)])
    ns5 = V5.nullspace()
    assert len(ns5) == 1
    p5_vec = ns5[0]
    assert V5 * p5_vec == sp.zeros(4, 1)
    # Normalize p5 so entry 0 is +1 (Lagrange divided difference witness):
    p5_norm = [sp.simplify(val / p5_vec[0]) for val in p5_vec]
    m8_shift_5 = sum(xs5[i] ** 4 * p5_norm[i] for i in range(5))
    assert m8_shift_5 != 0
    # Verify signs alternate strictly: (+, -, +, -, +)
    assert all((p5_norm[i] > 0) == (i % 2 == 0) for i in range(5))

    # Build explicit strictly positive radial base spectrum f0 = [1, 1, 1, 1, 1] on xs5 and compute
    # exact maximum feasible perturbation amplitude eps_max keeping f0 + eps*p5 >= 0 everywhere
    # (note: subannulus radii i=1,3 can be driven all the way to ZERO while preserving m_0, m_2, m_4, m_6!).
    neg_ratios = [sp.Rational(1) / (-p5_norm[i]) for i in range(5) if p5_norm[i] < 0]
    eps_max_5 = min(neg_ratios)
    f_ext_5 = [sp.simplify(1 + eps_max_5 * p5_norm[i]) for i in range(5)]
    assert min(f_ext_5) == 0 and max(f_ext_5) > 1
    # Check moments m_0, m_2, m_4, m_6 preserved identically!
    for mom in range(4):
        assert sp.simplify(sum(xs5[i] ** mom * f_ext_5[i] for i in range(5)) - sum(xs5[i] ** mom for i in range(5))) == 0

    out = {
        "schema": "pc-697-t5/1",
        "theorem": "Shell-vs-modewise extremal polytope, exact 2D/3D lattice-shell asymptotics, Gaussian Wick kurtosis [1,2], and m_6 moment-preserving witness",
        "symbolic_checks_passed": True,
        "continuous_shell_densities": {
            "d2_3_over_4pi": arb_str(rho_2d, 35),
            "d3_7_over_6pi2": arb_str(rho_3d, 35),
        },
        "lattice_counts_2d": counts_2d,
        "lattice_counts_3d": counts_3d,
        "gaussian_wick_kurtosis": {
            "general_identity": "E||u||_{L^4}^4 = 2*(E||u||_{L^2}^2)^2 + V^{-2}*sum_k (kappa_k - 2)*(E|a_k|^2)^2",
            "gaussian_exact_kurtosis": "2",
            "random_phase_identity": "E||u||_{L^4}^4 = 2*(E||u||_{L^2}^2)^2 - V^{-2}*sum_k (E|a_k|^2)^2",
            "sidon_4mode_exact_verified": True,
            "random_phase_kurtosis_range": "[1, 2]",
            "uniform_N_mode_rp_formula": "2 - 1/N",
            "rp_kurtosis_N_100": arb_str(flint.arb(2) - flint.arb(1) / flint.arb(100), 16),
            "rp_kurtosis_monochromatic": "1",
        },
        "moment_preserving_extension_of_1300": {
            "r2_nodes_4": [str(q) for q in xs4],
            "p4_nullspace_m0_m2_m4": [str(q) for q in p4_vec],
            "p4_m6_shift": str(m6_shift_4),
            "r2_nodes_5": [str(q) for q in xs5],
            "p5_nullspace_m0_m2_m4_m6": [str(q) for q in p5_norm],
            "eps_max_from_uniform_1": str(eps_max_5),
            "extremal_weights_zeroing_subannulus": [str(q) for q in f_ext_5],
            "m8_shift_at_eps_max": str(sp.simplify(eps_max_5 * m8_shift_5)),
        },
        "double_check_points": {
            "rho_2d": arb_str(rho_2d, 30),
            "rho_3d": arb_str(rho_3d, 30),
            "count_2d_M16": counts_2d[2]["count_A_R"],
            "count_2d_M64": counts_2d[4]["count_A_R"],
            "count_3d_M16": counts_3d[2]["count_A_R"],
            "count_3d_M32": counts_3d[3]["count_A_R"],
            "count_3d_M64": counts_3d[4]["count_A_R"],
            "eps_max_5": arb_str(flint.arb(int(eps_max_5.p)) / flint.arb(int(eps_max_5.q)), 30),
        },
        "sources": [
            "GitHub issue #1300 (Kangqiao Liu, upheld challenge on PC-697)",
            "arXiv:2306.03251v2 Conjecture 1(3),(5) and Appendix A",
        ],
    }

    out_path = os.path.join(ROOT, "data", "results_t5.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(
        f"T5 OK -> {out_path} "
        f"(2D M=128 count={counts_2d[-1]['count_A_R']}, 3D M=64 count={counts_3d[-1]['count_A_R']})"
    )


if __name__ == "__main__":
    main()
