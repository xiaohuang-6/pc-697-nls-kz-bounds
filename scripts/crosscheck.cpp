// Zero-dependency ISO C++17 independent cross-check for PC-697 (T1-T5).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror crosscheck.cpp -o crosscheck_bin -lm
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884197;

// Legendre polynomial P_n(x) and derivative P_n'(x) via stable three-term recurrence.
std::pair<double, double> legendre_p_dp(int n, double x) {
    double p0 = 1.0, p1 = x;
    if (n == 0) return {p0, 0.0};
    if (n == 1) return {p1, 1.0};
    for (int k = 2; k <= n; ++k) {
        double pk = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / static_cast<double>(k);
        p0 = p1;
        p1 = pk;
    }
    double dp = static_cast<double>(n) * (x * p1 - p0) / (x * x - 1.0);
    return {p1, dp};
}

// Compute n-point Gauss-Legendre nodes and weights on [a, b].
void gauss_legendre(int n, double a, double b, std::vector<double>& nodes, std::vector<double>& weights) {
    nodes.assign(n, 0.0);
    weights.assign(n, 0.0);
    const int m = (n + 1) / 2;
    const double mid = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    for (int i = 0; i < m; ++i) {
        double x = std::cos(kPi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
        for (int iter = 0; iter < 50; ++iter) {
            auto [p, dp] = legendre_p_dp(n, x);
            double dx = p / dp;
            x -= dx;
            if (std::fabs(dx) < 1e-15) break;
        }
        auto [p_end, dp_end] = legendre_p_dp(n, x);
        (void)p_end;
        double w = 2.0 / ((1.0 - x * x) * dp_end * dp_end);
        nodes[i] = mid - half * x;
        nodes[n - 1 - i] = mid + half * x;
        weights[i] = half * w;
        weights[n - 1 - i] = half * w;
    }
}

// T1: Exact rationalized eta_*(z) and xi_*(z) = eta_*(z)^2 / z.
double eta_star(double z, double e_wa, double e_ke, double c_g) {
    const double s = e_wa + e_ke;
    const double disc = s * s + 4.0 * c_g * e_wa * e_wa * z;
    return (2.0 * e_wa * e_wa * z) / (s + std::sqrt(disc));
}

double xi_star(double z, double e_wa, double e_ke, double c_g) {
    const double e = eta_star(z, e_wa, e_ke, c_g);
    return (e * e) / z;
}

// T2: Direct partial sum S(beta) = sum_{j=0}^{J} 2^{-2j/3} (1 + j ln 2)^beta.
double polylog_sum(double beta, int J) {
    const double r = std::pow(2.0, -2.0 / 3.0);
    const double ln2 = std::log(2.0);
    double acc = 0.0;
    double rj = 1.0;
    // Sum backwards for reduced rounding error.
    std::vector<double> terms(J + 1);
    for (int j = 0; j <= J; ++j) {
        terms[j] = rj * std::pow(1.0 + static_cast<double>(j) * ln2, beta);
        rj *= r;
    }
    for (int j = J; j >= 0; --j) acc += terms[j];
    return acc;
}

// T4a: Composite 2D Gauss-Legendre quadrature for I_ZT'(7/6) (2208.09279 Eq. A10).
double integrate_IZT_prime_7_6(int n_gl) {
    // Substitution R = exp(-u) would remove ln(R), or dyadic panels near R = 0 drive the
    // non-analyticity below 1e-13 cleanly; use exact sub-panels matching ln(R) scale.
    const std::vector<double> r_br = {0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.7, 0.98, 1.0};
    const std::vector<double> y_br = {0.0, 1e-10, 1e-7, 1e-5, 1e-3, 0.02, 0.1, 0.5};
    double total = 0.0;
    const double e76 = 7.0 / 6.0;
    for (std::size_t ir = 0; ir + 1 < r_br.size(); ++ir) {
        std::vector<double> rn, rw;
        gauss_legendre(n_gl, r_br[ir], r_br[ir + 1], rn, rw);
        for (std::size_t iy = 0; iy + 1 < y_br.size(); ++iy) {
            std::vector<double> yn, yw;
            gauss_legendre(n_gl, y_br[iy], y_br[iy + 1], yn, yw);
            double sub = 0.0;
            for (int a = 0; a < n_gl; ++a) {
                const double R = rn[a];
                const double q1 = R * R * R;
                const double xv = 1.0 - q1;
                const double q1_76 = std::pow(q1, e76);
                for (int b = 0; b < n_gl; ++b) {
                    const double Y = yn[b];
                    const double q2 = q1 + xv * Y;
                    const double q3 = q1 + xv * (1.0 - Y);
                    const double q23 = q2 * q3;
                    const double br = 1.0 + q1_76 - std::pow(q2, e76) - std::pow(q3, e76);
                    const double f = 18.0 * xv * std::pow(q23, -e76) * br * std::log(q1 / q23);
                    sub += rw[a] * yw[b] * f;
                }
            }
            total += sub;
        }
    }
    return total;
}

// T4b: Boundary-layer 1D integral for lim_{x -> 3/2^-} I_ZT(x).
double integrate_IZT_3_2_minus(int n_gl) {
    // Substitution q = sin^2(t) removes q^{-1/2} and (1-q)^{-1/2} endpoint singularities,
    // leaving only ln(sin^2 t) at t=0 (split dyadically for machine-epsilon GL accuracy).
    const std::vector<double> t_br = {
        0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5 * kPi - 0.25, 0.5 * kPi - 0.02, 0.5 * kPi
    };
    double total = 0.0;
    for (std::size_t it = 0; it + 1 < t_br.size(); ++it) {
        std::vector<double> tn, tw;
        gauss_legendre(n_gl, t_br[it], t_br[it + 1], tn, tw);
        for (int a = 0; a < n_gl; ++a) {
            const double t = tn[a];
            const double s = std::sin(t);
            const double c = std::cos(t);
            const double q = s * s;
            const double omq = c * c;
            // dq = 2*s*c dt, q^{-1/2}*(1-q)^{-3/2} * dq = 2*c^{-2} dt
            const double br = 1.0 - q * s - omq * c;
            const double f = 12.0 * (br / omq) * std::log(q);
            total += tw[a] * f;
        }
    }
    return total;
}

// T4c: Direct 3D IR log coefficient A_IR = 2 int_0^inf (q(1+q))^{-3/2} (1+q^{3/2}-(1+q)^{3/2}) dq.
double integrate_A_IR(int n_gl) {
    // Map q = (t / (1-t))^2, t in (0, 1): integrand is C^inf analytic on [0, 1]!
    // Rationalize [(1-t)^3 + t^3] - (1 - 2t + 2t^2)^{3/2} to eliminate endpoint cancellation.
    const std::vector<double> t_br = {0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0};
    double total = 0.0;
    for (std::size_t it = 0; it + 1 < t_br.size(); ++it) {
        std::vector<double> tn, tw;
        gauss_legendre(n_gl, t_br[it], t_br[it + 1], tn, tw);
        for (int a = 0; a < n_gl; ++a) {
            const double t = tn[a];
            const double s = 1.0 - t;
            const double p = s * s * s + t * t * t;
            const double g = 1.0 - 2.0 * t * s;  // 1 - 2t + 2t^2 > 0 everywhere
            const double g32 = g * std::sqrt(g);
            // Algebraic factorization: p^2 - g^3 = -3 * t^2 * s^2 * (1 + t*s)... compute directly in exact polynomial form:
            // p = 1 - 3ts, p^2 = 1 - 6ts + 9t^2 s^2
            // g = 1 - 2ts, g^3 = 1 - 6ts + 12t^2 s^2 - 8t^3 s^3
            // => p^2 - g^3 = t^2 * s^2 * (-3 + 8 * t * s) identically!
            const double ts = t * s;
            const double diff = (ts * ts * (-3.0 + 8.0 * ts)) / (p + g32);
            // Factor 2 (for q2->0 and q3->0) * 2 (from dq) = 4, and ts^2 cancels t^2 in denom!
            const double f = 4.0 * (s * s * (-3.0 + 8.0 * ts)) / ((p + g32) * g32);
            (void)diff;
            total += tw[a] * f;
        }
    }
    return total;
}

// T4d: Complete elliptic integral K(m) via AGM (m = k^2 in [0, 1)).
double ellipk_agm(double m) {
    double a = 1.0;
    double b = std::sqrt(1.0 - m);
    for (int i = 0; i < 60; ++i) {
        double an = 0.5 * (a + b);
        double bn = std::sqrt(a * b);
        if (std::fabs(an - bn) < 1e-16 * an) {
            a = an;
            break;
        }
        a = an;
        b = bn;
    }
    return 0.5 * kPi / a;
}

double kernel_2d(double o1, double o2, double o3, double o4) {
    double p12 = o1 * o2;
    double p34 = o3 * o4;
    double m = std::min(p12, p34);
    double M = std::max(p12, p34);
    return ellipk_agm(m / M) / (kPi * std::sqrt(M));
}

// T5: Exact integer floor(sqrt(n)) for non-negative int64_t.
int64_t isqrt_exact(int64_t n) {
    if (n <= 0) return 0;
    int64_t r = static_cast<int64_t>(std::sqrt(static_cast<double>(n)));
    while ((r + 1) * (r + 1) <= n) ++r;
    while (r * r > n) --r;
    return r;
}

int64_t count_shell_2d(int64_t M) {
    const int64_t lo2 = M * M;
    const int64_t hi2 = 4 * M * M;
    const int64_t lim = 2 * M;
    int64_t cnt = 0;
    for (int64_t x = -lim; x <= lim; ++x) {
        int64_t x2 = x * x;
        if (x2 >= hi2) continue;
        int64_t y_hi = isqrt_exact(hi2 - 1 - x2);
        if (x2 >= lo2) {
            cnt += 2 * y_hi + 1;
        } else {
            int64_t y_lo = isqrt_exact(lo2 - x2 - 1) + 1;
            if (y_lo <= y_hi) cnt += 2 * (y_hi - y_lo + 1);
        }
    }
    return cnt;
}

int64_t count_shell_3d(int64_t M) {
    const int64_t lo2 = M * M;
    const int64_t hi2 = 4 * M * M;
    const int64_t lim = 2 * M;
    int64_t cnt = 0;
    for (int64_t x = 0; x <= lim; ++x) {
        int64_t mx = (x == 0) ? 1 : 2;
        int64_t x2 = x * x;
        if (x2 >= hi2) continue;
        int64_t y_max = isqrt_exact(hi2 - 1 - x2);
        for (int64_t y = 0; y <= y_max; ++y) {
            int64_t my = (y == 0) ? 1 : 2;
            int64_t xy2 = x2 + y * y;
            if (xy2 >= hi2) continue;
            int64_t z_hi = isqrt_exact(hi2 - 1 - xy2);
            if (xy2 >= lo2) {
                cnt += mx * my * (2 * z_hi + 1);
            } else {
                int64_t z_lo = isqrt_exact(lo2 - xy2 - 1) + 1;
                if (z_lo <= z_hi) cnt += mx * my * 2 * (z_hi - z_lo + 1);
            }
        }
    }
    return cnt;
}

}  // namespace

int main() {
    std::cout << std::setprecision(16) << std::scientific;
    std::cout << "{\n";

    // T1
    std::cout << "  \"t1\": {\n"
              << "    \"z_m4\": " << eta_star(1e-4, 1.0, 1.0, 1.0) << ",\n"
              << "    \"z_1\": " << eta_star(1.0, 1.0, 1.0, 1.0) << ",\n"
              << "    \"z_p4\": " << eta_star(1e4, 1.0, 1.0, 1.0) << ",\n"
              << "    \"xi_1\": " << xi_star(1.0, 1.0, 1.0, 1.0) << ",\n"
              << "    \"xi_p4\": " << xi_star(1e4, 1.0, 1.0, 1.0) << "\n"
              << "  },\n";

    // T2
    std::cout << "  \"t2\": {\n"
              << "    \"S_0\": " << polylog_sum(0.0, 200) << ",\n"
              << "    \"S_1\": " << polylog_sum(1.0, 200) << ",\n"
              << "    \"S_2\": " << polylog_sum(2.0, 200) << ",\n"
              << "    \"S_1_3\": " << polylog_sum(1.0 / 3.0, 200) << "\n"
              << "  },\n";

    // T3
    const double L = 1e6;
    const double delta = 0.05;
    const double eps = 0.02;
    const double eta0 = 0.005;
    const double k1 = 1.0 + 0.5 * eps - eta0;
    const double b = 2.5;
    const double a = (b + k1) / 3.0;
    const double p = b / a;
    const double b6 = 6.0;
    const double a6 = (b6 + k1) / 3.0;
    const double p6 = b6 / a6;
    std::cout << "  \"t3\": {\n"
              << "    \"min_Tkin_over_T_L1e6_d0p05\": " << std::pow(L, 2.0 * delta) << ",\n"
              << "    \"sample_a\": " << a << ",\n"
              << "    \"sample_p\": " << p << ",\n"
              << "    \"sample_p_b6\": " << p6 << ",\n"
              << "    \"sample_rho_GH\": " << std::pow(L, 3.0 * (2.0 * a - b)) << ",\n"
              << "    \"sample_t_max_over_Tfor\": " << std::pow(L, 2.0 * k1 - eps - b) << "\n"
              << "  },\n";

    // T4 with convergence study N = 8, 16, 32, 64
    const double iztp_8 = integrate_IZT_prime_7_6(8);
    const double iztp_16 = integrate_IZT_prime_7_6(16);
    const double iztp_32 = integrate_IZT_prime_7_6(32);
    const double iztp_64 = integrate_IZT_prime_7_6(64);
    const double ci_64 = std::pow(3.0 / (8.0 * std::pow(kPi, 4) * std::fabs(iztp_64)), 1.0 / 3.0);
    const double jm_64 = std::fabs(iztp_64) / 3.0;
    const double izt32m_16 = integrate_IZT_3_2_minus(16);
    const double izt32m_32 = integrate_IZT_3_2_minus(32);
    const double izt32m_64 = integrate_IZT_3_2_minus(64);
    const double i32_exact = -4.0 * kPi + 16.0 * std::log(2.0);
    const double cd_64 = std::pow(-16.0 * std::pow(kPi, 4) * izt32m_64, -1.0 / 3.0);
    const double air_64 = integrate_A_IR(64);
    const double w2d_sample = kernel_2d(1.0, 2.0, 0.7, 2.3);
    std::cout << "  \"t4\": {\n"
              << "    \"IZT_prime_7_6_N8\": " << iztp_8 << ",\n"
              << "    \"IZT_prime_7_6_N16\": " << iztp_16 << ",\n"
              << "    \"IZT_prime_7_6_N32\": " << iztp_32 << ",\n"
              << "    \"IZT_prime_7_6_N64\": " << iztp_64 << ",\n"
              << "    \"Ci_hyper\": " << ci_64 << ",\n"
              << "    \"IZT_prime_7_6\": " << iztp_64 << ",\n"
              << "    \"jM_star\": " << jm_64 << ",\n"
              << "    \"I_3_2\": " << i32_exact << ",\n"
              << "    \"IZT_3_2_minus_N16\": " << izt32m_16 << ",\n"
              << "    \"IZT_3_2_minus_N32\": " << izt32m_32 << ",\n"
              << "    \"IZT_3_2_minus\": " << izt32m_64 << ",\n"
              << "    \"Cd_IZT_3_2_minus\": " << cd_64 << ",\n"
              << "    \"A_IR_3d\": " << air_64 << ",\n"
              << "    \"W2D_sample\": " << w2d_sample << "\n"
              << "  },\n";

    // T5
    // Independent Lagrange divided-difference nullspace for x = {1, 3/2, 2, 5/2, 3}
    const double xs5[5] = {1.0, 1.5, 2.0, 2.5, 3.0};
    double w5[5];
    for (int i = 0; i < 5; ++i) {
        double denom = 1.0;
        for (int j = 0; j < 5; ++j) {
            if (i != j) denom *= (xs5[i] - xs5[j]);
        }
        w5[i] = 1.0 / denom;
    }
    double eps_max_5 = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 5; ++i) {
        double pi_norm = w5[i] / w5[0];
        if (pi_norm < 0.0) eps_max_5 = std::min(eps_max_5, -1.0 / pi_norm);
    }
    std::cout << "  \"t5\": {\n"
              << "    \"rho_2d\": " << (3.0 / (4.0 * kPi)) << ",\n"
              << "    \"rho_3d\": " << (7.0 / (6.0 * kPi * kPi)) << ",\n"
              << "    \"count_2d_M16\": " << count_shell_2d(16) << ",\n"
              << "    \"count_2d_M64\": " << count_shell_2d(64) << ",\n"
              << "    \"count_3d_M16\": " << count_shell_3d(16) << ",\n"
              << "    \"count_3d_M32\": " << count_shell_3d(32) << ",\n"
              << "    \"count_3d_M64\": " << count_shell_3d(64) << ",\n"
              << "    \"eps_max_5\": " << eps_max_5 << "\n"
              << "  }\n"
              << "}\n";
    return 0;
}
