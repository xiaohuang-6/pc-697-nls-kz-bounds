# Rigorous Parameter-Regime Barriers, Inverse-Cascade Consistency, Kinetic-Limit Dictionary, Boundary-Layer KZ Constants, and Shell-Moment Extremes for PC-697

This document presents a **partial result** toward **PC-697** (`PC-000697`), *Rigorous stationary Kolmogorov–Zakharov spectra for driven, damped cubic nonlinear Schrödinger waves*.

## Honest Scope and Prior Work

We do **not** establish or refute uniform two-sided bounds on the volume-normalized dyadic shell wave action $W(R)$ for the unique stationary measure of Bedrossian's driven, damped cubic NLS equation (1.1) under isotropic, zero-momentum forcing across a growing direct inertial range $N^* \le R \le N_D$. That question remains strictly **open**.

We build directly on and explicitly credit:
- **Kangqiao Liu (`#1300`, upheld challenge)**: explicit volume-normalized shell observable $W(R) = (2V)^{-1}\sum_{k \in A_R}\mathbb{E}|a_k|^2$ with $V = (2\pi\lambda)^d$, $a_k = V^{-1/2}\int_{\mathbb{T}_\lambda^d} u(x)e^{-ik\cdot x}\,\mathrm{d}x$, separating shell-averaged bounds from modewise bounds, with a radial moment-preserving example for $(m_0, m_2, m_4)$.
- **Denis Titov (`#2419`, accepted B-grade partial result) and Xinglang Zhang & Zhiqing Cui (`#2426`, community confirmation review)**: directional/momentum-biased forcing obstruction in 2D at $\lambda = n$, $\sigma = n^{-12}$, $\nu = n^{-25}$, showing volume-averaged direct-shell action is at most $C n^{-1/2} K^{-4}$ for $K \ge 2$ when injected momentum stays biased.
- **Jacob Bedrossian (`arXiv:2306.03251v2`, *Nonlinearity* 37, 065007, 2024)**: Lemma 1.1 balances (1.2)–(1.3), Theorems 2.1–2.2, Lemma 2.4, Assumption 1, and Conjecture 1.
- **Ricardo Grande & Zaher Hani (`arXiv:2407.10711v2`, *Arch. Ration. Mech. Anal.* 250, 2026)**: rigorous subcritical derivation of the damped–driven wave kinetic equation (Theorems 1.1–1.2, Remark 1.4).
- **Charles Collot, Helge Dietert & Pierre Germain (`arXiv:2208.00947v2`, *Arch. Ration. Mech. Anal.* 248, 2024)**: stationary perturbation theory near $f_M(\omega) = \omega^{-7/6}$, flux definitions (4.3)–(4.11), and locality window $(1, 5/4)$.
- **Jiajun Wang (`arXiv:2610.34359v1`, 2026)**: global nonlinear stability near $f_M(\omega) = \omega^{-7/6}$ for the undamped isotropic cubic WKE with small forcing.
- **Zaher Hani, Yao Li, Andrea Nahmod & Gigliola Staffilani (`arXiv:2505.16018v1`, 2025)**: NESS with algebraic total-variation convergence for a reduced 3-mode resonant cascade model.
- **Ying Zhu, Boris Semisalov, Giorgio Krstulovic & Sergey Nazarenko (`arXiv:2208.09279v4`, *Phys. Rev. Lett.* 130, 133001, 2023)** and **Guillaume Costa, Giorgio Krstulovic & Sergey Nazarenko (`arXiv:2610.19935v1`, 2026)**: exact hypergeometric inverse-cascade constant $C_i$, direct log-corrected KZ constant $C_d$, and 3D WKE inverse-cascade stability with and without a condensate.

---

## Theorem 1 — Unconditional Weak-Nonlinearity Barrier $\sigma^3 \ll \nu \ll \sigma^2$ for All Forcing

Consider Bedrossian's driven, damped cubic NLS equation on $\mathbb{T}_\lambda^d$ with $D = 1 - \Delta$ and defocusing positive quartic Hamiltonian $\mathcal{H}_\lambda[u] = \frac{1}{2}\|\nabla u\|_{L^2_\lambda}^2 + \frac{\sigma}{4}\|u\|_{L^4_\lambda}^4$ (for any $d \ge 1$, any $\lambda, \sigma, \nu > 0$, and **any** forcing satisfying Assumption 1 — **no** uniqueness, **no** isotropy, **no** zero-momentum constraint, and **no** cascade hypothesis is required).

Let $\epsilon_{wa} = \frac{1}{2}\sum_j \|g_j^\lambda\|_{L^2_\lambda}^2$, $\epsilon_{ke} = \frac{1}{2}\sum_j \|\nabla g_j^\lambda\|_{L^2_\lambda}^2$, $C_g = \frac{1}{2}\sum_j \|g_j^\lambda\|_{L^4_\lambda}^2 < \infty$ (Assumption 1(2.15)), and define

$$\eta := \sigma\,\mathbb{E}\|u\|_{L^4_\lambda}^2, \qquad \xi := \frac{\nu}{\sigma}\,\mathbb{E}\|u\|_{L^4_\lambda}^4, \qquad z := \frac{\sigma^3}{\nu}.$$

**Statement.** For every invariant measure $\mu_{\lambda,\sigma,\nu}$ obeying Lemma 1.1 Eqs. (1.2)–(1.3):

1. **(Sharp quadratic barrier for (2.4))**
   $$\eta(\epsilon_{wa} + \epsilon_{ke} + C_g \eta) \ge z\,\epsilon_{wa}^2,$$
   and hence
   $$\eta \ge \eta_*(z) := \frac{2\epsilon_{wa}^2 z}{(\epsilon_{wa}+\epsilon_{ke}) + \sqrt{(\epsilon_{wa}+\epsilon_{ke})^2 + 4 C_g \epsilon_{wa}^2 z}}.$$
2. **(Monotone barrier for (2.9))**
   $$\xi \ge \xi_*(z) := \frac{\eta_*(z)^2}{z} = \frac{\epsilon_{wa}^2}{C_g}\,\frac{u - s}{u + s}, \qquad s := \epsilon_{wa} + \epsilon_{ke}, \quad u := \sqrt{s^2 + 4 C_g \epsilon_{wa}^2 z},$$
   with $\partial_u \xi_* = \frac{2\epsilon_{wa}^2 s}{C_g(u+s)^2} > 0$, $\lim_{z\to 0^+}\xi_*(z) = 0$, and $\lim_{z\to\infty}\xi_*(z) = \epsilon_{wa}^2/C_g > 0$.
3. **(Confinement to $\sigma^3 \ll \nu \ll \sigma^2$)** If either (2.4) ($\eta_k \to 0$) or (2.9) ($\xi_k \to 0$) holds, then necessarily $\lim_{k\to\infty} \nu_k/\sigma_k^3 = +\infty$. Combined with strong driving ($\nu_k/\sigma_k^2 \to 0$), any power-law limit $\nu = \sigma^p$ is strictly confined to $p \in (2, 3)$, super-exponentially tighter than Bedrossian's heuristic $\sigma \ll |\log\nu|^{-1}$ on p. 19.

**Proof.** Set $A := \mathbb{E}\|D^{1/2}u\|_{L^2_\lambda}^2$ and $B := \mathbb{E}\|\nabla D^{1/2}u\|_{L^2_\lambda}^2$. By Lemma 1.1(1.2), $A = (\sigma^2/\nu)\epsilon_{wa}$. By Lemma 1.1(1.3), positivity of the potential dissipation terms, and Hölder's inequality with (2.15),

$$B \le \frac{\sigma^2}{\nu}\epsilon_{ke} + \frac{\sigma^3}{2\nu}\sum_j \mathbb{E}\fint_{\mathbb{T}_\lambda^d} |u|^2|g_j^\lambda|^2\,\mathrm{d}x \le \frac{\sigma^2}{\nu}(\epsilon_{ke} + C_g \eta).$$

Note that $A + B = \mathbb{E}\|D u\|_{L^2_\lambda}^2 = V^{-1}\sum_k (1+|k|^2)^2 \mathbb{E}|a_k|^2$. Applying Cauchy–Schwarz to $(1+|k|^2) = 1 \cdot (1+|k|^2)$ yields

$$A^2 \le \mathbb{E}\|u\|_{L^2_\lambda}^2 \cdot (A + B),$$

with exact equality attained on any single frequency shell $|k_*|^2 = B/A$ (giving constant-modulus plane waves where $\|u\|_{L^4_\lambda} = \|u\|_{L^2_\lambda}$). By Cauchy–Schwarz on the probability torus $\mathbb{T}_\lambda^d$, $\mathbb{E}\|u\|_{L^2_\lambda}^2 \le \mathbb{E}\|u\|_{L^4_\lambda}^2 = \eta/\sigma$. Substituting $A$ and the upper bound on $B$ gives $\eta(\epsilon_{wa}+\epsilon_{ke}+C_g\eta) \ge z\epsilon_{wa}^2$, whose unique positive root is $\eta_*(z)$. (By contrast, using $\mathbb{E}\|\nabla u\|_{L^2}^2 \le \sqrt{x B}$ gives the strictly weaker constant $(3-\sqrt{5})/2 = \phi^{-2} \approx 0.381966$ at $\epsilon_{wa}=\epsilon_{ke}=1$, versus the sharp constant $1/2$.) For (2.9), Jensen's inequality gives $\mathbb{E}\|u\|_{L^4_\lambda}^4 \ge (\mathbb{E}\|u\|_{L^4_\lambda}^2)^2 = \eta^2/\sigma^2$, so $\xi \ge \eta^2/z \ge \eta_*(z)^2/z = \xi_*(z)$, which is strictly increasing in $z$. Hence $\eta_k \to 0$ or $\xi_k \to 0$ forces $z_k = \sigma_k^3/\nu_k \to 0$. For the momentum-variance remark, $\mathbb{E}|k|^2 = |\bar{k}|^2 + \mathrm{Var}(k)$, and Cauchy–Schwarz depends solely on $|k|^2$, so zero-momentum forcing ($\bar{k} = 0$) cannot evade $\eta_*(z)$. $\square$

*(Cross-check: `scripts/prove_theorem_1.py` / `data/results_t1.json` and `scripts/crosscheck.cpp`. Note that Denis Titov's `#2419` choice $\sigma = n^{-12}$, $\nu = n^{-25}$ has $p = 25/12 \approx 2.083333 \in (2,3)$ and $z = n^{-11}$.)*

---

## Theorem 2 — Unconditional Inconsistency of Conjecture 1(1)+(2)+(4) for $D = 1 - \Delta$, $(\mathrm{H}_{\mathrm{IR}})$-Conditional Dichotomy for 1(1)+(5), the $2^{-2j/3}$ Sign Audit, and the Hypoviscosity Threshold $\alpha \ge 1/3$

**Statement.**

1. **(General-$d$ WKE exponents and the $2^{-2j/3}$ typo)** For the 4-wave cubic NLS kinetic operator with $\omega(k) = |k|^2$ in any dimension $d \ge 2$, constant wave-action flux gives $s_Q = d - 2/3$ ($n_k \propto |k|^{-(d-2/3)}$), power spectrum $|k|^{d-1}n_k \propto |k|^{-1/3}$, and dyadic shell action $W(2^j) \asymp 2^{+2j/3}$ (matching Bedrossian p. 19 Eq. (6.1) and Conjecture 1(4)'s $s_* = -1/3$). Constant energy flux gives $s_E = d$, $|k|^{d-1}n_k \propto |k|^{-1}$, and $W(2^j) \asymp 1$ (up to logs). The printed $2^{-2j/3}$ on Bedrossian p. 20 (Conjecture 1(5)) and the PC-697 card has the opposite sign and corresponds to $s_* = +1/3$, contradicting Conjecture 1(4).
2. **(Inconsistency for $D = 1 - \Delta$: unconditional for 1(1)+(2)+(4), conditional for 1(1)+(5))** For any $d \ge 1$, any forcing obeying Assumption 1, and any sequence $(\lambda_k,\sigma_k,\nu_k) \to (\infty,0,0)$ with $\nu_k/\sigma_k^2 \to 0$:
   - *(Unconditional — Conjecture 1(1)+(2)+(4))* Bedrossian's Eq. (2.2) and Eq. (6.2) with $s_* = -1/3$ are **unconditionally mutually inconsistent** for $D = 1 - \Delta$. No added hypothesis on $|k| < N_F$ is needed because Eq. (6.2) at $s = 0 > -1/3$ controls **all** modes $|k| < 2$, including $|k| < N_F$ and $k = 0$.
   - *(Explicit dichotomy — Conjecture 1(1)+(5) with $2^{+2j/3}$)* Because Conjecture 1(5) bounds shells only for $N_F \le 2^j \le N_*$ (with $N_F \to 0$), we **withdraw** any unconditional inconsistency claim for 1(1)+(5) alone: wave action of order $\sigma_k^2/\nu_k$ placed in modes $|k| < N_F$ (for example, $k = 0$ or a nonzero mode $|k_{\mathrm{IR}}| = N_F/2$) simultaneously satisfies Eq. (1.2), Eq. (2.2) at every fixed $N_0 > 0$, and the shell bounds on $N_F \le 2^j \le N_*$ (while violating Eq. (6.2) at $s = 0$; explicit witness verified in `data/results_t2.json`). Introduce the explicit sub-$N_F$ control hypothesis:
     $$(\mathrm{H}_{\mathrm{IR}})\qquad \limsup_{k\to\infty}\frac{\nu_k}{\sigma_k^2}\,\mathbb{E}\|D^{1/2}P_{<N_F(k)}u\|_{L^2_{\lambda_k}}^2 = \delta_{\mathrm{IR}} < \epsilon_{wa}.$$
     **Under $(\mathrm{H}_{\mathrm{IR}})$**, Eq. (2.2) and the WKE-consistent upper bound $W(2^j) \le C_* 2^{+2j/3}(1+|j|\ln 2)^\beta$ on $N_F \le 2^j \le N_*$ (for any fixed $N_* > 0$ and $\beta \ge 0$) are **mutually inconsistent** for $D = 1 - \Delta$. Equivalently, without $(\mathrm{H}_{\mathrm{IR}})$, Eqs. (1.2), (2.2), and the shell upper bound **force** $\lim_{k\to\infty}(\nu_k/\sigma_k^2)\mathbb{E}\|D^{1/2}P_{<N_F(k)}u\|_{L^2_{\lambda_k}}^2 = \epsilon_{wa}$ (complete sub-$N_F$ pile-up).
3. **(Exact hypoviscosity threshold and conditional $N_F$ rates)** Consider generalized damping $D(k) = |k|^{-2\alpha} + |k|^{2\gamma}$ ($\alpha \ge 0$, $\gamma \ge 1$).
   - *(Unconditional threshold from (1.2), (2.2), and (6.2))* Assuming $\hat{u}(0) = 0$ (or finite regularized $D(0)$ with $\limsup_{k\to\infty}(\nu_k/\sigma_k^2)D(0)\mathbb{E}|\hat{u}(0)|^2/V^2 < \epsilon_{wa}$ when $\alpha > 0$, since $|k|^{-2\alpha}$ is singular at $k = 0$), compatibility between Eq. (2.2) and Eq. (6.2) at $s_* = -1/3$ **unconditionally requires $\alpha \ge 1/3$**. No $(\mathrm{H}_{\mathrm{IR}})$ hypothesis is needed here because Eq. (6.2) at $s = -\alpha > -1/3$ and $s = \gamma > -1/3$ controls all $0 < |k| < 2$.
   - *(Conditional $N_F$ scaling rates and $p < \alpha + 5/3$)* Equations (2.2), (6.2), and the shell bounds on $N_F \le 2^j \le N_*$ **alone do not imply** scaling rates for $N_F$. Only under the **additional explicit hypotheses** that (a) no significant wave-action dissipation lies below $N_F$, i.e., $\lim_{k\to\infty}(\nu_k/\sigma_k^2)\mathbb{E}\|D^{1/2}P_{<N_F(k)}u\|_{L^2_{\lambda_k}}^2 = 0$, and (b) two-sided pure-KZ shell scaling $c_1 2^{2j/3} \le W(2^j) \le c_2 2^{2j/3}$ holds across $N_F \le 2^j \le N_*$ (or with $(1+|j|\ln 2)^\beta$ for the polylog variant), wave-action balance (1.2) yields $N_F = \exp(-\Theta((\sigma^2/\nu)^{1/(1+\beta)}))$ at critical $\alpha = 1/3$ and $N_F \asymp (\nu/\sigma^2)^{1/(2\alpha - 2/3)}$ (up to polylogs if $\beta > 0$) for $\alpha > 1/3$. Under those same conditional hypotheses (and $\mathbb{E}\|u\|_{L^2}^2 = O(1)$ or polylog), requiring weak nonlinear frequency shift $\Delta\omega_{\mathrm{NL}}/\omega(N_F) \sim \sigma/N_F^2 \to 0$ for $\nu = \sigma^p$ yields $p < \alpha + 5/3$, which intersects strong driving ($p > 2$) iff $\alpha > 1/3$ (e.g., $\alpha = 1$ gives $q_F = 3/4$ and $p \in (2, 8/3)$, comparable to the hypoviscous damping $(k_d/k)^2$ used in `arXiv:2610.19935v1`).

**Proof.** On $\mathrm{supp}\,\psi \subset B(0,2)$ (Bedrossian Appendix A), $D(k) = 1+|k|^2 \le 5$. Taking $s = 0 > -1/3 = s_*$ in Eq. (6.2) yields $M_0 := \sup_k \mathbb{E}\|P_{\le 1}u\|_{L^2_{\lambda_k}}^2 < \infty$, controlling **all** modes $|k| < 2$ (including $|k| < N_F$ and $k = 0$), so $(\nu_k/\sigma_k^2)\mathbb{E}\|D^{1/2}P_{\le 1}u\|_{L^2_{\lambda_k}}^2 \le 5 M_0 (\nu_k/\sigma_k^2) \to 0$. Writing $u = P_{\le 1}u + (I - P_{\le 1})u$ and noting that $\mathrm{supp}(1-\psi) \subset \{|k| \ge 1\}$ lies where $1 - \psi(2k) = 1$ identically, we have $\|D^{1/2} u\|_{L^2}^2 \le 2\|D^{1/2} P_{\le 1} u\|_{L^2}^2 + 2 C_\psi^2 \|D^{1/2} P_{\ge 1/2} u\|_{L^2}^2$ with $C_\psi = 1 + \|\psi\|_\infty$. Applying Eq. (2.2) at $N_0 = 1/2$ gives $\epsilon_{wa} = \lim_{k\to\infty}(\nu_k/\sigma_k^2)\mathbb{E}\|D^{1/2}u\|_{L^2_{\lambda_k}}^2 = 0$, contradicting $\epsilon_{wa} > 0$.

For Conjecture 1(5) with fixed $N_* = 2^{j_*}$ and $W(2^j) \le C_* 2^{+2j/3}(1+|j|\ln 2)^\beta$ on $N_F \le 2^j \le N_*$, setting $j = j_* - m$ ($m \ge 0$) and using $1 + |j_* - m|\ln 2 \le (1 + |j_*|\ln 2)(1 + m\ln 2)$ bounds the shell dissipation sum by
$$\sum_{N_F \le 2^j \le N_*} (1 + 4\cdot 2^{2j})W(2^j) \le C_*(1 + 4N_*^2)N_*^{2/3}(1 + |\ln N_*|)^\beta S(\beta) < \infty,$$
where $S(\beta) := \sum_{m=0}^{\infty} 2^{-2m/3}(1+m\ln 2)^\beta < \infty$ for every $\beta \ge 0$ (closed forms for $\beta=0,1,2$ verified symbolically and at 80 dps in `data/results_t2.json`). Together with Eq. (2.2) at $N_0 = N_*/2$ (covering $|k| \ge N_*$), the total contribution of $|k| \ge N_F$ to $(\nu_k/\sigma_k^2)\mathbb{E}\|D^{1/2}u\|^2$ vanishes as $k \to \infty$. Hence $(\mathrm{H}_{\mathrm{IR}})$ yields $\epsilon_{wa} \le \delta_{\mathrm{IR}} < \epsilon_{wa}$, a contradiction; without $(\mathrm{H}_{\mathrm{IR}})$, placing $\mathbb{E}|a_0|^2/V = 2(\sigma^2/\nu)\epsilon_{wa} - 2 W_{\mathrm{shell}}$ at $k = 0$ (or dividing by $1 + N_F^2/4$ at $|k_{\mathrm{IR}}| = N_F/2$) satisfies (1.2), (2.2), and the shell bounds simultaneously (numerical witness at $\sigma = 10^{-6}$, $\nu = 10^{-14}$, $N_F = 2^{-40}$ verified in `data/results_t2.json`).

For general $D(k) = |k|^{-2\alpha}+|k|^{2\gamma}$ with $0 \le \alpha < 1/3$ and $\gamma \ge 1$ (under the stated $k = 0$ condition), both $s = -\alpha > -1/3$ and $s = 0 > -1/3$ lie in Eq. (6.2), giving $\mathbb{E}\|D^{1/2}P_{\le 1}u\|_{L^2}^2 \le \mathbb{E}\||\nabla|^{-\alpha}P_{\le 1}u\|_{L^2}^2 + 4^\gamma\mathbb{E}\|P_{\le 1}u\|_{L^2}^2 \le M_{-\alpha} + 4^\gamma M_0 < \infty$ uniformly in $k$, contradicting (1.2)+(2.2). Only when the added sub-$N_F$ vanishing-dissipation hypothesis and two-sided pure-KZ shell scaling on $[N_F, N_*]$ are imposed does Eq. (1.2) equate $\nu\sum_{N_F\le 2^j\le N_*} 2^{(2/3-2\alpha)j} \asymp \sigma^2$, yielding the conditional $N_F$ rates and $p < \alpha + 5/3$ above. For the literal typo $W(2^j) \asymp 2^{-2j/3}$ ($s_* = +1/3$, also conditional on the same pure-KZ balance without sub-$N_F$ pile-up), scaling gives $p < 3 + 3\alpha$ for (2.4)/(2.9), $p < 4$ for (2.10) at $(\alpha,\gamma)=(0,1)$, $p < 8/3$ for $\sigma\mathbb{E}\|u\|_{L^4}^4 \ll \mathbb{E}\|\nabla u\|_{L^2}^2$, and $p < 9/4 + 3\alpha/4$ for weak frequency shift at $N_F$. $\square$

---

## Theorem 3 — Exact Bedrossian $\leftrightarrow$ Grande–Hani Dictionary, Wick-Gauge Invariance, and Overlap Map

**Statement.**

1. **(Exact dictionary and gauge invariance)** Rescaling Bedrossian (1.1) on $\mathbb{T}_\lambda^d$ ($L = 2\pi\lambda$) by $u_{\mathrm{B}} = (\sigma/\sqrt{\nu})v_{\mathrm{GH}}$ maps its parameters to Grande–Hani (`arXiv:2407.10711v2`) via
   $$\lambda_{\mathrm{GH}} = \frac{\sigma^3}{\nu}, \qquad \nu_{\mathrm{GH}} = \nu, \qquad T_{\mathrm{kin}} = \frac{\nu^2}{\sigma^6}, \qquad T_{\mathrm{for}} = \frac{1}{\nu}, \qquad \varrho = \frac{T_{\mathrm{kin}}}{T_{\mathrm{for}}} = \left(\frac{\nu}{\sigma^2}\right)^3.$$
   In the three-parameter embedding (Remark 1.4, Eq. (1.26)) with $O(1)$ mode amplitude, $(\lambda,\nu_1,\nu_2) = (\sigma,\nu,\sigma)$, so strong driving ($b > 2a$ for $\sigma=L^{-a},\nu=L^{-b}$) lies strictly outside Grande–Hani's $\kappa_2 = 2\kappa_3$ slice ($b=2a$). The Wick-ordering phase gauge $v(t,x) = \exp(-i\Phi(t))u(t,x)$ with $\Phi(t) = 2\sigma\int_0^t\|u(s)\|_{L^2_\lambda}^2\,\mathrm{d}s$ leaves $|v_k(t)|^2 \equiv |u_k(t)|^2$ (and hence $W(R)$) strictly invariant, with mean phase-shift frequency $2\sigma\mathbb{E}\|u\|_{L^2_\lambda}^2 \le 2\eta \to 0$ under (2.4).
2. **(Disjointness of Theorem 1.2 Eq. (1.25))** Across all three branches of Grande–Hani Eq. (1.25) ($T \le L$, $L \le T \le L^2$, $L^2 \le T$ with $L^\delta \le T \le L^{d-\delta}$), Eq. (1.25) implies $\varrho = T_{\mathrm{kin}}/T \ge L^{2\delta} \to +\infty$ (minimum attained at $T = L^2$). Thus Theorem 1.2 covers only the linear forcing–dissipation regime $\varrho \to \infty$, excluding both $\varrho \in (0,\infty)$ and Bedrossian's strong-driving regime $\varrho \to 0$.
3. **(Theorem 1.1(ii) overlap window)** Mapping Grande–Hani Theorem 1.1(ii) ($\kappa_1 = 1 + \varepsilon/2-$, $\kappa_2 > 2\kappa_1$, $\kappa_2 < d$) into Bedrossian exponents $(\sigma=L^{-a}, \nu=L^{-b})$ gives $a = (b + 1 + \varepsilon/2-)/3$, $b \in (2+\varepsilon-, 3)$, and $p = b/a = 3b/(b+1) \in (2, 9/4)$ as $\varepsilon \to 0^+$. This window is **non-empty only for generically irrational tori in $d \ge 3$** (empty for $d = 2$ and rational square tori), and reaches only $t_{\max}/T_{\mathrm{for}} = L^{2-b} \to 0$, far short of stationary mixing.

**Proof.** Direct algebraic substitution verified in SymPy and 80-dps Arb (`scripts/prove_theorem_3.py`, `data/results_t3.json`), plus branch-by-branch boundary evaluation of $\varrho(T) = T_{\mathrm{kin}}/T$ on $[L^\delta, L]$, $[L, L^2]$, and $[L^2, L^{d-\delta}]$. Note that `#2419` ($\lambda = n$, $\sigma = n^{-12}$, $\nu = n^{-25}$) gives $\kappa_1 = 3(12)-25 = 11$ and $\kappa_2 = 25 \gg d = 2$, far outside Grande–Hani's finite-time kinetic window. $\square$

---

## Theorem 4 — Certified KZ Flux Constants, Exact $I_{\mathrm{ZT}}(3/2^-) = 3\,I(3/2)$ Boundary-Layer Proof, and 2D Elliptic Kernel

**Statement.**

1. **(d = 3 locality margin and inverse-cascade constant)** For the isotropic 3D cubic WKE (`arXiv:2208.00947v2` Eq. (1.2)), $\mathcal{C}(\omega^{-\alpha})$ is local on $\alpha \in (1, 5/4)$, giving $f_M(\omega) = \omega^{-7/6}$ exact margin $\min(7/6-1, 5/4-7/6) = 1/12$ (matching $\delta < 1/12$ in `2208.00947` Theorem 1.1 and `2610.34359` Eq. (1.4)), while $f_E(\omega) = \omega^{-3/2}$ exceeds $5/4$ by $1/4$ with exact IR logarithmic divergence coefficient $A_{\mathrm{IR}} = 2\int_0^\infty (q(1+q))^{-3/2}(1+q^{3/2}-(1+q)^{3/2})\,\mathrm{d}q = 2\bigl[-2\sqrt{q/(q+1)} - 2/\sqrt{q+1}\bigr]_0^\infty = 2(-4 - (-2)) = -4$. Evaluating `arXiv:2208.09279v4` Eq. (A11) (with $3\Gamma(1/3)$ multiplying all four hypergeometric terms) at 80 dps certifies $C_i$ (matching all 8 printed digits $7.5774045 \times 10^{-2}$), $I_{\mathrm{ZT}}'(7/6) = -3/(8\pi^4 C_i^3)$, and Collot–Dietert–Germain's flux constant $j_M^* = 1/(8\pi^4 C_i^3)$, independently confirmed by composite 2D Gauss–Legendre quadrature in both `mpmath` and ISO C++17.
2. **(Exact boundary-layer proof for $I_{\mathrm{ZT}}(3/2^-)$)** Letting $x = 3/2 - \epsilon$ ($\epsilon \downarrow 0$) in the Zakharov-transformed collision integral $I_{\mathrm{ZT}}(x)$ yields a $\delta(q_1)$ boundary layer since $p = 3x - 7/2 = 1 - 3\epsilon$ and $\int_0^1 3\epsilon\,q_1^{-1+\epsilon}\,\mathrm{d}q_1 = 3$. Integrating over $q_2 \in (0,1)$ and regularizing via Beta-function derivatives gives the exact identity
   $$\lim_{x \to 3/2^-} I_{\mathrm{ZT}}(x) = 6\int_0^1 q^{-1/2}(1-q)^{-3/2}\bigl(1 - q^{3/2} - (1-q)^{3/2}\bigr)\ln q\,\mathrm{d}q = 3(-4\pi + 16\ln 2) = -12\pi + 48\ln 2.$$
   Hence the printed numerical approximation $I(3/2^-) \approx -4.42$ in `arXiv:2208.09279v4` Eq. (A19) is **exactly** $3\,I(3/2)$, yielding $C_d(3/2^-) = 3^{-1/3} C_d(I(3/2)) = \bigl(16\pi^4(12\pi - 48\ln 2)\bigr)^{-1/3}$ (within $\approx 0.15\%$ of the rounded $5.26 \times 10^{-2}$ used in `2208.09279` and `2610.19935`). The log-correction exponent $z = -1/3$ follows from $3z + 1 = 0$ in Eq. (A17), with $\ln(\omega/\omega_f) = 2\ln(k/k_f)$ giving a factor $2^{1/3}$.
3. **(Exact d = 2 isotropic kernel)** For $d = 2$, the angle-averaged collision kernel is $W_{2D}(\omega_1,\omega_2,\omega_3,\omega_4) = \pi^{-1} M^{-1/2} K(m/M)$ with $m = \min(\omega_1\omega_2,\omega_3\omega_4)$ and $M = \max(\omega_1\omega_2,\omega_3\omega_4)$, homogeneous of degree $-1$, giving KZ exponents $\alpha_M^{(2D)} = 2/3$ ($n_k \propto k^{-4/3}$) and $\alpha_E^{(2D)} = 1$ ($n_k \propto k^{-2}$), with exact IR limit $W_{2D} \to (2\sqrt{\omega_1\omega_2})^{-1}$ as $\omega_3 \to 0$.

**Proof.** Regularized Beta evaluation $F(\delta) = \partial_a B(1/2,-1/2+\delta) - \partial_a B(2,-1/2+\delta) - \partial_a B(1/2,1+\delta) \to -2\pi + (8\ln 2 - 4) + 4 = 8\ln 2 - 2\pi$ (poles cancel identically; verified in SymPy and to $<10^{-70}$ in 80-dps `mpmath` and $<10^{-13}$ in ISO C++17 via $q = \sin^2 t$). Full numerical values live in `data/results_t4.json` and are cross-checked by `scripts/crosscheck.cpp`. $\square$

---

## Theorem 5 — Shell-vs-Modewise Extremal Polytope, Lattice Asymptotics, Gaussian Wick Kurtosis, and $m_6$ Extension of `#1300`

**Statement.**

1. **(Extremal ratios under shell bounds)** For fixed $W(R) = (2V)^{-1}\sum_{k\in A_R} v_k$ with $v_k = \mathbb{E}|a_k|^2 \ge 0$, the exact attainable extrema are $\min_k v_k / W(R) \in [0, 2V/\#A_R]$ and $\max_k v_k / W(R) \in [2V/\#A_R, 2V]$. Even under cubic symmetry ($D_4$ in 2D, minimum orbit size 4; $O_h$ in 3D, minimum orbit size 6), the peak-to-mean ratio $\max_k v_k / \bigl((\#A_R)^{-1}\sum_{k\in A_R} v_k\bigr)$ reaches $\#A_R/|O_{\min}| = \Theta((\lambda R)^d)$.
2. **(Exact Gauss circle/sphere shell asymptotics)** On $\mathbb{Z}_\lambda^d$ with $M = \lambda R$, $\#A_R/(VR^d)$ converges to $3/(4\pi)$ ($d=2$) and $7/(6\pi^2)$ ($d=3$), verified with exact integer lattice counts in Python and ISO C++17 across $M \in \{4,8,16,32,64,128\}$ (2D) and $\{4,8,16,32,64\}$ (3D).
3. **(Exact independent-phase 4th-moment identity and kurtosis)** For any independent centered-phase product measure (no nontrivial 4-wave additive resonance beyond pairings) with variances $v_k = \mathbb{E}|a_k|^2$ and modewise kurtoses $\kappa_k = \mathbb{E}|a_k|^4/v_k^2$,
   $$\mathbb{E}\|u\|_{L^4_\lambda}^4 = 2\bigl(\mathbb{E}\|u\|_{L^2_\lambda}^2\bigr)^2 + \frac{1}{V^2}\sum_{k\in\mathbb{Z}_\lambda^d} (\kappa_k - 2)v_k^2.$$
   For circularly symmetric complex Gaussians ($\kappa_k = 2$, Bedrossian Conjecture 1(3)) the total kurtosis is identically $2$ regardless of $\{v_k\}$; for fixed-amplitude random-phase waves ($\kappa_k = 1$) it equals $2 - (\sum v_k^2)/(\sum v_k)^2 \in [1, 2]$ ($1$ for a single plane wave, $2 - 1/N$ for $N$ equal modes), whereas heavy-tailed intermittency ($\kappa_k > 2$) drives the total kurtosis strictly above $2$.
4. **($m_6$ extension of `#1300`)** Complementing Kangqiao Liu's 4-radius $(m_0,m_2,m_4)$-preserving witness (`#1300`), the 5-radius Vandermonde nullspace at $r^2 \in \{1, 3/2, 2, 5/2, 3\}$ yields an explicit strictly alternating positive-spectrum perturbation preserving $(m_0, m_2, m_4, m_6)$ identically while driving subannulus radii to zero and shifting $m_8$ strictly.

**Proof.** Symbolic Sidon-set $\{0,1,3,7\}$ expansion, exact integer shell counting, and exact rational Vandermonde nullspace verified in `scripts/prove_theorem_5.py` / `data/results_t5.json` and cross-checked in `scripts/crosscheck.cpp`. $\square$

---

## Primary-Source Audit Summary

`scripts/audit_literature.py` produces `data/audit_report.json` with **zero hardcoded booleans**: every `checked_by_calculation` status (`flagged` vs `matches`) is computed dynamically from `data/results_t1.json`–`results_t5.json`. Exact counts, numerical residuals, and `manual_reading_only` entries are recorded in `data/audit_report.json` and summarized in `README.md`.
