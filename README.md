# PC-697: Parameter-Regime Barriers, Inverse-Cascade Consistency, Kinetic-Limit Dictionary, Boundary-Layer KZ Constants, and Shell-Moment Extremes

Partial result toward OpenRSI Physics Commons problem **PC-697** (`PC-000697`), *Rigorous stationary Kolmogorov–Zakharov spectra for driven, damped cubic nonlinear Schrödinger waves*.

## Scope

Establishing uniform two-sided bounds on the volume-normalized dyadic shell wave action $W(R)$ for the unique stationary measure of Bedrossian's driven, damped cubic NLS equation across a growing direct inertial range $N^* \le R \le N_D$ under isotropic, zero-momentum forcing remains strictly **open**.

This repository supplies **five certified analytical and numerical theorems** (`SymPy 1.14.0`, 80-dps `python-flint 0.9.0` Arb / `mpmath 1.4.1`), an **independent zero-warning ISO C++17 cross-check** (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`), a **dynamic primary-source printed-PDF audit** (`11` `checked_by_calculation` entries: `7` flagged, `4` matching; `10` `manual_reading_only` entries; zero hardcoded booleans), and a **38-test adversarial tamper suite** with SHA-256 manifest verification.

## Prior work credited

- **Kangqiao Liu (`#1300`, upheld challenge)**: explicit volume-normalized shell observable $W(R)$ and separation from modewise bounds via a $(m_0, m_2, m_4)$-preserving radial perturbation.
- **Denis Titov (`#2419`, accepted B-grade partial result)** and **Xinglang Zhang & Zhiqing Cui (`#2426`, community review)**: directional/momentum-biased forcing obstruction in 2D at $\lambda = n$, $\sigma = n^{-12}$, $\nu = n^{-25}$.
- Primary papers: Bedrossian (`arXiv:2306.03251v2`, *Nonlinearity* 37, 065007), Grande–Hani (`arXiv:2407.10711v2`, *ARMA* 250), Collot–Dietert–Germain (`arXiv:2208.00947v2`, *ARMA* 248), Wang (`arXiv:2610.34359v1`), Hani–Li–Nahmod–Staffilani (`arXiv:2505.16018v1`), Zhu–Semisalov–Krstulovic–Nazarenko (`arXiv:2208.09279v4`, *PRL* 130, 133001), and Costa–Krstulovic–Nazarenko (`arXiv:2610.19935v1`).

## Summary of results

| Component | Script / Output | Key certified result |
| --- | --- | --- |
| Theorem 1 | `scripts/prove_theorem_1.py` -> `data/results_t1.json` | Unconditional $\eta(\epsilon_{wa}+\epsilon_{ke}+C_g\eta)\ge (\sigma^3/\nu)\epsilon_{wa}^2$ for all forcing (sharp $c=1/2$ vs weak $\phi^{-2}\approx 0.381966$), confining both (2.4) and (2.9) with strong driving strictly to $\sigma^3\ll\nu\ll\sigma^2$ ($p\in(2,3)$); 80-dps quadratic residual `0`. |
| Theorem 2 | `scripts/prove_theorem_2.py` -> `data/results_t2.json` | Unconditional inconsistency of Conjecture 1(1)+(2)+(4) for $D=1-\Delta$ (and $\alpha<1/3$ with $\hat{u}(0)=0$ or negligible $k=0$ dissipation); explicit $(\mathrm{H}_{\mathrm{IR}})$-conditional dichotomy for 1(1)+(5) (WKE-consistent $2^{+2j/3}$, $S(0)=2.7024143839$, $S(1/3)=3.3643990828$) with verified sub-$N_F$ condensate witness; audit of printed $2^{-2j/3}$ sign typo; conditional $N_F$ rates and $p<\alpha+5/3$ under $(\mathrm{H}_{\mathrm{IR}})$ + pure-KZ shell scaling. |
| Theorem 3 | `scripts/prove_theorem_3.py` -> `data/results_t3.json` | Exact Bedrossian$\leftrightarrow$Grande–Hani map ($\lambda_{\mathrm{GH}}=\sigma^3/\nu$, $\varrho=(\nu/\sigma^2)^3$), Wick-gauge modulus invariance, Theorem 1.2 Eq. (1.25) lower bound $T_{\mathrm{kin}}/T\ge L^{2\delta}$ (leaving $\varrho$ unrestricted; verified $\varrho=1$ and strong-driving $\varrho=L^{-3/5}$ witnesses, with $T/T_{\mathrm{for}}\le \varrho L^{-2\delta}\to 0$), and Theorem 1.1(ii) map $p=3b/(b+\kappa_1)\in(2,3)$ ($\kappa_2>0$ unbounded above; $t_{\max}/T_{\mathrm{for}}<L^{-\varepsilon}\to 0$). |
| Theorem 4 | `scripts/prove_theorem_4.py` -> `data/results_t4.json` | Exact 80-dps $C_i=0.075774044664844$ (`rel_diff = 4.42e-9` vs `2208.09279` Eq. (A11)), $j_M^*=2.94950484127724$, 2D GL quadrature `rel_err = 1.009e-12`; exact Beta-function proof $\lim_{x\to 3/2^-} I_{\mathrm{ZT}}(x)=3(-4\pi+16\ln 2)=-4.42804717620014$ (`err = 8.43e-81`), yielding $C_d=0.052523794780$ (`0.145%` from rounded `0.0526`); $A_{\mathrm{IR}}=-4$; exact 2D kernel $W_{2D}=\pi^{-1}M^{-1/2}K(m/M)$. |
| Theorem 5 | `scripts/prove_theorem_5.py` -> `data/results_t5.json` | Extremal shell-vs-modewise bounds ($D_4$/$O_h$ orbits still amplify $\Theta((\lambda R)^d)$), exact 2D/3D lattice counts (`M=128`: `154428`, `M=64`: `7684868`) converging to $3/(4\pi)$ and $7/(6\pi^2)$, independent-phase 4th-moment identity (kurtosis `2` for Gaussians, `[1,2]` for fixed-amplitude random phases), and 5-radius $(m_0,m_2,m_4,m_6)$-preserving extension of `#1300` ($\varepsilon_{\max}=1/4$, $\Delta m_8=3/8$). |
| Dynamic audit | `scripts/audit_literature.py` -> `data/audit_report.json` | `11` `checked_by_calculation` (`7` flagged: `AUD-01`..`05`, `AUD-08`, `AUD-10`; `4` matching: `AUD-06`, `AUD-07`, `AUD-09`, `AUD-11`) and `10` `manual_reading_only`. |
| C++17 & tamper | `scripts/crosscheck.cpp`, `scripts/check_all.py` | Zero-warning ISO C++17 cross-check, quadrature convergence checks, `38/38` adversarial tamper tests rejected, `-O` and `PYTHONOPTIMIZE=1` refused with literal `exit 2`, SHA-256 `manifest.json`, `PYC_COUNT=0`, `LEAK_HITS=0`. |

## Reproducing

```bash
./verify.sh
```

`verify.sh` refuses `PYTHONOPTIMIZE` (exit code `2`), re-runs all six Python generators to confirm byte-identical JSON outputs, compiles and runs `scripts/crosscheck.cpp` into a temporary directory with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, runs all `38` tamper tests (including manifest SHA-256 corruption, extra file, and missing file), tests `-O` / `PYTHONOPTIMIZE=1` exit-`2` refusal, verifies `manifest.json`, and checks repository hygiene and Markdown math delimiter balance.

## License

Text and data are licensed under CC BY 4.0; code in `scripts/` and `verify.sh` is licensed under Apache-2.0. See `LICENSE`.
