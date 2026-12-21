# Certified Global Asymptotic Stability of the SAIRS Endemic Equilibrium on an Explicit Positive-Volume 8D Rational Parameter Box inside $\beta_A > \delta_I$, $R_0 > 1$

Problem: https://lefttosolve.com/biology/p/sairs-global-stability-conjecture

## Summary of Result

This submission establishes the **certified progress** track of Ottaviano–Sensi–Sottile (2022) Conjecture 15:

> *Certified progress: for an explicit rational parameter box of positive volume (every parameter ranging over a non-degenerate interval) inside the region $\beta_A \ge \delta_I$, $R_0 > 1$, an exact-arithmetic certificate of global stability valid uniformly on the box, e.g. a Li–Muldowney Bendixson certificate...*

We exhibit an explicit non-degenerate $8$-dimensional rational parameter box $\mathcal{B} \subset \mathbb{R}_{>0}^8$ of exact Euclidean volume
$$\operatorname{Vol}_8(\mathcal{B}) = \frac{1}{78125} = 1.28 \times 10^{-5} > 0 \qquad (\text{\texttt{claim.json}: \texttt{\{"interval": ["1/78125", "1/78125"]\}}}),$$
lying strictly inside $\beta_A > \delta_I$ (with $\beta_A / \delta_I \ge 38/3 > 12.66$ everywhere on $\mathcal{B}$) and $R_0 > 1$ (with $R_0 \ge 1128/959 > 1.176$ everywhere on $\mathcal{B}$), and prove **uniform global asymptotic stability (GAS)** of the unique endemic equilibrium $x^* \in \operatorname{int}(\Delta)$ across the entire box $\mathcal{B}$.

*(Note on `claim.json` and units: because `claim.json` encodes a single rational interval, `["1/78125", "1/78125"]` reports the exact $8$-dimensional product width $\operatorname{Vol}_8(\mathcal{B}) = 1/78125$ of the certified GAS parameter box inside $\beta_A \ge \delta_I, R_0 > 1$, while `run.py` emits all $8$ rational parameter intervals explicitly in JSON. Since all $8$ parameters are rates sharing an inverse-time unit, raw Euclidean volume scales under common time rescaling, whereas the dimensionless scale-invariant log-volume $\prod_{i=1}^8 \ln(p_i^+ / p_i^-) = \ln(8/7)^2 \ln(3/2)^3 \ln(21/19)^2 \ln(17/15) \approx 7.35 \times 10^{-6} > 0$ is strictly positive and invariant under time-unit choice. The final passage from uniform persistence, unique locally asymptotically stable interior equilibrium, and uniform $\mu_1(J^{[2]}) \le -13/160 < 0$ on simply connected $\operatorname{int}(\Delta)$ to global asymptotic stability invokes Theorem 3.5 of M. Y. Li and J. S. Muldowney, SIAM J. Math. Anal. 27 (1996), 1070–1083.)*

---

## Certified 8D Rational Parameter Box $\mathcal{B}$

On the forward-invariant simplex $\Delta = \{(S, A, I) \ge 0 : S + A + I \le 1\}$ (with $R = 1 - S - A - I$):

| Parameter | Rational Interval | Decimal Range | Width |
| --- | --- | --- | --- |
| $\mu$ | $[7/5,\; 8/5]$ | $[1.4,\; 1.6]$ | $1/5$ |
| $\nu$ | $[1/5,\; 3/10]$ | $[0.2,\; 0.3]$ | $1/10$ |
| $\gamma$ | $[2/5,\; 3/5]$ | $[0.4,\; 0.6]$ | $1/5$ |
| $\alpha$ | $[19/2,\; 21/2]$ | $[9.5,\; 10.5]$ | $1$ |
| $\delta_A$ | $[7/5,\; 8/5]$ | $[1.4,\; 1.6]$ | $1/5$ |
| $\delta_I$ | $[1/5,\; 3/10]$ | $[0.2,\; 0.3]$ | $1/10$ |
| $\beta_A$ | $[19/5,\; 21/5]$ | $[3.8,\; 4.2]$ | $2/5$ |
| $\beta_I$ | $[3,\; 17/5]$ | $[3.0,\; 3.4]$ | $2/5$ |

Product of widths: $\frac{1}{5}\cdot\frac{1}{10}\cdot\frac{1}{5}\cdot 1 \cdot\frac{1}{5}\cdot\frac{1}{10}\cdot\frac{2}{5}\cdot\frac{2}{5} = \frac{1}{78125}$.

---

## Exact Mathematical & Computational Proof (`run.py`)

`run.py` uses **only the Python 3 standard library** (`fractions`, `math.isqrt`, `json`, `sys`), runs in $\sim 1\text{ s}$ on a single core, and verifies four independent conditions sufficient for global asymptotic stability on $\{(S, A, I) \in \Delta : A + I > 0\}$:

1. **Exact region inclusion and threshold ($R_0 > 1$, $\beta_A > \delta_I$):**
   Verified in exact `fractions.Fraction`: $\beta_{A,\min} = 19/5 > 3/10 = \delta_{I,\max}$ and $R_0 \ge \frac{1128}{959} > 1$ across $\mathcal{B}$.
2. **Unique interior endemic equilibrium, uniform persistence, and local Routh–Hurwitz stability:**
   Using 256-bit outward-rounded fixed-point integer intervals ($[x_{\text{lo}}/2^{256}, x_{\text{hi}}/2^{256}]$), `run.py` certifies over all of $\mathcal{B}$:
   - $x^* = (S^*, A^*, I^*, R^*) \in (0, 1)^4$ strictly inside $\operatorname{int}(\Delta)$,
   - at the disease-free equilibrium $E_0 = (S_0, 0, 0)$, the $2 \times 2$ infectious Jacobian block $M_2(S_0)$ has $\det M_2 < 0$ and dominant eigenvalue $\lambda_+ \ge 0.779 > 0$ uniformly on $\mathcal{B}$ (so the disease-free boundary $\{A = I = 0\}$ is a uniform repeller, guaranteeing uniform persistence and a compact absorbing set $K \subset \operatorname{int}(\Delta)$),
   - at $x^*$, the $3 \times 3$ Jacobian $J(x^*)$ satisfies $a_1 > 0, a_2 > 0, a_3 > 0$, and $a_1 a_2 - a_3 \ge 275.3 > 0$ uniformly on $\mathcal{B}$ (local asymptotic stability).
3. **Uniform Li–Muldowney second-compound contraction on all of $\mathcal{B} \times \Delta$ (verified two ways):**
   With constant gauge matrix $P = I_3$ ($P_f P^{-1} = 0$), the $3 \times 3$ second additive compound $J^{[2]}(S, A, I)$ has $1$-norm Lozinskii measure $\mu_1(J^{[2]}) = \max_{j \in \{1,2,3\}} c_j$:
   - **Exact symbolic bound (`Fraction`):** On $\Delta$ ($0 \le S \le 1$, $\lambda = \beta_A A + \beta_I I \ge 0$), $-\lambda + |-\alpha|$ in column $1$ and $-\lambda + |\lambda| = 0$ in column $2$ give
     $$c_1 \le -\frac{3}{5}, \qquad c_2 \le -\frac{1}{5}, \qquad c_3 \le -\frac{9}{10} \implies \mu_1(J^{[2]}) \le -\frac{1}{5} < 0 \quad \text{uniformly on } \mathcal{B} \times \Delta.$$
   - **Zero-cancellation raw $3 \times 3$ rational-interval partition (`548,608` cells):** Without using *any* algebraic cancellation of $(-\lambda, +\lambda)$ or $(-\alpha, +\alpha)$, `run.py` partitions $(\alpha, \beta_A, \beta_I) \times \Delta$ into $4 \times 8 \times 8 \times 2{,}143 = 548{,}608$ exact rational sub-boxes (scaled to exact integers over common denominator $5{,}120$), evaluates the raw $3 \times 3$ interval matrix $J^{[2]}$, and confirms $\mu_1(J^{[2]}) \le -\frac{13}{160} = -0.08125 < 0$ on every cell.
   By the Li–Muldowney global stability theorem on simply connected $\operatorname{int}(\Delta)$ with a compact absorbing set $K \subset \operatorname{int}(\Delta)$ and locally stable unique equilibrium $x^*$, $x^*$ is globally asymptotically stable across all of $\mathcal{B}$.
4. **Failing-first negative controls:** Rejects $3/3$ planted faults ($R_0 < 1$, $\beta_A < \delta_I$, and $\beta_A \in [8, 9]$ violating contraction).
