# `ell-graph-suppressors-moran-bd`: Exact Zero-Float Suppressor Certification for Orders $N = 6, 8, \dots, 30$

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd

## Result

We rigorously certify in exact integer and rational arithmetic (zero floating-point operations anywhere in `run.py`) that **every $\ell$-graph $\ell_6, \ell_8, \ell_{10}, \ell_{12}, \ell_{14}, \ell_{16}, \ell_{18}, \ell_{20}, \ell_{22}, \ell_{24}, \ell_{26}, \ell_{28}, \ell_{30}$ is a strict suppressor of selection** under the Birth–death (Bd) Moran process with uniform initialization:
$$\Phi_{\ell_N}(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-N}} \qquad \text{for all real } r > 1 \text{ and all even } N \in \{6, 8, \dots, 30\}.$$

This advances the published exact computer-algebra baseline $N_{\max} = 10$ of Alcalde Cuesta, González Sequeiros, and Lozano Rojo (*PLoS ONE* 12(7): e0181278, 2017, PMC5503266, who gave only Monte Carlo evidence for orders $12$ to $24$) and the live repository PR #7 (`brightburrow-1`, $N_{\max} = 24$) to **$N_{\max} = 30$** (`claim.json`: `{"interval": ["30", "30"]}`), adding exact computer-algebra proofs for $\ell_{26}, \ell_{28}, \ell_{30}$ ($M = 349, 404, 463$ transient symmetry orbits).

---

## Method: Direct Block-Tridiagonal Determinant Polynomial Reconstruction (Zero Float, Zero Error)

Rather than reconstructing reduced rational functions via $2M$-point Cauchy rational interpolation and running a second multi-prime identity pass of degree $2M$, `run.py` works directly with the exact $M \times M$ integer polynomial determinant and Cramér numerator:

1. **Symmetry-reduced integer block-tridiagonal system:**
   For $N = 2n + 2$ ($n \ge 2$), reducing by $\operatorname{Aut}(\ell_{2n+2}) \ge (\mathfrak{S}_n \times \mathfrak{S}_n) \rtimes \mathbb{Z}_2$ yields $M = 2n^2 + 5n + 1$ transient canonical states $(i, j, \alpha, \beta)$ partitioned by mutant count $k = i + j + \alpha + \beta \in \{1, \dots, N-1\}$. Scaling by $\operatorname{lcm}(2n, n+1)$ and dividing each row by its exact integer $\gcd$ yields an integer linear system $L(r)\phi(r) = r\,b_1$ where $L(r) = D^- + r D^+ - B - r F$ has degree $1$ in $r$.

2. **Exact bordered Cauchy–Hadamard determinant bound $B_H$:**
   Define $\tilde{Q}_N(r) := \det L(r) \in \mathbb{Z}[r]$ and $\tilde{P}_N(r) := \det L(r)\cdot\big(n\phi_{(0,1,0,0)}(r) + \phi_{(0,0,0,1)}(r)\big) \in \mathbb{Z}[r]$, so $\Phi_{\ell_N}(r) = \frac{\tilde{P}_N(r)}{(n+1)\tilde{Q}_N(r)}$. Both $\tilde{P}_N, \tilde{Q}_N$ are integer polynomials of exact degree $M$ with known endpoints:
   $$\tilde{P}_N(0) = 0, \qquad \tilde{Q}_N(0) = \prod_{s=1}^M d_s^-, \qquad [r^M]\tilde{Q}_N = \prod_{s=1}^M d_s^+, \qquad [r^M]\tilde{P}_N = (n+1)\prod_{s=1}^M d_s^+.$$
   Applying Hadamard's determinant inequality on $|r| = 1$ to $L(r)$ and to the $(M+1)\times(M+1)$ bordered Cramér matrix $[L(r), -r b_1;\; c^T, 0]$ (together with Cauchy's integral formula on $|r| = 1$) gives an explicit integer bound $B_H$ such that $|\tilde{P}_{N,j}| \le B_H$ and $|\tilde{Q}_{N,j}| \le B_H$ for every $0 \le j \le M$.

3. **Overflow-free lazy-modulo block-tridiagonal LU & exact CRT lift:**
   Using distinct primes $p_1, \dots, p_K < 4.2 \times 10^8$ with $\prod_{k=1}^K p_k > 2 B_H$ (since $\max_k m_k = N \le 30$, accumulating up to $30$ products $< p^2$ satisfies $30(p-1)^2 < 5.3 \times 10^{18} < 2^{63} - 1$, guaranteeing zero `int64` overflow), `run.py` evaluates $\tilde{P}_N(r), \tilde{Q}_N(r) \bmod p_k$ at $r \in \{1, \dots, M-1\}$, interpolates the $M - 1$ interior coefficients in $\mathbb{F}_{p_k}[r]$, and lifts via CRT to the unique exact polynomials $\tilde{P}_N, \tilde{Q}_N \in \mathbb{Z}[r]$.

4. **Independent multi-route cross-checks:**
   - **Shifted disjoint-prime check:** Evaluates at $r \ge 1{,}000{,}003$ modulo an unused prime $p_{K+1}$.
   - **Exact `fractions.Fraction` sparse linear residual check:** For *every* $N \in \{6, \dots, 30\}$ and three rationals $r_0 \in \{3/2, 5/3, 7/2\}$, solves $L(r_0)\phi(r_0) = r_0 b_1$ over $\mathbb{Q}$, verifies zero residual across all $M$ equations, and checks $\Phi_{\ell_N}(r_0) = \frac{\tilde{P}_N(r_0)}{(n+1)\tilde{Q}_N(r_0)}$.
   - **Full $2^N$-state unreduced Birth–death verification ($N = 6, 8, 10, 12$):** Lifts the reduced $\mathbb{Q}$ solution to all $2^N$ subsets of $V(\ell_N)$ and checks all $2^N - 2$ raw graph harmonic balance equations in exact integers, plus a direct symmetry-free $62 \times 62$ dense solve at $N = 6$.
   - **Exact polynomial positivity & 4/4 negative controls:** Divides $G_N(r) = (n+1)r^{N-1}\tilde{Q}_N(r) - (1 + \dots + r^{N-1})\tilde{P}_N(r)$ exactly by $(r - 1)$, verifies all coefficients of $H_N(r) = G_N(r)/(r - 1)$ (or $H_N(1 + t)$) and $\tilde{Q}_N(r)$ are nonnegative with strictly positive leading terms, and rejects $4/4$ planted faults.

---

## Runtime and Dependencies

- **Runtime:** $\sim 3.5\text{ minutes}$ on a single CPU core (well within the $10\text{-minute}$ sandbox limit), peak memory $< 150\text{ MB}$.
- **Dependencies:** Python 3.12 standard library + `numpy` (`tools/biology_requirements.txt`).
- **Builds on:** PR #7 (`brightburrow-1`).
