# Positive Resolution of Question (b): An 11-Neuron Counterexample to the CTLN Target-Free Clique Conjecture at Standard Parameters $(\varepsilon, \delta) = (1/4, 1/2)$

Problem: https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample

## Summary of Result

While Question (a) ($n_{\min} = 6$ across all legal parameters $(\varepsilon, \delta)$, building on Geneson arXiv:2607.21396) was certified in PR #5 (`thijsmissiaen-1`), **Question (b)** remained open:

> *(b) Is there a counterexample, for any $n$, at the standard parameters $(\varepsilon, \delta) = (\tfrac{1}{4}, \tfrac{1}{2})$?*

We resolve Question (b) **affirmatively (`YES`)** by exhibiting an explicit $11$-neuron loopless digraph $G_{11}$ whose full support $\sigma = \{1, \dots, 11\}$ is a non-clique ($89$ directed edges, $21$ missing directed edges) and supports a strictly positive, nondegenerate, linearly (Hurwitz) stable fixed point $x^* > 0$ at $(\varepsilon, \delta) = (1/4, 1/2)$ ($\theta = 1$).

Together with an exhaustive exact rational refutation of all non-isomorphic loopless digraphs on $m \le 5$ vertices ($3, 16, 218, 9{,}608$ canonical digraphs) at $(\varepsilon, \delta) = (1/4, 1/2)$, `run.py` certifies from scratch that the minimal number of neurons of a counterexample at the standard parameters $(\varepsilon, \delta) = (1/4, 1/2)$ satisfies
$$6 \le n_{\min}(1/4, 1/2) \le 11 \qquad (\text{\texttt{claim.json}: \texttt{\{"interval": ["6", "11"]\}}}).$$

---

## Explicit 11-Neuron Counterexample at $(\varepsilon, \delta) = (1/4, 1/2)$

Here $G_{ij} = 1 \iff j \to i$ (so $W_{ii} = 0$, $W_{ij} = -1 + \varepsilon = -3/4$ if $G_{ij} = 1$, and $W_{ij} = -1 - \delta = -3/2$ if $G_{ij} = 0$ for $i \neq j$):

```text
01101111111
10110001111
10010011111
10100111111
11110110111
11111010111
11100001111
10111110111
11011111001
10011111101
11101111100
```

At $(\varepsilon, \delta) = (1/4, 1/2)$:
- **Legality:** $\delta = 1/2 > 0$ and $0 < \varepsilon = 1/4 < \frac{\delta}{1 + \delta} = \frac{1}{3}$ (here $q = \frac{\delta(1 - \varepsilon)}{\varepsilon} = \frac{3}{2}$, outside the Curto–Langdon–Morrison proven threshold $n - 2 - \frac{n-3}{2}\varepsilon = 8$).
- **Exact rational fixed point $(I_{11} - W)x^* = \mathbf{1}_{11}$:**
  $$x^* = \left(\frac{4}{292},\; \frac{29}{292},\; \frac{25}{292},\; \frac{25}{292},\; \frac{7}{292},\; \frac{7}{292},\; \frac{34}{292},\; \frac{7}{292},\; \frac{37}{292},\; \frac{35}{292},\; \frac{34}{292}\right)^T > 0$$
  (minimum coordinate $x^*_1 = \frac{4}{292} = \frac{1}{73} > 0$; since $\sigma = [11]$ is full support, off-support inequalities are vacuously satisfied and nondegenerate).
- **Exact Hurwitz stability:** Scaling $M = 4(I_{11} - W) \in \mathbb{Z}^{11 \times 11}$, `run.py` computes the exact integer characteristic polynomial $q(\mu) = \det(\mu I_{11} + M)$ by Faddeev–LeVerrier, verifies the Cayley–Hamilton zero-matrix identity $C_{11} + c_{11} I_{11} = 0$, and performs exact rational unpivoted LU decomposition on the $11 \times 11$ Hurwitz matrix, confirming all $11$ leading principal Hurwitz minors $\Delta_1, \dots, \Delta_{11} > 0$.

---

## Reproducibility & Self-Tests

`run.py` uses **only the Python 3 standard library** (`fractions`, `itertools`, `json`, `math`, `sys`) with zero floating-point arithmetic, finishes in $\sim 2\text{ s}$ on a single core, verifies Orbit–Stabilizer completeness across all $2^{20} = 1{,}048{,}576$ labeled $5$-vertex digraphs, and rejects $5/5$ planted negative controls (clique $K_6$, non-positive $x^*$, positive-but-unstable $K_6 \setminus C_6$, illegal $(1/2, 1/2)$, and self-loop).
