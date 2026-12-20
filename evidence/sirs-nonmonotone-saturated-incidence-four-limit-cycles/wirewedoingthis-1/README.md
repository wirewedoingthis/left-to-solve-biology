# Complete Algebraic Settlement: Maximum Weak-Focus Multiplicity of the Lu–Huang–Ruan–Yu SIRS Model is $3$ (Order $4$ is Impossible)

Problem: https://lefttosolve.com/biology/p/sirs-nonmonotone-saturated-incidence-four-limit-cycles

## Summary of Result

The problem asks:

> *Problem: either exhibit parameters at which an endemic equilibrium is a weak focus of multiplicity $\ge 4$ with the focus values $L_1 = L_2 = L_3 = 0 \neq L_4$ and the map $(\text{params}) \mapsto (L_1, L_2, L_3)$ of full rank (so 4 small limit cycles bifurcate), or prove multiplicity $\le 3$.*

We settle this open question completely in exact rational computer algebra: **a weak focus of multiplicity $\ge 4$ is impossible across the entire admissible parameter region** ($b, d, k, \delta, \mu, \alpha > 0$, $\beta > -2\sqrt{\alpha}$), and **multiplicity $3$ is attained transversally** (`claim.json`: `{"interval": ["3", "3"]}`).

---

## Complete Proof Verified Symbolically over $\mathbb{Q}$ in `run.py`

`run.py` uses **only the Python 3 standard library** (`fractions`, `math`, `json`, `sys`), runs in $< 0.5\text{ s}$ on a single core, and checks every algebraic step from the 3D SIRS equations to the third focal value without floating-point approximation:

### 1. Exact 3D-to-2D Invariant-Plane and Normal-Form Reduction
Summing the three SIRS equations gives $(S + I + R)' = b - d(S + I + R)$ (verified symbolically in `verify_symbolic_3d_to_normal_form()`). Thus the affine plane $\Sigma = \{S + I + R = b/d\}$ is forward-invariant with strictly negative transverse eigenvalue $-d < 0$; every equilibrium and every periodic orbit lies in $\Sigma$, so the center manifold and all small-amplitude Hopf limit cycles around any endemic equilibrium $(S^*, I^*, R^*) \in \Sigma$ are governed identically by the planar reduced system with $S = b/d - I - R$.

At any endemic equilibrium ($S^*, I^*, R^* > 0$), normalizing concentration units by $I^*$ (setting $\tilde{I} = I/I^*$, $\tilde{\beta} = \beta I^*$, $\tilde{\alpha} = \alpha (I^*)^2$, preserving $\tilde{\beta} > -2\sqrt{\tilde{\alpha}}$) and multiplying the vector field by the strictly positive factor $\frac{1 + \tilde{\beta}\tilde{I} + \tilde{\alpha}\tilde{I}^2}{k I^*} > 0$ (since $1 + \tilde{\beta}\tilde{I} + \tilde{\alpha}\tilde{I}^2 = (1 - \sqrt{\tilde{\alpha}}\tilde{I})^2 + (\tilde{\beta} + 2\sqrt{\tilde{\alpha}})\tilde{I} > 0$ for all $\tilde{I} > 0$) yields an exact cubic polynomial vector field. Let $Q_0 = 1 + \tilde{\beta} + \tilde{\alpha} > 0$, $Q_2 = \tilde{\alpha} > 0$, $Q_1 = Q_0 + Q_2 - 1$, $m = \frac{d+\mu}{k I^*} > 0$, and $p = \frac{d+\delta}{k I^*} > 0$.

At any Hopf equilibrium ($\operatorname{tr} J = -(1 + m Q_1) - p Q_0 = 0$, $\det J = \omega^2 > 0$), we have $1 + m Q_1 = -p Q_0 < 0$, which forces $Q_1 < 0$ and hence **$Q_2 = 1 - Q_0 + Q_1 < 1$ unconditionally**. Passing to eigenspace coordinates $(x = u,\; y = p Q_0 u + \omega v,\; ds = \omega\,d\tau)$, `run.py` verifies symbolically over $\mathbb{Q}$ that the system takes the exact normal form
$$\frac{du}{ds} = -v - X u^2 - u v - X u^3, \qquad \frac{dv}{ds} = u + V u^2 + Q_{11} u v + R u^3 - Y u^2 v,$$
where
$$X = \frac{m Q_2}{\omega} > 0, \qquad Y = \frac{p Q_2}{\omega} > 0, \qquad Q_{11} = \frac{p(1 - Q_2)}{\omega} > 0.$$

### 2. Exact Focal-Value Identities ($L_1, L_2, L_3$) via Two Independent Symbolic Engines
Both **Engine 1** (real Poincaré–Lyapunov polynomial recursion $H_2, \dots, H_8$) and **Engine 2** (complex Birkhoff normal-form recursion $F_2, \dots, F_8$) compute the focal values symbolically over $\mathbb{Q}(V)[X, Y, R]$ and verify identically:

1. **First focal value $L_1 = 0$:**
   $$L_1 = 0 \iff -(2X + Y) - (Q_{11} - 2X) V = 0 \iff V \neq 0 \;\;\text{and}\;\; Q_{11} = 2X - \frac{2X + Y}{V}.$$
   Since $Q_{11} > 0$, $X > 0$, and $Y > 0$, **every admissible $L_1 = 0$ point satisfies $V \in (-\infty, 0) \cup (1, +\infty)$** (because for all $V \in (0, 1]$, $2X - \frac{2X + Y}{V} \le 2X - (2X + Y) = -Y < 0$, contradicting $Q_{11} > 0$).
2. **Second focal value $L_2 = 0$ on $L_1 = 0$:**
   $$48 V^2 L_2 = (2X + Y)\Big[2X(1 - V)(2X + Y - 5XV) + V(2 - 5V)R\Big].$$
   Since $V \notin \{0, 2/5\}$ on $(-\infty, 0) \cup (1, +\infty)$, $L_2 = 0$ uniquely solves for $R = \frac{2X(1 - V)(5XV - 2X - Y)}{V(2 - 5V)}$.
3. **Third focal value $L_3$ on $L_1 = L_2 = 0$:**
   Substituting $R$ into $L_3$ yields the exact closed-form factorization
   $$L_3\big|_{L_1 = L_2 = 0} = \frac{X\, Y\, (2X + Y)\, (V - 1)\, (35 V^2 - 35 V + 6)}{192\, V\, (5V - 2)}.$$

### 3. Impossibility of Multiplicity $\ge 4$
Because $X > 0$, $Y > 0$, $2X + Y > 0$, and $V \in (-\infty, 0) \cup (1, +\infty)$:
- For $V < 0$: $V - 1 < 0$, $35 V^2 - 35 V + 6 > 6 > 0$, and $V(5V - 2) > 0$, so **$L_3|_{L_1 = L_2 = 0} < 0$ strictly**.
- For $V > 1$: $V - 1 > 0$, $35 V(V - 1) + 6 > 6 > 0$, and $V(5V - 2) > 3 > 0$, so **$L_3|_{L_1 = L_2 = 0} > 0$ strictly**.

All three real roots of $(V - 1)(35 V^2 - 35 V + 6)$, namely $\frac{35 \pm \sqrt{385}}{70} \in (0, 1)$ and $1$, lie in $(0, 1]$, strictly disjoint from $(-\infty, 0) \cup (1, +\infty)$. Thus $L_1 = L_2 = L_3 = 0$ has **no admissible solution**, proving multiplicity $\le 3$ globally.

### 4. Sharpness Witness (Multiplicity $3$ Certified in 256-Bit Outward-Rounded Intervals)
At exact rational $\tilde{\alpha} = \frac{1}{100}$, $\tilde{\beta} = -\frac{1982}{10000} > -\frac{2}{10} = -2\sqrt{\tilde{\alpha}}$, `run.py` encloses a root $p^* \in [3.05818298643104, 3.05818298643105]$ where $\operatorname{tr} J = L_1 = L_2 = 0$, $b, d, \delta, \mu, S^*, I^*, R^* > 0$, $L_3(p^*) \in [-1.8336 \times 10^{-5}, -1.8335 \times 10^{-5}] < 0$, and the triangular transversality Jacobian $\frac{\partial(\operatorname{tr} J, L_1, L_2)}{\partial(m, \mu, p)}$ is strictly nonsingular, confirming exact maximum multiplicity $3$.
