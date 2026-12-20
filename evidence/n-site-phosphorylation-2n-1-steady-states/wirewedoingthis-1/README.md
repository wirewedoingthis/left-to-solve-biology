# $n$-Site Distributive Phosphorylation Attains $2n - 1$ Nondegenerate Positive Steady States for $n = 5$ (and $n = 6$)

Problem: https://lefttosolve.com/biology/p/n-site-phosphorylation-2n-1-steady-states

## Result

We exhibit explicit positive rational mass-action rate constants and positive rational total amounts for which the sequential distributive $n$-site phosphorylation/dephosphorylation network attains the Wang–Sontag theoretical maximum of **$2n - 1$ nondegenerate positive steady states** in a single stoichiometric compatibility class:
- **Primary target ($n = 5$):** **$9 = 2(5) - 1$** certified nondegenerate positive steady states (`claim.json`: `{"interval": ["9", "9"]}`, since $N \ge 9$ is certified constructively here and $N \le 2n - 1 = 9$ is proved by Wang–Sontag 2008).
- **Bonus extension ($n = 6$):** **$11 = 2(6) - 1$** certified nondegenerate positive steady states, also verified from scratch inside `run.py` and emitted in the structured JSON summary.

---

## Explicit Rational Parameters ($n = 5$)

For $i = 0, \dots, 4$, the reactions are
$$S_i + E \underset{k_{\text{off},i}}{\overset{k_{\text{on},i}}{\rightleftharpoons}} ES_i \overset{k_{\text{cat},i}}{\longrightarrow} S_{i+1} + E, \qquad S_{i+1} + F \underset{l_{\text{off},i}}{\overset{l_{\text{on},i}}{\rightleftharpoons}} FS_{i+1} \overset{l_{\text{cat},i}}{\longrightarrow} S_i + F,$$
with totals $E_{\text{tot}} = 1$, $F_{\text{tot}} = 1$, $S_{\text{tot}} = \frac{1547}{200} = 7.735$, and exact rational rate constants constructed from
$$a = \left(\frac{22763}{50},\; \frac{205519}{20},\; \frac{3196}{25},\; \frac{959}{25},\; \frac{313}{400}\right), \qquad b = \left(\frac{2289}{50},\; \frac{262224}{25},\; \frac{453}{10},\; \frac{28601}{100},\; \frac{16779}{1000}\right),$$
$$\alpha = \left(1,\; \frac{255293}{100},\; \frac{15113}{50},\; \frac{44942}{25},\; \frac{532}{5},\; \frac{169}{100000}\right)$$
via $k_{\text{off},i} = k_{\text{cat},i} = b_i$, $k_{\text{on},i} = \frac{2 a_i b_i}{\alpha_i}$, $l_{\text{off},i} = l_{\text{cat},i} = a_i$, and $l_{\text{on},i} = \frac{2 a_i b_i}{\alpha_{i+1}}$ (all $30$ rate constants strictly positive in $\mathbb{Q}$, printed explicitly in `run.py` JSON output along with the $36$ rate constants for $n = 6$).

---

## Independent Zero-Float Verification Pipeline

`run.py` uses **only the Python 3 standard library** (`fractions`, `json`, `sys`), contains zero floating-point operations in the proof path, and runs in $< 0.5\text{ s}$ on one core:

1. **Exact rational elimination & Sturm root isolation:**
   In steady state, setting $u = E / F > 0$ gives $ES_i = \frac{k_{\text{on},i}}{k_{\text{off},i}+k_{\text{cat},i}} E S_i$, $FS_{i+1} = \frac{l_{\text{on},i}}{l_{\text{off},i}+l_{\text{cat},i}} F S_{i+1}$, and $S_i = \alpha_i u^i S_0$. Substituting into the three conservation laws $(E_{\text{tot}}, F_{\text{tot}}, S_{\text{tot}})$ yields a univariate polynomial $P(u) \in \mathbb{Q}[u]$ of degree $2n + 1$ ($11$ for $n = 5$; $13$ for $n = 6$). `run.py` computes the exact Sturm sequence over `fractions.Fraction`, verifies $P$ is square-free, isolates all positive real roots into pairwise-disjoint brackets $[u_{\text{lo}}, u_{\text{hi}}]$ of relative width $< 2^{-105}$, and checks $P(u_{\text{lo}}) P(u_{\text{hi}}) < 0$ on every bracket.
2. **Direct unreduced $(3n+3)$-species ODE, conservation, positivity, and Jacobian verification:**
   Using exact 256-bit outward-rounded fixed-point integer intervals ($[x_{\text{lo}} / 2^{256}, x_{\text{hi}} / 2^{256}]$ using floor `>> 256` and ceiling `-((-x) >> 256)`), `run.py` reconstructs all $3n + 3$ species intervals ($18$ species for $n = 5$; $21$ for $n = 6$) directly on each bracket $[u_{\text{lo}}, u_{\text{hi}}]$ and verifies:
   - strict positivity ($x_{\text{lo}} > 0$) of every free and complex species,
   - $0 \in \dot{x}_k$ for all $3n + 3$ raw mass-action ODEs and $0 \in c_m(x)$ for all $3$ conservation laws,
   - $0 \notin \det J_{\text{comp}}(x)$ for the full $(3n + 3) \times (3n + 3)$ compatibility-class Jacobian (3 conservation rows + $3n$ independent reaction rows) via outward-rounded interval Gaussian elimination, with alternating determinant signs $(+,-,+,-,+,-,+,-,+)$ across the $9$ roots (and $11$ roots for $n = 6$).
3. **Failing-first negative controls:** Confirms rejection of (1) a shifted $S_{\text{tot}} = 10^5$ lying in the monostationary regime, (2) a negated rate constant $k_{\text{on},0} < 0$, and (3) a singular Jacobian row duplication.
