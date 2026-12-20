# Tightened Certified Enclosure $\frac{1689}{5000} \le \beta \le \frac{42293}{100000}$ ($0.3378 \le \beta \le 0.42293$, Width $0.08513 < 0.1$)

Problem: https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant

## Result

`run.py` certifies the exact rational enclosure
$$\frac{1689}{5000} = 0.3378 \;\le\; \beta \;\le\; 0.42293 = \frac{42293}{100000},$$
narrowing the enclosure width to **$0.08513 < 0.1$** and improving **both** endpoints over the current record (`kernl-3`, PR #139: $[1343/4000,\; 4231/10000] = [0.33575,\; 0.4231]$, width $0.08735$).

---

## 1. Lower Bound ($\beta \ge \frac{1689}{5000} = 0.3378$): Two-End Zipper with Local Hairpin-$3$ Moves

For a uniform RNA string $x \in \{A, U, G, C\}^{2m+3}$ ($n = 2m + 3$), let $X = x_1 \dots x_m$ and $Y = x_n x_{n-1} \dots x_{m+4}$ (independent uniform strings of length $m$ separated by a 3-letter buffer $x_{m+1} x_{m+2} x_{m+3}$). Consider an online strategy holding lookahead windows of length $H = 5$ on both $X$ and $Y$, with cursor offset $o = p - q \in [-D, D]$ ($D = 12$). At cursors $(p, q)$ ($0 \le p, q < m - H$), the strategy chooses among five moves:
1. **Cross-end match** (if $(X_{p+1}, Y_{q+1})$ pairs): emit $(p + 1,\; n - q)$, advance $(p, q) \to (p + 1, q + 1)$ ($2$ letters consumed, $o$ unchanged, $+1$ pair).
2. **Skip $X$** (if $o + 1 \le D$): advance $p \to p + 1$ ($1$ letter consumed, $o \to o + 1$, $0$ pairs).
3. **Skip $Y$** (if $o - 1 \ge -D$): advance $q \to q + 1$ ($1$ letter consumed, $o \to o - 1$, $0$ pairs).
4. **Left internal hairpin-$3$** (if $o + 5 \le D$ and $(X_{p+1}, X_{p+5})$ pairs): emit $(p + 1,\; p + 5)$, advance $p \to p + 5$ ($5$ letters of $X$ consumed and refreshed uniformly, $o \to o + 5$, $+1$ pair).
5. **Right internal hairpin-$3$** (if $o - 5 \ge -D$ and $(Y_{q+1}, Y_{q+5})$ pairs): emit $(n - q - 4,\; n - q)$, advance $q \to q + 5$ ($5$ letters of $Y$ consumed and refreshed uniformly, $o \to o - 5$, $+1$ pair).

**Structural validity (disjointness, span $\ge 4$, non-crossing):**
At step $(p, q)$, all previously emitted endpoints lie in $\{1, \dots, p\} \cup \{n - q + 1, \dots, n\}$, and all subsequently emitted endpoints lie in $\{p' + 1, \dots, m\} \cup \{m + 4, \dots, n - q'\}$.
- Every cross-end pair $(p + 1, n - q)$ spans $(n - q) - (p + 1) \ge (m + 4) - m = 4$ and encloses all future pairs.
- Every left hairpin $(p + 1, p + 5)$ has span $4$ (leaving $3$ unpaired positions $p+2, p+3, p+4$ inside), uses indices in $[p+1, p+5] \subseteq [1, m]$, and advances $p$ to $p + 5$, so all future left indices are $\ge p + 6 > p + 5$ and all future right indices are $\le n - q$. Hence $(p + 1, p + 5)$ sits strictly inside all earlier cross-end pairs and strictly to the left of all future pairs (never crossing any pair). Symmetrically for $(n - q - 4, n - q)$.

**Exact `int64` Bellman submartingale certificate:**
Over all $(2D + 1) \cdot 4^5 \cdot 4^5 = 25 \times 1024 \times 1024 = 26{,}214{,}400$ states, with $\Lambda = \frac{6756}{10000}$ and Lagrangian step reward $r = \Delta(\text{pairs}) - \Lambda \frac{\Delta p + \Delta q}{2}$, `run.py` rounds $V = \operatorname{round}(2 Q \cdot 2^{14} v)$ (`int64`), verifies $2048(\max |V| + 2 Q \cdot 2^{14}) < 2^{62}$ (zero overflow), and verifies
$$1024\, (T V)(s) \;\ge\; 1024\, V(s) \qquad \text{for every state } s$$
in exact 64-bit integer arithmetic (multiplying by $4^5 = 1024$ makes all expectations over $16$ new letters for a cross-match, $4$ for a skip, and $1024$ for a 5-letter hairpin exact integer sums). By optional stopping at the bounded stopping time $\tau = \inf\{t : \max(p_t, q_t) \ge m - H\} \le 2m$, $\mathbb{E}[N(X_{2m+3})] \ge \Lambda(m - H - D/2) - O(1)$, so
$$\beta = \lim_{n \to \infty} \frac{\mathbb{E}[N(X_n)]}{n} \ge \frac{\Lambda}{2} = \frac{6756}{20000} = \frac{1689}{5000} = 0.3378.$$

---

## 2. Upper Bound ($\beta \le \frac{42293}{100000} = 0.42293$): $82$-State Max-Span Loop Supersolution

### Proof of Exclusion Rules (R1)–(R3) for Every $n \ge 0$
For any $x \in \{A, U, G, C\}^n$, choose an optimal secondary structure $M^*(x)$ maximizing $|M|$ and, among all structures of cardinality $N(x)$, **maximizing total arch span** $\Omega(M) = \sum_{(p, q) \in M} (q - p)$. Decompose any loop of $M^*(x)$ from left to right into alternating unpaired runs and child arches $U_0 B_1 U_1 \cdots B_k U_k$ with $B_r = (p_r, q_r)$:
- **(R1) Saturation within each loop:** No two unpaired bases $a < b$ of the same loop at distance $b - a \ge 4$ can form a legal base pair — otherwise $M^* \cup \{(a, b)\}$ is non-crossing (both $a, b$ belong to the same loop) and has $N(x) + 1$ pairs, contradicting optimality of $|M^*|$. Note that any two unpaired bases in *different* runs $U_i, U_j$ ($i < j$) are separated by at least one child arch $B_r$, which spans $q_r - p_r \ge 4$ ($5$ positions), so $b - a \ge 6 \ge 4$ automatically.
- **(R2) Left non-widening:** No unpaired base $a \in U_i$ to the left of $B_r = (p_r, q_r)$ ($i < r$) can pair with $x_{q_r}$ — otherwise replacing $(p_r, q_r)$ by $(a, q_r)$ keeps cardinality $|M^*| = N(x)$, preserves non-crossing (every element between $a$ and $p_r$ lies in the same loop and becomes enclosed by $(a, q_r)$), has span $q_r - a > q_r - p_r \ge 4$, and strictly increases $\Omega(M^*)$ by $p_r - a \ge 1$, contradiction.
- **(R3) Right non-widening:** Symmetrically, no unpaired base $b \in U_j$ to the right of $B_r = (p_r, q_r)$ ($j \ge r$) can pair with $x_{p_r}$ — otherwise replacing $(p_r, q_r)$ by $(p_r, b)$ strictly increases $\Omega(M^*)$ by $b - q_r \ge 1$, contradiction.

`run.py` also cross-checks (R1)–(R3) **exhaustively on all $4^n$ strings for $0 \le n \le 7$** ($21{,}845$ strings) and on $400$ random strings of lengths $8 \le n \le 28$.

### Exact 256-Bit Outward-Rounded Supersolution
Tracking $(f_q, f_u)$ ($4$-bit masks of letters forbidden as future child right-endpoints $x_{q_r}$ by (R2) and as future unpaired bases by (R1)/(R3), with $f_q \subseteq f_u$) gives just $3^4 = 81$ loop states $L_0, \dots, L_{80}$ plus $1$ interior-loop variable $B_{\text{in}}$ ($82$ variables total). Using exact integer run counts for unpaired run lengths $0 \le m \le 9$ and an explicit 4-residue-class maximal-independent-set upper bound for $m \ge 10$ (since bases in the same residue class $\bmod 4$ are at distance $\ge 4$ and must lie in one of the $3$ maximal independent sets of $P_4$), `run.py` certifies $T_{\text{hi}}(\hat{B}_{\text{in}}, \hat{L}) \le (\hat{B}_{\text{in}}, \hat{L})$ in **exact 256-bit outward-rounded integer arithmetic** at $u = \frac{787}{10}$, $z = \frac{157813}{1000000}$, and checks the exact integer power inequality
$$787^{42293} \cdot 157813^{100000} > 10^{642293} \iff z \cdot u^{42293/100000} > 1,$$
proving $\mathbb{E}[u^{N(X_n)}] \le \hat{L}_0 z^{-n}$ and hence $\beta \le \frac{42293}{100000} = 0.42293$.

---

## Runtime, Memory, and Self-Tests

- **Runtime:** $\sim 70\text{ s}$ on one CPU core (upper bound $< 2\text{ s}$, lower bound $\sim 68\text{ s}$), peak memory $\sim 320\text{ MB}$ (`<< 2\text{ GB}`).
- **Dependencies:** Python 3.12 standard library + `numpy` (`tools/biology_requirements.txt`).
- **Builds on:** PR #18 (`andreasfp96-stack-1`), PR #64 (`kernl-1`), PR #139 (`kernl-3`).
