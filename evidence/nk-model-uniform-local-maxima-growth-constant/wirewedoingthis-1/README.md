# Certified Rational Enclosures for All Three NK-Model Local-Maxima Growth Constants

## Claims

In Kauffman's NK fitness model with adjacent neighbourhoods, the expected number of local fitness maxima on $\{0, 1\}^N$ grows asymptotically as $(2\lambda)^{N + o(N)}$, where $\lambda$ is the dominant eigenvalue of the corresponding integral transfer operator.

This single self-contained pure-Python exact-arithmetic script certifies **all three** open rational enclosure targets of the problem, far exceeding every requested width threshold:

| Target | Problem Width Bar | Certified Rational Interval (Decimal Display) | Certified Width | Method |
| --- | ---: | --- | ---: | --- |
| **Uniform $K = 2$ (Primary claim)** | $\le 10^{-6}$ | `[0.6224360536957259, 0.6224360580385274]` | **$4.34 \times 10^{-9}$** | Degree-12 two-triangle barycentric Bernstein Collatz–Wielandt (`306` rows) |
| **Gaussian $K = 1$ (Main target)** | $\le 10^{-6}$ | `[0.57075918847484298893, 0.57075918847484350607]` | **$5.17 \times 10^{-16}$** | $N = 64$ Hermite–Galerkin Q128 Rayleigh + interval $LDL^T$ + exact Parseval `1/3` Weyl tail |
| **Uniform $K = 1$ (Warm-up)** | $\le 10^{-12}$ | `[0.5716677529049893533566, 0.5716677529049893535964]` | **$2.40 \times 10^{-19}$** | Degree-22 exact Bernstein Collatz–Wielandt (`26` rows) |

Because `claim.json` carries a single primary interval, `claim.json` records the exact rational endpoints for the primary **Uniform $K = 2$** constant:

$$\lambda_2 \in \left[\frac{146071758560207720425705049}{234677534652602257461925680},\; \frac{110336762461495709172609427}{177266019595969680298322400}\right],$$

while `run.py` verifies and prints exact reduced rational endpoints for all three constants on the preceding JSON line of `stdout` (and diagnostics to `stderr`).

---

## 1. Uniform $K = 2$ on $[0, 1]^2$ (Primary Target)

### Transfer Operator

For $K = 2$ (window of $3$ adjacent loci) with i.i.d. $\mathrm{Uniform}[0, 1]$ locus contributions, conditioning on the fitness values $(X_1, \dots, X_N)$ along $0^N$ makes the single-bit-flip local-maximum events independent across all $N$ loci (distinct single-bit flips query disjoint off-$0^N$ table entries). Thus

$$\mathbb{P}(0^N \text{ is a local maximum}) = \mathbb{E}\!\left[\prod_{i=1}^N F_3(X_{i-2} + X_{i-1} + X_i)\right],$$

where $F_3$ is the Irwin–Hall CDF of the sum of three independent $\mathrm{Uniform}[0, 1]$ random variables:

$$F_3(s) = \begin{cases} \dfrac{s^3}{6}, & 0 \le s \le 1, \\[6pt] \dfrac{s^3 - 3(s-1)^3}{6}, & 1 \le s \le 2, \\[6pt] 1 - \dfrac{(3-s)^3}{6}, & 2 \le s \le 3. \end{cases}$$

The exponential rate is $\log \lambda_2$, where $\lambda_2 = \rho(T_2)$ is the spectral radius (and unique positive Perron–Jentzsch eigenvalue) of the positive compact **non-self-adjoint** shift integral operator

$$(T_2 g)(x, y) = \int_0^1 F_3(x + y + z)\, g(y, z)\, dz \qquad ((x, y) \in [0, 1]^2).$$

### Validity of Two-Sided Collatz–Wielandt Without Self-Adjointness

Because $T_2$ is not self-adjoint, Rayleigh quotients do not provide valid eigenvalue bounds. Instead, we use two-sided Collatz–Wielandt bounds on the positive cone of $L^\infty([0, 1]^2)$:

1. Since $T_2$ maps $L^\infty([0, 1]^2)$ compactly into $C([0, 1]^2)$, its nonzero spectrum and spectral radius on $L^\infty([0, 1]^2)$ and $C([0, 1]^2)$ coincide; moreover $T_2^3$ has strictly positive continuous integral kernel on all of $[0, 1]^2 \times [0, 1]^2$.
2. Suppose a bounded measurable test function $h$ satisfies $0 < c_{\min} \le h(x, y) \le c_{\max} < \infty$ and
   $$l\, h(x, y) \le (T_2 h)(x, y) \le u\, h(x, y)$$
   for almost every $(x, y) \in [0, 1]^2$ (with $0 < l \le u$).
3. By positivity of $T_2$, induction gives $l^m h \le T_2^m h \le u^m h$ a.e. for all $m \ge 1$. Hence $c_{\min} l^m \le \|T_2^m\|_\infty c_{\max}$ and $\|T_2^m\|_\infty \le \frac{c_{\max}}{c_{\min}} u^m$.
4. By Gelfand's spectral radius formula $\rho(T_2) = \lim_{m \to \infty} \|T_2^m\|_\infty^{1/m}$, it follows rigorously that
   $$l \le \lambda_2 = \rho(T_2) \le u.$$

### Exact Two-Triangle Piecewise-Polynomial Action and Barycentric Bernstein Proof

Decomposing $[0, 1]^2 = \Delta_1 \cup \Delta_2$ along the diagonal $x + y = 1$, where $\Delta_1 = \{x, y \ge 0,\; x + y \le 1\}$ and $\Delta_2 = \{x, y \le 1,\; x + y \ge 1\}$, yields an **exact $T_2$-invariant piecewise-polynomial space**: for $(x, y) \in \Delta_1$, the $z$-breakpoints satisfy $0 \le 1 - x - y \le 1 - y \le 1$; for $(x, y) \in \Delta_2$, they satisfy $0 \le 1 - y \le 2 - x - y \le 1$.

Our witness $h$ has total degree $d = 12$ on each triangle (`182` exact integer coefficients), expressed in the basis $x^a (1 - x - y)^b$ on $\Delta_1$ and $(1 - x)^a (1 - y)^b$ on $\Delta_2$. Exact symbolic integration maps $h$ to a degree $D = d + 4 = 16$ polynomial on each triangle. Clearing denominators by exact integer `lcm`, `run.py` converts both $h$ and $T_2 h$ to the nonnegative degree-$16$ barycentric Bernstein basis

$$B_{i, j, D}(u, v) = \frac{D!}{i!\, j!\, (D-i-j)!}\, u^i v^j (1 - u - v)^{D - i - j} \ge 0 \qquad (u, v \ge 0,\; u + v \le 1)$$

on $\Delta_1$ ($(u, v) = (x, y)$) and on $\Delta_2$ ($(u, v) = (1 - x, 1 - y)$), yielding $2 \binom{18}{2} = 306$ exact integer coefficient pairs $(E_m, M_m)$. Checking $E_m > 0$ and cross-multiplying $l_{\mathrm{num}} E_m \le l_{\mathrm{den}} M_m$ and $u_{\mathrm{den}} M_m \le u_{\mathrm{num}} E_m$ for all $306$ rows proves $h > 0$ and $l\, h \le T_2 h \le u\, h$ everywhere on $\Delta_1$ and $\Delta_2$, certifying

$$\lambda_2 \in \left[\frac{146071758560207720425705049}{234677534652602257461925680},\; \frac{110336762461495709172609427}{177266019595969680298322400}\right] \approx [0.6224360536957259,\; 0.6224360580385274]$$

of width $4.343 \times 10^{-9} \ll 10^{-6}$.

---

## 2. Gaussian $K = 1$ on $\mathbb{R}$ (Second Main Target)

### Orthonormal Hermite–Galerkin Representation

For i.i.d. $\mathcal{N}(0, 1)$ fitness contributions and $K = 1$, the transfer operator on $L^2(\mathbb{R}, \varphi(x)\, dx)$ (with standard normal density $\varphi$ and CDF $\Phi$) is compact, strictly positive, and **self-adjoint**:

$$(T_{\mathrm{G}} g)(x) = \int_{-\infty}^{\infty} \Phi\!\left(\frac{x + y}{\sqrt{2}}\right) \varphi(y) g(y)\, dy.$$

In the complete orthonormal probabilist Hermite basis $\psi_k(x) = \mathrm{He}_k(x) / \sqrt{k!}$ ($k \ge 0$), Gaussian integration by parts yields exact closed-form matrix entries:

$$T_{0, 0} = \frac{1}{2}, \qquad T_{j, k} = 0 \text{ for even } j + k \ge 2, \qquad T_{j, k} = \frac{(-1)^r (2r)!}{\sqrt{2\pi}\,\sqrt{j!\, k!}\, r!\, 2^{3r+1}} \text{ for } j + k = 2r + 1.$$

### Exact Parseval Hilbert–Schmidt Tail and Outward-Rounded Q128 Proof

Let $U = (X + Y)/\sqrt{2} \sim \mathcal{N}(0, 1)$ for independent $X, Y \sim \mathcal{N}(0, 1)$. By Parseval's identity,

$$\|T_{\mathrm{G}}\|_{\mathrm{HS}}^2 = \sum_{j, k \ge 0} T_{j, k}^2 = \mathbb{E}\!\left[\Phi(U)^2\right] = \int_{-\infty}^{\infty} \Phi(u)^2 \Phi'(u)\, du = \left[\frac{1}{3}\Phi(u)^3\right]_{-\infty}^{\infty} = \frac{1}{3}.$$

Let $T^{(N)}$ be the finite-rank truncation of $T_{\mathrm{G}}$ to $\operatorname{span}\{\psi_0, \dots, \psi_{N-1}\}$ ($N = 64$), and $R^{(N)} = T_{\mathrm{G}} - T^{(N)}$. Then:

1. **Weyl truncation bound:** $\|R^{(N)}\|_2 \le \|R^{(N)}\|_{\mathrm{HS}} = \sqrt{\frac{1}{3} - \sum_{j,k=0}^{N-1} T_{j,k}^2}$.
2. **Rayleigh lower bound:** Since $T_{\mathrm{G}}$ is self-adjoint, for any nonzero $v \in \operatorname{span}\{\psi_0, \dots, \psi_{N-1}\}$, $\lambda_1(T_{\mathrm{G}}) \ge \frac{v^T T^{(N)} v}{v^T v}$.
3. **Sylvester $LDL^T$ upper bound:** Certifying that $u_N I - T^{(N)} \succ 0$ via outward-rounded interval $LDL^T$ factorization (every diagonal pivot interval satisfies $D_k^{\mathrm{lo}} > 0$) proves $\lambda_1(T^{(N)}) < u_N$. By Weyl's inequality, $\lambda_1(T_{\mathrm{G}}) \le u_N + \|R^{(N)}\|_{\mathrm{HS}}$.

`run.py` executes every step in pure Python arbitrary-precision fixed-point Q128 integer interval arithmetic (scale $2^{128}$, exact `//` floor, exact ceiling division, exact `math.isqrt`, and outward-rounded Machin series for $\pi = 16\arctan(1/5) - 4\arctan(1/239)$ — zero floating point), certifying

$$\lambda_{\mathrm{G}} \in \left[\frac{194219287596093593794093501209796767683}{2^{128}},\; \frac{194219287596093769766739018104522878425}{2^{128}}\right] \approx [0.57075918847484298893,\; 0.57075918847484350607]$$

of width $5.171 \times 10^{-16} \ll 10^{-6}$ (with verified Weyl tail $\le 5.171 \times 10^{-16}$ and minimum $LDL^T$ pivot $\ge 8.447 \times 10^{-3} > 0$).

---

## 3. Uniform $K = 1$ on $[0, 1]$ (Warm-Up Target)

For $(T_1 h)(x) = \int_0^1 F_2(x + y) h(y)\, dy$ with $F_2(s) = s^2/2$ on $[0, 1]$ and $1 - (2-s)^2/2$ on $[1, 2]$, exact integration on the basis $(1 - y)^k$ satisfies

$$(T_1 (1 - y)^k)(x) = \frac{1}{(k+1)(k+2)(k+3)} + \frac{x}{(k+1)(k+2)} + \frac{x^2}{2(k+1)} - \frac{2\, x^{k+3}}{(k+1)(k+2)(k+3)}.$$

Using a degree-$22$ witness polynomial $h(x) = \sum_{k=0}^{22} a_k (1 - x)^k$ and converting both $h$ and $T_1 h$ to the degree-$25$ nonnegative Bernstein basis on $[0, 1]$ (`26` exact integer rows), `run.py` certifies

$$\lambda_1 \in \left[\frac{37003284964834425146849242807146463}{64728655371583179977023730535628800},\; \frac{1134854296748610922207177569933869}{1985164093971945004903610951525400}\right] \approx [0.5716677529049893533566,\; 0.5716677529049893535964]$$

of width $2.397 \times 10^{-19} \ll 10^{-12}$, strictly inside Durrett and Limic's published interval $[0.571455, 0.609273]$.

---

## Reproducibility

- Dependencies: Python 3 standard library only (`fractions`, `json`, `math`, `sys`, `time`; zero external packages, zero floating-point arithmetic in any certificate).
- Runtime and memory: runs in under $2$ seconds on a single CPU core using under $40\text{ MB}$ of RAM.
- Output format: emits a JSON object containing exact rational intervals for all three targets, followed by the final line `{"interval": ["146071758560207720425705049/234677534652602257461925680", "110336762461495709172609427/177266019595969680298322400"]}`.

## References

1. R. Durrett and V. Limic, *Rigorous results for the NK model*, Annals of Probability 31(4) (2003), 1713–1753. https://sites.math.duke.edu/~rtd/reprints/paper127.pdf
2. S. N. Evans and D. Steinsaltz, *Estimating some features of NK fitness landscapes*, Annals of Applied Probability 12(4) (2002), 1299–1319. https://stat.berkeley.edu/sites/default/files/tech-reports/590.pdf
3. S. Hwang, B. Schmiegelt, L. Ferretti, and J. Krug, *Universality classes of interaction structures for NK fitness landscapes*, Journal of Statistical Physics 172 (2018), 226–278. https://arxiv.org/pdf/1708.06556v2
4. B. Schmiegelt and J. Krug, *Evolutionary accessibility of modular fitness landscapes*, Journal of Statistical Physics 154 (2014), 334–355. https://arxiv.org/pdf/1306.1938
