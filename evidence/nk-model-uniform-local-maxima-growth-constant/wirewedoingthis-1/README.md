# Certified Rational Enclosures for Local-Maxima Growth Constants in Kauffman's NK Model

This submission certifies rigorous rational enclosures for all three growth constants requested in the problem statement, all re-verified from scratch inside `run.py` using only the Python 3.12 standard library:

| Case | Certified Rational Interval | Decimal Enclosure | Width | Target |
| --- | --- | --- | --- | --- |
| **$K=2$ Uniform ($\lambda_2$, primary `claim.json`)** | `[1401601380034931/2251799813685248, 700800704199307/1125899906842624]` | `[0.622436049384470, 0.622436061980475]` | `1.260e-08` | `<= 1e-6` |
| **$K=1$ Gaussian ($\lambda_1^G$)** | `[5140941737066761/9007199254740992, 160654493986789/281474976710656]` | `[0.570759188474797, 0.570759418347638]` | `2.299e-07` | `<= 1e-6` |
| **$K=1$ Uniform ($\lambda_1$, warm-up)** | `[643640669740639/1125899906842624, 5149125357925331/9007199254740992]` | `[0.5716677529049710, 0.5716677529049953]` | `2.431e-14` | `<= 1e-12` |

The primary `claim.json` interval and final stdout JSON line report the $K=2$ uniform growth constant $\lambda_2$; `run.py` verifies all three constants and prints all three certified intervals to `stderr` before emitting the final JSON line.

---

## 1. $K=2$ Uniform Growth Constant $\lambda_2$ (100% Exact Rational Proof)

### Integral Operator and Perron–Frobenius / Collatz–Wielandt Bracket
For adjacent $K=2$ neighborhoods (window of 3 loci, $\phi_i(x_i, x_{i+1}, x_{i+2}) \sim \mathrm{i.i.d.}\; U[0,1]$), flipping locus $j$ on $0^N$ replaces $\phi_{j-2}(0,0,0) + \phi_{j-1}(0,0,0) + \phi_j(0,0,0)$ by three fresh independent $U[0,1]$ variables whose sum has Irwin–Hall CDF $F_3(s)$ on $[0, 3]$ ($s^3/6$ on $[0,1]$, $(s^3 - 3(s-1)^3)/6$ on $[1,2]$, $1 - (3-s)^3/6$ on $[2,3]$). The tuples flipped at distinct loci $j$ are pairwise disjoint for $N \ge 4$, so $\lim_{N\to\infty} P(0^N\text{ is local max})^{1/N} = \lambda_2$, the spectral radius of the compact positive operator on $L^2([0,1]^2)$:
$$(T_2 g)(x, y) = \int_0^1 F_3(x + y + z)\,g(y, z)\,dz.$$
Although $T_2$ is non-symmetric, its square $T_2^2$ has the strictly positive continuous kernel $F_3(x+y+z)F_3(y+z+w)$ on $(0,1]^2 \times (0,1]^2$. By Jentzsch's theorem, $\lambda_2$ is a simple positive eigenvalue with strictly positive left and right eigenfunctions ($T_2^* v = \lambda_2 v$, $v > 0$ a.e.). Hence for any strictly positive measurable bounded test function $h \in L^\infty([0,1]^2)$,
$$\lambda_{\mathrm{lo}} h \le T_2 h \le \lambda_{\mathrm{hi}} h \quad \text{a.e. on } [0,1]^2 \implies \lambda_{\mathrm{lo}} \le \lambda_2 \le \lambda_{\mathrm{hi}}.$$

### Exact 2-Triangle Closed Space and Duffy–Bernstein Certification
Because $F_3$ has a $C^2$ ($C^3$ after integration) kink at $s = 1$ and $s = 2$, the eigenfunction of $T_2$ has a $C^3$ singularity along the diagonal $x + y = 1$. The piecewise-polynomial space
$$h(x, y) = \begin{cases} h_{\mathrm{lo}}(x, y), & x + y \le 1, \\ h_{\mathrm{hi}}(x, y), & x + y \ge 1, \end{cases}$$
with total degree $D_h = 10$ on each triangle (66 exact dyadic rational coefficients per triangle) is **strictly closed** under $T_2$ (producing exact degree-$14$ polynomials $(T_2 h)_{\mathrm{lo}}$ on $x+y \le 1$ and $(T_2 h)_{\mathrm{hi}}$ on $x+y \ge 1$). Writing $h(y, z) = h_{\mathrm{lo}}(y, z) + (h_{\mathrm{hi}} - h_{\mathrm{lo}})(y, z)\mathbf{1}_{z \ge 1-y}$ yields exact closed-form polynomial formulas for $(T_2 h)_{\mathrm{lo}}$ and $(T_2 h)_{\mathrm{hi}}$, evaluated in `run.py` with zero rounding error in `fractions.Fraction`.

Positivity of $h > 0$, $T_2 h - \lambda_{\mathrm{lo}} h \ge 0$, and $\lambda_{\mathrm{hi}} h - T_2 h \ge 0$ on each triangle is certified by pulling back via the exact Duffy maps $(x, y) = (u, (1-u)v)$ (lower triangle) and $(x, y) = (1-u, 1-(1-u)v)$ (upper triangle) onto $[0,1]^2$, partitioning $[0,1]^2$ into $6 \times 6$ sub-boxes, and verifying that every tensor-Bernstein coefficient is strictly positive (for $h$) or nonnegative (for the Collatz–Wielandt differences) in exact `Fraction` arithmetic.

---

## 2. $K=1$ Gaussian Growth Constant $\lambda_1^G$ (26-Digit Proved Directed-Rounded Intervals)

For i.i.d. standard normal fitness $\phi_i \sim \mathcal{N}(0, 1)$, the integral operator on $L^2(\mathbb{R}, \varphi(y)\,dy)$ ($\varphi(y) = (2\pi)^{-1/2} e^{-y^2/2}$) is the symmetric Hilbert–Schmidt operator
$$(T_G g)(x) = \int_{-\infty}^\infty \Phi\!\left(\frac{x+y}{\sqrt{2}}\right) g(y)\,\varphi(y)\,dy.$$

### Lower Bound (Exact Closed-Form Gaussian-RBF Rayleigh Quotient)
Using a linear combination $g(x) = c_0 + \sum_{k=1}^{24} c_k \exp\!\big(-(x-\mu_k)^2/(2 s_r^2)\big)$ with exact dyadic centers and coefficients, every Gram overlap $\langle g_j, g_k\rangle_\varphi$ and operator inner product $\langle g_j, T_G g_k\rangle_\varphi = w_j w_k \Phi\!\big((m_j+m_k)/\sqrt{2 + \sigma_j^2 + \sigma_k^2}\big)$ evaluates in exact closed form with zero numerical quadrature. Since $T_G$ is symmetric, $\lambda_1^G \ge \langle g, T_G g\rangle_\varphi / \langle g, g\rangle_\varphi \ge \lambda_{\mathrm{lo}}$.

### Upper Bound (Clamped Gaussian-RBF Schur Test on All of $\mathbb{R}$)
Let $h_{\mathrm{core}}(x) = \sum_{k=0}^{43} d_k \exp\!\big(-(x-\tilde\mu_k)^2/(2 s_u^2)\big)$ ($R = 8$, $s_u = 3/4$), whose image $(T_G h_{\mathrm{core}})(x) = \sum_k d_k \tilde w_k \Phi((x + \tilde m_k)/\tau)$ is exact in closed form. Define the strictly positive measurable clamped function on all of $\mathbb{R}$:
$$h_{\mathrm{up}}(x) = \begin{cases} h_{\mathrm{core}}(-R), & x < -R, \\ h_{\mathrm{core}}(x), & x \in [-R, R], \\ c_\infty, & x > R. \end{cases}$$
Because $0 \le \Phi \le 1$ and $|h_{\mathrm{core}}(y)| \le \sum_k |d_k|$ for all $y \in \mathbb{R}$, the truncation difference satisfies for every $x \in \mathbb{R}$:
$$\left|(T_G h_{\mathrm{up}})(x) - (T_G h_{\mathrm{core}})(x)\right| \le 2\Phi(-R)\left(\max(|h_{\mathrm{core}}(-R)|, c_\infty) + \sum_{k=0}^{43} |d_k|\right) =: \varepsilon_{\mathrm{tail}} \approx 1.57 \times 10^{-14}.$$
Checking all three regions:
- On $[-R, R]$: adaptive interval bisection proves $h_{\mathrm{core}}(x) > 0$ and $f(x) := \lambda_{\mathrm{hi}} h_{\mathrm{core}}(x) - (T_G h_{\mathrm{core}}(x) + \varepsilon_{\mathrm{tail}}) \ge 0$ using the exact $C^2$ linear-interpolation remainder bound $\min_{[a,b]} f \ge \min(f(a), f(b)) - \frac{(b-a)^2}{8}\max(0, \sup_{[a,b]} f'')$.
- On $(-\infty, -R)$: monotonicity of $\Phi$ and positivity of $h_{\mathrm{up}}$ give $(T_G h_{\mathrm{up}})(x) \le (T_G h_{\mathrm{up}})(-R) \le \lambda_{\mathrm{hi}} h_{\mathrm{core}}(-R) = \lambda_{\mathrm{hi}} h_{\mathrm{up}}(x)$.
- On $(R, \infty)$: $\Phi \le 1$ gives $(T_G h_{\mathrm{up}})(x) \le \int_{\mathbb{R}} h_{\mathrm{core}}\,\varphi + \varepsilon_{\mathrm{tail}} = \sum_k d_k \tilde w_k + \varepsilon_{\mathrm{tail}} \le \lambda_{\mathrm{hi}} c_\infty = \lambda_{\mathrm{hi}} h_{\mathrm{up}}(x)$.

By Schur's test for symmetric nonnegative kernels ($2 f(x) f(y) \le \frac{h_{\mathrm{up}}(y)}{h_{\mathrm{up}}(x)} f(x)^2 + \frac{h_{\mathrm{up}}(x)}{h_{\mathrm{up}}(y)} f(y)^2$), this certifies $\lambda_1^G \le \lambda_{\mathrm{hi}}$.

### Rigorous Directed-Rounded Transcendental Error Analysis
Because Python's `Decimal.exp()` does not guarantee directed rounding in all modes, `run.py` **never calls `Decimal.exp()`**. All transcendental intervals are built solely from 26-digit General Decimal Arithmetic exact directed `+`, `-`, `*`, `/` (`ROUND_FLOOR` / `ROUND_CEILING`):
- `proved_exp_scalar(x)`: for $x \le -90$, uses $0 < e^x \le e^{-90} < 10^{-39}$ (since $e > 163/60 \implies e^3 > 20 \implies e^{90} > 20^{30} > 10^{39}$); otherwise reduces $|x| \to y = |x|/2^m \le 1/16$, sums the positive degree-13 Taylor polynomial with rigorous remainder $\le t_{13} y / 13$ (valid because $\frac{1}{14(1 - y/15)} \le \frac{240}{3346} < \frac{1}{13}$), squares $m$ times, and reciprocates if $x < 0$.
- `verified_sqrt_lo` / `verified_sqrt_hi`: explicitly checks $s_{\mathrm{lo}}^2 \le x$ and $s_{\mathrm{hi}}^2 \ge x$ with directed multiplication.
- `dec_iv_erfc_pos(x)`: uses the strictly positive series $\operatorname{erf}(x) = \frac{2}{\sqrt{\pi}}e^{-x^2}\sum_{n\ge 0} \frac{2^n x^{2n+1}}{(2n+1)!!}$ with explicit geometric tail bound $t_N r/(1-r)$ for $x \le 3.8$, and the alternating asymptotic series (where odd/even partial sums strictly bracket $\operatorname{erfc}(x)$) for $x > 3.8$.
- $\pi$ is enclosed via Machin's alternating series $16\arctan(1/5) - 4\arctan(1/239)$ with explicit remainder.

---

## 3. $K=1$ Uniform Warm-Up $\lambda_1$ (Exact Rational CW + $3\times 3$ Secular Root)

For $(T_1 g)(x) = \int_0^1 F_2(x+y)g(y)\,dy$, `run.py` certifies a degree-14 exact-dyadic polynomial $h(x) > 0$ on $[0,1]$ in pure `fractions.Fraction` arithmetic via 16-subinterval Bernstein positivity of $h$, $T_1 h - \lambda_{\mathrm{lo}} h$, and $\lambda_{\mathrm{hi}} h - T_1 h$, achieving width $2.431 \times 10^{-14} \le 10^{-12}$. In addition, differentiating $\lambda_1 g'''(x) = -2 g(1-x)$ and splitting $g(1/2 + z) = E(z) + O(z)$ with $O = \mu^{-3} E'''$, $\mu = (2/\lambda_1)^{1/3}$, collapses the $6\times 6$ ODE system to a $3\times 3$ real secular determinant in $\{\cos(\mu z), \cosh(\frac{\sqrt{3}}{2}\mu z)\cos(\frac{1}{2}\mu z), \sinh(\frac{\sqrt{3}}{2}\mu z)\sin(\frac{1}{2}\mu z)\}$; `run.py` also certifies a strict sign change of this determinant across `[643640669740047/2^50, 2574562678965221/2^52]`.

## References
- S. N. Evans and D. Steinsaltz (2002), *Estimating some features of NK fitness landscapes*, Ann. Appl. Probab. 12(4), 1299–1319.
- R. Durrett and V. Limic (2003), *Rigorous results for the NK model*, Ann. Probab. 31(4), 1713–1753.
- S. Hwang, B. Schmiegelt, L. Ferretti, and J. Krug (2018), *Universality classes of interaction structures for NK fitness landscapes*, J. Stat. Phys. 172, 226–278 (arXiv:1708.06556).
