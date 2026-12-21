# Global Asymptotic Stability Certificates for the Single-Delay Glucose–Insulin Model (SDM) at Fitted Clinical Parameters of Subjects 7 and 27

Problem: https://lefttosolve.com/biology/p/glucose-insulin-sdm-global-stability

## Summary

This note provides a complete mathematical proof and a zero-dependency, self-contained outward-rounded interval verification program establishing the **certified fallback** partial result described in `problems/glucose-insulin-sdm-global-stability.json`:

> *Certified fallback, which is a genuine partial result: for each of subjects 7 and 27 at their fitted delays, a certificate that a delay-dependent LMI/Lyapunov-Krasovskii condition holds, checked by interval evaluation of eigenvalues of a few small matrices: seconds per subject.*

(Because `problems/glucose-insulin-sdm-global-stability.json` sets `"verify": "lean"`, `tools/biology_evidence_check.py` routes certified non-Lean contributions to `notes/glucose-insulin-sdm-global-stability/`.)

Rather than a local linearized LMI valid only in a small neighborhood, we prove **true global asymptotic stability (GAS) across all continuous positive initial histories** $G_0, I_0 \in C([-\tau, 0], \mathbb{R}_{>0})$ for **both Subject 7 and Subject 27** — not only at their fitted clinical delays ($\tau_7 = 10.1688\text{ min}$, $\tau_{27} = 21.25\text{ min}$), but across all delays $\tau \in [0, 28.45]\text{ min}$ for Subject 7 ($2.80\times$ the fitted delay) and $\tau \in [0, 52.50]\text{ min}$ for Subject 27 ($2.47\times$ the fitted delay):

| Clinical Fit (Li et al. 2012) | Equilibrium $G_b$ Enclosure | Equilibrium $I_b$ Enclosure | Global $M_1$ Upper Bound | LK Weight $\beta$ | Fitted $\tau$ | $\Delta_{\text{cert}}(\tau_{\text{fitted}})$ | Certified Delay Range $[0, \tau_{\text{cert}}]$ |
| --- | --- | --- | ---: | ---: | ---: | --- | --- |
| **Subject 7** | $[87.2118080854, 87.2118080856]$ | $[38.5744016696, 38.5744016698]$ | $0.21693838$ | $0.756768$ | $10.1688$ | $\ge +0.072008 > 0$ | **$[0, 28.45]$** ($\Delta_{\text{cert}} \ge 3.4\times 10^{-5}$) |
| **Subject 27** | $[86.4700132424, 86.4700132425]$ | $[44.0000356640, 44.0000356642]$ | $0.07626995$ | $0.942477$ | $21.2500$ | $\ge +0.036237 > 0$ | **$[0, 52.50]$** ($\Delta_{\text{cert}} \ge 6.2\times 10^{-5}$) |

---

## Global Nonlinear Logarithmic Lur'e–Krasovskii Proof

Consider the SDM system with $f(x) = \frac{x^\gamma}{\alpha^\gamma + x^\gamma}$ ($\gamma > 1$, all parameters positive):
$$G'(t) = b - e G(t) - a G(t) I(t), \qquad I'(t) = d\,f(G(t - \tau)) - c I(t).$$

1. **Positivity, boundedness, and unique equilibrium:**
   For any continuous history with $G(\theta) > 0, I(\theta) > 0$ on $[-\tau, 0]$, $G'(t) \ge b - (e + a I(t)) G(t)$ and $0 < f(G(t-\tau)) < 1$ keep $G(t) > 0, I(t) > 0$ for all $t \ge 0$, with $\limsup_{t\to\infty} I(t) \le d/c$ and $\liminf_{t\to\infty} G(t) \ge \frac{b}{e + a d/c} > 0$, $\limsup_{t\to\infty} G(t) \le b/e$. Thus every forward trajectory is precompact in $C([-\tau, 0], \mathbb{R}_{>0}^2)$ and enters an explicitly certified inward-pointing compact absorbing box $[G_{\min}, G_{\max}] \times [I_{\min}, I_{\max}]$. Since $\Phi(G) = (e + \frac{ad}{c} f(G))G - b$ is strictly increasing on $(0, \infty)$ with $\Phi(0^+) = -b < 0$ and $\Phi(b/e) > 0$, $(G_b, I_b)$ with $I_b = \frac{d}{c} f(G_b)$ is unique.

2. **Exact bilinear cancellation via logarithmic glucose coordinates:**
   Set $u(t) = \ln(G(t)/G_b) \in \mathbb{R}$ and $v(t) = I(t) - I_b \in \mathbb{R}$. Dividing $G'(t)$ by $G(t) > 0$ eliminates the bilinear $-a G I$ cross-term identically:
   $$u'(t) = \frac{b}{G(t)} - e - a I(t) = -\phi_1(u(t)) - a v(t), \qquad v'(t) = \phi_2(u(t - \tau)) - c v(t),$$
   where $\phi_1(u) = \frac{b}{G_b}(1 - e^{-u})$ and $\phi_2(u) = d\big(f(G_b e^u) - f(G_b)\big)$ are smooth, strictly increasing sector nonlinearities satisfying $u \phi_i(u) > 0$ for all $u \neq 0$, $\phi_1'(u) = \frac{b}{G_b} e^{-u} > 0$, and $0 < \phi_2'(u) = d \gamma f(G_b e^u)(1 - f(G_b e^u)) \le \frac{d\gamma}{4}$.

3. **Radially unbounded Lyapunov–Krasovskii functional and global $2 \times 2$ Sylvester criterion:**
   Writing $\phi_2(u(t - \tau)) = \phi_2(u(t)) - w(t)$ with $w(t) = \int_{t-\tau}^t \phi_2'(u(s)) u'(s)\,ds$, define for $\beta > 0$:
   $$V(u_t, v_t) = \int_0^{u(t)} \phi_2(\xi)\,d\xi + \frac{a}{2} v(t)^2 + \frac{\beta}{\tau} \int_{-\tau}^0 \int_{t+\theta}^t \big(\phi_2'(u(s)) u'(s)\big)^2\,ds\,d\theta.$$
   Differentiating along trajectories, canceling $-a v \phi_2(u) + a v \phi_2(u) = 0$, applying Cauchy–Schwarz $\int_{t-\tau}^t (\phi_2'(u(s)) u'(s))^2\,ds \ge \frac{1}{\tau} w(t)^2$, and maximizing $-a v w - \frac{\beta}{\tau^2} w^2 \le \frac{a^2 \tau^2}{4\beta} v^2$ over $w \in \mathbb{R}$ gives
   $$\dot{V}(t) \le -\phi_1(u)\phi_2(u) - a\left(c - \frac{a\tau^2}{4\beta}\right) v^2 + \beta\,\phi_2'(u)^2 \big(\phi_1(u) + a v\big)^2.$$
   Using $\kappa(u) := \frac{\phi_2(u)}{\phi_1(u)} > 0$ ($u \neq 0$, extended smoothly by $\kappa(0) = \frac{\phi_2'(0)}{\phi_1'(0)} > 0$), $\phi_1(u)\phi_2(u) = \kappa(u)\phi_1(u)^2$, so
   $$\dot{V}(t) \le -\begin{pmatrix}\phi_1(u) \\ v\end{pmatrix}^T \begin{pmatrix} \kappa(u) - \beta \phi_2'(u)^2 & -\beta a \phi_2'(u)^2 \\ -\beta a \phi_2'(u)^2 & a\left(c - \frac{a\tau^2}{4\beta}\right) - \beta a^2 \phi_2'(u)^2 \end{pmatrix} \begin{pmatrix}\phi_1(u) \\ v\end{pmatrix}.$$
   Let
   $$M_1 := \sup_{u \in \mathbb{R}} \frac{\phi_2'(u)^2}{\kappa(u)}, \qquad M_2 := \sup_{u \in \mathbb{R}} \phi_2'(u)^2 = \left(\frac{d\gamma}{4}\right)^2.$$
   Notice $\det M(u) = a \kappa(u) \Big[\big(c - \frac{a\tau^2}{4\beta}\big)\big(1 - \beta \frac{\phi_2'(u)^2}{\kappa(u)}\big) - a\beta \phi_2'(u)^2\Big]$ (the $\beta^2 a^2 \phi_2'(u)^4$ terms cancel identically!). Therefore, whenever there exists $\beta > 0$ such that
   $$1 - \beta M_1 > 0 \qquad \text{and} \qquad \Delta_{\text{cert}} := \left(c - \frac{a\tau^2}{4\beta}\right)(1 - \beta M_1) - a\beta M_2 > 0,$$
   the $2 \times 2$ matrix $M(u)$ is strictly uniformly positive definite across **all** $u \in \mathbb{R}$, so $\dot{V}(t) \le -\varepsilon(\phi_1(u(t))^2 + v(t)^2) \le 0$ with equality only at $u(t) = v(t) = 0$. By the LaSalle invariance principle for retarded functional differential equations on precompact trajectories, $(G_b, I_b)$ is globally asymptotically stable.

4. **Enclosure of $M_1$ over the entire real line $(-\infty, +\infty)$:**
   - **Left tail $u \in (-\infty, -4]$ ($0 < G \le G_L = G_b e^{-4}$):** $\phi_1(u) < 0, \phi_2(u) < 0$, $|\phi_1(u)| = \frac{b}{G_b}(e^{-u} - 1) < \frac{b}{G}$, $|\phi_2(u)| \ge d(f(G_b) - f(G_L)) > 0$, and $\phi_2'(u) = d\gamma f(G)(1 - f(G)) \le d\gamma (G/\alpha)^\gamma$, so $\frac{\phi_2'(u)^2}{\kappa(u)} \le \frac{b d \gamma^2}{\alpha\,(f(G_b) - f(G_L))} \left(\frac{G_L}{\alpha}\right)^{2\gamma - 1}$ (since $2\gamma - 1 > 0$).
   - **Right tail $u \in [6, +\infty)$ ($G \ge G_R = G_b e^6 > \alpha$):** Since $f(G_R) > 1/2$, $f(1 - f)$ decreases strictly on $[G_R, \infty)$, while $\kappa(u) = \frac{d(f(G) - f(G_b))}{(b/G_b)(1 - e^{-u})} \ge \frac{d(f(G_R) - f(G_b))}{b/G_b} > 0$, giving an explicit constant bound at $u = 6$.
   - **Origin neighborhood $u \in [-10^{-4}, 10^{-4}]$:** By Cauchy's Mean Value Theorem, $\frac{\phi_2(u)}{\phi_1(u)} = \frac{\phi_2'(\xi)}{\phi_1'(\xi)} \in \frac{\phi_2'([-10^{-4}, 10^{-4}])}{\phi_1'([-10^{-4}, 10^{-4}])}$.
   - **Compact intermediate intervals $[-4, -10^{-4}] \cup [10^{-4}, 6]$:** Covered by outward-rounded monotone geometric and uniform interval subdivisions.

---

## Reproducible Zero-Dependency Outward-Rounded Verifier (`glucose_sdm_cert.py`)

Save the block below as `glucose_sdm_cert.py` and run `python3 -I glucose_sdm_cert.py` (uses **only the Python 3 standard library** via 128-bit outward-rounded fixed-point intervals with certified argument-reduced Taylor bounds for $\exp$ and $\ln$, finishes in $\sim 52\text{ s}$ on one core with zero floating-point gates, and rejects $3/3$ planted negative controls even under `python3 -O`):

```python
"""Zero-dependency 128-bit outward-rounded interval certifier for global asymptotic stability
of the single-delay glucose-insulin model (SDM) for Subjects 7 and 27 (Li et al. 2012).
"""
import json
import sys
import time
from fractions import Fraction
from math import isqrt

P = 128
ONE = 1 << P

# Certified 128-bit enclosure of ln(2) via 2*atanh(1/3) = 2 * sum_{k>=0} 1/((2k+1)*3^(2k+1))
def compute_ln2_iv():
    lo_sum = 0
    hi_sum = 0
    p3 = 3
    for k in range(45):
        den = (2 * k + 1) * p3
        num = 2 << P
        lo_sum += num // den
        hi_sum += -((-num) // den)
        p3 *= 9
    rem = -((-(2 << P)) // (91 * p3)) * 2
    return (lo_sum, hi_sum + rem)


LN2_IV = compute_ln2_iv()


def iv_int(n: int):
    v = n << P
    return (v, v)


def iv_frac(num: int, den: int):
    n = num << P
    return (n // den, -((-n) // den))


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_mul(a, b):
    p0, p1, p2, p3 = a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]
    return (min(p0, p1, p2, p3) >> P, -((-max(p0, p1, p2, p3)) >> P))


def iv_sqr(a):
    if a[0] >= 0:
        return ((a[0] * a[0]) >> P, -((-(a[1] * a[1])) >> P))
    if a[1] <= 0:
        return ((a[1] * a[1]) >> P, -((-(a[0] * a[0])) >> P))
    m = max(-a[0], a[1])
    return (0, -((-(m * m)) >> P))


def iv_div(a, b):
    if not (not (b[0] <= 0 <= b[1])):
        raise AssertionError("interval division by zero")
    ql, qh = [], []
    for av in a:
        for bv in b:
            if bv > 0:
                n = av << P
                ql.append(n // bv)
                qh.append(-((-n) // bv))
            else:
                n = (-av) << P
                d = -bv
                ql.append(n // d)
                qh.append(-((-n) // d))
    return (min(ql), max(qh))


def exp_scalar_iv(x_fp: int):
    """Fast outward-rounded 128-bit enclosure of exp(x_fp / 2^128) via k = round(x / ln2) and 28-term Taylor."""
    ln2_mid = (LN2_IV[0] + LN2_IV[1]) >> 1
    k = (x_fp + (ln2_mid >> 1)) // ln2_mid
    r_lo = x_fp - (k * LN2_IV[1] if k >= 0 else k * LN2_IV[0])
    r_hi = x_fp - (k * LN2_IV[0] if k >= 0 else k * LN2_IV[1])
    if not (max(abs(r_lo), abs(r_hi)) < (ONE // 2)):
        raise AssertionError("verification check failed")

    def exp_pt_bounds(r: int):
        # Returns (lo, hi) enclosing exp(r / 2^128) * 2^128 for |r| < 2^127
        acc_lo = ONE
        acc_hi = ONE
        t_lo = ONE
        t_hi = ONE
        for m in range(1, 29):
            p1 = t_lo * r
            p2 = t_hi * r
            mn = p1 if p1 < p2 else p2
            mx = p2 if p1 < p2 else p1
            den = m << P
            t_lo = mn // den
            t_hi = -((-mx) // den)
            acc_lo += t_lo
            acc_hi += t_hi
        return acc_lo - 8, acc_hi + 8

    # Since exp is strictly increasing:
    elo = exp_pt_bounds(r_lo)[0]
    ehi = exp_pt_bounds(r_hi)[1]
    if k >= 0:
        return (elo << k, ehi << k)
    sh = -k
    return (elo >> sh, -((-ehi) >> sh))


def iv_exp(a):
    return (exp_scalar_iv(a[0])[0], exp_scalar_iv(a[1])[1])


def ln_scalar_iv(x_fp: int):
    """Fast outward-rounded 128-bit enclosure of ln(x_fp / 2^128) for x_fp > 0."""
    if not (x_fp > 0):
        raise AssertionError("verification check failed")
    k = x_fp.bit_length() - 1 - P
    if k >= 0:
        m_lo = x_fp >> k
        m_hi = -((-x_fp) >> k)
    else:
        m_lo = x_fp << (-k)
        m_hi = m_lo
    if m_lo > (4 * ONE) // 3:
        k += 1
        m_lo >>= 1
        m_hi = -((-m_hi) >> 1)
    # Monotone t(m) = (m - 1)/(m + 1) in [-1/5, 1/7]
    t_lo = ((m_lo - ONE) << P) // (m_lo + ONE)
    t_hi = -((-(m_hi - ONE) << P) // (m_hi + ONE))
    if not (max(abs(t_lo), abs(t_hi)) <= (ONE // 4)):
        raise AssertionError("verification check failed")

    def atanh_bounds(t: int):
        t2_lo = (t * t) >> P
        t2_hi = -((-(t * t)) >> P)
        acc_lo = 0
        acc_hi = 0
        p_lo = t
        p_hi = t
        for j in range(24):
            d = 2 * j + 1
            acc_lo += p_lo // d
            acc_hi += -((-p_hi) // d)
            q1 = p_lo * t2_lo
            q2 = p_lo * t2_hi
            q3 = p_hi * t2_lo
            q4 = p_hi * t2_hi
            p_lo = min(q1, q2, q3, q4) >> P
            p_hi = -((-max(q1, q2, q3, q4)) >> P)
        return 2 * acc_lo - 8, 2 * acc_hi + 8

    alo = atanh_bounds(t_lo)[0]
    ahi = atanh_bounds(t_hi)[1]
    k_ln2_lo = k * LN2_IV[0] if k >= 0 else k * LN2_IV[1]
    k_ln2_hi = k * LN2_IV[1] if k >= 0 else k * LN2_IV[0]
    return (alo + k_ln2_lo, ahi + k_ln2_hi)


def iv_ln(a):
    return (ln_scalar_iv(a[0])[0], ln_scalar_iv(a[1])[1])


def iv_pow_pos(x, p):
    return iv_exp(iv_mul(p, iv_ln(x)))


def iv_hill(x, alpha, gamma):
    def h_pt(xpt):
        r = iv_div(alpha, (xpt, xpt))
        rp = iv_pow_pos(r, gamma)
        return iv_div(iv_int(1), iv_add(iv_int(1), rp))
    return (h_pt(x[0])[0], h_pt(x[1])[1])


def iv_f_one_minus_f(f):
    half = (ONE >> 1, ONE >> 1)
    qtr = (ONE >> 2, ONE >> 2)
    res = iv_sub(qtr, iv_sqr(iv_sub(f, half)))
    return (max(0, res[0]), min(ONE >> 2, res[1]))


def enclose_equilibrium(s):
    # Bisect in float, then certify strict opposite residual signs in 128-bit intervals
    af = s["a"][0] / ONE
    bf = s["b"][0] / ONE
    cf = s["c"][0] / ONE
    df = s["d"][0] / ONE
    ef = s["e"][0] / ONE
    alf = s["alpha"][0] / ONE
    gmf = s["gamma"][0] / ONE
    lo, hi = 1e-3, bf / ef
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        r = (mid / alf) ** gmf
        val = (ef + (af * df / cf) * (r / (1.0 + r))) * mid - bf
        if val < 0:
            lo = mid
        else:
            hi = mid
    import math
    mant, exp_g = math.frexp(0.5 * (lo + hi))
    g_center = int(mant * (1 << 53)) << (P - 53 + exp_g)
    adc = iv_div(iv_mul(s["a"], s["d"]), s["c"])

    def eq_res(gpt):
        fg = iv_hill((gpt, gpt), s["alpha"], s["gamma"])
        return iv_sub(iv_mul(iv_add(s["e"], iv_mul(adc, fg)), (gpt, gpt)), s["b"])

    rad = 1 << (P - 40)
    for _ in range(25):
        g_lo, g_hi = g_center - rad, g_center + rad
        if eq_res(g_lo)[1] < 0 and eq_res(g_hi)[0] > 0:
            break
        rad <<= 2
    else:
        raise AssertionError("failed to bracket equilibrium G_b")
    s["Gb"] = (g_lo, g_hi)
    s["fb"] = iv_hill(s["Gb"], s["alpha"], s["gamma"])
    s["Ib"] = iv_mul(iv_div(s["d"], s["c"]), s["fb"])
    s["p1_0"] = iv_div(s["b"], s["Gb"])


def certify_subject(spec, fault: int = 0):
    s = {k: iv_frac(*spec[k]) for k in ("a", "b", "c", "d", "e", "alpha", "gamma", "tau")}
    beta = iv_frac(*spec["beta"])
    if fault == 1:
        s["tau"] = iv_int(80)
    elif fault == 2:
        s["tau"] = iv_int(35)
    elif fault == 3:
        beta = iv_int(10)

    enclose_equilibrium(s)

    # Global M_1 over (-inf, +inf)
    uL = iv_int(-4)
    uR = iv_int(6)
    two_g_m1 = iv_sub(iv_mul(iv_int(2), s["gamma"]), iv_int(1))
    GL = iv_mul(s["Gb"], iv_exp(uL))
    fL = iv_hill(GL, s["alpha"], s["gamma"])
    dfL = iv_sub(s["fb"], fL)
    if not (dfL[0] > 0):
        raise AssertionError("verification check failed")
    R_left = iv_mul(
        iv_div(iv_mul(iv_mul(s["b"], s["d"]), iv_sqr(s["gamma"])), iv_mul(s["alpha"], dfL)),
        iv_pow_pos(iv_div(GL, s["alpha"]), two_g_m1),
    )

    GR = iv_mul(s["Gb"], iv_exp(uR))
    if not (GR[0] > s["alpha"][1]):
        raise AssertionError("verification check failed")
    fR = iv_hill(GR, s["alpha"], s["gamma"])
    dfR = iv_sub(fR, s["fb"])
    if not (dfR[0] > 0 and fR[0] > (ONE >> 1)):
        raise AssertionError("verification check failed")
    p2p_R = iv_mul(iv_mul(s["d"], s["gamma"]), iv_f_one_minus_f(fR))
    kappa_R = iv_div(iv_mul(s["d"], dfR), s["p1_0"])
    R_right = iv_div(iv_sqr(p2p_R), kappa_R)

    delta = iv_frac(1, 10000)
    u_cen = (-delta[1], delta[1])
    p1p_cen = iv_mul(s["p1_0"], iv_exp(iv_neg(u_cen)))
    f_cen = iv_hill(iv_mul(s["Gb"], iv_exp(u_cen)), s["alpha"], s["gamma"])
    p2p_cen = iv_mul(iv_mul(s["d"], s["gamma"]), iv_f_one_minus_f(f_cen))
    R_cen = iv_div(iv_sqr(p2p_cen), iv_div(p2p_cen, p1p_cen))

    M1_hi = max(R_left[1], R_right[1], R_cen[1])

    def check_sub(au_fp: int, bu_fp: int):
        nonlocal M1_hi
        p1a = iv_mul(s["p1_0"], iv_sub(iv_int(1), iv_exp((-au_fp, -au_fp))))
        p1b = iv_mul(s["p1_0"], iv_sub(iv_int(1), iv_exp((-bu_fp, -bu_fp))))
        p2a = iv_mul(s["d"], iv_sub(iv_hill(iv_mul(s["Gb"], iv_exp((au_fp, au_fp))), s["alpha"], s["gamma"]), s["fb"]))
        p2b = iv_mul(s["d"], iv_sub(iv_hill(iv_mul(s["Gb"], iv_exp((bu_fp, bu_fp))), s["alpha"], s["gamma"]), s["fb"]))
        p1_iv = (p1a[0], p1b[1])
        p2_iv = (p2a[0], p2b[1])
        if not (not (p1_iv[0] <= 0 <= p1_iv[1]) and not (p2_iv[0] <= 0 <= p2_iv[1])):
            raise AssertionError("verification check failed")
        kap = iv_div(p2_iv, p1_iv)
        if not (kap[0] > 0):
            raise AssertionError("verification check failed")
        f_sub = iv_hill(iv_mul(s["Gb"], iv_exp((au_fp, bu_fp))), s["alpha"], s["gamma"])
        p2p_sub = iv_mul(iv_mul(s["d"], s["gamma"]), iv_f_one_minus_f(f_sub))
        r_hi = iv_div(iv_sqr(p2p_sub), kap)[1]
        if r_hi > M1_hi:
            M1_hi = r_hi

    # Geometric grid on [1e-4, 0.5] and [-0.5, -1e-4] (ratio 1002/1000)
    cur = delta[1]
    u_geom = ONE >> 1
    while cur < u_geom:
        nxt = min(u_geom, (cur * 1002) // 1000)
        if nxt == cur:
            nxt = cur + 1
        check_sub(-nxt, -cur)
        check_sub(cur, nxt)
        cur = nxt

    # Uniform grid on [-4, -0.5] (2000 cells) and [0.5, 6] (3000 cells)
    for k in range(2000):
        a_u = uL[0] + ((-u_geom - uL[0]) * k) // 2000
        b_u = -u_geom if k == 1999 else (uL[0] + ((-u_geom - uL[0]) * (k + 1)) // 2000)
        check_sub(a_u, b_u)
    for k in range(3000):
        a_u = u_geom + ((uR[0] - u_geom) * k) // 3000
        b_u = uR[0] if k == 2999 else (u_geom + ((uR[0] - u_geom) * (k + 1)) // 3000)
        check_sub(a_u, b_u)

    M1_iv = (0, M1_hi)
    M2_iv = iv_sqr(iv_div(iv_mul(s["d"], s["gamma"]), iv_int(4)))

    def check_sylvester(tau_iv):
        s1 = iv_sub(iv_int(1), iv_mul(beta, M1_iv))
        delay_pen = iv_div(iv_mul(s["a"], iv_sqr(tau_iv)), iv_mul(iv_int(4), beta))
        c_eff = iv_sub(s["c"], delay_pen)
        dcert = iv_sub(iv_mul(c_eff, s1), iv_mul(iv_mul(s["a"], beta), M2_iv))
        ok = s1[0] > 0 and c_eff[0] > 0 and dcert[0] > 0
        return ok, s1, dcert

    ok_fit, s1_fit, dc_fit = check_sylvester(s["tau"])
    if fault != 0:
        return ok_fit, {}

    tau_max_iv = (0, iv_frac(*spec["tau_cert"])[1])
    ok_max, _, dc_max = check_sylvester(tau_max_iv)
    return (ok_fit and ok_max), {
        "Gb": [round(s["Gb"][0] / ONE, 10), round(s["Gb"][1] / ONE, 10)],
        "Ib": [round(s["Ib"][0] / ONE, 10), round(s["Ib"][1] / ONE, 10)],
        "M1_upper": round(M1_hi / ONE, 10),
        "minor1_1_minus_beta_M1_lo": round(s1_fit[0] / ONE, 8),
        "Delta_cert_at_fitted_tau_lo": round(dc_fit[0] / ONE, 8),
        "Delta_cert_at_max_tau_lo": round(dc_max[0] / ONE, 8),
    }


def main():
    t0 = time.time()
    subj7 = {
        "a": (369212, 1000000000), "b": (124217, 100000), "c": (18146, 100000),
        "d": (189992, 10000), "e": (10081, 10000000000), "alpha": (102628, 1000),
        "gamma": (331137, 100000), "tau": (101688, 10000),
        "beta": (756768, 1000000), "tau_cert": (2845, 100),
    }
    subj27 = {
        "a": (637576, 10000000000), "b": (246901, 1000000), "c": (9, 100),
        "d": (323333, 10000), "e": (5, 100000), "alpha": (160, 1),
        "gamma": (32, 10), "tau": (2125, 100),
        "beta": (942477, 1000000), "tau_cert": (5250, 100),
    }

    # Failing-first negative controls (3/3 must reject)
    for f in (1, 2, 3):
        ok_bad, _ = certify_subject(subj7, fault=f)
        if not (not ok_bad):
            raise AssertionError(f"negative control fault={f} unexpectedly passed")

    ok7, info7 = certify_subject(subj7, fault=0)
    ok27, info27 = certify_subject(subj27, fault=0)
    if not (ok7 and ok27):
        raise AssertionError("verification check failed")

    print(json.dumps({
        "certified_global_asymptotic_stability": True,
        "elapsed_sec": round(time.time() - t0, 3),
        "Subject_7": info7,
        "Subject_27": info27,
    }))


if __name__ == "__main__":
    main()
```
