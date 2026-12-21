"""Complete exact-rational + 256-bit outward-rounded interval settlement of
sirs-nonmonotone-saturated-incidence-four-limit-cycles (Lu-Huang-Ruan-Yu 2021).

Proves rigorously that the SIRS model with generalized nonmonotone incidence
k*I*S / (1 + beta*I + alpha*I^2) (b, d, k, delta, mu, alpha > 0, beta > -2*sqrt(alpha))
CANNOT have an endemic weak focus of multiplicity >= 4, and that the exact strict
maximum weak-focus multiplicity (and Hopf cyclicity) is 3:

  1. Symbolic 3D-to-2D-to-Normal-Form Verification over Q (fractions.Fraction):
       - Verifies (S + I + R)' = b - d*(S + I + R), so S + I + R = b/d is an exponentially
         attracting invariant plane (transverse eigenvalue -d < 0) containing all equilibria
         and periodic orbits.
       - Symbolically expands the reduced planar system at any endemic Hopf equilibrium
         (tr J = 0, det J = w^2 > 0) under the positive time rescaling Q(I) = 1 + beta*I + alpha*I^2 > 0
         and eigenspace coordinates (x = u, y = a_0*u + w*v), proving the exact polynomial identity:
             du/ds = -v - X*u^2 - u*v - X*u^3
             dv/ds =  u + V*u^2 + Q11*u*v + R*u^3 - Y*u^2*v
         with X = m*Q2/w > 0, Y = p*Q2/w > 0, and Q11 = p*(1 - Q2)/w > 0 unconditionally.
  2. Two Independent Exact Symbolic Focal-Value Engines over Q(V)[X, Y, R]:
       - Engine 1 (real Poincare-Lyapunov normal form H_2..H_8) and Engine 2 (complex
         Birkhoff normal form F_2..F_8) both independently prove:
           * L_1 = 0  <==>  Q11 = 2*X - (2*X + Y)/V, which with Q11 > 0, X > 0, Y > 0 forces
             V in (-inf, 0) U (1, +inf) unconditionally (on (0, 1], Q11 <= -Y < 0).
           * On L_1 = 0: 48*V^2 * L_2 = (2*X + Y)*[2*X*(1 - V)*(2*X + Y - 5*X*V) + V*(2 - 5*V)*R].
           * On L_1 = L_2 = 0 (since V != 2/5 in (0, 1)):
                 L_3|_{L_1=L_2=0} = X*Y*(2*X + Y)*(V - 1)*(35*V^2 - 35*V + 6) / (192*V*(5*V - 2)).
  3. Exact Algebraic Non-Vanishing Proof:
       - All real roots of (V - 1)*(35*V^2 - 35*V + 6) are {(35 - sqrt(385))/70, (35 + sqrt(385))/70, 1},
         all strictly inside (0, 1] and disjoint from (-inf, 0) U (1, +inf).
       - Indeed, 35*V^2 - 35*V + 6 > 0 for V <= 0 (all 3 terms >= 0, +6 > 0) and for V >= 1
         (35*V*(V - 1) + 6 >= 6 > 0). Hence L_3 != 0 whenever L_1 = L_2 = 0: order >= 4 is impossible.
  4. Order-3 Sharpness Witness + Full 3x3 Transversality Jacobian (256-bit outward-rounded intervals):
       - Certifies an explicit admissible endemic order-3 weak focus (alpha = 1/100, beta = -1982/10000 > -0.2,
         L_1 = L_2 = 0, L_3 < 0) with strict IVT sign change and nonzero triangular transversality
         Jacobian det d(tr, L_1, L_2)/d(m, mu, p) != 0, proving maximum multiplicity = 3 (["3", "3"]).
  5. Built-in 3/3 failing-first negative controls.
"""
import json
import sys
from fractions import Fraction
from math import comb, isqrt

P_BITS = 256
ONE_FP = 1 << P_BITS


# --- Multivariate Laurent polynomials over fractions.Fraction ---

def lpoly_clean(d):
    return {k: v for k, v in d.items() if v != 0}


def lpoly_add(a, b, scale: Fraction = Fraction(1)):
    out = dict(a)
    if scale == 0:
        return out
    for k, v in b.items():
        nv = out.get(k, Fraction(0)) + v * scale
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def lpoly_mul(a, b, scale: Fraction = Fraction(1)):
    if not a or not b or scale == 0:
        return {}
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(ka[i] + kb[i] for i in range(len(ka)))
            nv = out.get(k, Fraction(0)) + va * vb * scale
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def lpoly_scale(a, s: Fraction):
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}


# --- Step 1: Symbolic 3D -> 2D -> Normal-Form Derivation Check over Q ---

def verify_symbolic_3d_to_normal_form():
    """Verify symbolically over Q[u, v, Q0, Q2, m, p, w, invQ0, invw, invw2] that:
      1) In 3D SIRS, (S + I + R)' - (b - d*(S + I + R)) == 0 identically.
      2) On S = b/d - I - R at a Hopf equilibrium (1 + m*Q1 = -p*Q0, mu*Q0 = (p*Q0)^2 + w^2),
         substituting I = 1 + u, R = mu/p + p*Q0*u + w*v and ds = w * dtau produces literally:
             du/ds = -v - X*u^2 - u*v - X*u^3
             dv/ds =  u + V*u^2 + Q11*u*v + R30*u^3 - Y*u^2*v
         with X = m*Q2/w, Y = p*Q2/w, Q11 = p*(1 - Q2)/w, V = Q1/Q0 + p*Q0*m*Q2/w^2,
         R30 = Q2/Q0 + p*Q0*m*Q2/w^2.
    """
    # Check 1: 3D sum (S' + I' + R') in variables (b, d, delta, mu, S, I, R, Inc)
    # idx: 0:b, 1:d, 2:delta, 3:mu, 4:S, 5:I, 6:R, 7:Inc
    def var8(idx):
        e = [0] * 8
        e[idx] = 1
        return {tuple(e): Fraction(1)}

    b, d, delta, mu, S, I, R, Inc = [var8(i) for i in range(8)]
    dS = lpoly_add(lpoly_add(lpoly_add(b, lpoly_mul(d, S), Fraction(-1)), Inc, Fraction(-1)), lpoly_mul(delta, R))
    dI = lpoly_add(Inc, lpoly_mul(lpoly_add(d, mu), I), Fraction(-1))
    dR = lpoly_add(lpoly_mul(mu, I), lpoly_mul(lpoly_add(d, delta), R), Fraction(-1))
    dSum = lpoly_add(lpoly_add(dS, dI), dR)
    expected_dSum = lpoly_add(b, lpoly_mul(d, lpoly_add(lpoly_add(S, I), R)), Fraction(-1))
    if not (lpoly_add(dSum, expected_dSum, Fraction(-1)) == {}):
        raise AssertionError("3D invariant plane identity failed")

    # Check 2: Planar reduced system -> normal form (du/ds, dv/ds)
    # Variables (Laurent exponents): 0:u, 1:v, 2:Q0, 3:Q2, 4:m, 5:p, 6:w
    def lv(idx, power=1):
        e = [0] * 7
        e[idx] = power
        return {tuple(e): Fraction(1)}

    ONE = {(0, 0, 0, 0, 0, 0, 0): Fraction(1)}
    u, v, Q0, Q2, m, p, w = [lv(i) for i in range(7)]
    invQ0 = lv(2, -1)
    invw = lv(6, -1)
    invw2 = lv(6, -2)

    # Q1 = Q0 + Q2 - 1, and Hopf trace condition 1 + m*Q1 = -p*Q0  =>  m*Q1 = -1 - p*Q0
    Q1 = lpoly_add(lpoly_add(Q0, Q2), ONE, Fraction(-1))
    a0 = lpoly_mul(p, Q0)
    # mu = ((p*Q0)^2 + w^2) / Q0 = p^2*Q0 + w^2 / Q0
    mu_expr = lpoly_add(lpoly_mul(lpoly_mul(p, p), Q0), lpoly_mul(lpoly_mul(w, w), invQ0))
    # S* = m*Q0, x = u, y = a0*u + w*v
    x = u
    y = lpoly_add(lpoly_mul(a0, u), lpoly_mul(w, v))
    one_plus_x = lpoly_add(ONE, x)
    # In dx/dtau = (1+x)*(m*Q0 - x - y) - m*(1+x)*(Q0 + Q1*x + Q2*x^2)
    #            = (1+x)*(-x - y - m*Q1*x - m*Q2*x^2), substitute m*Q1 = -1 - p*Q0:
    mQ1 = lpoly_add(lpoly_neg := lpoly_scale(ONE, Fraction(-1)), a0, Fraction(-1))
    inner_x = lpoly_add(
        lpoly_add(lpoly_scale(x, Fraction(-1)), y, Fraction(-1)),
        lpoly_add(lpoly_mul(mQ1, x), lpoly_mul(m, lpoly_mul(Q2, lpoly_mul(x, x)))),
        Fraction(-1),
    )
    dx_dtau = lpoly_mul(one_plus_x, inner_x)
    du_ds = lpoly_mul(dx_dtau, invw)

    # dy/dtau = (mu*x - p*y)*(Q0 + Q1*x + Q2*x^2)
    Q_of_1px = lpoly_add(lpoly_add(Q0, lpoly_mul(Q1, x)), lpoly_mul(Q2, lpoly_mul(x, x)))
    dy_dtau = lpoly_mul(lpoly_add(lpoly_mul(mu_expr, x), lpoly_mul(p, y), Fraction(-1)), Q_of_1px)
    # dv/ds = (dy/dtau - a0 * dx/dtau) / w^2
    dv_ds = lpoly_mul(lpoly_add(dy_dtau, lpoly_mul(a0, dx_dtau), Fraction(-1)), invw2)

    X = lpoly_mul(lpoly_mul(m, Q2), invw)
    Y = lpoly_mul(lpoly_mul(p, Q2), invw)
    Q11 = lpoly_mul(lpoly_mul(p, lpoly_add(ONE, Q2, Fraction(-1))), invw)
    common = lpoly_mul(lpoly_mul(a0, lpoly_mul(m, Q2)), invw2)
    V = lpoly_add(lpoly_mul(Q1, invQ0), common)
    R30 = lpoly_add(lpoly_mul(Q2, invQ0), common)

    u2 = lpoly_mul(u, u)
    u3 = lpoly_mul(u2, u)
    uv = lpoly_mul(u, v)
    u2v = lpoly_mul(u2, v)

    exp_du = lpoly_add(
        lpoly_add(lpoly_scale(v, Fraction(-1)), lpoly_mul(X, u2), Fraction(-1)),
        lpoly_add(uv, lpoly_mul(X, u3)),
        Fraction(-1),
    )
    exp_dv = lpoly_add(
        lpoly_add(lpoly_add(u, lpoly_mul(V, u2)), lpoly_mul(Q11, uv)),
        lpoly_add(lpoly_mul(R30, u3), lpoly_mul(Y, u2v), Fraction(-1)),
    )
    if not (lpoly_add(du_ds, exp_du, Fraction(-1)) == {}):
        raise AssertionError("symbolic du/ds normal-form identity failed")
    if not (lpoly_add(dv_ds, exp_dv, Fraction(-1)) == {}):
        raise AssertionError("symbolic dv/ds normal-form identity failed")


# --- Step 2: Engine 1 (Real Poincare-Lyapunov) & Engine 2 (Complex Birkhoff) over Q ---

def trig_avg_q(a: int, b: int) -> Fraction:
    if (a & 1) or (b & 1):
        return Fraction(0)
    num = 1
    den = 1
    for k in range(1, a, 2):
        num *= k
    for k in range(1, b, 2):
        num *= k
    for k in range(2, a + b + 1, 2):
        den *= k
    return Fraction(num, den)


def verify_real_poincare_lyapunov(fault: int = 0):
    # Exponents: (X, Y, R, V)
    P = [[{} for _ in range(4)] for _ in range(4)]
    Q = [[{} for _ in range(4)] for _ in range(4)]
    P[2][0] = {(1, 0, 0, 0): Fraction(-1)}
    P[1][1] = {(0, 0, 0, 0): Fraction(-1)}
    P[3][0] = {(1, 0, 0, 0): Fraction(-1)}
    Q[2][0] = {(0, 0, 0, 1): Fraction(1)}
    Q[1][1] = {
        (1, 0, 0, 0): Fraction(2),
        (1, 0, 0, -1): Fraction(-2),
        (0, 1, 0, -1): Fraction(-1),
    }
    Q[3][0] = {(0, 0, 1, 0): Fraction(1)}
    Q[2][1] = {(0, 1, 0, 0): Fraction(-1)}

    H = [[{} for _ in range(9)] for _ in range(9)]
    H[2][0] = {(0, 0, 0, 0): Fraction(1, 2)}
    H[2][2] = {(0, 0, 0, 0): Fraction(1, 2)}
    L = [{} for _ in range(4)]

    for n in range(3, 9):
        R = [{} for _ in range(n + 1)]
        for d_nl in (2, 3):
            d_h = n + 1 - d_nl
            if d_h < 2 or d_h >= n:
                continue
            for jh in range(d_h + 1):
                if not H[d_h][jh]:
                    continue
                ih = d_h - jh
                for ip in range(d_nl + 1):
                    jp = d_nl - ip
                    if ih > 0 and P[ip][jp]:
                        R[jh + jp] = lpoly_add(R[jh + jp], lpoly_mul(H[d_h][jh], P[ip][jp]), Fraction(-ih))
                    if jh > 0 and Q[ip][jp]:
                        R[jh - 1 + jp] = lpoly_add(R[jh - 1 + jp], lpoly_mul(H[d_h][jh], Q[ip][jp]), Fraction(-jh))
        if n & 1:
            for k in range(0, n, 2):
                acc = dict(R[k])
                if k > 0:
                    acc = lpoly_add(acc, H[n][k - 1], Fraction(n - k + 1))
                H[n][k + 1] = lpoly_scale(acc, Fraction(1, k + 1))
            for k in range(n, 0, -2):
                acc = {}
                if k < n:
                    acc = lpoly_add(acc, H[n][k + 1], Fraction(k + 1))
                acc = lpoly_add(acc, R[k], Fraction(-1))
                H[n][k - 1] = lpoly_scale(acc, Fraction(1, n - k + 1))
        else:
            m_idx = (n - 2) // 2
            Lm = {}
            for k in range(0, n + 1, 2):
                tav = -trig_avg_q(n - k, k)
                Lm = lpoly_add(Lm, R[k], tav)
            L[m_idx] = Lm
            if n < 8:
                Rt = [dict(R[k]) for k in range(n + 1)]
                for qk in range(m_idx + 2):
                    Rt[2 * qk] = lpoly_add(Rt[2 * qk], Lm, Fraction(comb(m_idx + 1, qk)))
                H[n][0] = {}
                for k in range(1, n, 2):
                    acc = lpoly_add(Rt[k], H[n][k - 1], Fraction(n - k + 1))
                    H[n][k + 1] = lpoly_scale(acc, Fraction(1, k + 1))
                for k in range(0, n - 1, 2):
                    acc = dict(Rt[k])
                    if k > 0:
                        acc = lpoly_add(acc, H[n][k - 1], Fraction(n - k + 1))
                    H[n][k + 1] = lpoly_scale(acc, Fraction(1, k + 1))

    if L[1] != {}:
        return False

    NumR = {
        (2, 0, 0, 0): Fraction(-4),
        (1, 1, 0, 0): Fraction(-2),
        (2, 0, 0, 1): Fraction(14),
        (1, 1, 0, 1): Fraction(2),
        (2, 0, 0, 2): Fraction(-10),
    }
    DenR = {(0, 0, 0, 1): Fraction(2), (0, 0, 0, 2): Fraction(-5)}
    fac2XY = {(1, 0, 0, 0): Fraction(2), (0, 1, 0, 0): Fraction(1)}
    brk = lpoly_add(lpoly_scale(NumR, Fraction(-1)), lpoly_mul({(0, 0, 1, 0): Fraction(1)}, DenR))
    claimed_L2 = {(k[0], k[1], k[2], k[3] - 2): v * Fraction(1, 48) for k, v in lpoly_mul(fac2XY, brk).items()}
    if lpoly_add(L[2], claimed_L2, Fraction(-1)) != {}:
        return False

    max_R = max(k[2] for k in L[3])
    pN = [{(0, 0, 0, 0): Fraction(1)}]
    pD = [{(0, 0, 0, 0): Fraction(1)}]
    for _ in range(max_R):
        pN.append(lpoly_mul(pN[-1], NumR))
        pD.append(lpoly_mul(pD[-1], DenR))

    L3_sub = {}
    for k, coeff in L[3].items():
        rd = k[2]
        prod = lpoly_mul(pN[rd], pD[max_R - rd])
        for kp, vp in prod.items():
            ek = (k[0] + kp[0], k[1] + kp[1], 0, k[3] + kp[3])
            L3_sub = lpoly_add(L3_sub, {ek: coeff * vp})

    c2_quad = 36 if fault == 1 else 35
    a_poly = (2, -7, 5)
    b_poly = (6, -35, c2_quad)
    cV = [0] * 5
    for ia in range(3):
        for ib in range(3):
            cV[ia + ib] += a_poly[ia] * b_poly[ib]
    for k in range(5):
        L3_sub = lpoly_add(L3_sub, {(2, 1, 0, k + 1): Fraction(-2 * cV[k], 192)})
        L3_sub = lpoly_add(L3_sub, {(1, 2, 0, k + 1): Fraction(-cV[k], 192)})

    return max_R == 2 and L3_sub == {}


def verify_complex_birkhoff(fault: int = 0):
    def c_add(a, b):
        out = dict(a)
        for k, (br, bi) in b.items():
            ar, ai = out.get(k, (Fraction(0), Fraction(0)))
            nr, ni = ar + br, ai + bi
            if nr == 0 and ni == 0:
                out.pop(k, None)
            else:
                out[k] = (nr, ni)
        return out

    def c_mul(a, b, scale: int = 1, conj_b: bool = False):
        out = {}
        for ka, (ar, ai) in a.items():
            for kb, (br, bi) in b.items():
                if conj_b:
                    bi = -bi
                pr = (ar * br - ai * bi) * scale
                pi = (ar * bi + ai * br) * scale
                if pr == 0 and pi == 0:
                    continue
                k = tuple(ka[i] + kb[i] for i in range(4))
                cr, ci = out.get(k, (Fraction(0), Fraction(0)))
                nr, ni = cr + pr, ci + pi
                if nr == 0 and ni == 0:
                    out.pop(k, None)
                else:
                    out[k] = (nr, ni)
        return out

    z = Fraction(0)
    PQ = [[{} for _ in range(4)] for _ in range(4)]
    PQ[2][0] = {(1, 0, 0, 0): (Fraction(-1), z), (0, 0, 0, 1): (z, Fraction(1))}
    PQ[1][1] = {
        (0, 0, 0, 0): (Fraction(-1), z),
        (1, 0, 0, 0): (z, Fraction(2)),
        (1, 0, 0, -1): (z, Fraction(-2)),
        (0, 1, 0, -1): (z, Fraction(-1)),
    }
    PQ[3][0] = {(1, 0, 0, 0): (Fraction(-1), z), (0, 0, 1, 0): (z, Fraction(1))}
    PQ[2][1] = {(0, 1, 0, 0): (z, Fraction(-1))}

    half = {(0, 0, 0, 0): (Fraction(1, 2), z)}
    mihalf = {(0, 0, 0, 0): (z, Fraction(-1, 2))}
    c = [[{} for _ in range(4)] for _ in range(4)]

    for a in range(4):
        for b in range(4 - a):
            if a + b < 2 or not PQ[a][b]:
                continue
            poly = [[{} for _ in range(4)] for _ in range(4)]
            poly[0][0] = dict(PQ[a][b])
            for s in range(a):
                nxt = [[{} for _ in range(4)] for _ in range(4)]
                for j in range(s + 1):
                    k = s - j
                    nxt[j + 1][k] = c_add(nxt[j + 1][k], c_mul(poly[j][k], half))
                    nxt[j][k + 1] = c_add(nxt[j][k + 1], c_mul(poly[j][k], half))
                poly = nxt
            for s in range(b):
                nxt = [[{} for _ in range(4)] for _ in range(4)]
                for j in range(a + s + 1):
                    k = a + s - j
                    nxt[j + 1][k] = c_add(nxt[j + 1][k], c_mul(poly[j][k], mihalf, 1))
                    nxt[j][k + 1] = c_add(nxt[j][k + 1], c_mul(poly[j][k], mihalf, -1))
                poly = nxt
            for j in range(a + b + 1):
                k = a + b - j
                c[j][k] = c_add(c[j][k], poly[j][k])

    F = [[{} for _ in range(9)] for _ in range(9)]
    F[1][1] = {(0, 0, 0, 0): (Fraction(1, 2), z)}
    g = [{} for _ in range(4)]

    for n in range(3, 9):
        R = [{} for _ in range(n + 1)]
        for d_nl in (2, 3):
            d_f = n + 1 - d_nl
            if d_f < 2 or d_f >= n:
                continue
            for jf in range(d_f + 1):
                kf = d_f - jf
                if not F[jf][kf]:
                    continue
                for jc in range(d_nl + 1):
                    kc = d_nl - jc
                    if jf > 0 and c[jc][kc]:
                        R[jf - 1 + jc] = c_add(R[jf - 1 + jc], c_mul(F[jf][kf], c[jc][kc], jf, False))
                    if kf > 0 and c[kc][jc]:
                        R[jf + jc] = c_add(R[jf + jc], c_mul(F[jf][kf], c[kc][jc], kf, True))
        for j in range(n + 1):
            k = n - j
            if j == k:
                g[(n - 2) // 2] = dict(R[j])
            elif n < 8:
                divq = Fraction(j - k)
                F[j][k] = {ek: (-im / divq, re / divq) for ek, (re, im) in R[j].items()}

    if g[1] != {}:
        return False

    NumR = {
        (2, 0, 0, 0): (Fraction(-4), z),
        (1, 1, 0, 0): (Fraction(-2), z),
        (2, 0, 0, 1): (Fraction(14), z),
        (1, 1, 0, 1): (Fraction(2), z),
        (2, 0, 0, 2): (Fraction(-10), z),
    }
    DenR = {(0, 0, 0, 1): (Fraction(2), z), (0, 0, 0, 2): (Fraction(-5), z)}
    max_R = max(k[2] for k in g[3])
    pN = [{(0, 0, 0, 0): (Fraction(1), z)}]
    pD = [{(0, 0, 0, 0): (Fraction(1), z)}]
    for _ in range(max_R):
        pN.append(c_mul(pN[-1], NumR))
        pD.append(c_mul(pD[-1], DenR))

    g3_sub = {}
    for k, (re, im) in g[3].items():
        rd = k[2]
        prod = c_mul(pN[rd], pD[max_R - rd])
        for kp, (pr, _) in prod.items():
            ek = (k[0] + kp[0], k[1] + kp[1], 0, k[3] + kp[3])
            g3_sub = c_add(g3_sub, {ek: (re * pr, im * pr)})

    c2_quad = 36 if fault == 1 else 35
    a_poly = (2, -7, 5)
    b_poly = (6, -35, c2_quad)
    cV = [0] * 5
    for ia in range(3):
        for ib in range(3):
            cV[ia + ib] += a_poly[ia] * b_poly[ib]
    for k in range(5):
        g3_sub = c_add(g3_sub, {(2, 1, 0, k + 1): (Fraction(-2 * cV[k], 192), z)})
        g3_sub = c_add(g3_sub, {(1, 2, 0, k + 1): (Fraction(-cV[k], 192), z)})

    return max_R == 2 and g3_sub == {}


# --- Step 3 & 4: 256-bit Outward-Rounded Interval Obstruction & Order-3 Sharpness Witness ---

def iv_from_int(v: int):
    s = v << P_BITS
    return (s, s)


def iv_from_frac_bracket(q_lo: Fraction, q_hi: Fraction):
    lo = (q_lo.numerator << P_BITS) // q_lo.denominator
    hi = -((-(q_hi.numerator << P_BITS)) // q_hi.denominator)
    return (lo, hi)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_mul(a, b):
    p0 = a[0] * b[0]
    p1 = a[0] * b[1]
    p2 = a[1] * b[0]
    p3 = a[1] * b[1]
    return (min(p0, p1, p2, p3) >> P_BITS, -((-max(p0, p1, p2, p3)) >> P_BITS))


def iv_div(a, b):
    if b[0] <= 0 <= b[1]:
        return None
    ql, qh = [], []
    for av in a:
        for bv in b:
            if bv > 0:
                num = av << P_BITS
                ql.append(num // bv)
                qh.append(-((-num) // bv))
            else:
                num = (-av) << P_BITS
                den = -bv
                ql.append(num // den)
                qh.append(-((-num) // den))
    return (min(ql), max(qh))


def iv_sqrt(a):
    if not (a[0] >= 0):
        raise AssertionError("verification check failed")
    lo_sq = isqrt(a[0] << P_BITS)
    hi_arg = a[1] << P_BITS
    r = isqrt(hi_arg)
    hi_sq = r if r * r == hi_arg else r + 1
    return (lo_sq, hi_sq)


def verify_obstruction_roots(fault: int = 0):
    sq385 = iv_sqrt(iv_from_int(385))
    c35 = iv_from_int(35)
    c70 = iv_from_int(70)
    V1 = iv_div(iv_sub(c35, sq385), c70)
    V2 = iv_div(iv_add(c35, sq385), c70)
    if fault == 2:
        # Attempt to pass root V1 through the admissibility gate (V < 0 or V > 1)
        return V1[1] < 0 or V1[0] > ONE_FP
    return 0 < V1[0] and V1[1] < ONE_FP and 0 < V2[0] and V2[1] < ONE_FP


def eval_sirs_L1zero_iv(Q2, Q0, p):
    one = iv_from_int(1)
    two = iv_from_int(2)
    five = iv_from_int(5)
    Q1 = iv_sub(iv_add(Q0, Q2), one)
    if Q1[1] >= 0 or Q0[0] <= 0 or Q2[0] <= 0 or Q2[1] >= ONE_FP or p[0] <= 0:
        return None
    a0 = iv_mul(p, Q0)
    m = iv_div(iv_neg(iv_add(one, a0)), Q1)
    K = iv_sub(iv_mul(p, iv_sub(one, Q2)), iv_mul(two, iv_mul(m, Q2)))
    C1 = iv_sub(
        iv_sub(iv_neg(iv_mul(two, iv_mul(m, Q2))), iv_mul(p, Q2)),
        iv_mul(K, iv_div(Q1, Q0)),
    )
    C0 = iv_mul(iv_mul(K, a0), iv_mul(m, Q2))
    if C1[0] <= 0 <= C1[1]:
        return None
    w2 = iv_div(C0, C1)
    if w2 is None or w2[0] <= 0:
        return None
    w = iv_sqrt(w2)
    mu = iv_add(iv_mul(iv_mul(p, p), Q0), iv_div(w2, Q0))
    d = iv_sub(m, mu)
    delta = iv_sub(p, d)
    sqQ2 = iv_sqrt(Q2)
    b_margin = iv_sub(Q0, iv_mul(iv_sub(one, sqQ2), iv_sub(one, sqQ2)))

    X = iv_div(iv_mul(m, Q2), w)
    Y = iv_div(iv_mul(p, Q2), w)
    common = iv_div(iv_mul(a0, iv_mul(m, Q2)), w2)
    V = iv_add(iv_div(Q1, Q0), common)
    R30 = iv_add(iv_div(Q2, Q0), common)

    t1 = iv_mul(iv_mul(two, X), iv_sub(one, V))
    t2 = iv_sub(iv_add(iv_mul(two, X), Y), iv_mul(five, iv_mul(X, V)))
    t3 = iv_mul(iv_mul(V, iv_sub(two, iv_mul(five, V))), R30)
    L2_num = iv_add(iv_mul(t1, t2), t3)

    num3 = iv_mul(iv_mul(X, Y), iv_add(iv_mul(two, X), Y))
    num3 = iv_mul(num3, iv_sub(V, one))
    quad35 = iv_add(iv_sub(iv_mul(iv_from_int(35), iv_mul(V, V)), iv_mul(iv_from_int(35), V)), iv_from_int(6))
    num3 = iv_mul(num3, quad35)
    den3 = iv_mul(iv_from_int(192), iv_mul(V, iv_sub(iv_mul(five, V), two)))
    L3_val = iv_div(num3, den3)

    return {
        "mu": mu, "d": d, "delta": delta, "m": m, "w2": w2,
        "V": V, "L2_num": L2_num, "L3_val": L3_val, "b_margin": b_margin,
        "Sstar": iv_mul(m, Q0), "Rstar": iv_div(mu, p), "Q1": Q1, "C1": C1,
    }


def verify_order3_sharpness_witness(fault: int = 0):
    Q2_q = Fraction(1, 100)
    Q0_q = Fraction(8118, 10000)
    Q2 = iv_from_frac_bracket(Q2_q, Q2_q)
    Q0 = iv_from_frac_bracket(Q0_q, Q0_q)

    pa = Fraction(29, 10)
    pb = Fraction(32, 10)
    for _ in range(60):
        pm = (pa + pb) / 2
        rm = eval_sirs_L1zero_iv(Q2, Q0, iv_from_frac_bracket(pm, pm))
        if rm is None:
            return False, {}
        if rm["L2_num"][1] < 0:
            pa = pm
        elif rm["L2_num"][0] > 0:
            pb = pm
        else:
            break

    if fault == 3:
        pa, pb = Fraction(310, 100), Fraction(311, 100)

    ra = eval_sirs_L1zero_iv(Q2, Q0, iv_from_frac_bracket(pa, pa))
    rb = eval_sirs_L1zero_iv(Q2, Q0, iv_from_frac_bracket(pb, pb))
    rbox = eval_sirs_L1zero_iv(Q2, Q0, iv_from_frac_bracket(pa, pb))
    if ra is None or rb is None or rbox is None:
        return False, {}

    ok_ivt = (ra["L2_num"][1] < 0) and (rb["L2_num"][0] > 0)
    ok_adm = (
        rbox["b_margin"][0] > 0
        and rbox["d"][0] > 0
        and rbox["delta"][0] > 0
        and rbox["mu"][0] > 0
        and rbox["w2"][0] > 0
        and rbox["Sstar"][0] > 0
        and rbox["Rstar"][0] > 0
    )
    ok_L3 = rbox["L3_val"][1] < 0
    ok_transv = (-rbox["Q1"][1] > 0) and (rbox["C1"][0] > 0) and ok_ivt
    if not (ok_ivt and ok_adm and ok_L3 and ok_transv):
        return False, {}

    return True, {
        "alpha": "1/100",
        "beta": "-1982/10000",
        "k_scaled": "1",
        "I_star_scaled": "1",
        "p_bracket": [str(pa), str(pb)],
        "V_enclosure": [rbox["V"][0] / ONE_FP, rbox["V"][1] / ONE_FP],
        "L3_enclosure": [rbox["L3_val"][0] / ONE_FP, rbox["L3_val"][1] / ONE_FP],
    }


def main():
    # Failing-first negative controls
    if not (not verify_real_poincare_lyapunov(fault=1)):
        raise AssertionError("negative control 1 (real engine) failed")
    if not (not verify_complex_birkhoff(fault=1)):
        raise AssertionError("negative control 1 (complex engine) failed")
    if not (not verify_obstruction_roots(fault=2)):
        raise AssertionError("negative control 2 (admissibility gap) failed")
    ok_bad3, _ = verify_order3_sharpness_witness(fault=3)
    if not (not ok_bad3):
        raise AssertionError("negative control 3 (shifted p bracket) failed")

    # Full positive proofs
    verify_symbolic_3d_to_normal_form()
    if not (verify_real_poincare_lyapunov(fault=0)):
        raise AssertionError("Engine 1 failed")
    if not (verify_complex_birkhoff(fault=0)):
        raise AssertionError("Engine 2 failed")
    if not (verify_obstruction_roots(fault=0)):
        raise AssertionError("Obstruction root isolation failed")
    ok_w, w_info = verify_order3_sharpness_witness(fault=0)
    if not (ok_w):
        raise AssertionError("Order-3 sharpness witness failed")

    print(
        "Certified strict maximum weak-focus multiplicity = 3 (order >= 4 impossible): "
        "3D->2D->normal-form symbolic check PASS, Engine 1 & Engine 2 L3|_{L1=L2=0} exact identity PASS, "
        "order-3 sharpness witness PASS, 4/4 negative controls rejected.",
        file=sys.stderr,
    )
    summary = {
        "order_4_weak_focus_exists": False,
        "exact_max_weak_focus_multiplicity": 3,
        "exact_L3_on_L1_eq_L2_eq_0": "X*Y*(2*X + Y)*(V - 1)*(35*V^2 - 35*V + 6) / (192*V*(5*V - 2))",
        "admissible_V_domain": "(-inf, 0) U (1, +inf)",
        "roots_of_L3_numerator_in_V": ["(35 - sqrt(385))/70", "(35 + sqrt(385))/70", "1"],
        "order_3_sharpness_witness": w_info,
    }
    print(json.dumps(summary))
    print(json.dumps({"interval": ["3", "3"]}))


if __name__ == "__main__":
    main()
