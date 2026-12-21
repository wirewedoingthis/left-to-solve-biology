"""Exact rational Sturm + 256-bit outward-rounded integer-interval certifier for
n-site sequential distributive phosphorylation multistationarity (2n - 1 steady states).

Settles the primary open question (n = 5 -> 9 nondegenerate positive steady states, matching
the Wang-Sontag upper bound 2n - 1 = 9) and additionally certifies n = 6 -> 11 nondegenerate
positive steady states (matching 2n - 1 = 11), using only the Python 3 standard library:
  1. Exact rational (fractions.Fraction) positivity check on all 6n mass-action rate constants
     and 3 conservation totals (E_tot, F_tot, S_tot).
  2. Exact Wang-Sontag / Flockerzi rational steady-state elimination to the degree-(2n+1)
     univariate polynomial P(u) in u = E / F over Q, followed by exact Sturm-sequence root
     isolation into disjoint positive rational brackets [u_lo, u_hi] of relative width < 2^-100.
  3. Independent 256-bit outward-rounded fixed-point interval verification on every isolated
     bracket directly against the unreduced (3n + 3)-species mass-action ODEs:
       - strict positivity of all 3n + 3 concentrations (E, F, S_0..S_n, ES_0..ES_{n-1}, FS_1..FS_n),
       - zero enclosure of all 3n + 3 mass-action ODE right-hand sides and all 3 conservation residuals,
       - nonvanishing determinant (0 not in det_iv) of the full (3n + 3) x (3n + 3) compatibility-class
         Jacobian via outward-rounded interval Gaussian elimination.
  4. Built-in failing-first negative controls (wrong S_tot, non-positive rate constant, singular Jacobian).
"""
import json
import sys
from fractions import Fraction

P_BITS = 256
ONE_FP = 1 << P_BITS


# --- Exact 256-bit outward-rounded fixed-point interval arithmetic [lo / 2^256, hi / 2^256] ---

def iv_from_int(v: int):
    s = v << P_BITS
    return (s, s)


def iv_from_frac(q: Fraction):
    num = q.numerator << P_BITS
    den = q.denominator
    lo = num // den
    hi = -((-num) // den)
    return (lo, hi)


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
    mn = min(p0, p1, p2, p3)
    mx = max(p0, p1, p2, p3)
    return (mn >> P_BITS, -((-mx) >> P_BITS))


def iv_contains_zero(a) -> bool:
    return a[0] <= 0 <= a[1]


def iv_strictly_pos(a) -> bool:
    return a[0] > 0


def iv_div(a, b):
    if iv_contains_zero(b):
        return None
    q_los = []
    q_his = []
    for av in a:
        for bv in b:
            if bv > 0:
                num = av << P_BITS
                q_los.append(num // bv)
                q_his.append(-((-num) // bv))
            else:
                num = (-av) << P_BITS
                den = -bv
                q_los.append(num // den)
                q_his.append(-((-num) // den))
    return (min(q_los), max(q_his))


def iv_to_float_pair(a):
    return (a[0] / ONE_FP, a[1] / ONE_FP)


# --- Exact univariate polynomial & Sturm sequence over fractions.Fraction ---

def poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_norm_pos(p):
    p = poly_trim(p)
    if not p:
        return []
    sc = abs(p[-1])
    return [c / sc for c in p]


def poly_deriv(p):
    p = poly_trim(p)
    if len(p) <= 1:
        return []
    return poly_trim([p[i] * i for i in range(1, len(p))])


def poly_rem(a, b):
    r = poly_trim(a)
    b = poly_trim(b)
    db = len(b) - 1
    lb = b[-1]
    while len(r) - 1 >= db and r:
        sh = len(r) - 1 - db
        fac = r[-1] / lb
        for i in range(db + 1):
            r[i + sh] -= fac * b[i]
        r = poly_trim(r)
    return r


def poly_eval_sgn(p, x: Fraction) -> int:
    if not p:
        return 0
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return 1 if acc > 0 else (-1 if acc < 0 else 0)


def sturm_build(P):
    p0 = poly_norm_pos(P)
    p1 = poly_norm_pos(poly_deriv(p0))
    seq = [p0, p1]
    while len(seq[-1]) > 1:
        rem = poly_rem(seq[-2], seq[-1])
        if not rem:
            break
        neg_rem = poly_norm_pos([-c for c in rem])
        seq.append(neg_rem)
    sqfree = (len(seq[-1]) == 1)
    return seq, sqfree


def sturm_var(seq, x: Fraction) -> int:
    var = 0
    prev = 0
    for poly in seq:
        s = poly_eval_sgn(poly, x)
        if s != 0:
            if prev != 0 and s != prev:
                var += 1
            prev = s
    return var


def sturm_var_inf(seq) -> int:
    var = 0
    prev = 0
    for poly in seq:
        s = 1 if poly[-1] > 0 else (-1 if poly[-1] < 0 else 0)
        if s != 0:
            if prev != 0 and s != prev:
                var += 1
            prev = s
    return var


def isolate_roots(seq, a: Fraction, b: Fraction, va: int, vb: int, out: list):
    nr = va - vb
    if nr <= 0:
        return
    tol = (Fraction(1) + a) / (1 << 105)
    if nr == 1 and (b - a) < tol and poly_eval_sgn(seq[0], a) != 0 and poly_eval_sgn(seq[0], b) != 0:
        out.append((a, b))
        return
    mid = (a + b) / 2
    if poly_eval_sgn(seq[0], mid) == 0:
        eps = (b - a) / (1 << 110)
        m1, m2 = mid - eps, mid + eps
        vm1, vm2 = sturm_var(seq, m1), sturm_var(seq, m2)
        isolate_roots(seq, a, m1, va, vm1, out)
        if vm1 - vm2 == 1:
            out.append((m1, m2))
        isolate_roots(seq, m2, b, vm2, vb, out)
    else:
        vm = sturm_var(seq, mid)
        isolate_roots(seq, a, mid, va, vm, out)
        isolate_roots(seq, mid, b, vm, vb, out)


def iv_certify_nonsingular(dim: int, M):
    A = [[M[i][j] for j in range(dim)] for i in range(dim)]
    det = iv_from_int(1)
    for col in range(dim):
        piv = -1
        best_mag = 0
        for r in range(col, dim):
            cell = A[r][col]
            if iv_contains_zero(cell):
                continue
            mag = min(abs(cell[0]), abs(cell[1]))
            if mag > best_mag:
                best_mag = mag
                piv = r
        if piv < 0:
            return False, (0, 0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = iv_neg(det)
        piv_val = A[col][col]
        det = iv_mul(det, piv_val)
        for r in range(col + 1, dim):
            if A[r][col] == (0, 0):
                continue
            fac = iv_div(A[r][col], piv_val)
            if fac is None:
                return False, (0, 0)
            for j in range(col + 1, dim):
                A[r][j] = iv_sub(A[r][j], iv_mul(fac, A[col][j]))
    ok = not iv_contains_zero(det)
    return ok, det


def build_rates_from_witness(n: int, a_str, b_str, al_str, S_str):
    a_in = [Fraction(s) for s in a_str]
    b_in = [Fraction(s) for s in b_str]
    al_in = [Fraction(s) for s in al_str]
    kon, koff, kcat, lon, loff, lcat = [], [], [], [], [], []
    for i in range(n):
        koff.append(b_in[i])
        kcat.append(b_in[i])
        kon.append(Fraction(2) * b_in[i] * a_in[i] / al_in[i])
        loff.append(a_in[i])
        lcat.append(a_in[i])
        lon.append(Fraction(2) * a_in[i] * b_in[i] / al_in[i + 1])
    return {
        "n": n,
        "E_tot": Fraction(1),
        "F_tot": Fraction(1),
        "S_tot": Fraction(S_str),
        "k_on": kon,
        "k_off": koff,
        "k_cat": kcat,
        "l_on": lon,
        "l_off": loff,
        "l_cat": lcat,
    }


def certify_network(params, fault: int = 0):
    """Independent verifier taking ONLY (n, E_tot, F_tot, S_tot, 6n rate constants)."""
    n = params["n"]
    Etot = params["E_tot"]
    Ftot = params["F_tot"]
    Stot = Fraction(100000) if fault == 1 else params["S_tot"]
    kon = list(params["k_on"])
    koff = list(params["k_off"])
    kcat = list(params["k_cat"])
    lon = list(params["l_on"])
    loff = list(params["l_off"])
    lcat = list(params["l_cat"])
    if fault == 2:
        kon[0] = -kon[0]

    if Etot <= 0 or Ftot <= 0 or Stot <= 0:
        return 0, []
    for i in range(n):
        if min(kon[i], koff[i], kcat[i], lon[i], loff[i], lcat[i]) <= 0:
            return 0, []

    # Exact rational steady-state elimination in u = E / F > 0
    K = [(koff[i] + kcat[i]) / kon[i] for i in range(n)]
    L = [(loff[i] + lcat[i]) / lon[i] for i in range(n)]
    alpha = [Fraction(1)]
    A_c = []
    B_c = []
    for i in range(n):
        alpha.append(alpha[i] * (kcat[i] / K[i]) / (lcat[i] / L[i]))
        ai = alpha[i] / K[i]
        A_c.append(ai)
        B_c.append(ai * (kcat[i] / lcat[i]))

    Q1 = [Etot * B_c[i] - Ftot * A_c[i] for i in range(n)]
    Q3 = [A_c[i] + B_c[i] for i in range(n)]
    Q2 = [Fraction(0)] * (n + 1)
    for i in range(n):
        Q2[i] -= A_c[i]
        Q2[i + 1] += B_c[i]

    CQ2 = [Fraction(0)] * (2 * n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            CQ2[i + j] += alpha[i] * Q2[j]
    Q3Q1 = [Fraction(0)] * (2 * n - 1)
    for i in range(n):
        for j in range(n):
            Q3Q1[i + j] += Q3[i] * Q1[j]
    Q1Q2 = [Fraction(0)] * (2 * n)
    for i in range(n):
        for j in range(n + 1):
            Q1Q2[i + j] += Q1[i] * Q2[j]

    P = [Fraction(0)] * (2 * n + 2)
    for k in range(2 * n + 1):
        P[k + 1] += Ftot * CQ2[k]
        P[k] -= Etot * CQ2[k]
    for k in range(2 * n - 1):
        P[k + 2] += Ftot * Q3Q1[k]
        P[k + 1] -= Etot * Q3Q1[k]
    for k in range(2 * n):
        P[k + 1] -= Stot * Q1Q2[k]
    P = poly_trim(P)

    seq, sqfree = sturm_build(P)
    if not sqfree:
        return 0, []

    umax = Fraction(1)
    for c in P[:-1]:
        umax = max(umax, abs(c / P[-1]) + Fraction(1))
    bhi = Fraction(1)
    while bhi <= umax:
        bhi *= 2

    v0 = sturm_var(seq, Fraction(0))
    vinf = sturm_var_inf(seq)
    vhi = sturm_var(seq, bhi)
    if not (vhi == vinf):
        raise AssertionError("verification check failed")

    brackets = []
    isolate_roots(seq, Fraction(0), bhi, v0, vhi, brackets)

    # Verify strict opposite signs of P at endpoints of every isolated bracket (independent IVT check!)
    for blo, bhi_r in brackets:
        if not (blo > 0 and blo < bhi_r):
            raise AssertionError("verification check failed")
        if not (poly_eval_sgn(P, blo) * poly_eval_sgn(P, bhi_r) == -1):
            raise AssertionError("verification check failed")
    for idx in range(len(brackets) - 1):
        if not (brackets[idx][1] < brackets[idx + 1][0]):
            raise AssertionError("verification check failed")

    # Convert parameters to 256-bit outward-rounded intervals
    iv_Etot = iv_from_frac(Etot)
    iv_Ftot = iv_from_frac(Ftot)
    iv_Stot = iv_from_frac(Stot)
    iv_alpha = [iv_from_frac(x) for x in alpha]
    iv_A = [iv_from_frac(x) for x in A_c]
    iv_B = [iv_from_frac(x) for x in B_c]
    iv_kon = [iv_from_frac(x) for x in kon]
    iv_koff = [iv_from_frac(x) for x in koff]
    iv_kcat = [iv_from_frac(x) for x in kcat]
    iv_lon = [iv_from_frac(x) for x in lon]
    iv_loff = [iv_from_frac(x) for x in loff]
    iv_lcat = [iv_from_frac(x) for x in lcat]

    nspec = 3 * n + 3
    certified_states = []

    for blo, bhi_r in brackets:
        u = iv_from_frac_bracket(blo, bhi_r)
        A_u = iv_from_int(0)
        B_u = iv_from_int(0)
        for i in range(n - 1, -1, -1):
            A_u = iv_add(iv_mul(A_u, u), iv_A[i])
            B_u = iv_add(iv_mul(B_u, u), iv_B[i])

        d1 = iv_sub(iv_mul(iv_Etot, B_u), iv_mul(iv_Ftot, A_u))
        d2 = iv_sub(iv_mul(u, B_u), A_u)
        num_s0 = iv_sub(iv_mul(u, iv_Ftot), iv_Etot)
        if iv_contains_zero(d1) or iv_contains_zero(d2) or iv_contains_zero(num_s0):
            continue
        f_iv = iv_div(d1, d2)
        if f_iv is None or not iv_strictly_pos(f_iv):
            continue
        e_iv = iv_mul(u, f_iv)
        ud1 = iv_mul(u, d1)
        s0_iv = iv_div(num_s0, ud1)
        s0e_iv = iv_div(num_s0, d2)
        if s0_iv is None or s0e_iv is None or not iv_strictly_pos(s0_iv) or not iv_strictly_pos(s0e_iv):
            continue

        s_iv = []
        c_iv = []
        d_iv = []
        upow = iv_from_int(1)
        all_pos = iv_strictly_pos(e_iv) and iv_strictly_pos(f_iv)
        for i in range(n + 1):
            si = iv_mul(iv_mul(s0_iv, iv_alpha[i]), upow)
            s_iv.append(si)
            if not iv_strictly_pos(si):
                all_pos = False
            if i < n:
                ci = iv_mul(iv_mul(s0e_iv, iv_A[i]), upow)
                di = iv_mul(iv_mul(s0e_iv, iv_B[i]), upow)
                c_iv.append(ci)
                d_iv.append(di)
                if not iv_strictly_pos(ci) or not iv_strictly_pos(di):
                    all_pos = False
            upow = iv_mul(upow, u)
        if not all_pos:
            continue

        # Direct unreduced mass-action ODE & conservation residuals
        res_e = iv_from_int(0)
        res_f = iv_from_int(0)
        res_s = [iv_from_int(0) for _ in range(n + 1)]
        ode_ok = True
        for i in range(n):
            von = iv_mul(iv_mul(iv_kon[i], s_iv[i]), e_iv)
            voff = iv_mul(iv_koff[i], c_iv[i])
            vcat = iv_mul(iv_kcat[i], c_iv[i])
            won = iv_mul(iv_mul(iv_lon[i], s_iv[i + 1]), f_iv)
            woff = iv_mul(iv_loff[i], d_iv[i])
            wcat = iv_mul(iv_lcat[i], d_iv[i])
            rc_i = iv_sub(iv_sub(von, voff), vcat)
            rd_i = iv_sub(iv_sub(won, woff), wcat)
            if not iv_contains_zero(rc_i) or not iv_contains_zero(rd_i):
                ode_ok = False
            res_e = iv_sub(res_e, rc_i)
            res_f = iv_sub(res_f, rd_i)
            res_s[i] = iv_add(iv_add(iv_sub(res_s[i], von), voff), wcat)
            res_s[i + 1] = iv_add(iv_sub(iv_add(res_s[i + 1], vcat), won), woff)

        if not iv_contains_zero(res_e) or not iv_contains_zero(res_f):
            ode_ok = False
        for i in range(n + 1):
            if not iv_contains_zero(res_s[i]):
                ode_ok = False

        ce = e_iv
        cf = f_iv
        cs = iv_from_int(0)
        for i in range(n + 1):
            cs = iv_add(cs, s_iv[i])
        for i in range(n):
            ce = iv_add(ce, c_iv[i])
            cf = iv_add(cf, d_iv[i])
            cs = iv_add(cs, iv_add(c_iv[i], d_iv[i]))
        if (not iv_contains_zero(iv_sub(ce, iv_Etot))
                or not iv_contains_zero(iv_sub(cf, iv_Ftot))
                or not iv_contains_zero(iv_sub(cs, iv_Stot))):
            ode_ok = False
        if not ode_ok:
            continue

        # Full (3n+3) x (3n+3) compatibility-class Jacobian (rows 0..2 = conservation laws,
        # rows 3..3n+2 = independent ODEs for S_1..S_n, ES_0..ES_{n-1}, FS_1..FS_n)
        zero_iv = iv_from_int(0)
        one_iv = iv_from_int(1)
        J = [[zero_iv for _ in range(nspec)] for _ in range(nspec)]
        J[0][0] = one_iv
        for i in range(n):
            J[0][2 + n + 1 + i] = one_iv
        J[1][1] = one_iv
        for i in range(n):
            J[1][2 + n + 1 + n + i] = one_iv
        for i in range(n + 1):
            J[2][2 + i] = one_iv
        for i in range(n):
            J[2][2 + n + 1 + i] = one_iv
            J[2][2 + n + 1 + n + i] = one_iv

        for i in range(n):
            idx_si = 2 + i
            idx_si1 = 2 + i + 1
            idx_ci = 2 + n + 1 + i
            idx_di = 2 + n + 1 + n + i
            kon_e = iv_mul(iv_kon[i], e_iv)
            kon_s = iv_mul(iv_kon[i], s_iv[i])
            lon_f = iv_mul(iv_lon[i], f_iv)
            lon_s1 = iv_mul(iv_lon[i], s_iv[i + 1])
            ksum = iv_add(iv_koff[i], iv_kcat[i])
            lsum = iv_add(iv_loff[i], iv_lcat[i])

            J[idx_ci][0] = iv_add(J[idx_ci][0], kon_s)
            J[idx_ci][idx_si] = iv_add(J[idx_ci][idx_si], kon_e)
            J[idx_ci][idx_ci] = iv_sub(J[idx_ci][idx_ci], ksum)

            J[idx_di][1] = iv_add(J[idx_di][1], lon_s1)
            J[idx_di][idx_si1] = iv_add(J[idx_di][idx_si1], lon_f)
            J[idx_di][idx_di] = iv_sub(J[idx_di][idx_di], lsum)

            if i >= 1:
                row_si = 2 + i
                J[row_si][0] = iv_sub(J[row_si][0], kon_s)
                J[row_si][idx_si] = iv_sub(J[row_si][idx_si], kon_e)
                J[row_si][idx_ci] = iv_add(J[row_si][idx_ci], iv_koff[i])
                J[row_si][idx_di] = iv_add(J[row_si][idx_di], iv_lcat[i])

            row_si1 = 2 + i + 1
            J[row_si1][idx_ci] = iv_add(J[row_si1][idx_ci], iv_kcat[i])
            J[row_si1][1] = iv_sub(J[row_si1][1], lon_s1)
            J[row_si1][idx_si1] = iv_sub(J[row_si1][idx_si1], lon_f)
            J[row_si1][idx_di] = iv_add(J[row_si1][idx_di], iv_loff[i])

        if fault == 3:
            J[4] = list(J[3])

        jac_ok, det_iv = iv_certify_nonsingular(nspec, J)
        if jac_ok:
            u_flt = iv_to_float_pair(u)
            det_flt = iv_to_float_pair(det_iv)
            certified_states.append({
                "u_approx": 0.5 * (u_flt[0] + u_flt[1]),
                "det_sign": 1 if det_iv[0] > 0 else -1,
                "det_enclosure": [f"{det_flt[0]:.4e}", f"{det_flt[1]:.4e}"],
            })

    return len(certified_states), certified_states


def main():
    a5 = ("45526/100", "1027595/100", "12784/100", "3836/100", "7825/10000")
    b5 = ("4578/100", "1048896/100", "4530/100", "28601/100", "16779/1000")
    al5 = ("1/1", "255293/100", "30226/100", "179768/100", "10640/100", "169/100000")
    S5 = "1547/200"

    a6 = (
        "266685798911365/100000000000000", "984101366572904/10000000000000000",
        "148168551271433/100000000000000000", "204975198507037/10000000000000000",
        "29659178621816/100000000000000000", "894334519851596/1000000000000000000000",
    )
    b6 = (
        "294745749393367/10000000000000000", "222920161353366/100000000000000",
        "647857508775858/10000000000000000", "228672858265955/10000000000000000",
        "214688030203584/100000000000000000", "100137842227683/10000000000000000000",
    )
    al6 = (
        "1/1", "167191480747988/10000000000000", "698846230072147/1000000000000000",
        "209223108476543/10000000000000000", "152580053370206/10000000000000000",
        "752567005279066/10000000000000000000", "916790393759513/1000000000000000000000000000000000",
    )
    S6 = "934163949402822/100000000000000"

    p5 = build_rates_from_witness(5, a5, b5, al5, S5)
    p6 = build_rates_from_witness(6, a6, b6, al6, S6)

    # Failing-first negative controls (all 3 must fail to certify 9 steady states)
    for f_id in (1, 2, 3):
        c_bad, _ = certify_network(p5, fault=f_id)
        if not (c_bad < 9):
            raise AssertionError(f"negative control fault={f_id} unexpectedly certified {c_bad} states")

    c5, st5 = certify_network(p5, fault=0)
    c6, st6 = certify_network(p6, fault=0)
    if not (c5 == 9):
        raise AssertionError(f"expected 9 steady states for n=5, got {c5}")
    if not (c6 == 11):
        raise AssertionError(f"expected 11 steady states for n=6, got {c6}")

    # Verify alternating index signs (+1, -1, +1, ..., +1) across the 9 and 11 ordered roots
    signs5 = [s["det_sign"] for s in st5]
    signs6 = [s["det_sign"] for s in st6]
    if not (len(set(signs5[::2])) == 1 and len(set(signs5[1::2])) == 1 and signs5[0] == -signs5[1]):
        raise AssertionError("verification check failed")
    if not (len(set(signs6[::2])) == 1 and len(set(signs6[1::2])) == 1 and signs6[0] == -signs6[1]):
        raise AssertionError("verification check failed")

    print(
        f"Certified n=5 -> {c5}/9 and n=6 -> {c6}/11 nondegenerate positive steady states "
        f"(3/3 negative controls rejected).",
        file=sys.stderr,
    )
    summary = {
        "n5": {
            "n": 5,
            "certified_steady_states": c5,
            "wang_sontag_upper_bound": 9,
            "E_tot": str(p5["E_tot"]),
            "F_tot": str(p5["F_tot"]),
            "S_tot": str(p5["S_tot"]),
            "k_on": [str(x) for x in p5["k_on"]],
            "k_off": [str(x) for x in p5["k_off"]],
            "k_cat": [str(x) for x in p5["k_cat"]],
            "l_on": [str(x) for x in p5["l_on"]],
            "l_off": [str(x) for x in p5["l_off"]],
            "l_cat": [str(x) for x in p5["l_cat"]],
            "steady_states": st5,
        },
        "n6": {
            "n": 6,
            "certified_steady_states": c6,
            "wang_sontag_upper_bound": 11,
            "E_tot": str(p6["E_tot"]),
            "F_tot": str(p6["F_tot"]),
            "S_tot": str(p6["S_tot"]),
            "k_on": [str(x) for x in p6["k_on"]],
            "k_off": [str(x) for x in p6["k_off"]],
            "k_cat": [str(x) for x in p6["k_cat"]],
            "l_on": [str(x) for x in p6["l_on"]],
            "l_off": [str(x) for x in p6["l_off"]],
            "l_cat": [str(x) for x in p6["l_cat"]],
            "steady_states": st6,
        },
    }
    print(json.dumps(summary))
    print(json.dumps({"interval": ["9", "9"]}))


if __name__ == "__main__":
    main()
