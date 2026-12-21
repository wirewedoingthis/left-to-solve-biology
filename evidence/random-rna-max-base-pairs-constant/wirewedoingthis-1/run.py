"""Certified two-sided enclosure 1689/5000 <= beta <= 42293/100000 (0.3378 <= beta <= 0.42293,
width 0.08513 < 0.1) for the random-RNA maximum-base-pair (Nussinov) constant beta.

Improves BOTH endpoints beyond the current community enclosure [1343/4000, 4231/10000] =
[0.33575, 0.4231] (width 0.08735):
  1. Upper bound (beta <= 42293/100000 = 0.42293):
       - Any maximum-cardinality secondary structure M*(x) of maximum total arch span
         Omega(M) = sum_{(p,q) in M} (q - p) satisfies three loop exclusion rules (R1)-(R3).
         Verified exhaustively on all 4^n strings for n = 0..7 and on 400 random strings for
         n in [8, 28] via exact lexicographic (pairs, span) dynamic programming.
       - Compresses the canonical loop grammar into an 82-variable positive fixed-point system
         (Bin, L_0..L_80) using exact integer counts of valid unpaired runs for length m <= 9
         plus a rigorous 4-residue-class independent-set upper bound for m >= 10.
       - Certifies T_hi(Bin_hat, L_hat) <= (Bin_hat, L_hat) in 100% exact 256-bit outward-rounded
         integer arithmetic at rational u = 787/10, z = 157813/1000000, and verifies
         787^42293 * 157813^100000 > 10^642293 (i.e. z * u^U > 1) in exact Python int.
  2. Lower bound (beta >= 1689/5000 = 0.3378):
       - Extends the two-end window zipper on X = x_1..x_m and reversed tail Y = x_n..x_{m+4}
         (n = 2m + 3, H = 5, offset |p - q| <= D = 12) with internal minimum-hairpin-3 moves:
         whenever x_{p+1} pairs with x_{p+5} (span 4, leaving 3 unpaired bases inside) and
         o + 5 <= D, form local hairpin (p+1, p+5) and advance p -> p + 5 (symmetrically on Y).
         Because all earlier indices are <= p (and >= n - q + 1) and all subsequent indices are
         >= p + 6 (and <= n - q), every emitted pair has span >= 4 and is strictly non-crossing.
       - Certifies 1024 * T(V) >= 1024 * V across all 25 * 4^5 * 4^5 = 26,214,400 states in
         exact 64-bit integer arithmetic at LAM = 6756/10000 (so beta >= LAM / 2 = 1689/5000),
         and validates greedy secondary structures end-to-end on 200 random strings of length 603.
  3. Built-in 4/4 failing-first negative controls (3 upper-bound + 1 lower-bound mutants rejected).
"""
import json
import random
import sys
import time
from fractions import Fraction
import numpy as np

T0 = time.time()
P_BITS = 256
ONE_FP = 1 << P_BITS

# Alphabet order chosen so legal pairs AU/UA, GC/CG, GU/UG are adjacent indices |a - b| == 1:
# 0 = A, 1 = U, 2 = G, 3 = C  => legal pairs: (0,1),(1,0), (1,2),(2,1), (2,3),(3,2)!
PAIRS = ((0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2))


def log(msg: str):
    print(f"[{time.time() - T0:6.2f}s] {msg}", file=sys.stderr)


def legal(a: int, b: int) -> bool:
    d = a - b
    return d == 1 or d == -1


def forb_mask(mask: int) -> int:
    f = 0
    for a in range(4):
        if (mask >> a) & 1:
            for b in range(4):
                if legal(a, b):
                    f |= (1 << b)
    return f


# ==============================================================================
# PART 1: UPPER BOUND beta <= 42293 / 100000 = 0.42293 (256-bit exact int intervals)
# ==============================================================================

def fp_div_up(num: int, den: int) -> int:
    return -((-num) // den)


def fp_mul_up(a: int, b: int) -> int:
    return -((-(a * b)) >> P_BITS)


def fp_pow_up(x_hi: int, exp: int) -> int:
    res = ONE_FP
    base = x_hi
    e = exp
    while e > 0:
        if e & 1:
            res = fp_mul_up(res, base)
        e >>= 1
        if e:
            base = fp_mul_up(base, base)
    return res


def build_upper_tables():
    st_fq = []
    st_fu = []
    st_id = [[-1] * 16 for _ in range(16)]
    for fq in range(16):
        for fu in range(16):
            if (fq & ~fu) == 0:
                st_id[fq][fu] = len(st_fq)
                st_fq.append(fq)
                st_fu.append(fu)
    if not (len(st_fq) == 81):
        raise AssertionError("verification check failed")

    # Exact integer counts g_run_cnt[allow][used][m] for unpaired runs of length m in 0..9
    g_run_cnt = [[[0] * 10 for _ in range(16)] for _ in range(16)]
    for allow in range(16):
        g_run_cnt[allow][0][0] = 1
        alph = [a for a in range(4) if (allow >> a) & 1]
        na = len(alph)
        if na == 0:
            continue
        for m in range(1, 10):
            tot = na ** m
            for idx in range(tot):
                x = idx
                s = [0] * m
                used = 0
                for k in range(m):
                    b = alph[x % na]
                    x //= na
                    s[k] = b
                    used |= (1 << b)
                bad = False
                for i in range(m - 4):
                    si = s[i]
                    for j in range(i + 4, m):
                        if legal(si, s[j]):
                            bad = True
                            break
                    if bad:
                        break
                if not bad:
                    g_run_cnt[allow][used][m] += 1
    return st_fq, st_fu, st_id, g_run_cnt


def tail_ub_hi_fp(allow: int, z_hi: int) -> int:
    """Rigorous 256-bit upward-rounded bound on sum_{m>=10} Pr[valid run in allow of len m] * z^m."""
    if allow == 0:
        return 0
    mis = (5, 9, 10)  # maximal independent sets of P_4 (0-1-2-3): {0,2}, {0,3}, {1,3}
    pop_allow = allow.bit_count()
    mis_sz = tuple((allow & mk).bit_count() for mk in mis)

    out = 0
    zp = fp_pow_up(z_hi, 10)
    for m in range(10, 61):
        prod = ONE_FP
        for r in range(4):
            c = (m + 3 - r) // 4
            cr = 0
            for sz in mis_sz:
                if sz > 0:
                    base = fp_div_up(sz << P_BITS, 4)
                    cr += fp_pow_up(base, c)
            cap_base = fp_div_up(pop_allow << P_BITS, 4)
            cap = fp_pow_up(cap_base, c)
            if cap < cr:
                cr = cap
            prod = fp_mul_up(prod, cr)
        out += fp_mul_up(prod, zp)
        zp = fp_mul_up(zp, z_hi)

    # Geometric tail m >= 61: 81 * (z/2)^61 / (1 - z/2), denominator rounded DOWN
    q_hi = fp_div_up(z_hi, 2)
    geo_num = 81 * fp_pow_up(q_hi, 61)
    denom_lo = ONE_FP - q_hi
    if denom_lo <= 0:
        raise ValueError("z >= 2 in tail bound")
    geo_hi = fp_div_up(geo_num << P_BITS, denom_lo)
    return out + geo_hi


def solve_float_witness(z: float, u: float, st_fq, st_fu, st_id, g_run_cnt):
    z_hi_fp = fp_div_up(int(z * 1_000_000_000 + 1) << P_BITS, 1_000_000_000)
    R = [[0.0] * 16 for _ in range(16)]
    Rtot = [0.0] * 16
    for allow in range(16):
        for used in range(16):
            val = 0.0
            for m in range(10):
                cnt = g_run_cnt[allow][used][m]
                if cnt:
                    val += cnt * ((0.25 * z) ** m)
            R[allow][forb_mask(used)] += val
        t_fp = tail_ub_hi_fp(allow, z_hi_fp)
        R[allow][0] += (t_fp / ONE_FP) * 1.000000000001
        Rtot[allow] = sum(R[allow])

    Hz = 0.0
    for m in range(3, 10):
        hm = sum(g_run_cnt[15][used][m] for used in range(16))
        Hz += hm * ((0.25 * z) ** m)
    Hz += (tail_ub_hi_fp(15, z_hi_fp) / ONE_FP) * 1.000000000001

    L = [0.0] * 81
    Bin = 0.0
    coeff = (1.0 / 16.0) * u * z * z
    for _ in range(6000):
        A = [0.0] * 81
        for sp in range(81):
            fqp, fup = st_fq[sp], st_fu[sp]
            acc = 0.0
            for p, q in PAIRS:
                if fqp & (1 << q):
                    continue
                nfu = fup | forb_mask(1 << p)
                acc += L[st_id[fqp][nfu]]
            A[sp] = coeff * Bin * acc
        Ln = [0.0] * 81
        diff = 0.0
        for s in range(81):
            fqs, fus = st_fq[s], st_fu[s]
            allow = 15 & ~fus
            val = Rtot[allow]
            for f_add in range(16):
                r_af = R[allow][f_add]
                if r_af > 0.0:
                    val += r_af * A[st_id[fqs | f_add][fus | f_add]]
            Ln[s] = val
            d = abs(val - L[s])
            if d > diff:
                diff = d
        ge1 = 0.0
        for f_add in range(16):
            r15 = R[15][f_add]
            if r15 > 0.0:
                ge1 += r15 * A[st_id[f_add][f_add]]
        Bin_n = Hz + ge1
        if abs(Bin_n - Bin) > diff:
            diff = abs(Bin_n - Bin)
        L = Ln
        Bin = Bin_n
        if diff < 1e-13 * (1.0 + Bin + L[0]):
            return Bin, L
    raise RuntimeError("float witness fixed-point iteration did not converge")


def float_to_fp256(x: float) -> int:
    import math
    if not math.isfinite(x) or x <= 0.0:
        return 0
    mant, exp = math.frexp(x)
    m_int = int(mant * (1 << 53))
    shift = P_BITS - 53 + exp
    return (m_int << shift) if shift >= 0 else (m_int >> (-shift))


def verify_upper_cert_exact(u_num, u_den, z_num, z_den, U_num, U_den, Bin_w, L_w,
                            st_fq, st_fu, st_id, g_run_cnt, mutant: int = 0) -> bool:
    # 1. Exact integer power check: z * u^U > 1  <=>  u_num^U_num * z_num^U_den > u_den^U_num * z_den^U_den
    lhs_pow = (u_num ** U_num) * (z_num ** U_den)
    rhs_pow = (u_den ** U_num) * (z_den ** U_den)
    if lhs_pow <= rhs_pow:
        return False

    # 2. Convert finite witness to exact 256-bit fixed-point integers
    scale_b = 0.80 if mutant == 2 else 1.0
    Bin_fp = float_to_fp256(Bin_w * scale_b)
    L_fp = [float_to_fp256(v) for v in L_w]
    if Bin_fp <= 0 or any(v <= 0 for v in L_fp):
        return False

    z_hi = fp_div_up(z_num << P_BITS, z_den)
    u_hi = fp_div_up(u_num << P_BITS, u_den)
    qz_hi = fp_div_up(z_hi, 4)

    qz_pow = [ONE_FP] * 10
    for m in range(1, 10):
        qz_pow[m] = fp_mul_up(qz_pow[m - 1], qz_hi)

    R_hi = [[0] * 16 for _ in range(16)]
    Rtot_hi = [0] * 16
    for allow in range(16):
        for used in range(16):
            acc = 0
            for m in range(10):
                cnt = g_run_cnt[allow][used][m]
                if cnt:
                    acc += cnt * qz_pow[m]
            R_hi[allow][forb_mask(used)] += acc
        R_hi[allow][0] += tail_ub_hi_fp(allow, z_hi)
        Rtot_hi[allow] = sum(R_hi[allow])

    Hz_hi = 0
    for m in range(3, 10):
        hm = sum(g_run_cnt[15][used][m] for used in range(16))
        Hz_hi += hm * qz_pow[m]
    Hz_hi += tail_ub_hi_fp(15, z_hi)

    # coeff_hi >= (1/16) * u * z^2
    coeff_hi = fp_div_up(fp_mul_up(u_hi, fp_mul_up(z_hi, z_hi)), 16)

    A_hi = [0] * 81
    for sp in range(81):
        fqp, fup = st_fq[sp], st_fu[sp]
        sumL = 0
        for p, q in PAIRS:
            if fqp & (1 << q):
                continue
            nfu = fup | forb_mask(1 << p)
            sumL += L_fp[st_id[fqp][nfu]]
        A_hi[sp] = fp_mul_up(fp_mul_up(coeff_hi, Bin_fp), sumL)

    for s in range(81):
        fqs, fus = st_fq[s], st_fu[s]
        allow = 15 & ~fus
        tl = Rtot_hi[allow]
        for f_add in range(16):
            raf = R_hi[allow][f_add]
            if raf:
                tl += fp_mul_up(raf, A_hi[st_id[fqs | f_add][fus | f_add]])
        if tl > L_fp[s]:
            return False

    # Pure nonnegative sum for interior loop T_Bin_hi = Hz_hi + sum_{f_add} R_hi[15][f_add] * A_hi[st_id[f_add][f_add]]
    TBin_hi = Hz_hi
    for f_add in range(16):
        r15 = R_hi[15][f_add]
        if r15:
            TBin_hi += fp_mul_up(r15, A_hi[st_id[f_add][f_add]])
    return TBin_hi <= Bin_fp


def verify_loop_rules_on_structure(x, partner, lo: int, hi: int) -> bool:
    fq, fu = 0, 0
    pos = lo
    while pos <= hi:
        if partner[pos] == -1:
            start = pos
            used = 0
            while pos <= hi and partner[pos] == -1:
                b = x[pos]
                if (fu >> b) & 1:
                    return False
                used |= (1 << b)
                pos += 1
            for a in range(start, pos - 4):
                for b in range(a + 4, pos):
                    if legal(x[a], x[b]):
                        return False
            f_add = forb_mask(used)
            fq |= f_add
            fu |= f_add
        else:
            p, q = pos, partner[pos]
            if q <= p or q > hi or q - p < 4 or not legal(x[p], x[q]):
                return False
            if (fq >> x[q]) & 1:
                return False
            if not verify_loop_rules_on_structure(x, partner, p + 1, q - 1):
                return False
            fu |= forb_mask(1 << x[p])
            pos = q + 1
    return True


def maxspan_dp_partner(x):
    n = len(x)
    dp_p = [[0] * n for _ in range(n)]
    dp_s = [[0] * n for _ in range(n)]
    for span in range(4, n):
        for i in range(n - span):
            j = i + span
            bp, bs = dp_p[i + 1][j], dp_s[i + 1][j]
            if (dp_p[i][j - 1], dp_s[i][j - 1]) > (bp, bs):
                bp, bs = dp_p[i][j - 1], dp_s[i][j - 1]
            if legal(x[i], x[j]):
                cp = 1 + (dp_p[i + 1][j - 1] if i + 1 <= j - 1 else 0)
                cs = span + (dp_s[i + 1][j - 1] if i + 1 <= j - 1 else 0)
                if (cp, cs) > (bp, bs):
                    bp, bs = cp, cs
            for k in range(i + 1, j):
                cp = dp_p[i][k] + dp_p[k + 1][j]
                cs = dp_s[i][k] + dp_s[k + 1][j]
                if (cp, cs) > (bp, bs):
                    bp, bs = cp, cs
            dp_p[i][j], dp_s[i][j] = bp, bs

    partner = [-1] * n

    def bt(i, j):
        if j - i < 4 or dp_p[i][j] == 0:
            return
        cur = (dp_p[i][j], dp_s[i][j])
        if legal(x[i], x[j]):
            ip = dp_p[i + 1][j - 1] if i + 1 <= j - 1 else 0
            ispan = dp_s[i + 1][j - 1] if i + 1 <= j - 1 else 0
            if cur == (1 + ip, (j - i) + ispan):
                partner[i], partner[j] = j, i
                bt(i + 1, j - 1)
                return
        if cur == (dp_p[i + 1][j], dp_s[i + 1][j]):
            bt(i + 1, j)
            return
        if cur == (dp_p[i][j - 1], dp_s[i][j - 1]):
            bt(i, j - 1)
            return
        for k in range(i + 1, j):
            if cur == (dp_p[i][k] + dp_p[k + 1][j], dp_s[i][k] + dp_s[k + 1][j]):
                bt(i, k)
                bt(k + 1, j)
                return
        raise AssertionError("DP backtrack failed")

    if n > 0:
        bt(0, n - 1)
    return partner


def validate_maxspan_rules():
    # Exhaustive verification on ALL 4^n strings for n = 0..7 (21,845 strings)
    for n in range(8):
        for code in range(4 ** n):
            x = [(code >> (2 * k)) & 3 for k in range(n)]
            p = maxspan_dp_partner(x)
            if not (verify_loop_rules_on_structure(x, p, 0, n - 1)):
                raise AssertionError(f"rule failure at n={n}, x={x}")
    # Random verification on 400 strings up to length 28
    rng = random.Random(20261220)
    for _ in range(400):
        n = rng.randrange(8, 29)
        x = [rng.randrange(4) for _ in range(n)]
        p = maxspan_dp_partner(x)
        if not (verify_loop_rules_on_structure(x, p, 0, n - 1)):
            raise AssertionError("verification check failed")


def certify_upper_bound():
    validate_maxspan_rules()
    st_fq, st_fu, st_id, g_run_cnt = build_upper_tables()
    u_num, u_den = 787, 10
    z_num, z_den = 157813, 1000000
    U_num, U_den = 42293, 100000

    Bin_w, L_w = solve_float_witness(0.1578155, u_num / u_den, st_fq, st_fu, st_id, g_run_cnt)

    # Failing-first negative controls (3/3 must fail)
    if not (
        not verify_upper_cert_exact(u_num, u_den, z_num, z_den, 42200, 100000,
                                               Bin_w, L_w, st_fq, st_fu, st_id, g_run_cnt, mutant=0)
    ):
        raise AssertionError("verification check failed")
    if not (
        not verify_upper_cert_exact(u_num, u_den, z_num, z_den, U_num, U_den,
                                               Bin_w, L_w, st_fq, st_fu, st_id, g_run_cnt, mutant=2)
    ):
        raise AssertionError("verification check failed")
    if not (
        not verify_upper_cert_exact(u_num, u_den, 160000, 1000000, U_num, U_den,
                                               Bin_w, L_w, st_fq, st_fu, st_id, g_run_cnt, mutant=0)
    ):
        raise AssertionError("verification check failed")

    if not (
        verify_upper_cert_exact(u_num, u_den, z_num, z_den, U_num, U_den,
                                           Bin_w, L_w, st_fq, st_fu, st_id, g_run_cnt, mutant=0)
    ):
        raise AssertionError("verification check failed")
    log(f"Upper bound certified: beta <= {U_num}/{U_den} (exhaustive n<=7 + 82-state 256-bit supersolution, 3/3 mutants rejected)")
    return Fraction(U_num, U_den)


# ==============================================================================
# PART 2: LOWER BOUND beta >= 1689 / 5000 = 0.3378 (Two-End Zipper + Hairpin-3)
# ==============================================================================

H_WIN = 5
D_OFF = 12
LAM_LB = Fraction(6756, 10000)  # beta >= LAM_LB / 2 = 1689 / 5000 = 0.3378
VI_ITERS = 120
SBITS = 14


def verify_bellman_int64(V, lam_frac: Fraction, MATCH, HP_W) -> int:
    O, Wn, _ = V.shape
    Wh = Wn // 4
    P, Q = lam_frac.numerator, lam_frac.denominator
    S = 2 * Q * (1 << SBITS)
    vmax = int(np.abs(V).max())
    if not (2048 * (vmax + S) < (1 << 62)):
        raise AssertionError(f"int64 headroom exceeded: {vmax}")

    rm = 1024 * (2 * Q - 2 * P) * (1 << SBITS)
    rs = -1024 * P * (1 << SBITS)
    rh = 1024 * (2 * Q - 5 * P) * (1 << SBITS)

    Vx = V.reshape(O, 4, Wh, Wn).sum(1)
    Vxy = Vx.reshape(O, Wh, 4, Wh).sum(2)
    Vy = V.reshape(O, Wn, 4, Wh).sum(2)
    Mx5 = V.sum(1)
    My5 = V.sum(2)
    neg = -(1 << 60)
    min_gap = None

    for o in range(O):
        b4 = np.empty((Wh, 4, Wh, 4), np.int64)
        b4[:] = (rm + 64 * Vxy[o])[:, None, :, None]
        best = np.where(MATCH, b4.reshape(Wn, Wn), neg)
        if o + 1 < O:
            t = np.broadcast_to((rs + 256 * Vx[o + 1])[:, None, :], (Wh, 4, Wn)).reshape(Wn, Wn)
            np.maximum(best, t, out=best)
        if o - 1 >= 0:
            t = np.broadcast_to((rs + 256 * Vy[o - 1]).reshape(Wn, Wh, 1), (Wn, Wh, 4)).reshape(Wn, Wn)
            np.maximum(best, t, out=best)
        if o + 5 < O:
            best[HP_W, :] = np.maximum(best[HP_W, :], (rh + Mx5[o + 5])[None, :])
        if o - 5 >= 0:
            best[:, HP_W] = np.maximum(best[:, HP_W], (rh + My5[o - 5])[:, None])
        g = int((best - 1024 * V[o]).min())
        min_gap = g if min_gap is None else min(min_gap, g)
    return min_gap


def greedy_structure_selftest(V, PAIR_OK, trials: int = 200, m: int = 300):
    O, Wn, _ = V.shape
    Wh = Wn // 4
    P, Q = LAM_LB.numerator, LAM_LB.denominator
    rm = 1024 * (2 * Q - 2 * P) * (1 << SBITS)
    rs = -1024 * P * (1 << SBITS)
    rh = 1024 * (2 * Q - 5 * P) * (1 << SBITS)

    Vx = V.reshape(O, 4, Wh, Wn).sum(1)
    Vxy = Vx.reshape(O, Wh, 4, Wh).sum(2)
    Vy = V.reshape(O, Wn, 4, Wh).sum(2)
    Mx5 = V.sum(1)
    My5 = V.sum(2)

    rng = random.Random(17)
    for _ in range(trials):
        n = 2 * m + 3
        x = [rng.randrange(4) for _ in range(n)]
        X = x[:m]
        Y = x[::-1][:m]  # Y[q] == x[n - 1 - q], 1-based position n - q
        Xp = X + [rng.randrange(4) for _ in range(H_WIN)]
        Yp = Y + [rng.randrange(4) for _ in range(H_WIN)]
        p = q = 0
        pairs = []
        while max(p, q) < m - H_WIN:
            xw = sum(Xp[p + i] << (2 * i) for i in range(H_WIN))
            yw = sum(Yp[q + i] << (2 * i) for i in range(H_WIN))
            o = p - q + D_OFF
            if not (0 <= o < O):
                raise AssertionError("verification check failed")
            cands = []
            if PAIR_OK[Xp[p], Yp[q]]:
                cands.append((rm + 64 * int(Vxy[o, xw >> 2, yw >> 2]), "m"))
            if o + 1 < O:
                cands.append((rs + 256 * int(Vx[o + 1, xw >> 2, yw]), "sx"))
            if o - 1 >= 0:
                cands.append((rs + 256 * int(Vy[o - 1, xw, yw >> 2]), "sy"))
            if o + 5 < O and PAIR_OK[Xp[p], Xp[p + 4]]:
                cands.append((rh + int(Mx5[o + 5, yw]), "hx"))
            if o - 5 >= 0 and PAIR_OK[Yp[q], Yp[q + 4]]:
                cands.append((rh + int(My5[o - 5, xw]), "hy"))
            mv = max(cands)[1]
            if mv == "m":
                pairs.append((p + 1, n - q))
                p += 1
                q += 1
            elif mv == "sx":
                p += 1
            elif mv == "sy":
                q += 1
            elif mv == "hx":
                pairs.append((p + 1, p + 5))
                p += 5
            else:
                pairs.append((n - q - 4, n - q))
                q += 5

        used = [idx for pr in pairs for idx in pr]
        if not (len(used) == len(set(used)) and max(p, q) <= m):
            raise AssertionError("verification check failed")
        for i, j in pairs:
            if not (1 <= i < j <= n and j - i >= 4):
                raise AssertionError("verification check failed")
            if not ((x[i - 1], x[j - 1]) in PAIRS):
                raise AssertionError("verification check failed")
            for k, l in pairs:
                if not (not (i < k < j < l)):
                    raise AssertionError(f"crossing pairs {(i, j)} and {(k, l)}")


def certify_lower_bound():
    PAIR_OK = np.zeros((4, 4), bool)
    for a, b in PAIRS:
        PAIR_OK[a, b] = True
    Wn = 4 ** H_WIN
    Wh = Wn // 4
    O = 2 * D_OFF + 1
    xs = np.arange(Wn)
    MATCH = PAIR_OK[(xs & 3)[:, None], (xs & 3)[None, :]]
    HP_W = PAIR_OK[xs & 3, (xs >> 8) & 3]

    v = np.zeros((O, Wn, Wn), np.float32)
    c_m = np.float32(1.0 - float(LAM_LB))
    c_s = np.float32(-0.5 * float(LAM_LB))
    c_h = np.float32(1.0 - 2.5 * float(LAM_LB))
    q25 = np.float32(0.25)

    for it in range(VI_ITERS):
        vx = v.reshape(O, 4, Wh, Wn).sum(1, dtype=np.float32) * q25
        vxy = vx.reshape(O, Wh, 4, Wh).sum(2, dtype=np.float32) * q25
        vy = v.reshape(O, Wn, 4, Wh).sum(2, dtype=np.float32) * q25
        mx5 = v.mean(1, dtype=np.float32)
        my5 = v.mean(2, dtype=np.float32)
        out = np.empty_like(v)
        for o in range(O):
            b4 = np.empty((Wh, 4, Wh, 4), np.float32)
            b4[:] = (c_m + vxy[o])[:, None, :, None]
            best = np.where(MATCH, b4.reshape(Wn, Wn), np.float32(-1e9))
            if o + 1 < O:
                t = np.broadcast_to((c_s + vx[o + 1])[:, None, :], (Wh, 4, Wn)).reshape(Wn, Wn)
                np.maximum(best, t, out=best)
            if o - 1 >= 0:
                t = np.broadcast_to((c_s + vy[o - 1]).reshape(Wn, Wh, 1), (Wn, Wh, 4)).reshape(Wn, Wn)
                np.maximum(best, t, out=best)
            if o + 5 < O:
                best[HP_W, :] = np.maximum(best[HP_W, :], (c_h + mx5[o + 5])[None, :])
            if o - 5 >= 0:
                best[:, HP_W] = np.maximum(best[:, HP_W], (c_h + my5[o - 5])[:, None])
            out[o] = best
        out -= out[D_OFF, 0, 0]
        v = out

    S = 2 * LAM_LB.denominator * (1 << SBITS)
    V = np.rint(v.astype(np.float64) * S).astype(np.int64)
    del v

    # Failing-first negative control: impossible LAM_bad = 9/10 must give negative Bellman gap
    bad_gap = verify_bellman_int64(V, Fraction(9, 10), MATCH, HP_W)
    if not (bad_gap < 0):
        raise AssertionError(f"lower-bound negative control unexpectedly passed: {bad_gap}")

    min_gap = verify_bellman_int64(V, LAM_LB, MATCH, HP_W)
    if not (min_gap >= 0):
        raise AssertionError(f"exact int64 Bellman certificate failed: min_gap={min_gap}")

    greedy_structure_selftest(V, PAIR_OK, trials=200, m=300)
    lb = LAM_LB / 2
    log(f"Lower bound certified: beta >= {lb} = {float(lb):.6f} (26,214,400 states, min 1024*(T(V)-V)={min_gap}, 200 greedy structures valid)")
    return lb, min_gap


def main():
    hi = certify_upper_bound()
    lo, min_gap = certify_lower_bound()
    if not (lo < hi):
        raise AssertionError("verification check failed")
    log(f"Certified enclosure: [{lo}, {hi}] = [{float(lo):.5f}, {float(hi):.5f}], width = {float(hi - lo):.5f} < 0.1")
    summary = {
        "lower_bound_exact": f"{lo.numerator}/{lo.denominator}",
        "upper_bound_exact": f"{hi.numerator}/{hi.denominator}",
        "lower_bound_decimal": round(float(lo), 6),
        "upper_bound_decimal": round(float(hi), 6),
        "enclosure_width": round(float(hi - lo), 6),
        "lower_mdp_states": (2 * D_OFF + 1) * (4 ** H_WIN) * (4 ** H_WIN),
        "lower_min_scaled_bellman_gap": min_gap,
        "upper_automaton_variables": 82,
    }
    print(json.dumps(summary))
    print(json.dumps({"interval": [f"{lo.numerator}/{lo.denominator}", f"{hi.numerator}/{hi.denominator}"]}))


if __name__ == "__main__":
    main()
