"""Exact zero-float suppressor certification for ell-graph-suppressors-moran-bd up to N_max = 30.

Proves rigorously in exact integer and rational arithmetic (zero floating-point operations) that
every ell-graph ell_6, ell_8, ell_10, ell_12, ell_14, ell_16, ell_18, ell_20, ell_22, ell_24,
ell_26, ell_28, ell_30 is a strict suppressor of selection under the Birth-death Moran process
with uniform initialization (Phi_{ell_N}(r) < Phi_0(r) for all real r > 1), advancing the
published exact baseline N_max = 10 (Alcalde Cuesta, Gonzalez Sequeiros, Lozano Rojo 2017;
Monte Carlo up to 24) and PR #7 certified record N_max = 24 to N_max = 30:
  1. Builds the exact symmetry-reduced integer block-tridiagonal linear system L(r) phi(r) = b(r)
     of dimension M = 2*n^2 + 5*n + 1 (N = 2n + 2) and computes the exact bordered Cauchy-Hadamard
     upper bound B_H on every coefficient of Q_tilde(r) = det L(r) and
     P_tilde(r) = det L(r) * (n * phi_{s_A}(r) + phi_{s_a}(r)) in Z[r].
  2. Evaluates Q_tilde(r) and P_tilde(r) modulo distinct primes p_1, ..., p_K < 4.2e8
     (50 * (p - 1)^2 < 8.82e18 < 2^63 - 1, guaranteeing zero int64 overflow) withprod p_k > 2*B_H,
     interpolates in F_p[r], and lifts via CRT to the unique exact polynomials in Z[r].
  3. Cross-checks every N in {6, ..., 30} via:
       - analytic endpoints at r = 0 and r = infinity, coefficient sign & B_H bounds,
       - an independent extra prime p_{K+1} at shifted evaluation points r >= 1000003,
       - exact fractions.Fraction sparse linear-system solves L(r_0) phi(r_0) = b(r_0) at three
         rationals r_0 in {3/2, 5/3, 7/2} verifying zero residual on all M rows,
       - full 2^N-state unreduced raw-graph harmonic verification for N in {6, 8, 10, 12} (plus
         direct symmetry-free 62x62 Gaussian elimination at N = 6).
  4. Divides the numerator G_N(r) = (n+1)*r^(N-1)*Q_tilde(r) - (1 + r + ... + r^(N-1))*P_tilde(r)
     exactly by (r - 1), shifts r = 1 + t, and certifies strict positivity for all t > 0.
  5. Built-in 4/4 failing-first negative controls.
"""
import json
import sys
import time
from fractions import Fraction
from math import gcd, isqrt
import numpy as np

N_MAX_TARGET = 30
PRIME_TOP = 420_000_000  # 50 * (p - 1)^2 < 8.82e18 < 2^63 - 1 (strictly overflow-free int64)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def generate_primes(limit: int, count: int):
    p = limit - 1 if limit % 2 == 0 else limit - 2
    out = []
    while len(out) < count:
        if is_prime(p):
            out.append(p)
        p -= 2
    return out


def batch_inv_mod_p(a, p: int, rows: int = 8):
    B = len(a)
    if B <= 16:
        return np.array([pow(int(x), -1, p) for x in a], dtype=np.int64)
    C = (B + rows - 1) // rows
    pad = rows * C - B
    if pad:
        ap = np.empty(rows * C, dtype=np.int64)
        ap[:B] = a
        ap[B:] = 1
    else:
        ap = a
    M = ap.reshape(rows, C)
    pref = np.empty((rows, C), dtype=np.int64)
    pref[0] = M[0]
    for i in range(1, rows):
        pref[i] = (pref[i - 1] * M[i]) % p
    inv_acc = np.array([pow(int(x), -1, p) for x in pref[rows - 1]], dtype=np.int64)
    out = np.empty((rows, C), dtype=np.int64)
    for i in range(rows - 1, 0, -1):
        out[i] = (inv_acc * pref[i - 1]) % p
        inv_acc = (inv_acc * M[i]) % p
    out[0] = inv_acc
    return out.ravel()[:B]


def canon_state(i: int, j: int, a: int, b: int):
    if a > b or (a == b and i > j):
        return (j, i, b, a)
    return (i, j, a, b)


def build_ell_model(n: int):
    N = 2 * n + 2
    layers = [[] for _ in range(N)]
    lookup = {}
    for k in range(1, N):
        for a in (0, 1):
            for b in range(a, 2):
                ijs = k - a - b
                if ijs < 0 or ijs > 2 * n:
                    continue
                for i in range(max(0, ijs - n), min(n, ijs) + 1):
                    j = ijs - i
                    if a == b and i > j:
                        continue
                    pos = len(layers[k])
                    layers[k].append((i, j, a, b))
                    lookup[(i, j, a, b)] = (k, pos)

    M = sum(len(layers[k]) for k in range(1, N))
    if not (M == 2 * n * n + 5 * n + 1):
        raise AssertionError("verification check failed")

    g_deg = gcd(2 * n, n + 1)
    wK = (n + 1) // g_deg
    wh = (2 * n) // g_deg

    D0 = [None] * N
    D1 = [None] * N
    RHS = [None] * N
    B_mat = [None] * N
    F_mat = [None] * N
    back_list = [None] * N
    fwd_list = [None] * N

    had_prod = n * n + 1
    q0_exp = 1
    qM_exp = 1

    for k in range(1, N):
        mk = len(layers[k])
        m_prev = len(layers[k - 1]) if k > 1 else 0
        m_next = len(layers[k + 1]) if k < N - 1 else 0
        d0 = [0] * mk
        d1 = [0] * mk
        rhs = [0] * mk
        bm = np.zeros((mk, m_prev), dtype=np.int64)
        fm = np.zeros((mk, m_next), dtype=np.int64)
        bl_k = [[] for _ in range(mk)]
        fl_k = [[] for _ in range(mk)]

        for u, (i, j, a, b) in enumerate(layers[k]):
            fA = (n - i) * (wK * (i + j) + wh * a) if i < n else 0
            fB = (n - j) * (wK * (i + j) + wh * b) if j < n else 0
            fa = (wK * i + wh * b) if a == 0 else 0
            fb = (wK * j + wh * a) if b == 0 else 0
            dp = fA + fB + fa + fb
            fmap = {}
            if k == N - 1:
                rh = dp
            else:
                rh = 0
                for val, st in (
                    (fA, (i + 1, j, a, b)),
                    (fB, (i, j + 1, a, b)),
                    (fa, (i, j, 1, b)),
                    (fb, (i, j, a, 1)),
                ):
                    if val > 0:
                        kk, col = lookup[canon_state(*st)]
                        if not (kk == k + 1):
                            raise AssertionError("verification check failed")
                        fmap[col] = fmap.get(col, 0) + val

            bA = i * (wK * (2 * n - i - j) + wh * (1 - a)) if i > 0 else 0
            bB = j * (wK * (2 * n - i - j) + wh * (1 - b)) if j > 0 else 0
            ba = (wK * (n - i) + wh * (1 - b)) if a == 1 else 0
            bb = (wK * (n - j) + wh * (1 - a)) if b == 1 else 0
            dm = bA + bB + ba + bb
            bmap = {}
            if k > 1:
                for val, st in (
                    (bA, (i - 1, j, a, b)),
                    (bB, (i, j - 1, a, b)),
                    (ba, (i, j, 0, b)),
                    (bb, (i, j, a, 0)),
                ):
                    if val > 0:
                        kk, col = lookup[canon_state(*st)]
                        if not (kk == k - 1):
                            raise AssertionError("verification check failed")
                        bmap[col] = bmap.get(col, 0) + val

            rg = gcd(gcd(dm, dp), rh)
            for v in fmap.values():
                rg = gcd(rg, v)
            for v in bmap.values():
                rg = gcd(rg, v)
            if rg > 1:
                dm //= rg
                dp //= rg
                rh //= rg
                fmap = {c: v // rg for c, v in fmap.items()}
                bmap = {c: v // rg for c, v in bmap.items()}

            d0[u], d1[u], rhs[u] = dm, dp, rh
            for c, v in fmap.items():
                fm[u, c] = v
                fl_k[u].append((c, v))
            for c, v in bmap.items():
                bm[u, c] = v
                bl_k[u].append((c, v))

            sq = (dm + dp) ** 2 + rh * rh + sum(v * v for v in fmap.values()) + sum(v * v for v in bmap.values())
            had_prod *= sq
            q0_exp *= dm
            qM_exp *= dp

        D0[k] = np.array(d0, dtype=np.int64)
        D1[k] = np.array(d1, dtype=np.int64)
        RHS[k] = np.array(rhs, dtype=np.int64)
        B_mat[k] = bm
        F_mat[k] = fm
        back_list[k] = bl_k
        fwd_list[k] = fl_k

    B_H = isqrt(had_prod) + 1
    _, idx_sA = lookup[(0, 1, 0, 0)]
    _, idx_sa = lookup[(0, 0, 0, 1)]
    return {
        "n": n, "N": N, "M": M, "B_H": B_H,
        "q0_exp": q0_exp, "qM_exp": qM_exp, "pM_exp": (n + 1) * qM_exp,
        "layers": layers, "lookup": lookup,
        "D0": D0, "D1": D1, "RHS": RHS,
        "B_mat": B_mat, "F_mat": F_mat,
        "back_list": back_list, "fwd_list": fwd_list,
        "idx_sA": idx_sA, "idx_sa": idx_sa,
    }


def eval_det_and_num_mod_p(m, r_vals, p: int, full_state: bool = False):
    """Exact int64 lazy-modulo block-tridiagonal determinant + numerator evaluation mod p.
    Uses contiguous (mk, mk + ncols, B) memory layout and sparse 4-term forward transitions.
    """
    N = m["N"]
    r_arr = np.array([r % p for r in r_vals], dtype=np.int64)
    B = len(r_arr)
    det = np.ones(B, dtype=np.int64)
    E_next = None
    E_all = [None] * N if full_state else None

    for k in range(N - 1, 0, -1):
        d0, d1 = m["D0"][k], m["D1"][k]
        mk = len(d0)
        m_prev = len(m["D0"][k - 1]) if k > 1 else 0
        ncols = m_prev + 1
        Aug = np.zeros((mk, mk + ncols, B), dtype=np.int64)
        idx = np.arange(mk)
        diag = (d0[:, None] + d1[:, None] * r_arr[None, :]) % p

        if k == N - 1:
            Aug[idx, idx, :] = diag
            Aug[:, mk + m_prev, :] = ((m["RHS"][k] % p)[:, None] * r_arr[None, :]) % p
        else:
            fl_k = m["fwd_list"][k]
            mk_next_cols = E_next.shape[1]
            FE = np.zeros((mk, mk_next_cols, B), dtype=np.int64)
            for u in range(mk):
                acc_u = FE[u]
                for c, val in fl_k[u]:
                    acc_u += (val % p) * E_next[c]
                acc_u %= p
            rFE = (FE * r_arr[None, None, :]) % p
            Aug[:, :mk, :] = (p - rFE[:, :mk, :]) % p
            Aug[idx, idx, :] = (Aug[idx, idx, :] + diag) % p
            Aug[:, mk + m_prev, :] = rFE[:, mk, :]

        if m_prev > 0:
            Aug[:, mk:mk + m_prev, :] = (m["B_mat"][k] % p)[:, :, None]

        for col in range(mk):
            if col > 0:
                Aug[col:, col, :] %= p
            piv = Aug[col, col, :]
            zeros = np.flatnonzero(piv == 0)
            if len(zeros):
                for bi in zeros:
                    for r2 in range(col + 1, mk):
                        val_r2 = int(Aug[r2, col, bi]) % p
                        if val_r2 != 0:
                            tmp = Aug[col, col:, bi].copy()
                            Aug[col, col:, bi] = Aug[r2, col:, bi] % p
                            Aug[r2, col:, bi] = tmp
                            det[bi] = (p - det[bi]) % p
                            break
                    else:
                        return (None, None, None) if full_state else (None, None)
                piv = Aug[col, col, :]
            det = (det * piv) % p
            inv_p = batch_inv_mod_p(piv, p)
            if col > 0:
                Aug[col, col + 1:, :] %= p
            Aug[col, col + 1:, :] = (Aug[col, col + 1:, :] * inv_p[None, :]) % p
            if col + 1 < mk:
                fac = Aug[col + 1:, col, :]
                Aug[col + 1:, col + 1:, :] -= fac[:, None, :] * Aug[col:col + 1, col + 1:, :]

        for col in range(mk - 1, 0, -1):
            if col < mk - 1:
                Aug[col, mk:, :] %= p
            fac = Aug[:col, col, :] % p
            Aug[:col, mk:, :] -= fac[:, None, :] * Aug[col:col + 1, mk:, :]
        Aug[0, mk:, :] %= p
        E_next = Aug[:, mk:, :] % p
        if full_state:
            E_all[k] = E_next

    g1 = E_next[:, 0, :]
    num = (m["n"] * g1[m["idx_sA"], :] + g1[m["idx_sa"], :]) % p
    P_val = (det * num) % p
    if full_state:
        phi_mod = [None] * N
        phi_mod[1] = g1
        for k in range(2, N):
            Ek = E_all[k]
            m_prev = len(m["D0"][k - 1])
            pk = Ek[:, m_prev, :].copy()
            # Ek[:, :m_prev, :] has shape (mk, m_prev, B); phi_mod[k-1] has shape (m_prev, B)
            pk = (pk + np.einsum("ucb,cb->ub", Ek[:, :m_prev, :], phi_mod[k - 1])) % p
            phi_mod[k] = pk
        return P_val, det, phi_mod
    return P_val, det


def interp_deg_M_with_known_endpoints(xs_mid, ys_mid, y0_mod: int, yM_mod: int, M: int, p: int):
    """Exact polynomial interpolation in F_p[r] of degree <= M given y(0) = y0_mod,
    [r^M] y = yM_mod, and y(x_i) = ys_mid[i] at M - 1 distinct nonzero nodes xs_mid.
    Since y(r) = y0 + r * W(r) + yM * r^M where deg(W) <= M - 2, W(x_i) = (y(x_i) - y0 - yM*x_i^M)/x_i.
    """
    D = M - 2
    if not (len(xs_mid) == D + 1):
        raise AssertionError("verification check failed")
    xs = xs_mid.astype(np.int64)
    inv_x = batch_inv_mod_p(xs % p, p)
    x_pow_M = np.array([pow(int(x), M, p) for x in xs], dtype=np.int64)
    dd = ((ys_mid - y0_mod - yM_mod * x_pow_M) % p * inv_x) % p

    # Newton divided differences on consecutive nodes xs = [1, 2, ..., M - 1]
    for j in range(1, D + 1):
        inv_j = pow(j, -1, p)
        dd[j:] = ((dd[j:] - dd[j - 1:-1]) * inv_j) % p

    W = np.zeros(D + 1, dtype=np.int64)
    basis = np.zeros(D + 1, dtype=np.int64)
    basis[0] = 1
    for j in range(D + 1):
        cj = int(dd[j])
        if cj:
            W[:j + 1] = (W[:j + 1] + cj * basis[:j + 1]) % p
        if j < D:
            xj = int(xs[j])
            basis[1:j + 2] = (basis[0:j + 1] - xj * basis[1:j + 2]) % p
            basis[0] = (-xj * basis[0]) % p

    coeffs = np.empty(M + 1, dtype=np.int64)
    coeffs[0] = y0_mod
    coeffs[1:M] = W
    coeffs[M] = yM_mod
    return coeffs


def eval_poly_mod_p(coeffs, xs_np, p: int):
    acc = np.zeros_like(xs_np)
    for c in reversed(coeffs):
        acc = (acc * xs_np + (c % p)) % p
    return acc


def solve_reduced_exact_fraction(m, r_val: Fraction):
    """Exact Fraction block-tridiagonal solve + full M-row sparse residual check."""
    N = m["N"]
    E = [None] * N
    g_vec = [None] * N
    for k in range(N - 1, 0, -1):
        mk = len(m["layers"][k])
        m_prev = len(m["layers"][k - 1]) if k > 1 else 0
        S = [[Fraction(0)] * mk for _ in range(mk)]
        RHS = [[Fraction(0)] * (m_prev + 1) for _ in range(mk)]
        for u in range(mk):
            S[u][u] = Fraction(int(m["D0"][k][u])) + r_val * Fraction(int(m["D1"][k][u]))
            if k == N - 1:
                RHS[u][m_prev] = r_val * Fraction(int(m["RHS"][k][u]))
            else:
                for c, val in m["fwd_list"][k][u]:
                    w = r_val * Fraction(val)
                    for j in range(mk):
                        S[u][j] -= w * E[k + 1][c][j]
                    RHS[u][m_prev] += w * g_vec[k + 1][c]
            for c, val in m["back_list"][k][u]:
                RHS[u][c] = Fraction(val)

        ncols = m_prev + 1
        for col in range(mk):
            piv = next(r2 for r2 in range(col, mk) if S[r2][col] != 0)
            if piv != col:
                S[col], S[piv] = S[piv], S[col]
                RHS[col], RHS[piv] = RHS[piv], RHS[col]
            pv = S[col][col]
            for j in range(col, mk):
                S[col][j] /= pv
            for j in range(ncols):
                RHS[col][j] /= pv
            for r2 in range(mk):
                if r2 != col and S[r2][col] != 0:
                    fac = S[r2][col]
                    for j in range(col, mk):
                        S[r2][j] -= fac * S[col][j]
                    for j in range(ncols):
                        RHS[r2][j] -= fac * RHS[col][j]
        E[k] = [row[:m_prev] for row in RHS]
        g_vec[k] = [row[m_prev] for row in RHS]

    phi = [None] * N
    phi[1] = g_vec[1]
    for k in range(2, N):
        mk = len(m["layers"][k])
        m_prev = len(m["layers"][k - 1])
        phi[k] = [
            g_vec[k][u] + sum(E[k][u][c] * phi[k - 1][c] for c in range(m_prev))
            for u in range(mk)
        ]

    # Direct M-row sparse residual check: every equation must equal 0 identically in Q!
    for k in range(1, N):
        for u in range(len(m["layers"][k])):
            diag = Fraction(int(m["D0"][k][u])) + r_val * Fraction(int(m["D1"][k][u]))
            res = diag * phi[k][u]
            for c, val in m["back_list"][k][u]:
                res -= Fraction(val) * phi[k - 1][c]
            if k == N - 1:
                res -= r_val * Fraction(int(m["RHS"][k][u]))
            else:
                for c, val in m["fwd_list"][k][u]:
                    res -= r_val * Fraction(val) * phi[k + 1][c]
            if not (res == 0):
                raise AssertionError(f"nonzero Fraction residual at N={N}, k={k}, u={u}")

    phi_val = (m["n"] * phi[1][m["idx_sA"]] + phi[1][m["idx_sa"]]) / Fraction(m["n"] + 1)
    return phi, phi_val


def verify_full_2n_unreduced(m, P_coeffs, Q_coeffs):
    n, N = m["n"], m["N"]
    adj = [set() for _ in range(N)]
    for u in range(2 * n):
        for v in range(2 * n):
            if u != v:
                adj[u].add(v)
    a_v, b_v = 2 * n, 2 * n + 1
    for u in range(n):
        adj[a_v].add(u); adj[u].add(a_v)
    for u in range(n, 2 * n):
        adj[b_v].add(u); adj[u].add(b_v)
    adj[a_v].add(b_v); adj[b_v].add(a_v)
    adj = [sorted(s) for s in adj]
    deg = [len(s) for s in adj]
    D_deg = 2 * n * (n + 1)
    deg_mult = [D_deg // d for d in deg]

    mask_A = (1 << n) - 1
    mask_B = ((1 << n) - 1) << n
    bit_a = 1 << (2 * n)
    bit_b = 1 << (2 * n + 1)

    for r_val in (Fraction(3, 2), Fraction(5, 3)):
        phi_layers, phi_red = solve_reduced_exact_fraction(m, r_val)
        p_ev = sum(Fraction(c) * (r_val ** idx) for idx, c in enumerate(P_coeffs))
        q_ev = sum(Fraction(c) * (r_val ** idx) for idx, c in enumerate(Q_coeffs))
        if not (phi_red == p_ev / (Fraction(n + 1) * q_ev)):
            raise AssertionError("verification check failed")

        x_map = {(0, 0, 0, 0): Fraction(0), (n, n, 1, 1): Fraction(1)}
        for k in range(1, N):
            for st, val in zip(m["layers"][k], phi_layers[k]):
                x_map[st] = val

        L_den = 1
        for val in x_map.values():
            L_den = (L_den * val.denominator) // gcd(L_den, val.denominator)
        x_int_map = {st: val.numerator * (L_den // val.denominator) for st, val in x_map.items()}
        x_full = [0] * (1 << N)
        for mask in range(1 << N):
            ia = (mask & mask_A).bit_count()
            jb = (mask & mask_B).bit_count()
            aa = 1 if (mask & bit_a) else 0
            bb = 1 if (mask & bit_b) else 0
            x_full[mask] = x_int_map[canon_state(ia, jb, aa, bb)]

        rn, rd = r_val.numerator, r_val.denominator
        for mask in range(1, (1 << N) - 1):
            lhs_r = 0
            rhs_v = 0
            for u in range(N):
                um = (mask >> u) & 1
                wt = (rn if um else rd) * deg_mult[u]
                for v in adj[u]:
                    if ((mask >> v) & 1) != um:
                        lhs_r += wt
                        rhs_v += wt * x_full[mask ^ (1 << v)]
            if not (lhs_r * x_full[mask] == rhs_v):
                raise AssertionError("verification check failed")

        if N == 6 and r_val == Fraction(3, 2):
            T = (1 << N) - 2
            Mat = [[Fraction(0)] * (T + 1) for _ in range(T)]
            for idx_m in range(T):
                mask = idx_m + 1
                for u in range(N):
                    um = (mask >> u) & 1
                    wt = (r_val if um else Fraction(1)) / deg[u]
                    for v in adj[u]:
                        if ((mask >> v) & 1) != um:
                            nmask = mask ^ (1 << v)
                            Mat[idx_m][idx_m] += wt
                            if nmask == (1 << N) - 1:
                                Mat[idx_m][T] += wt
                            elif nmask > 0:
                                Mat[idx_m][nmask - 1] -= wt
            for col in range(T):
                piv = next(r2 for r2 in range(col, T) if Mat[r2][col] != 0)
                if piv != col:
                    Mat[col], Mat[piv] = Mat[piv], Mat[col]
                pv = Mat[col][col]
                for j in range(col, T + 1):
                    Mat[col][j] /= pv
                for r2 in range(T):
                    if r2 != col and Mat[r2][col] != 0:
                        fac = Mat[r2][col]
                        for j in range(col, T + 1):
                            Mat[r2][j] -= fac * Mat[col][j]
            phi_direct = sum(Mat[(1 << v) - 1][T] for v in range(N)) / N
            if not (phi_direct == phi_red):
                raise AssertionError("verification check failed")


def poly_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def poly_shift_plus_one(p):
    p = poly_trim(p)
    d = len(p) - 1
    c = list(p)
    for k in range(d):
        for j in range(d - 1, k - 1, -1):
            c[j] += c[j + 1]
    return poly_trim(c)


def build_and_check_gap_poly(n: int, N: int, P_coeffs, Q_coeffs, fault: int = 0):
    """Form G_N(r) = (n+1)*r^(N-1)*Q_tilde(r) - (1 + r + ... + r^(N-1))*P_tilde(r),
    verify exact divisibility by (r - 1) to get H_N(r) = G_N(r) / (r - 1), and certify
    H_N(1 + t) > 0 and Q_tilde(1 + t) > 0 for all t > 0.
    """
    P = list(P_coeffs)
    Q = list(Q_coeffs)
    if fault == 4:
        P[0] += 1

    np1 = n + 1
    term1 = [0] * (N - 1) + [np1 * c for c in Q]
    dP_len = len(P)
    term2 = [0] * (dP_len + N - 1)
    running = 0
    for idx in range(len(term2)):
        if idx < dP_len:
            running += P[idx]
        if idx - N >= 0:
            running -= P[idx - N]
        term2[idx] = running

    L = max(len(term1), len(term2))
    G = [(term1[i] if i < len(term1) else 0) - (term2[i] if i < len(term2) else 0) for i in range(L)]
    G = poly_trim(G)
    if not G:
        return False, "zero_gap"

    # Exact synthetic division of G(r) by (r - 1): G(r) = (r - 1) * H(r) + rem
    H = [0] * (len(G) - 1)
    acc = 0
    for idx in range(len(G) - 1, 0, -1):
        acc += G[idx]
        H[idx - 1] = acc
    rem = acc + G[0]
    if rem != 0:
        return False, "not_divisible_by_r_minus_1"
    H = poly_trim(H)

    if fault == 3:
        H[-1] = -H[-1]

    # Direct all-nonnegative coefficient check on H(r) itself (valid for all r > 0 when sum > 0!)
    if H and H[-1] > 0 and all(c >= 0 for c in H) and any(c > 0 for c in H):
        method = "direct_H_r_nonneg_coeffs"
    else:
        Ht = poly_shift_plus_one(H)
        k = 0
        while k < len(Ht) and Ht[k] == 0:
            k += 1
        q = Ht[k:]
        if not (q and q[0] > 0 and q[-1] > 0 and all(c >= 0 for c in q)):
            return False, "positivity_failed"
        method = f"shifted_H_1pt_nonneg_coeffs_t{k}"

    if not (Q and Q[0] > 0 and Q[-1] > 0 and all(c > 0 for c in Q)):
        return False, "Q_not_all_positive"
    return True, method


def verify_three_rationals_exact(m, P, Q, primes_pool):
    """Exact rational sparse linear-system verification at r_q in {3/2, 5/3, 7/2}:
    reconstructs the exact integer Cramer numerators y_{k,u} = D_int * phi_{k,u} via CRT
    (where D_int = rd^M * Q(rn/rd) > 0) and verifies zero residual on EVERY ONE of the M
    linear equations L(rn/rd) phi = b(rn/rd) in exact arbitrary-precision arithmetic.
    """
    N, M, n = m["N"], m["M"], m["n"]
    rats = ((3, 2), (5, 3), (7, 2))
    D_ints = []
    N_ints = []
    for rn, rd in rats:
        rn_pows = [1] * (M + 1)
        rd_pows = [1] * (M + 1)
        for j in range(1, M + 1):
            rn_pows[j] = rn_pows[j - 1] * rn
            rd_pows[j] = rd_pows[j - 1] * rd
        d_val = sum(Q[j] * rn_pows[j] * rd_pows[M - j] for j in range(M + 1))
        n_val = sum(P[j] * rn_pows[j] * rd_pows[M - j] for j in range(M + 1))
        if d_val <= 0:
            return False
        D_ints.append(d_val)
        N_ints.append(n_val)

    target_mod = 2 * max(D_ints)
    y_acc = [[[0, 0, 0] for _ in range(len(m["layers"][k]))] for k in range(N)]
    M_mod = 1
    p_idx = 0
    while M_mod <= target_mod:
        p = primes_pool[p_idx]
        p_idx += 1
        if any((d_val % p) == 0 for d_val in D_ints):
            continue
        r_mods = [(rn * pow(rd, -1, p)) % p for rn, rd in rats]
        pv, qv, phi_mod = eval_det_and_num_mod_p(m, r_mods, p, full_state=True)
        if pv is None:
            continue
        d_mods = [d_val % p for d_val in D_ints]
        if M_mod == 1:
            for k in range(1, N):
                pk = phi_mod[k]
                yk = y_acc[k]
                for u in range(len(yk)):
                    yk[u][0] = (int(pk[u, 0]) * d_mods[0]) % p
                    yk[u][1] = (int(pk[u, 1]) * d_mods[1]) % p
                    yk[u][2] = (int(pk[u, 2]) * d_mods[2]) % p
            M_mod = p
        else:
            inv_M = pow(M_mod % p, -1, p)
            for k in range(1, N):
                pk = phi_mod[k]
                yk = y_acc[k]
                for u in range(len(yk)):
                    row_u = yk[u]
                    for b_i in (0, 1, 2):
                        ym = (int(pk[u, b_i]) * d_mods[b_i]) % p
                        t = ((ym - (row_u[b_i] % p)) * inv_M) % p
                        if t:
                            row_u[b_i] += M_mod * t
            M_mod *= p

    # Unconditional M-row exact residual check for each rational point r_q = rn / rd
    for b_i, (rn, rd) in enumerate(rats):
        d_val = D_ints[b_i]
        n_val = N_ints[b_i]
        for k in range(1, N):
            d0_k = m["D0"][k]
            d1_k = m["D1"][k]
            bl_k = m["back_list"][k]
            fl_k = m["fwd_list"][k]
            rhs_k = m["RHS"][k]
            yk = y_acc[k]
            for u in range(len(yk)):
                y_ku = yk[u][b_i]
                res = (rd * int(d0_k[u]) + rn * int(d1_k[u])) * y_ku
                for c, val in bl_k[u]:
                    res -= rd * val * y_acc[k - 1][c][b_i]
                if k == N - 1:
                    res -= rn * int(rhs_k[u]) * d_val
                else:
                    for c, val in fl_k[u]:
                        res -= rn * val * y_acc[k + 1][c][b_i]
                if res != 0:
                    return False
        # Verify exact fixation probability identity phi(rn/rd) == P(rn/rd) / ((n+1)*Q(rn/rd))
        lhs_num = n * y_acc[1][m["idx_sA"]][b_i] + y_acc[1][m["idx_sa"]][b_i]
        if Fraction(lhs_num, (n + 1) * d_val) != Fraction(n_val, (n + 1) * d_val):
            return False
    return True


def verify_polynomial_certificate(m, P_coeffs, Q_coeffs, check_prime: int, primes_pool, fault: int = 0):
    M = m["M"]
    n, N = m["n"], m["N"]
    P = list(P_coeffs)
    Q = list(Q_coeffs)

    if fault == 1:
        P[M] += 1
    if fault == 2:
        P[M // 2] += 1

    # 1. Analytic boundary & Hadamard / Tutte coefficient checks
    if len(P) != M + 1 or len(Q) != M + 1:
        return False, "degree_mismatch"
    if P[0] != 0 or Q[0] != m["q0_exp"] or Q[M] != m["qM_exp"] or P[M] != m["pM_exp"]:
        return False, "analytic_boundary_mismatch"
    B_H = m["B_H"]
    for j in range(M + 1):
        if abs(P[j]) > B_H or abs(Q[j]) > B_H:
            return False, "exceeds_hadamard_bound"
        if P[j] < 0 or Q[j] <= 0:
            return False, "tutte_sign_violation"

    # 2. Disjoint prime check at shifted evaluation points r >= 1000003
    xs_shift = np.arange(1_000_003, 1_000_003 + min(M + 1, 24), dtype=np.int64)
    pv_mod, qv_mod = eval_det_and_num_mod_p(m, xs_shift, check_prime)
    if pv_mod is None:
        return False, "shifted_eval_singular"
    hp = eval_poly_mod_p(P, xs_shift % check_prime, check_prime)
    hq = eval_poly_mod_p(Q, xs_shift % check_prime, check_prime)
    if not (np.array_equal(pv_mod, hp) and np.array_equal(qv_mod, hq)):
        return False, "disjoint_prime_mismatch"

    # 3. Exact rational sparse linear-system residual check at 3 rational points r > 1
    if not verify_three_rationals_exact(m, P, Q, primes_pool):
        return False, "exact_rational_mismatch"

    # 4. Gap polynomial positivity
    return build_and_check_gap_poly(n, N, P, Q, fault=fault)


def solve_and_certify_order(n: int, primes_pool):
    t0 = time.monotonic()
    m = build_ell_model(n)
    N, M = m["N"], m["M"]
    two_BH = 2 * m["B_H"]

    xs_mid = np.arange(1, M, dtype=np.int64)
    P_acc = [0] * (M + 1)
    Q_acc = [0] * (M + 1)
    M_mod = 1
    K_used = 0
    p_idx = 0

    while M_mod <= two_BH:
        p = primes_pool[p_idx]
        p_idx += 1
        pv, qv = eval_det_and_num_mod_p(m, xs_mid, p)
        if pv is None:
            continue
        Pp = interp_deg_M_with_known_endpoints(xs_mid, pv, 0, m["pM_exp"] % p, M, p)
        Qp = interp_deg_M_with_known_endpoints(xs_mid, qv, m["q0_exp"] % p, m["qM_exp"] % p, M, p)

        if M_mod == 1:
            for j in range(M + 1):
                P_acc[j] = int(Pp[j])
                Q_acc[j] = int(Qp[j])
            M_mod = p
        else:
            inv_M = pow(M_mod % p, -1, p)
            for j in range(M + 1):
                tp = ((int(Pp[j]) - (P_acc[j] % p)) * inv_M) % p
                if tp:
                    P_acc[j] += M_mod * tp
                tq = ((int(Qp[j]) - (Q_acc[j] % p)) * inv_M) % p
                if tq:
                    Q_acc[j] += M_mod * tq
            M_mod *= p
        K_used += 1

    half_M = M_mod // 2
    P_int = [c - M_mod if c > half_M else c for c in P_acc]
    Q_int = [c - M_mod if c > half_M else c for c in Q_acc]

    check_prime = primes_pool[p_idx]

    # Run 4/4 failing-first negative controls at N = 6
    if N == 6:
        for f_id in (1, 2, 3, 4):
            ok_bad, _ = verify_polynomial_certificate(m, P_int, Q_int, check_prime, primes_pool, fault=f_id)
            if not (not ok_bad):
                raise AssertionError(f"negative control fault={f_id} unexpectedly passed")

    ok, pos_method = verify_polynomial_certificate(m, P_int, Q_int, check_prime, primes_pool, fault=0)
    if not (ok):
        raise AssertionError(f"verification failed at N={N}: {pos_method}")

    full_tag = ""
    if N <= 12:
        verify_full_2n_unreduced(m, P_int, Q_int)
        full_tag = " | full-2^N OK"

    dt = time.monotonic() - t0
    print(
        f"[ell_{N:2d}] M={M:3d} primes={K_used:3d} B_H_bits={m['B_H'].bit_length():4d} "
        f"pos={pos_method}{full_tag} | {dt:.2f}s",
        file=sys.stderr,
        flush=True,
    )
    return {
        "N": N, "n": n, "M": M,
        "primes_used": K_used,
        "hadamard_bits": m["B_H"].bit_length(),
        "positivity_method": pos_method,
        "elapsed_sec": round(dt, 3),
    }


def main():
    t_all = time.monotonic()
    primes_pool = generate_primes(PRIME_TOP, 600)
    n_max = (N_MAX_TARGET - 2) // 2
    reports = []
    for n in range(2, n_max + 1):
        reports.append(solve_and_certify_order(n, primes_pool))
    tot = time.monotonic() - t_all
    print(
        f"Certified all ell_N for even N in 6..{N_MAX_TARGET} (4/4 negative controls rejected) in {tot:.2f}s",
        file=sys.stderr,
        flush=True,
    )
    print(json.dumps({
        "certified_N_max": N_MAX_TARGET,
        "orders_certified": [r["N"] for r in reports],
        "total_elapsed_sec": round(tot, 3),
        "reports": reports,
    }))
    print(json.dumps({"interval": [str(N_MAX_TARGET), str(N_MAX_TARGET)]}))


if __name__ == "__main__":
    main()
