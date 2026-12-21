"""Exact rational certifier settling Question (b) of ctln-target-free-clique-smallest-counterexample:
exhibits an explicit 11-neuron counterexample to the CTLN target-free clique conjecture at the
standard parameters (eps, delta) = (1/4, 1/2), and proves 6 <= n_min(1/4, 1/2) <= 11.

Uses ONLY the Python 3 standard library (fractions.Fraction, itertools, json, sys) with zero
floating-point operations anywhere:
  1. Certifies the 11-neuron witness at (eps, delta) = (1/4, 1/2) with full support sigma = [11]:
       - parameter legality: delta = 1/2 > 0 and 0 < eps = 1/4 < delta/(1 + delta) = 1/3,
       - loopless non-clique digraph (89 directed edges, 21 missing off-diagonal directed edges),
       - exact rational solve (I - W) x* = 1 with zero residual and strict positivity x*_i > 0,
       - exact integer Faddeev-LeVerrier characteristic polynomial of (-I + W) with built-in
         Cayley-Hamilton zero-matrix verification,
       - exact Routh-Hurwitz stability via unpivoted rational LU (all 11 pivots > 0, so every
         eigenvalue of -I + W has strictly negative real part).
  2. Exhaustively enumerates all non-isomorphic loopless digraphs on m in {2, 3, 4, 5} vertices
     (verifying the Orbit-Stabilizer sum m!/|Aut(G)| == 2^(m(m-1)) -> 3, 16, 218, 9608 graphs)
     and proves over Q that NO support of size <= 5 admits a non-clique linearly stable fixed point
     at (eps, delta) = (1/4, 1/2); since any clique with an external target has positive off-support
     input theta*eps/(m - (m-1)*eps) > 0, this proves n_min(1/4, 1/2) >= 6 from scratch.
  3. Built-in 5/5 failing-first negative controls (clique, non-positive fixed point, positive-but-
     unstable graph, illegal parameters, self-loop).
"""
import itertools
import json
import sys
from fractions import Fraction
from math import factorial, gcd


WITNESS_11_ROWS = (
    "01101111111",
    "10110001111",
    "10010011111",
    "10100111111",
    "11110110111",
    "11111010111",
    "11100001111",
    "10111110111",
    "11011111001",
    "10011111101",
    "11101111100",
)


def exact_solve_q(A_in, b_in):
    """Exact Gaussian elimination over Fraction; returns x or None if singular."""
    n = len(A_in)
    A = [[Fraction(v) for v in row] for row in A_in]
    b = [Fraction(v) for v in b_in]
    for col in range(n):
        piv = -1
        for row in range(col, n):
            if A[row][col] != 0:
                piv = row
                break
        if piv < 0:
            return None
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
        piv_val = A[col][col]
        for row in range(col + 1, n):
            if A[row][col] == 0:
                continue
            fac = A[row][col] / piv_val
            A[row][col] = Fraction(0)
            for j in range(col + 1, n):
                A[row][j] -= fac * A[col][j]
            b[row] -= fac * b[col]
    x = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        acc = b[i]
        for j in range(i + 1, n):
            acc -= A[i][j] * x[j]
        x[i] = acc / A[i][i]
    return x


def exact_charpoly_plus_int_matrix(M):
    """Exact integer coefficients a[0..n] of q(mu) = det(mu*I + M), verified by Cayley-Hamilton."""
    n = len(M)
    c = [0] * (n + 1)
    c[0] = 1
    C = [list(row) for row in M]
    c[1] = -sum(C[i][i] for i in range(n))
    for k in range(2, n + 1):
        for i in range(n):
            C[i][i] += c[k - 1]
        Cnext = [[0] * n for _ in range(n)]
        for i in range(n):
            Mi = M[i]
            Cni = Cnext[i]
            for t in range(n):
                mit = Mi[t]
                if mit:
                    Ct = C[t]
                    for j in range(n):
                        Cni[j] += mit * Ct[j]
        C = Cnext
        tr = sum(C[i][i] for i in range(n))
        if not (tr % k == 0):
            raise AssertionError(f"Faddeev-LeVerrier trace not divisible by {k}")
        c[k] = -(tr // k)
    for i in range(n):
        C[i][i] += c[n]
    for i in range(n):
        for j in range(n):
            if not (C[i][j] == 0):
                raise AssertionError("Cayley-Hamilton zero-matrix check failed")
    return [(-c[k] if (k & 1) else c[k]) for k in range(n + 1)]


def exact_routh_hurwitz(a):
    """Exact rational unpivoted LU check on Hurwitz matrix H of q(mu) = sum_{k=0}^n a_k mu^{n-k}."""
    n = len(a) - 1
    if any(ak <= 0 for ak in a):
        return False, []
    H = [
        [Fraction(a[2 * r - c + 1]) if 0 <= 2 * r - c + 1 <= n else Fraction(0) for c in range(n)]
        for r in range(n)
    ]
    pivots = []
    for col in range(n):
        piv = H[col][col]
        if piv <= 0:
            return False, pivots
        pivots.append(piv)
        for row in range(col + 1, n):
            if H[row][col] == 0:
                continue
            fac = H[row][col] / piv
            H[row][col] = Fraction(0)
            for j in range(col + 1, n):
                H[row][j] -= fac * H[col][j]
    return True, pivots


def verify_ctln_counterexample(G, eps: Fraction, delta: Fraction):
    """Verify full-support CTLN counterexample on digraph G at parameters (eps, delta).
    Returns (ok, reason, details).
    """
    n = len(G)
    if n < 2:
        return False, "invalid_n", {}
    if not (eps > 0 and delta > 0 and eps < delta / (1 + delta)):
        return False, "illegal_parameters", {}
    missing_edges = 0
    for i in range(n):
        if len(G[i]) != n:
            return False, "bad_shape", {}
        if G[i][i] != 0:
            return False, "self_loop", {}
        for j in range(n):
            if i != j:
                if G[i][j] not in (0, 1):
                    return False, "bad_entry", {}
                if G[i][j] == 0:
                    missing_edges += 1
    if missing_edges == 0:
        return False, "is_clique", {}

    # Scale I - W by common denominator D = lcm(eps.denominator, delta.denominator)
    D = (eps.denominator * delta.denominator) // gcd(eps.denominator, delta.denominator)
    w_edge = int((1 - eps) * D)        # (I - W)_{ij} for j -> i (i != j)
    w_non = int((1 + delta) * D)       # (I - W)_{ij} for j -/> i (i != j)

    M = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                M[i][j] = D
            elif G[i][j] == 1:
                M[i][j] = w_edge
            else:
                M[i][j] = w_non

    rhs = [Fraction(D)] * n
    x = exact_solve_q(M, rhs)
    if x is None:
        return False, "singular_I_minus_W", {}

    # Exact residual check M x == D * 1
    for i in range(n):
        res = sum(M[i][j] * x[j] for j in range(n)) - Fraction(D)
        if not (res == 0):
            raise AssertionError("verification check failed")
    if any(xi <= 0 for xi in x):
        return False, "non_positive_fixed_point", {}

    # -I + W = -(1/D) M is Hurwitz-stable iff q(mu) = det(mu*I + M) is Hurwitz-stable
    a = exact_charpoly_plus_int_matrix(M)
    rh_ok, pivots = exact_routh_hurwitz(a)
    if not rh_ok:
        return False, "not_hurwitz_stable", {}

    det_minors = []
    acc = Fraction(1)
    for p in pivots:
        acc *= p
        det_minors.append(acc)

    return True, "certified", {
        "n": n,
        "eps": str(eps),
        "delta": str(delta),
        "directed_edges": n * (n - 1) - missing_edges,
        "missing_directed_edges": missing_edges,
        "x_star": [str(xi) for xi in x],
        "min_x_star": str(min(x)),
        "scaled_charpoly_det_mu_I_plus_D_I_minus_W": [str(ak) for ak in a],
        "hurwitz_leading_minors_positive": all(dm > 0 for dm in det_minors),
        "hurwitz_pivot_count": len(pivots),
    }


def prove_no_counterexample_up_to_5_at_std_params():
    """Exhaustive canonical enumeration over all loopless digraphs of size m in {2, 3, 4, 5}
    proving that NO non-clique support of size <= 5 is a stable CTLN fixed point at (1/4, 1/2).
    """
    eps = Fraction(1, 4)
    delta = Fraction(1, 2)
    expected_canon = {2: 3, 3: 16, 4: 218, 5: 9608}
    counts = {}

    for m in (2, 3, 4, 5):
        perms = list(itertools.permutations(range(m)))
        off_pos = [(i, j) for i in range(m) for j in range(m) if i != j]
        nbits = m * (m - 1)
        pos_idx = {pair: k for k, pair in enumerate(off_pos)}
        perm_maps = []
        for p in perms:
            perm_maps.append(tuple(pos_idx[(p[i], p[j])] for (i, j) in off_pos))

        seen = [False] * (1 << nbits)
        orbit_sum = 0
        canon_graphs = 0
        m_fact = factorial(m)

        for mask in range(1 << nbits):
            if seen[mask]:
                continue
            aut = 0
            orb = set()
            for pmap in perm_maps:
                pm = 0
                for dst_bit, src_bit in enumerate(pmap):
                    if (mask >> src_bit) & 1:
                        pm |= (1 << dst_bit)
                if pm == mask:
                    aut += 1
                orb.add(pm)
            for pm in orb:
                seen[pm] = True
            orbit_sum += m_fact // aut
            canon_graphs += 1

            if mask == (1 << nbits) - 1:
                continue  # clique (cannot be a non-target-free counterexample support)

            G = [[0] * m for _ in range(m)]
            for bit_k, (i, j) in enumerate(off_pos):
                if (mask >> bit_k) & 1:
                    G[i][j] = 1
            ok, _, _ = verify_ctln_counterexample(G, eps, delta)
            if not (not ok):
                raise AssertionError(f"unexpected counterexample at m={m}, mask={mask}")

        if not (orbit_sum == (1 << nbits)):
            raise AssertionError(f"Orbit-Stabilizer mismatch at m={m}")
        if not (canon_graphs == expected_canon[m]):
            raise AssertionError(f"canonical count mismatch at m={m}: {canon_graphs}")
        counts[m] = canon_graphs

    return counts


def run_negative_controls():
    eps = Fraction(1, 4)
    delta = Fraction(1, 2)
    # 1. Clique K_6 -> rejected as clique
    k6 = [[0 if i == j else 1 for j in range(6)] for i in range(6)]
    ok, reason, _ = verify_ctln_counterexample(k6, eps, delta)
    if not (not ok and reason == "is_clique"):
        raise AssertionError("verification check failed")

    # 2. Graph with non-positive solution (star into vertex 0)
    star6 = [[1 if (i == 0 and j > 0) else 0 for j in range(6)] for i in range(6)]
    ok, reason, _ = verify_ctln_counterexample(star6, eps, delta)
    if not (not ok and reason == "non_positive_fixed_point"):
        raise AssertionError("verification check failed")

    # 3. Symmetric positive fixed point that is NOT Hurwitz-stable: K_6 minus directed 6-cycle
    k6_minus_c6 = [
        [0 if (i == j or j == (i + 1) % 6) else 1 for j in range(6)]
        for i in range(6)
    ]
    ok, reason, _ = verify_ctln_counterexample(k6_minus_c6, eps, delta)
    if not (not ok and reason == "not_hurwitz_stable"):
        raise AssertionError("verification check failed")

    # 4. Illegal parameters (eps = 1/2, delta = 1/2 violates eps < delta/(1+delta) = 1/3)
    G11 = [[int(ch) for ch in row] for row in WITNESS_11_ROWS]
    ok, reason, _ = verify_ctln_counterexample(G11, Fraction(1, 2), Fraction(1, 2))
    if not (not ok and reason == "illegal_parameters"):
        raise AssertionError("verification check failed")

    # 5. Self-loop tamper
    G_loop = [list(row) for row in G11]
    G_loop[0][0] = 1
    ok, reason, _ = verify_ctln_counterexample(G_loop, eps, delta)
    if not (not ok and reason == "self_loop"):
        raise AssertionError("verification check failed")


def main():
    run_negative_controls()
    canon_counts = prove_no_counterexample_up_to_5_at_std_params()

    G11 = [[int(ch) for ch in row] for row in WITNESS_11_ROWS]
    ok, reason, cert11 = verify_ctln_counterexample(G11, Fraction(1, 4), Fraction(1, 2))
    if not (ok and reason == "certified"):
        raise AssertionError(f"11-neuron witness failed: {reason}")

    print(
        f"Certified Question (b) = YES at (eps, delta) = (1/4, 1/2): n=11 witness verified over Q "
        f"(min x* = {cert11['min_x_star']}), exhaustive m<=5 non-existence ({canon_counts}), "
        f"and 5/5 negative controls rejected.",
        file=sys.stderr,
    )
    out = {
        "question_b_standard_parameters": {
            "answer": "YES",
            "eps": "1/4",
            "delta": "1/2",
            "n_min_enclosure_at_standard_params": ["6", "11"],
            "exhaustive_nonexistence_canonical_digraphs_checked": {str(k): v for k, v in canon_counts.items()},
            "witness_n11_adjacency_rows": list(WITNESS_11_ROWS),
            "certificate": cert11,
        }
    }
    print(json.dumps(out))
    print(json.dumps({"interval": ["6", "11"]}))


if __name__ == "__main__":
    main()
