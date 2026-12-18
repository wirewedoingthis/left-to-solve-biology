#!/usr/bin/env python3
"""Certified counterexample to Delta_HSPR(n) = floor(3(n-2)/2) at n = 9.

Proves that for the Horizontal Subtree Prune and Regraft (HSPR) graph on
ranked phylogenetic trees with n = 9 leaves (|V| = 57,153,600, regular of
degree (n-1)(n-2) = 56; Collienne, Whidden, and Gavryushkin, Bull. Math.
Biol. 86, 2024, art. 24, Theorem 2 & Theorem 3):

  1. Exact small-n cross-checks (n = 4, 5, 6, 7): verifies the direct
     Theorem 3 move generator, exact regularity (n-1)(n-2), undirected
     symmetry, canonical ranked-shape orbit sum, and exact diameters
     Delta_HSPR(4..7) = 3, 4, 6, 7 = floor(3(n-2)/2).
  2. Exact fast-generator equivalence audit: exhaustively checks the
     rank-decomposed neighbor generator against the direct cluster-bitmask
     Theorem 3 definition on 100% of trees for n = 4, 5, 6 and on the full
     n = 9 witness path plus deterministic test trees.
  3. Exact distance d_HSPR(T_src, T_dst) = 11 for n = 9:
     - Upper bound d <= 11: verifies every step of an explicit 11-step
       HSPR path from T_src to T_dst under the direct Theorem 3 definition.
     - Lower bound d >= 11: performs exact unconditional bidirectional BFS
       of radius 5 from T_src and radius 5 from T_dst over the full
       57,153,600-vertex HSPR graph, proving B_5(T_src) intersect
       B_5(T_dst) = empty set.
  4. Combined with the classical upper bound Delta_HSPR(n) <= 2(n-2) = 14
     (Collienne-Whidden-Gavryushkin 2024), certifies:
       11 <= Delta_HSPR(9) <= 14,
     strictly exceeding the conjectured value floor(3(9-2)/2) = 10.
"""

import array
import json
import math
import sys
import time

# Exact vertex counts R(k) = prod_{m=2}^k C(m, 2) = k!(k-1)!/2^(k-1)
R_CNT = [1, 1, 1, 3, 18, 180, 2700, 56700, 1587600, 57153600]
C2_TBL = [k * (k - 1) // 2 for k in range(10)]

# Pair index d = j*(j-1)//2 + i for 0 <= i < j < 9
PAIR_I = []
PAIR_J = []
for _j in range(1, 9):
    for _i in range(_j):
        PAIR_I.append(_i)
        PAIR_J.append(_j)
PAIR_I = tuple(PAIR_I)
PAIR_J = tuple(PAIR_J)

# Precomputed 9-bit lookup tables for exact rank_tree step transitions:
# For any alive mask in 0..511 and any 2-bit subset sub of alive:
#   STEP_D[alive][sub] = pair index j*(j-1)//2 + i in the compressed active list
#   B2BIT[sub]         = higher set bit of sub (cleared from alive after merge)
B2BIT = [0] * 512
for _m in range(1, 512):
    if _m.bit_count() == 2:
        _lo = _m & -_m
        B2BIT[_m] = _m ^ _lo
B2BIT = tuple(B2BIT)

STEP_D = [None] * 512
for _alive in range(512):
    if _alive.bit_count() < 2:
        continue
    _row = bytearray(512)
    _bits = [b for b in range(9) if (_alive >> b) & 1]
    _nb = len(_bits)
    for _ia in range(_nb):
        _ba = 1 << _bits[_ia]
        for _ib in range(_ia + 1, _nb):
            _bb = 1 << _bits[_ib]
            _row[_ba | _bb] = (_ib * (_ib - 1) >> 1) + _ia
    STEP_D[_alive] = bytes(_row)
STEP_D = tuple(STEP_D)


def unrank_tree(n, tid):
    """Bijection: mixed-radix integer tid in [0, R(n)) -> tuple of n-1 cluster masks."""
    digits = [0] * (n - 1)
    x = tid
    for idx in range(n - 3, -1, -1):
        c2 = C2_TBL[n - idx]
        x, digits[idx] = divmod(x, c2)
    if x != 0:
        raise ValueError(f"tree id {tid} out of range for n={n}")
    act = [1 << i for i in range(n)]
    clusters = []
    for idx in range(n - 1):
        d = digits[idx]
        i = PAIR_I[d]
        j = PAIR_J[d]
        m = act[i] | act[j]
        clusters.append(m)
        act[i] = m
        del act[j]
    return tuple(clusters)


def rank_tree(n, clusters):
    """Inverse bijection: tuple of n-1 cluster masks -> mixed-radix tid in [0, R(n))."""
    if len(clusters) != n - 1:
        raise ValueError("wrong cluster count")
    alive = (1 << n) - 1
    tid = 0
    for idx in range(n - 2):
        sub = clusters[idx] & alive
        if sub.bit_count() != 2:
            raise ValueError(f"invalid ranked tree cluster at step {idx}")
        d = STEP_D[alive][sub]
        alive ^= B2BIT[sub]
        tid = tid * C2_TBL[n - idx] + d
    if clusters[n - 2] != (1 << n) - 1:
        raise ValueError("root cluster does not contain all leaves")
    return tid


def validate_ranked_tree(n, clusters):
    """Direct set-merging validator for a ranked tree cluster sequence."""
    if len(clusters) != n - 1:
        return False
    act = [1 << i for i in range(n)]
    for m in clusters:
        found = False
        k = len(act)
        for i in range(k):
            ai = act[i]
            for j in range(i + 1, k):
                if (ai | act[j]) == m and (ai & act[j]) == 0:
                    act[i] = m
                    del act[j]
                    found = True
                    break
            if found:
                break
        if not found:
            return False
    return len(act) == 1 and act[0] == (1 << n) - 1


def hspr_neighbors_direct(n, clusters):
    """Direct Collienne-Whidden-Gavryushkin (2024) Theorem 3 HSPR neighbor generator.

    Acts at every non-root internal rank r in {1, ..., n-2} (0-based idx 0..n-3).
    Note: at the root rank r = n-1, there are no other edges spanning rank n-1,
    so pruning a child of the root and regrafting above the root leaves the tree
    unchanged. Hence every tree has exact HSPR degree sum_{r=1}^{n-2} 2(n-r-1)
    = (n-1)(n-2).
    """
    act = [1 << i for i in range(n)]
    nbs = []
    for r in range(n - 2):
        cr = clusters[r]
        fi = fj = -1
        for i, a in enumerate(act):
            if cr & a:
                if fi < 0:
                    fi = i
                else:
                    fj = i
                    break
        A = act[fi]
        B = act[fj]
        for p, Ct in enumerate(act):
            if p == fi or p == fj:
                continue
            for pruned in (B, A):
                c2 = list(clusters)
                c2[r] = pruned | Ct
                for m in range(r + 1, n - 1):
                    cm = clusters[m]
                    hb = (cm & pruned) != 0
                    hc = (cm & Ct) != 0
                    if hb != hc:
                        c2[m] = cm ^ pruned
                nbs.append(rank_tree(n, c2))
        act[fi] = A | B
        del act[fj]
    return nbs


def is_legal_hspr_step_direct(n, c1, c2):
    """Independent step checker directly from Theorem 3 (no ranking tables)."""
    if not (validate_ranked_tree(n, c1) and validate_ranked_tree(n, c2)):
        return False
    act = [1 << i for i in range(n)]
    for r in range(n - 2):
        cr = c1[r]
        fi = fj = -1
        for i, a in enumerate(act):
            if cr & a:
                if fi < 0:
                    fi = i
                else:
                    fj = i
                    break
        A = act[fi]
        B = act[fj]
        if c1[:r] == c2[:r]:
            for p, Ct in enumerate(act):
                if p == fi or p == fj:
                    continue
                for pruned in (B, A):
                    if c2[r] != (pruned | Ct):
                        continue
                    ok = True
                    for m in range(r + 1, n - 1):
                        cm = c1[m]
                        expm = (cm ^ pruned) if (((cm & pruned) != 0) != ((cm & Ct) != 0)) else cm
                        if c2[m] != expm:
                            ok = False
                            break
                    if ok:
                        return True
        act[fi] = A | B
        del act[fj]
    return False


def build_rank1_table(k):
    """Precompute all 2(k-2) rank-1 HSPR neighbors for every k-leaf tree in [0, R(k))."""
    rk = R_CNT[k]
    rk_prev = R_CNT[k - 1]
    c2_k = C2_TBL[k]
    full_mask = (1 << k) - 1
    deg_r1 = 2 * (k - 2)
    # Precompute for each rank-1 pair d0 the list of moves (nd0, prune_bit, target_bit, same_upper)
    pair_moves = []
    for d0 in range(c2_k):
        i = PAIR_I[d0]
        j = PAIR_J[d0]
        ib = 1 << i
        jb = 1 << j
        mv = []
        for p in range(k):
            if p == i or p == j:
                continue
            pb = 1 << p
            # Prune j -> regraft onto p
            if p < j:
                nd0 = (j * (j - 1) >> 1) + p
                mv.append((nd0 * rk_prev, jb, pb, 0, True))
            else:
                nd0 = (p * (p - 1) >> 1) + j
                mv.append((nd0 * rk_prev, jb, pb, full_mask ^ pb, False))
            # Prune i -> regraft onto p
            if p < i:
                nd0 = (i * (i - 1) >> 1) + p
                mv.append((nd0 * rk_prev, ib, pb, full_mask ^ ib, False))
            else:
                nd0 = (p * (p - 1) >> 1) + i
                mv.append((nd0 * rk_prev, ib, pb, full_mask ^ pb, False))
        pair_moves.append(tuple(mv))

    # Build table by iterating over upper (k-1)-leaf trees u once, unpacking clusters once
    table = [None] * rk
    # Precompute cluster masks of each (k-1)-leaf tree u on 0..k-2
    step_d = STEP_D
    b2bit = B2BIT
    c2_sub = tuple(C2_TBL[k - 1 - s] for s in range(k - 3))
    c2_len = k - 3

    for d0 in range(c2_k):
        i = PAIR_I[d0]
        j = PAIR_J[d0]
        base_id = d0 * rk_prev
        moves = pair_moves[d0]
        # Map 0..k-2 leaf slots to k-bit active clusters entering rank 2
        slots = [1 << t for t in range(k) if t != j]
        slots[i] |= (1 << j)
        for u in range(rk_prev):
            # Unpack u into clusters on k leaves
            act = slots.copy()
            x = u
            digs = [0] * (k - 2)
            for idx in range(k - 4, -1, -1):
                x, digs[idx] = divmod(x, C2_TBL[k - 1 - idx])
            cs = []
            for idx in range(k - 3):
                dd = digs[idx]
                ii = PAIR_I[dd]
                jj = PAIR_J[dd]
                mm = act[ii] | act[jj]
                cs.append(mm)
                act[ii] = mm
                del act[jj]
            # Generate all 2(k-2) rank-1 neighbors
            out = []
            for nd0_off, xb, pb, alive0, same_u in moves:
                if same_u:
                    out.append(nd0_off + u)
                else:
                    xp = xb | pb
                    alive = alive0
                    res = 0
                    for idx in range(c2_len):
                        cm = cs[idx]
                        t = cm & xp
                        if t and t != xp:
                            cm ^= xb
                        sub = cm & alive
                        res = res * c2_sub[idx] + step_d[alive][sub]
                        alive ^= b2bit[sub]
                    out.append(nd0_off + res)
            table[base_id + u] = tuple(out)
    return tuple(table)


def generate_canonical_shapes(n):
    """Generate all E_{n-1} (A000111) canonical ranked tree shapes on n leaves.

    Returns list of (tree_id, num_cherries) and verifies orbit sum == R(n).
    Because internal vertices have distinct ranks 1..n-1, every automorphism of
    a ranked binary tree fixes every internal vertex and only swaps leaf pairs
    inside cherries, so |Aut(T)| = 2^(num_cherries).
    """
    shapes = []

    def rec(step, next_leaf, active_int, clusters, cherries):
        if step == n - 1:
            shapes.append((rank_tree(n, clusters), cherries))
            return
        rem_leaves = n - next_leaf
        # 1. Merge two fresh leaves -> creates a cherry
        if rem_leaves >= 2:
            m = (1 << next_leaf) | (1 << (next_leaf + 1))
            clusters.append(m)
            active_int.append(m)
            rec(step + 1, next_leaf + 2, active_int, clusters, cherries + 1)
            active_int.pop()
            clusters.pop()
        # 2. Merge one fresh leaf with an existing internal cluster
        if rem_leaves >= 1:
            lb = 1 << next_leaf
            for idx in range(len(active_int)):
                old = active_int[idx]
                m = old | lb
                active_int[idx] = m
                clusters.append(m)
                rec(step + 1, next_leaf + 1, active_int, clusters, cherries)
                clusters.pop()
                active_int[idx] = old
        # 3. Merge two distinct existing internal clusters
        ni = len(active_int)
        for i in range(ni):
            ai = active_int[i]
            for j in range(i + 1, ni):
                aj = active_int[j]
                m = ai | aj
                nxt_int = [active_int[t] for t in range(ni) if t != i and t != j]
                nxt_int.append(m)
                clusters.append(m)
                rec(step + 1, next_leaf, nxt_int, clusters, cherries)
                clusters.pop()

    rec(0, 0, [], [], 0)
    fact_n = math.factorial(n)
    orbit_sum = sum(fact_n >> c for _, c in shapes)
    if orbit_sum != R_CNT[n]:
        raise RuntimeError(f"orbit sum mismatch for n={n}: {orbit_sum} != {R_CNT[n]}")
    return shapes


def verify_small_diameters(r1_tables):
    """Verify exact HSPR diameters Delta_HSPR(4..7) = 3, 4, 6, 7 and generator equivalence."""
    expected_diam = {4: 3, 5: 4, 6: 6, 7: 7}
    expected_shapes = {4: 2, 5: 5, 6: 16, 7: 61}
    results = {}

    for n in (4, 5, 6, 7):
        rn = R_CNT[n]
        deg = (n - 1) * (n - 2)
        shapes = generate_canonical_shapes(n)
        if len(shapes) != expected_shapes[n]:
            raise RuntimeError(f"shape count mismatch for n={n}")

        # Build fast neighbor lookup using r1_tables[3..n]
        r_mods = [(R_CNT[k], r1_tables[k]) for k in range(3, n + 1)]

        # Exhaustive cross-check against direct Theorem 3 generator for n = 4, 5, 6
        if n <= 6:
            edge_set = set()
            for u in range(rn):
                fast_nbs = []
                for mod_k, tbl_k in r_mods:
                    t = u % mod_k
                    base = u - t
                    for x in tbl_k[t]:
                        fast_nbs.append(base + x)
                direct_nbs = hspr_neighbors_direct(n, unrank_tree(n, u))
                if len(fast_nbs) != deg or len(set(fast_nbs)) != deg:
                    raise RuntimeError(f"degree failure at n={n}, u={u}")
                if sorted(fast_nbs) != sorted(direct_nbs):
                    raise RuntimeError(f"fast vs direct mismatch at n={n}, u={u}")
                for v in fast_nbs:
                    edge_set.add((u, v))
            # Verify undirected symmetry on 100% of edges
            for u, v in edge_set:
                if (v, u) not in edge_set:
                    raise RuntimeError(f"asymmetric HSPR edge at n={n}: {u}->{v}")
        else:
            # Cross-check fast vs direct generator on all canonical shapes plus 100 deterministic trees
            probes_7 = [sid for sid, _ in shapes] + [(k * 557) % rn for k in range(100)]
            for u in probes_7:
                fast_nbs = []
                for mod_k, tbl_k in r_mods:
                    t = u % mod_k
                    base = u - t
                    for x in tbl_k[t]:
                        fast_nbs.append(base + x)
                direct_nbs = hspr_neighbors_direct(n, unrank_tree(n, u))
                if len(fast_nbs) != deg or len(set(fast_nbs)) != deg:
                    raise RuntimeError(f"degree failure at n={n}, u={u}")
                if sorted(fast_nbs) != sorted(direct_nbs):
                    raise RuntimeError(f"fast vs direct mismatch at n={n}, u={u}")

        # Bit-parallel multi-source BFS across ALL canonical shapes simultaneously
        num_s = len(shapes)
        all_mask = (1 << num_s) - 1
        seen = [0] * rn
        frontier = {}
        for bit_idx, (sid, _) in enumerate(shapes):
            b = 1 << bit_idx
            seen[sid] |= b
            frontier[sid] = frontier.get(sid, 0) | b

        dist = 0
        while frontier:
            nxt = {}
            for u, bits in frontier.items():
                for mod_k, tbl_k in r_mods:
                    t = u % mod_k
                    base = u - t
                    for x in tbl_k[t]:
                        v = base + x
                        new_bits = bits & ~seen[v]
                        if new_bits:
                            seen[v] |= new_bits
                            nxt[v] = nxt.get(v, 0) | new_bits
            if not nxt:
                break
            frontier = nxt
            dist += 1

        # Verify full connectivity for every canonical shape
        for v in range(rn):
            if seen[v] != all_mask:
                raise RuntimeError(f"graph disconnected at n={n}, v={v}")
        if dist != expected_diam[n]:
            raise RuntimeError(f"Delta_HSPR({n})={dist}, expected {expected_diam[n]}")
        results[n] = {
            "vertices": rn,
            "degree": deg,
            "canonical_shapes": num_s,
            "diameter": dist,
        }
        print(
            f"[small-n] n={n} R(n)={rn} shapes={num_s} deg={deg} "
            f"Delta_HSPR={dist} == floor(3(n-2)/2) PASS",
            file=sys.stderr,
        )
    return results


def build_n9_r1_moves():
    """Precompute metadata for rank-1 HSPR moves on n = 9 (36 pairs x 14 moves)."""
    r8 = R_CNT[8]
    full9 = 511
    tbl = []
    for d0 in range(36):
        i = PAIR_I[d0]
        j = PAIR_J[d0]
        ib = 1 << i
        jb = 1 << j
        same_moves = []
        perm_moves = []
        for p in range(9):
            if p == i or p == j:
                continue
            pb = 1 << p
            # Prune j -> p
            if p < j:
                nd0 = (j * (j - 1) >> 1) + p
                same_moves.append((nd0 - d0) * r8)
            else:
                nd0 = (p * (p - 1) >> 1) + j
                perm_moves.append((nd0 * r8, jb, jb | pb, full9 ^ pb))
            # Prune i -> p
            if p < i:
                nd0 = (i * (i - 1) >> 1) + p
                perm_moves.append((nd0 * r8, ib, ib | pb, full9 ^ ib))
            else:
                nd0 = (p * (p - 1) >> 1) + i
                perm_moves.append((nd0 * r8, ib, ib | pb, full9 ^ pb))
        tbl.append((tuple(same_moves), tuple(perm_moves)))
    return tuple(tbl)


def build_n9_r2_moves():
    """Precompute metadata for rank-2 HSPR moves on n = 9 (28 pairs x 12 moves)."""
    r7 = R_CNT[7]
    tbl = []
    for d1 in range(28):
        i = PAIR_I[d1]
        j = PAIR_J[d1]
        same_moves = []
        perm_moves = []
        for p in range(8):
            if p == i or p == j:
                continue
            # Prune slot j -> slot p
            if p < j:
                nd1 = (j * (j - 1) >> 1) + p
                same_moves.append((nd1 - d1) * r7)
            else:
                nd1 = (p * (p - 1) >> 1) + j
                perm_moves.append((nd1 * r7, j, p, p))
            # Prune slot i -> slot p
            if p < i:
                nd1 = (i * (i - 1) >> 1) + p
                perm_moves.append((nd1 * r7, i, p, i))
            else:
                nd1 = (p * (p - 1) >> 1) + i
                perm_moves.append((nd1 * r7, i, p, p))
        tbl.append((tuple(same_moves), tuple(perm_moves)))
    return tuple(tbl)


def expand_n9_layer(frontier, visited, mark, other_mark, collect_next, r1_tables, r1_moves_9, r2_moves_9):
    """Expand one full BFS layer on the n = 9 HSPR graph (57,153,600 vertices).

    Returns (next_frontier_or_None, newly_marked_count, collision_flag).
    Inlined inner loop keeps pure-stdlib bidirectional BFS well inside the
    single-core 600 s sandbox budget.
    """
    step_d = STEP_D
    b2bit = B2BIT
    pair_i = PAIR_I
    pair_j = PAIR_J
    r1_3 = r1_tables[3]
    r1_4 = r1_tables[4]
    r1_5 = r1_tables[5]
    r1_6 = r1_tables[6]
    r1_7 = r1_tables[7]

    nxt = array.array("I") if collect_next else None
    nxt_append = nxt.append if collect_next else None
    new_cnt = 0

    for u in frontier:
        # Ranks 3..7 (30 moves)
        t7 = u % 56700
        p7 = u - t7
        for x in r1_7[t7]:
            v = p7 + x
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        t6 = t7 % 2700
        p6 = u - t6
        for x in r1_6[t6]:
            v = p6 + x
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        t5 = t6 % 180
        p5 = u - t5
        for x in r1_5[t5]:
            v = p5 + x
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        t4 = t5 % 18
        p4 = u - t4
        for x in r1_4[t4]:
            v = p4 + x
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        t3 = t4 % 3
        p3 = u - t3
        for x in r1_3[t3]:
            v = p3 + x
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        # Unpack digits and clusters once for ranks 1 and 2
        d0, rem = divmod(u, 1587600)
        d1, rem = divmod(rem, 56700)
        d2, rem = divmod(rem, 2700)
        d3, rem = divmod(rem, 180)
        d4, rem = divmod(rem, 18)
        d5, d6 = divmod(rem, 3)

        i0 = pair_i[d0]
        j0 = pair_j[d0]
        act = [1, 2, 4, 8, 16, 32, 64, 128, 256]
        act[i0] |= act[j0]
        del act[j0]
        act1 = tuple(act)
        alive1 = 511 ^ (1 << j0)

        i1 = pair_i[d1]
        j1 = pair_j[d1]
        c1 = act[i1] | act[j1]
        act[i1] = c1
        del act[j1]

        i2 = pair_i[d2]
        j2 = pair_j[d2]
        c2 = act[i2] | act[j2]
        act[i2] = c2
        del act[j2]

        i3 = pair_i[d3]
        j3 = pair_j[d3]
        c3 = act[i3] | act[j3]
        act[i3] = c3
        del act[j3]

        i4 = pair_i[d4]
        j4 = pair_j[d4]
        c4 = act[i4] | act[j4]
        act[i4] = c4
        del act[j4]

        i5 = pair_i[d5]
        j5 = pair_j[d5]
        c5 = act[i5] | act[j5]
        act[i5] = c5
        del act[j5]

        c6 = act[pair_i[d6]] | act[pair_j[d6]]

        # Rank 2 (12 moves)
        base8 = d0 * 1587600
        same2, perm2 = r2_moves_9[d1]
        for delta in same2:
            v = u + delta
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        for nd1_off, sx, sp, sdrop in perm2:
            xb = act1[sx]
            xp = (xb & -xb) | (act1[sp] & -act1[sp])
            alive = alive1 ^ (act1[sdrop] & -act1[sdrop])
            t = c2 & xp
            sub = (c2 ^ xb if t and t != xp else c2) & alive
            q2 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c3 & xp
            sub = (c3 ^ xb if t and t != xp else c3) & alive
            q3 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c4 & xp
            sub = (c4 ^ xb if t and t != xp else c4) & alive
            q4 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c5 & xp
            sub = (c5 ^ xb if t and t != xp else c5) & alive
            q5 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c6 & xp
            sub = (c6 ^ xb if t and t != xp else c6) & alive
            q6 = step_d[alive][sub]
            v = base8 + nd1_off + ((((q2 * 15 + q3) * 10 + q4) * 6 + q5) * 3 + q6)
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        # Rank 1 (14 moves)
        same1, perm1 = r1_moves_9[d0]
        for delta in same1:
            v = u + delta
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

        for nd0_off, xb, xp, alive0 in perm1:
            alive = alive0
            t = c1 & xp
            sub = (c1 ^ xb if t and t != xp else c1) & alive
            q1 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c2 & xp
            sub = (c2 ^ xb if t and t != xp else c2) & alive
            q2 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c3 & xp
            sub = (c3 ^ xb if t and t != xp else c3) & alive
            q3 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c4 & xp
            sub = (c4 ^ xb if t and t != xp else c4) & alive
            q4 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c5 & xp
            sub = (c5 ^ xb if t and t != xp else c5) & alive
            q5 = step_d[alive][sub]
            alive ^= b2bit[sub]
            t = c6 & xp
            sub = (c6 ^ xb if t and t != xp else c6) & alive
            q6 = step_d[alive][sub]
            v = nd0_off + (((((q1 * 21 + q2) * 15 + q3) * 10 + q4) * 6 + q5) * 3 + q6)
            st = visited[v]
            if not st:
                visited[v] = mark
                new_cnt += 1
                if collect_next:
                    nxt_append(v)
            elif st == other_mark:
                return nxt, new_cnt, True

    return nxt, new_cnt, False


def clusters_to_lists(n, clusters):
    """Convert cluster bitmasks to 1-indexed sorted leaf lists."""
    return [[i + 1 for i in range(n) if (m >> i) & 1] for m in clusters]


def clusters_to_newick(n, clusters):
    """Convert ranked cluster sequence to Newick string with rank annotations."""
    act = {1 << i: str(i + 1) for i in range(n)}
    for r, m in enumerate(clusters, start=1):
        parts = [(mask, label) for mask, label in act.items() if (mask & m) == mask]
        if len(parts) != 2:
            raise RuntimeError("invalid cluster sequence for Newick")
        (m1, s1), (m2, s2) = parts
        del act[m1]
        del act[m2]
        act[m] = f"({s1},{s2})r{r}"
    return next(iter(act.values())) + ";"


def main():
    t0 = time.monotonic()

    # 1. Precompute exact rank-1 HSPR tables for k = 3..7
    r1_tables = {k: build_rank1_table(k) for k in range(3, 8)}
    r1_moves_9 = build_n9_r1_moves()
    r2_moves_9 = build_n9_r2_moves()
    print(f"[init] rank-1 tables k=3..7 built in {time.monotonic() - t0:.2f}s", file=sys.stderr)

    # 2. Cross-check small diameters Delta_HSPR(4..7) = 3, 4, 6, 7 and 100% n=4..6 equivalence
    small_stats = verify_small_diameters(r1_tables)

    # 3. Counterexample witness for n = 9: explicit 11-step HSPR path
    n = 9
    path_ids = (
        23797725,  # step 0 (T_src)
        17447325,  # step 1
        1568383,   # step 2
        1228183,   # step 3
        23042,     # step 4
        422843,    # step 5
        536243,    # step 6
        533543,    # step 7
        543659,    # step 8
        565259,    # step 9
        564719,    # step 10
        564827,    # step 11 (T_dst)
    )
    src_id = path_ids[0]
    dst_id = path_ids[-1]

    # Allocate full-graph BFS state array (57.15 MB) and directly audit expand_n9_layer
    # against the elementary Theorem 3 generator on every path vertex plus 53 probes.
    visited = bytearray(R_CNT[n])

    def check_expand_matches_direct(tid, cl):
        direct_nbs = hspr_neighbors_direct(n, cl)
        visited[tid] = 1
        fast_nbs, cnt, collided = expand_n9_layer(
            [tid], visited, 1, 2, True, r1_tables, r1_moves_9, r2_moves_9
        )
        visited[tid] = 0
        for v in fast_nbs:
            visited[v] = 0
        if collided or cnt != 56 or len(direct_nbs) != 56 or len(set(direct_nbs)) != 56:
            raise RuntimeError(f"degree != 56 at n=9 id={tid}")
        if sorted(direct_nbs) != sorted(fast_nbs):
            raise RuntimeError(f"expand_n9_layer vs direct Theorem 3 mismatch at id={tid}")
        return direct_nbs

    # Verify every tree on the path, exact degree 56, expand_n9_layer == direct
    # equivalence, and every HSPR step in both directions
    path_clusters = [unrank_tree(n, tid) for tid in path_ids]
    prev_direct_nbs = None
    for step_idx, (tid, cl) in enumerate(zip(path_ids, path_clusters)):
        if not validate_ranked_tree(n, cl) or rank_tree(n, cl) != tid:
            raise RuntimeError(f"path tree validation failed at step {step_idx}")
        direct_nbs = check_expand_matches_direct(tid, cl)
        if step_idx > 0:
            if not is_legal_hspr_step_direct(n, path_clusters[step_idx - 1], cl):
                raise RuntimeError(f"illegal HSPR step {step_idx - 1} -> {step_idx}")
            if tid not in prev_direct_nbs:
                raise RuntimeError(f"forward HSPR step missing at {step_idx - 1} -> {step_idx}")
            if path_ids[step_idx - 1] not in direct_nbs:
                raise RuntimeError(f"reverse HSPR step missing at {step_idx} -> {step_idx - 1}")
        prev_direct_nbs = direct_nbs

    # Additional deterministic cross-checks of expand_n9_layer vs direct n=9 generator
    probes_9 = [0, 1, 57153599] + [(k * 1143073 + 97) % R_CNT[n] for k in range(50)]
    for probe in probes_9:
        check_expand_matches_direct(probe, unrank_tree(n, probe))
    print(
        f"[path] verified 11-step HSPR path {src_id} -> {dst_id} (d <= 11) and "
        f"exact n=9 expand_n9_layer==direct degree-56 equivalence",
        file=sys.stderr,
    )

    # 4. Exact unconditional bidirectional BFS: prove B_5(src) intersect B_5(dst) = empty
    t_bfs = time.monotonic()
    visited[src_id] = 1
    src_hist = [1]
    frontier = array.array("I", [src_id])
    for depth in range(5):
        collect = depth < 4
        frontier, cnt, collided = expand_n9_layer(
            frontier, visited, 1, 2, collect, r1_tables, r1_moves_9, r2_moves_9
        )
        if collided:
            raise RuntimeError("unexpected collision during src ball expansion")
        src_hist.append(cnt)
        print(
            f"[bfs-src] d={depth + 1} layer_size={cnt} elapsed={time.monotonic() - t_bfs:.2f}s",
            file=sys.stderr,
        )

    if visited[dst_id] == 1:
        raise RuntimeError("dst lies inside B_5(src): distance <= 5!")
    visited[dst_id] = 2
    dst_hist = [1]
    frontier = array.array("I", [dst_id])
    for depth in range(5):
        collect = depth < 4
        frontier, cnt, collided = expand_n9_layer(
            frontier, visited, 2, 1, collect, r1_tables, r1_moves_9, r2_moves_9
        )
        if collided:
            raise RuntimeError(f"B_5(src) intersects B_{depth + 1}(dst): distance <= {5 + depth + 1}!")
        dst_hist.append(cnt)
        print(
            f"[bfs-dst] d={depth + 1} layer_size={cnt} elapsed={time.monotonic() - t_bfs:.2f}s",
            file=sys.stderr,
        )

    # Disjointness of B_5(src) and B_5(dst) on an undirected graph proves d(src, dst) >= 11.
    # Together with the verified 11-step path, exact distance is 11.
    # Classical upper bound Delta_HSPR(n) <= 2(n-2) = 14 (Collienne-Whidden-Gavryushkin 2024).
    exact_dist = len(path_ids) - 1
    upper_bound = 2 * (n - 2)
    if exact_dist != 11 or exact_dist <= (3 * (n - 2)) // 2:
        raise RuntimeError("counterexample condition not met")

    print(
        f"[certified] d_HSPR({src_id}, {dst_id}) = {exact_dist} > 10 = floor(3(9-2)/2); "
        f"|B_5(src)|={sum(src_hist)}, |B_5(dst)|={sum(dst_hist)}, intersection=0; "
        f"total={time.monotonic() - t0:.2f}s",
        file=sys.stderr,
    )

    witness_summary = {
        "n": n,
        "vertices": R_CNT[n],
        "degree": (n - 1) * (n - 2),
        "src_id": src_id,
        "dst_id": dst_id,
        "src_clusters": clusters_to_lists(n, path_clusters[0]),
        "dst_clusters": clusters_to_lists(n, path_clusters[-1]),
        "src_newick": clusters_to_newick(n, path_clusters[0]),
        "dst_newick": clusters_to_newick(n, path_clusters[-1]),
        "exact_distance": exact_dist,
        "conjectured_diameter": (3 * (n - 2)) // 2,
        "b5_src_layers": src_hist,
        "b5_dst_layers": dst_hist,
        "b5_intersection": 0,
        "path_ids": list(path_ids),
        "small_n_diameters": {str(k): v["diameter"] for k, v in small_stats.items()},
    }
    print(json.dumps(witness_summary, separators=(",", ":")))
    print(json.dumps({"interval": [str(exact_dist), str(upper_bound)]}))


if __name__ == "__main__":
    main()
