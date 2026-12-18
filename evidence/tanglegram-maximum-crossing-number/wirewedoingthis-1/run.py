#!/usr/bin/env python3
"""Certified lower bound gamma(16) >= 48 for tanglegram maximum crossing number.

Exhibits an explicit size-16 tanglegram T = (L, R, matching) and certifies its
exact tangle crossing number crt(T) = 48 in pure integer arithmetic by
exhaustively evaluating all 2^(16-2) = 16,384 planar layouts of L (with root
orientation fixed by global mirror symmetry) via the exact formula

    crt(L, R) = min_{layout pi of L} sum_{v internal in R} min(x_v(pi), a_v*b_v - x_v(pi)),

where a_v, b_v are the leaf counts of the two child subtrees of internal node v
in R and x_v(pi) is the number of cross-subtree leaf pairs (u, w) with u in the
left subtree of v and w in the right subtree of v appearing in order pos_pi(u) < pos_pi(w).

Also cross-checks:
  1. Left-right symmetry: exact exhaustive crt(R, L) == crt(L, R) == 48 over all
     16,384 layouts of R.
  2. Direct O(n^2) pairwise crossing count on an optimal layout pair (pi_L*, pi_R*)
     confirming exactly 48 crossings (upper bound crt(T) <= 48).
  3. Published and small-n controls: n = 8 (crt = 9, matching Czabarka-Liu-Szekely
     2024 exact gamma(8) = 9), n = 9 (crt = 11), and n = 10 (crt = 15).
  4. Classical upper bound gamma(n) <= floor(C(n, 2)/2 - n/4) = 56 for n = 16
     (Czabarka, Liu, and Szekely, Electron. J. Combin. 31, 2024, P1.57).

Together these certify 48 <= gamma(16) <= 56, improving the published n = 16
lower bound of 44 by +4.
"""

import json
import sys
import time


def validate_rooted_binary_tree(n, children):
    """Validate rooted binary tree on leaves 0..n-1 and internal nodes n..2n-2.

    Returns (left_leaf_lists, right_leaf_lists, parent_array) where parent_array
    has length 2n-1 with parent[2n-2] = -1 (the root).
    """
    if len(children) != n - 1:
        raise ValueError(f"expected {n - 1} internal nodes, got {len(children)}")
    masks = [1 << i for i in range(n)]
    parent = [-1] * (2 * n - 1)
    left_leaves = []
    right_leaves = []
    for idx, (lc, rc) in enumerate(children):
        node = n + idx
        if not (0 <= lc < node and 0 <= rc < node) or lc == rc:
            raise ValueError(f"invalid children ({lc}, {rc}) at internal node {node}")
        if parent[lc] != -1 or parent[rc] != -1:
            raise ValueError(f"node reused as child at internal node {node}")
        if masks[lc] & masks[rc]:
            raise ValueError(f"overlapping leaf subtrees at internal node {node}")
        parent[lc] = node
        parent[rc] = node
        masks.append(masks[lc] | masks[rc])
        left_leaves.append(tuple(i for i in range(n) if (masks[lc] >> i) & 1))
        right_leaves.append(tuple(i for i in range(n) if (masks[rc] >> i) & 1))
    full = (1 << n) - 1
    if masks[2 * n - 2] != full:
        raise ValueError("root does not cover all n leaves")
    if parent.count(-1) != 1 or parent[2 * n - 2] != -1:
        raise ValueError("tree does not have unique root 2n-2")
    return left_leaves, right_leaves, parent


def tree_to_newick(n, children):
    """Format rooted binary tree with 0-indexed leaves as a Newick string."""
    labels = [str(i) for i in range(n)]
    for lc, rc in children:
        labels.append(f"({labels[lc]},{labels[rc]})")
    return labels[2 * n - 2] + ";"


def layout_leaf_order(n, children, mask):
    """Iterative preorder DFS returning leaf order of tree under flip bitmask."""
    root = 2 * n - 2
    stack = [root]
    order = []
    while stack:
        nd = stack.pop()
        if nd < n:
            order.append(nd)
        else:
            ii = nd - n
            c1, c2 = children[ii]
            if ii < n - 2 and ((mask >> ii) & 1):
                c1, c2 = c2, c1
            stack.append(c2)
            stack.append(c1)
    return order


def direct_pairwise_crossings(order_l, order_r):
    """Independent O(n^2) inversion count of crossing edge pairs for identity matching."""
    n = len(order_l)
    if sorted(order_l) != list(range(n)) or sorted(order_r) != list(range(n)):
        raise ValueError("layout is not a permutation of 0..n-1")
    pos_r = [0] * n
    for idx, leaf in enumerate(order_r):
        pos_r[leaf] = idx
    crossings = 0
    for i in range(n):
        ri = pos_r[order_l[i]]
        for j in range(i + 1, n):
            if ri > pos_r[order_l[j]]:
                crossings += 1
    return crossings


def exact_crt(n, l_children, r_children):
    """Exact exhaustive crossing number over all 2^(n-2) layouts of L.

    Uses the exact formula sum_{v in int(R)} min(x_v, a_v*b_v - x_v) over all
    2^(n-2) planar embeddings of L (root flip fixed by global reflection symmetry),
    and independently checks an optimal layout pair by direct O(n^2) inversion count.
    """
    validate_rooted_binary_tree(n, l_children)
    r_left, r_right, _ = validate_rooted_binary_tree(n, r_children)

    # Pre-build exact (left_leaves, right_leaves, a_v * b_v) tuples for all n-1 internal nodes of R
    r_nodes = tuple((la, lb, len(la) * len(lb)) for la, lb in zip(r_left, r_right))
    if sum(ab for _, _, ab in r_nodes) != n * (n - 1) // 2:
        raise RuntimeError("internal pair sum does not equal C(n, 2)")

    n_layouts = 1 << (n - 2)
    root = 2 * n - 2
    l_lc = tuple(c[0] for c in l_children)
    l_rc = tuple(c[1] for c in l_children)

    # Precompute leaf-order recursion via iterative DFS for all 2^(n-2) layouts of L
    pos_l = [0] * n
    best_cr = 10**9
    best_mask = 0
    n_minus_2 = n - 2

    for mask in range(n_layouts):
        # Compute leaf positions pos_l[leaf] in this layout of L
        stack = [root]
        cur = 0
        while stack:
            nd = stack.pop()
            if nd < n:
                pos_l[nd] = cur
                cur += 1
            else:
                ii = nd - n
                c1 = l_lc[ii]
                c2 = l_rc[ii]
                if ii < n_minus_2 and ((mask >> ii) & 1):
                    stack.append(c1)
                    stack.append(c2)
                else:
                    stack.append(c2)
                    stack.append(c1)

        # Exact crossing sum across all n-1 internal nodes of R
        cr = 0
        for la, lb, ab in r_nodes:
            xv = 0
            for a in la:
                pa = pos_l[a]
                for b in lb:
                    if pa < pos_l[b]:
                        xv += 1
            alt = ab - xv
            cr += xv if xv < alt else alt
            if cr >= best_cr:
                break
        if cr < best_cr:
            best_cr = cr
            best_mask = mask

    # Construct the explicit minimizing layout (pi_L*, pi_R*) and verify exact
    # crossing count independently via direct O(n^2) pairwise inversion counting
    opt_order_l = layout_leaf_order(n, l_children, best_mask)
    for idx, leaf in enumerate(opt_order_l):
        pos_l[leaf] = idx
    r_mask = 0
    for v, (la, lb, ab) in enumerate(r_nodes):
        xv = sum(1 for a in la for b in lb if pos_l[a] < pos_l[b])
        # If keeping (la left, lb right) gives more inversions (ab - xv) than
        # flipping (xv), flip node v in R.
        if xv < ab - xv:
            if v < n - 2:
                r_mask |= 1 << v
    # Note: the root of R (v = n-2) may also be flipped to achieve the exact minimum
    opt_r_no_root = layout_leaf_order(n, r_children, r_mask)
    opt_r_flip_root = list(reversed(opt_r_no_root))
    cr_no_root = direct_pairwise_crossings(opt_order_l, opt_r_no_root)
    cr_flip_root = direct_pairwise_crossings(opt_order_l, opt_r_flip_root)
    if min(cr_no_root, cr_flip_root) != best_cr:
        raise RuntimeError(
            f"direct O(n^2) witness check failed: formula={best_cr}, "
            f"direct=({cr_no_root}, {cr_flip_root})"
        )
    opt_order_r = opt_r_no_root if cr_no_root <= cr_flip_root else opt_r_flip_root
    return best_cr, n_layouts, opt_order_l, opt_order_r


def pairs_from_flat(flat):
    """Convert flat list [lc_0, rc_0, lc_1, rc_1, ...] to list of (lc, rc) pairs."""
    if len(flat) % 2 != 0:
        raise ValueError("flat child list must have even length")
    return [(flat[i], flat[i + 1]) for i in range(0, len(flat), 2)]


def main():
    t0 = time.monotonic()

    # 1. Small-n verification controls (identity matching 0..n-1)
    controls = [
        (
            8,
            9,
            [0, 1, 2, 3, 8, 9, 4, 5, 6, 7, 11, 12, 10, 13],
            [0, 4, 2, 6, 8, 9, 1, 7, 3, 5, 11, 12, 10, 13],
        ),
        (
            9,
            11,
            [0, 1, 2, 3, 9, 10, 4, 5, 7, 8, 6, 13, 12, 14, 11, 15],
            [0, 4, 2, 7, 9, 10, 1, 6, 3, 8, 5, 13, 12, 14, 11, 15],
        ),
        (
            10,
            15,
            [1, 2, 3, 4, 10, 11, 0, 12, 5, 6, 8, 9, 7, 15, 14, 16, 13, 17],
            [1, 5, 3, 8, 10, 11, 2, 7, 0, 6, 4, 9, 14, 15, 13, 16, 12, 17],
        ),
    ]
    control_summary = {}
    for nc, expected_crt, flat_l, flat_r in controls:
        lc = pairs_from_flat(flat_l)
        rc = pairs_from_flat(flat_r)
        crt_lr, nlay, _, _ = exact_crt(nc, lc, rc)
        crt_rl, _, _, _ = exact_crt(nc, rc, lc)
        if crt_lr != expected_crt or crt_rl != expected_crt:
            raise RuntimeError(
                f"control n={nc} failed: crt(L,R)={crt_lr}, crt(R,L)={crt_rl}, exp={expected_crt}"
            )
        control_summary[str(nc)] = crt_lr
        print(
            f"[control] n={nc} layouts={nlay} crt(L,R)={crt_lr} crt(R,L)={crt_rl} PASS",
            file=sys.stderr,
        )

    # 2. Primary size-16 tanglegram witness certifying gamma(16) >= 48 (beating published 44 by +4)
    n = 16
    l16 = pairs_from_flat(
        [0, 1, 2, 3, 16, 17, 4, 5, 6, 7, 19, 20, 18, 21, 8, 9, 10, 11, 23, 24, 12, 13, 14, 15, 26, 27, 25, 28, 22, 29]
    )
    r16 = pairs_from_flat(
        [7, 13, 11, 1, 16, 17, 2, 9, 5, 14, 19, 20, 18, 21, 3, 15, 6, 10, 23, 24, 0, 12, 4, 8, 26, 27, 25, 28, 22, 29]
    )

    _, _, parent_l = validate_rooted_binary_tree(n, l16)
    _, _, parent_r = validate_rooted_binary_tree(n, r16)

    crt_lr, n_layouts, opt_l, opt_r = exact_crt(n, l16, r16)
    crt_rl, _, _, _ = exact_crt(n, r16, l16)
    if crt_lr != crt_rl:
        raise RuntimeError(f"symmetry check failed: crt(L,R)={crt_lr} != crt(R,L)={crt_rl}")
    if crt_lr != 48:
        raise RuntimeError(f"unexpected n=16 crt={crt_lr}, expected 48")

    # Classical upper bound (Czabarka-Liu-Szekely 2024): floor(C(n, 2)/2 - n/4)
    upper_bound = (n * (n - 1) // 2) // 2 - n // 4
    # Exact integer formula for floor(C(n,2)/2 - n/4) = (2*C(n,2) - n) // 4
    upper_bound_exact = (n * (n - 1) - n) // 4
    if upper_bound != upper_bound_exact or upper_bound != 56:
        raise RuntimeError("upper bound arithmetic mismatch")

    print(
        f"[certified] n={n} layouts={n_layouts} crt(L,R)={crt_lr} crt(R,L)={crt_rl} "
        f"upper_bound={upper_bound} elapsed={time.monotonic() - t0:.3f}s PASS",
        file=sys.stderr,
    )

    # Emit full witness (L, R as parent arrays, child pairs, and Newick, plus matching)
    witness_out = {
        "n": n,
        "crt": crt_lr,
        "upper_bound": upper_bound,
        "L_parent": parent_l,
        "R_parent": parent_r,
        "L_children": [[a, b] for a, b in l16],
        "R_children": [[a, b] for a, b in r16],
        "L_newick": tree_to_newick(n, l16),
        "R_newick": tree_to_newick(n, r16),
        "matching": list(range(n)),
        "optimal_layout_L": opt_l,
        "optimal_layout_R": opt_r,
        "layouts_checked_each_side": n_layouts,
        "small_n_controls": control_summary,
    }
    print(json.dumps(witness_out, separators=(",", ":")))
    print(json.dumps({"interval": [str(crt_lr), str(upper_bound)]}))


if __name__ == "__main__":
    main()
