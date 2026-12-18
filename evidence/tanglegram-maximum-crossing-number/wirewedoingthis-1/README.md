# Certified Lower Bound $\gamma(16) \ge 48$ for the Tanglegram Maximum Crossing Number

## Claim

For tanglegrams of size $n = 16$, we certify:

$$48 \le \gamma(16) \le 56,$$

recorded in `claim.json` as `{"interval": ["48", "56"]}`.

This improves the published explicit lower bound $\gamma(16) \ge 44$ of Czabarka, Liu, and Székely (2024) by $+4$ crossings, strictly clearing the $n = 16$ target ($\operatorname{crt}(T) \ge 45$).

## Mathematical Definitions

A **tanglegram** $T = (L, R, \sigma)$ of size $n$ consists of two rooted binary trees $L$ and $R$, each with $n$ leaves labelled $\{0, 1, \dots, n-1\}$, together with a perfect matching $\sigma$ identifying leaf $i$ of $L$ with leaf $\sigma(i)$ of $R$ (after relabelling leaves of $R$, we take $\sigma$ to be the identity matching $i \leftrightarrow i$).

A **planar layout** $(\pi_L, \pi_R)$ chooses a left-to-right ordering of the two children at every internal vertex of $L$ and every internal vertex of $R$, inducing linear leaf orders $\pi_L, \pi_R$ on $\{0, \dots, n-1\}$. Two matching edges $\{u, u\}$ and $\{w, w\}$ cross if and only if $u$ and $w$ appear in opposite relative orders in $\pi_L$ and $\pi_R$. The **tangle crossing number** is

$$\operatorname{crt}(T) = \min_{\pi_L, \pi_R} \#\big\{\{u, w\} \subset \{0, \dots, n-1\} : (\pi_L(u) - \pi_L(w))(\pi_R(u) - \pi_R(w)) < 0\big\},$$

and the maximum over all size-$n$ tanglegrams is $\gamma(n) = \max_{|T| = n} \operatorname{crt}(T)$.

### Exact Integer Evaluation Formula

Fix a planar layout $\pi_L$ of $L$. Every unordered pair of leaves $\{u, w\}$ has a unique lowest common ancestor $v = \operatorname{lca}_R(u, w)$ among the $n - 1$ internal vertices of $R$, with one leaf in the left child subtree $A_v$ of $v$ and one in the right child subtree $B_v$ of $v$. Whether $\{u, w\}$ crosses depends **only** on the left/right orientation chosen at vertex $v$ in $R$, independently across all internal vertices $v$ of $R$:

- Let $x_v(\pi_L) = \#\{(u, w) \in A_v \times B_v : \pi_L(u) < \pi_L(w)\}$ and let $a_v = |A_v|$, $b_v = |B_v|$.
- One orientation of $v$ yields $x_v(\pi_L)$ crossings among pairs with $\operatorname{lca}_R = v$; the flipped orientation yields $a_v b_v - x_v(\pi_L)$ crossings.

Moreover, globally reflecting both $\pi_L$ and $\pi_R$ preserves every crossing, so the orientation at the root of $L$ may be fixed without loss of generality. Hence the exact crossing number is

$$\operatorname{crt}(L, R) = \min_{\pi_L \in \{0, 1\}^{n-2}} \sum_{v \in \operatorname{int}(R)} \min\!\big(x_v(\pi_L),\; a_v b_v - x_v(\pi_L)\big).$$

## Explicit Size-16 Witness ($\operatorname{crt}(T_{16}) = 48$)

Both trees $L$ and $R$ are complete binary trees $B_{16}$ on leaves $\{0, \dots, 15\}$, paired by the identity leaf matching $i \leftrightarrow i$:

- **$L$ (Newick):** `((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))));`
- **$R$ (Newick):** `((((7,13),(11,1)),((2,9),(5,14))),(((3,15),(6,10)),((0,12),(4,8))));`

Equivalently, indexing internal nodes $16, \dots, 30$ (root $= 30$), the child pairs $(l_i, r_i)$ are:

- $L$: `(0,1), (2,3), (16,17), (4,5), (6,7), (19,20), (18,21), (8,9), (10,11), (23,24), (12,13), (14,15), (26,27), (25,28), (22,29)`
- $R$: `(7,13), (11,1), (16,17), (2,9), (5,14), (19,20), (18,21), (3,15), (6,10), (23,24), (0,12), (4,8), (26,27), (25,28), (22,29)`

Or equivalently, as two identical canonical complete binary trees $B_{16}$ with leaf permutation matching `[7, 13, 11, 1, 2, 9, 5, 14, 3, 15, 6, 10, 0, 12, 4, 8]`.

## Verification and Bounds

1. **Lower bound $\gamma(16) \ge 48$:**
   `run.py` validates both rooted binary trees from scratch and evaluates $\sum_v \min(x_v, a_v b_v - x_v)$ over all $2^{14} = 16{,}384$ layouts of $L$ in exact integer arithmetic, obtaining minimum $\operatorname{crt}(L, R) = 48$. As an independent consistency check, it also evaluates all $16{,}384$ layouts of $R$ to verify $\operatorname{crt}(R, L) = 48$, and reconstructs an explicit optimal layout pair $(\pi_L^*, \pi_R^*)$ whose crossing count is independently verified to equal $48$ by direct $O(n^2)$ inversion counting.

2. **Upper bound $\gamma(16) \le 56$:**
   Czabarka, Liu, and Székely (2024, Theorem 1) prove $\gamma(n) \le \lfloor \frac{1}{2}\binom{n}{2} - \frac{n}{4} \rfloor$ for all $n \ge 1$. For $n = 16$, $\frac{1}{2}\binom{16}{2} - \frac{16}{4} = 60 - 4 = 56$.

3. **Small-$n$ controls verified inside `run.py`:**
   `run.py` also certifies exact $\operatorname{crt}(L, R) = \operatorname{crt}(R, L)$ for three smaller tanglegram witnesses (using the same exhaustive $2^{n-2}$ evaluator plus direct $O(n^2)$ layout check):
   - $n = 8$: $\operatorname{crt} = 9$ (matching the exact value $\gamma(8) = 9$ of Czabarka–Liu–Székely 2024),
   - $n = 9$: $\operatorname{crt} = 11$ (certifying $\gamma(9) \ge 11$),
   - $n = 10$: $\operatorname{crt} = 15$ (certifying $\gamma(10) \ge 15$).

4. **Honest scope:**
   `run.py` certifies $\operatorname{crt}(T_{16}) = 48$ (hence $\gamma(16) \ge 48$, beating the published $44$ by $+4$) and pairs it with the published upper bound $56$. Determining the exact value of $\gamma(16)$ remains open; the certified interval claimed is `["48", "56"]`.

## Reproducibility

- Dependencies: Python 3 standard library only (`json`, `sys`, `time`; pure exact integer arithmetic, zero floating point).
- Runtime and memory: runs in under $1$ second on a single CPU core using under $20\text{ MB}$ of RAM.
- Output format: emits a JSON object containing `L_parent`, `R_parent`, `L_children`, `R_children`, `L_newick`, `R_newick`, `matching`, an explicit optimal layout pair, and small-$n$ controls, followed by the final line `{"interval": ["48", "56"]}`.

## References

1. É. Czabarka, J. Liu, and L. A. Székely, *On the maximum tanglegram crossing number*, Electronic Journal of Combinatorics 31(1) (2024), P1.57. https://arxiv.org/pdf/2307.04309
2. Anderson et al., *Tanglegrams*, arXiv:1709.08119 (2017). https://arxiv.org/pdf/1709.08119
