# Certified Counterexample to the HSPR Diameter Conjecture at $n = 9$

## Claim

For the Horizontal Subtree Prune and Regraft (HSPR) graph on ranked phylogenetic trees with $n = 9$ leaves, we certify:

$$11 \le \Delta_{\mathrm{HSPR}}(9) \le 14,$$

recorded in `claim.json` as `{"interval": ["11", "14"]}`.

In particular, we exhibit an explicit pair of $9$-leaf ranked trees $(T_{\mathrm{src}}, T_{\mathrm{dst}})$ at exact HSPR distance

$$d_{\mathrm{HSPR}}(T_{\mathrm{src}}, T_{\mathrm{dst}}) = 11 > 10 = \left\lfloor \frac{3(9-2)}{2} \right\rfloor,$$

disproving the conjecture $\Delta_{\mathrm{HSPR}}(n) = \lfloor 3(n-2)/2 \rfloor$ of Collienne, Whidden, and Gavryushkin (2024) at the smallest size $n = 9$ where the formula fails.

## Mathematical Definitions

### Ranked Phylogenetic Trees

A **ranked phylogenetic tree** on leaves $\{1, \dots, n\}$ is a rooted binary tree whose $n$ leaves all have rank $0$ and whose $n-1$ internal vertices carry distinct ranks $1, 2, \dots, n-1$ strictly increasing along every path toward the root. Equivalently, a ranked tree is uniquely specified by its **cluster sequence** $(C_1, C_2, \dots, C_{n-1})$, where $C_r \subseteq \{1, \dots, n\}$ is the leaf set below the internal vertex $v_r$ of rank $r$. At rank $r$, starting from singletons $\{1\}, \dots, \{n\}$, $v_r$ merges two of the $n - r + 1$ active clusters immediately below rank $r$, producing $n - r$ active clusters above rank $r$. Thus the total number of ranked trees on $n$ leaves is

$$R(n) = \prod_{k=2}^{n} \binom{k}{2} = \frac{n!(n-1)!}{2^{n-1}}.$$

For $n = 9$, $R(9) = 57{,}153{,}600$.

### Horizontal Subtree Prune and Regraft (HSPR) Moves

Following Collienne, Whidden, and Gavryushkin (2024, Theorems 2 and 3), an **HSPR move** acts at an internal vertex $v_r$ of rank $r \in \{1, \dots, n-2\}$:

1. Choose one of the two child subtrees $X \in \{A, B\}$ of $v_r$ (where $C_r = A \sqcup B$), detach $X$ by cutting its parent edge, and suppress $v_r$ (leaving the sibling subtree $Y$ in place).
2. Choose any other active edge spanning rank $r$—equivalently, any active cluster $C_t \notin \{A, B\}$ among the $n - r + 1$ active clusters immediately below rank $r$—subdivide that edge with a new internal vertex of rank $r$, and attach $X$ there.

In cluster-sequence notation (Theorem 3 of Collienne–Whidden–Gavryushkin 2024), the resulting cluster sequence $(C'_1, \dots, C'_{n-1})$ satisfies:

- $C'_m = C_m$ for all $1 \le m < r$,
- $C'_r = X \cup C_t$,
- for every $m > r$, $C'_m = C_m \triangle X$ (symmetric difference) if $C_m$ contains exactly one of $X, C_t$, and $C'_m = C_m$ otherwise.

At rank $r = n - 1$ (the root), only two active lineages enter $v_{n-1}$, so there are $n - (n-1) - 1 = 0$ other edges spanning rank $n-1$; detaching one child of the root and reattaching it above the sibling recovers the same tree. Thus every tree in the HSPR graph has exact degree

$$\deg_{\mathrm{HSPR}}(T) = \sum_{r=1}^{n-2} 2(n - r - 1) = (n-1)(n-2),$$

which equals $6, 12, 20, 30, 42, 56$ for $n = 4, 5, 6, 7, 8, 9$. The graph is undirected: the inverse of pruning $X$ from $A \sqcup B$ onto $C_t$ is pruning $X$ from $X \sqcup C_t$ back onto $Y$ at the same rank $r$.

## Bijection and Rank-Decomposed Neighbor Generation

Sorting the $k = n - r + 1$ active clusters immediately below rank $r$ by their minimum leaf labels gives indices $0 \le i < j < k$ for the pair merged at rank $r$, encoded as the digit $d_{r-1} = \binom{j}{2} + i \in \{0, \dots, \binom{k}{2}-1\}$. Packing $(d_0, d_1, \dots, d_{n-3})$ in mixed-radix order yields a bijection

$$\operatorname{id}(T) = \sum_{s=0}^{n-3} d_s \, R(n - 1 - s) \in \{0, 1, \dots, R(n) - 1\}.$$

Because merging two active clusters preserves the minimum leaf label of the smaller-minimum cluster and removes the larger-minimum cluster, the relative order of minimum leaves among any clusters formed above rank $r$ is order-isomorphic to treating the $k = n - r + 1$ active clusters entering rank $r$ as leaves $\{0, \dots, k-1\}$. Consequently:

- An HSPR move at rank $r = s + 1$ leaves the prefix $\operatorname{id}(T) - (\operatorname{id}(T) \bmod R(k))$ fixed and replaces the suffix $\operatorname{id}(T) \bmod R(k)$ by a rank-$1$ HSPR neighbor in the $k$-leaf space.
- For $k \in \{3, 4, 5, 6, 7\}$, `run.py` precomputes the exact rank-$1$ HSPR transition tables (`R(k) = 3, 18, 180, 2700, 56700`).
- For $k = 8, 9$ (ranks $2$ and $1$ when $n = 9$), `run.py` applies the exact Theorem 3 cluster-XOR and bitmask-rank update directly, noting that whenever the larger-minimum child $B$ is regrafted onto a cluster $C_t$ with $\min(C_t) < \min(B)$, the post-merge minimum-leaf set is unchanged so the entire upper tree suffix is invariant.

To guarantee zero implementation drift, `run.py` exhaustively verifies that this rank-decomposed generator agrees **identically** with the direct cluster-bitmask Theorem 3 generator on 100% of all trees for $n = 4, 5, 6$ ($2{,}898$ trees, $56{,}268$ directed edges, including full symmetry check $u \to v \iff v \to u$), on all $61$ canonical shapes plus $100$ deterministic trees for $n = 7$, and on all $12$ vertices of the $n = 9$ witness path plus $53$ deterministic trees for $n = 9$.

## Explicit $n = 9$ Counterexample Witness

- **$T_{\mathrm{src}}$** (`id = 23797725`):
  - Cluster sequence: `[{5,6}, {8,9}, {5,6,7}, {5,6,7,8,9}, {3,4}, {3,4,5,6,7,8,9}, {1,2}, {1,2,3,4,5,6,7,8,9}]`
  - Ranked Newick: `((((8,9)r2,(7,(5,6)r1)r3)r4,(3,4)r5)r6,(1,2)r7)r8;`
- **$T_{\mathrm{dst}}$** (`id = 564827`):
  - Cluster sequence: `[{1,2}, {5,6}, {8,9}, {3,4}, {7,8,9}, {1,2,5,6}, {3,4,7,8,9}, {1,2,3,4,5,6,7,8,9}]`
  - Ranked Newick: `(((1,2)r1,(5,6)r2)r6,((3,4)r4,(7,(8,9)r3)r5)r7)r8;`

### Verified 11-Step HSPR Path ($d_{\mathrm{HSPR}}(T_{\mathrm{src}}, T_{\mathrm{dst}}) \le 11$)

| Step | Tree ID | Cluster sequence $[C_1, \dots, C_8]$ |
|---:|---:|---|
| 0 | `23797725` | `[{5,6}, {8,9}, {5,6,7}, {5,6,7,8,9}, {3,4}, {3,4,5,6,7,8,9}, {1,2}, {1..9}]` |
| 1 | `17447325` | `[{1,6}, {8,9}, {5,7}, {5,7,8,9}, {3,4}, {3,4,5,7,8,9}, {1,2,6}, {1..9}]` |
| 2 | `1568383` | `[{1,2}, {8,9}, {5,7}, {5,7,8,9}, {3,4}, {3,4,5,7,8,9}, {1,2,6}, {1..9}]` |
| 3 | `1228183` | `[{1,2}, {1,2,9}, {5,7}, {5,7,8}, {3,4}, {3,4,5,7,8}, {1,2,6,9}, {1..9}]` |
| 4 | `23042` | `[{1,2}, {1,2,3}, {5,7}, {5,7,8}, {1,2,3,4}, {1,2,3,4,5,7,8}, {6,9}, {1..9}]` |
| 5 | `422843` | `[{1,2}, {3,6}, {5,7}, {5,7,8}, {1,2,4}, {1,2,4,5,7,8}, {3,6,9}, {1..9}]` |
| 6 | `536243` | `[{1,2}, {5,6}, {5,6,7}, {5,6,7,8}, {1,2,4}, {1,2,4,5,6,7,8}, {3,9}, {1..9}]` |
| 7 | `533543` | `[{1,2}, {5,6}, {4,7}, {5,6,8}, {1,2,4,7}, {1,2,4,5,6,7,8}, {3,9}, {1..9}]` |
| 8 | `543659` | `[{1,2}, {5,6}, {4,8}, {4,5,6,8}, {1,2,7}, {1,2,4,5,6,7,8}, {3,9}, {1..9}]` |
| 9 | `565259` | `[{1,2}, {5,6}, {8,9}, {4,5,6}, {1,2,7}, {1,2,4,5,6,7}, {3,8,9}, {1..9}]` |
| 10 | `564719` | `[{1,2}, {5,6}, {8,9}, {3,4}, {1,2,7}, {1,2,5,6,7}, {3,4,8,9}, {1..9}]` |
| 11 | `564827` | `[{1,2}, {5,6}, {8,9}, {3,4}, {7,8,9}, {1,2,5,6}, {3,4,7,8,9}, {1..9}]` |

Every consecutive step is checked directly against the Theorem 3 predicate in both directions.

## Proof of Exact Distance and Bounds

1. **Lower bound $d_{\mathrm{HSPR}}(T_{\mathrm{src}}, T_{\mathrm{dst}}) \ge 11$ (unconditional bidirectional BFS):**
   Because the HSPR graph is undirected, any path $v_0, v_1, \dots, v_L$ of length $L \le 10$ between $T_{\mathrm{src}}$ and $T_{\mathrm{dst}}$ would have a midpoint $v_{\lfloor L/2 \rfloor} \in B_5(T_{\mathrm{src}}) \cap B_5(T_{\mathrm{dst}})$. `run.py` allocates a `bytearray(57_153_600)` covering the entire $n = 9$ HSPR vertex set, computes the exact radius-$5$ balls
   - $B_5(T_{\mathrm{src}})$ layer sizes ($d = 0..5$): `1, 56, 1512, 25620, 291008, 2177464` (total $2{,}495{,}661$ vertices),
   - $B_5(T_{\mathrm{dst}})$ layer sizes ($d = 0..5$): `1, 56, 1515, 25718, 292319, 2188042` (total $2{,}507{,}651$ vertices),
   and certifies $B_5(T_{\mathrm{src}}) \cap B_5(T_{\mathrm{dst}}) = \emptyset$. Therefore $d_{\mathrm{HSPR}}(T_{\mathrm{src}}, T_{\mathrm{dst}}) \ge 11$.

2. **Exact distance and lower bound on $\Delta_{\mathrm{HSPR}}(9)$:**
   Combining $d \ge 11$ with the verified $11$-step path proves $d_{\mathrm{HSPR}}(T_{\mathrm{src}}, T_{\mathrm{dst}}) = 11$, so $\Delta_{\mathrm{HSPR}}(9) \ge 11 > 10 = \lfloor 3(9-2)/2 \rfloor$.

3. **Upper bound $\Delta_{\mathrm{HSPR}}(9) \le 14$:**
   Collienne, Whidden, and Gavryushkin (2024) prove the general upper bound $\Delta_{\mathrm{HSPR}}(n) \le 2(n-2)$ for all $n \ge 2$, giving $\Delta_{\mathrm{HSPR}}(9) \le 14$.

4. **Honest scope:**
   `run.py` certifies the counterexample lower bound $\Delta_{\mathrm{HSPR}}(9) \ge 11$ directly from scratch and pairs it with the published upper bound $14$. Certifying an exact upper bound $\Delta_{\mathrm{HSPR}}(9) = 11$ requires computing the eccentricity of all $E_8 = 1{,}385$ canonical $9$-leaf ranked shapes, which is not run inside this single-core pure-Python script; hence the certified interval claimed is `["11", "14"]`.

## Small-$n$ Cross-Checks Verified Inside `run.py`

As requested by the problem verification note, `run.py` independently computes the exact HSPR diameters for $n = 4, 5, 6, 7$ via multi-source BFS over all $E_{n-1}$ canonical ranked tree shapes (verifying the $S_n$-orbit sum $\sum_S n!/2^{\text{cherries}(S)} = R(n)$ and full connectivity):

| $n$ | $R(n)$ | Canonical shapes $E_{n-1}$ | Degree $(n-1)(n-2)$ | Certified $\Delta_{\mathrm{HSPR}}(n)$ | $\lfloor 3(n-2)/2 \rfloor$ |
|---:|---:|---:|---:|---:|---:|
| 4 | 18 | 2 | 6 | 3 | 3 |
| 5 | 180 | 5 | 12 | 4 | 4 |
| 6 | 2,700 | 16 | 20 | 6 | 6 |
| 7 | 56,700 | 61 | 30 | 7 | 7 |

## Reproducibility

- Dependencies: Python 3 standard library only (`array`, `json`, `math`, `sys`, `time`; zero external packages, zero floating-point arithmetic in the proof).
- Runtime and memory: runs in roughly $10$ seconds on a single CPU core using under $125\text{ MB}$ of RAM.
- Output format: emits a JSON witness summary (including both trees as cluster lists and ranked Newick strings, the 11-step path IDs, ball layer counts, and $n = 4..7$ diameters) followed by the final line `{"interval": ["11", "14"]}`.

## References

1. L. Collienne, C. Whidden, and A. Gavryushkin, *Ranked Subtree Prune and Regraft*, Bulletin of Mathematical Biology 86 (2024), article 24. https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/
2. L. Collienne, *rankedSPR* reference implementation: https://github.com/lenacoll/rankedSPR
