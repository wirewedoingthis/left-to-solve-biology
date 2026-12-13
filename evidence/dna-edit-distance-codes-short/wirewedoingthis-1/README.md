# Certified Constructive Lower Bound for Quaternary Edit-Distance Codes: $E_4(7, 3) \ge 367$

This submission improves the lower bound for single-edit-correcting quaternary (DNA) codes of length $n = 7$ and minimum Levenshtein distance $d = 3$ from the previously best known $364$ (maintained table at `abrahamyeung.com/edit-codes`, 5 Dec 2026) to **$E_4(7, 3) \ge 367$** (an explicit 367-word code, $+3$ words over the previous record).

| Cell | Previous Bounds (5 Dec 2026) | This Submission | Status |
| --- | --- | --- | --- |
| **$E_4(7, 3)$** | $364 \le E_4(7, 3) \le 614$ | **$367 \le E_4(7, 3) \le 16384$** (explicit 367-word code) | Beats lower bound by $+3$ |

Note on `claim.json`: `run.py` is 100% self-contained and proves the lower bound $E_4(7, 3) \ge 367$ directly by exhaustive dynamic-programming verification of all $\binom{367}{2} = 67{,}161$ unordered pairs, together with the trivial alphabet-size upper bound $E_4(7, 3) \le 4^7 = 16384$.

---

## Construction and Symmetry Structure

Let $G = S_4 \times \mathbb{Z}_2$ act on $\{A, C, G, T\}^7$ by alphabet permutations and string reversal. Consider the order-6 cyclic subgroup
$$C_6 = \langle (A\;C\;G) \circ \mathrm{rev} \rangle \le S_4 \times \mathbb{Z}_2,$$
whose generator sends $w_1 w_2 \cdots w_7 \mapsto \pi(w_7)\pi(w_6)\cdots\pi(w_1)$ with $\pi(A)=C, \pi(C)=G, \pi(G)=A, \pi(T)=T$. Because every element of $S_4 \times \mathbb{Z}_2$ is an isometry of Levenshtein distance, the conflict graph on $\{A, C, G, T\}^7$ (edges connecting words with $d_L(u, v) < 3$) projects onto a weighted quotient graph of internally valid $C_6$-orbits ($2{,}218$ valid orbits, with vertex weights equal to orbit sizes $w \in \{1, 2, 3, 6\}$).

Dynamic-penalty local search (DLS) with weighted $(1,1)$, $(1,2)$, and $(1,3)$ swaps on this $2{,}218$-vertex weighted quotient graph finds a maximum-weight independent set of total weight **$367$**, composed of 68 $C_6$-orbits (55 of size 6, 12 of size 3, 1 of size 1). Because $C_6$ admits odd-sized orbits (fixed point `TTTTTTT` of size 1, and reversal-invariant $T$-free/mixed orbits of size 3), the construction achieves an odd code size unreachable by subgroups acting freely with even orbit sizes.

## Verification

`run.py` uses only the Python 3 standard library (`json`, `sys`), runs in under 1 second, and checks:
1. All 367 codewords are distinct, have length $n = 7$, and use only symbols in `{A, C, G, T}`.
2. For every unordered pair $(u, v)$ ($67{,}161$ pairs total), exact unit-cost Levenshtein dynamic programming satisfies $d_L(u, v) \ge 3$.

Exact pairwise Levenshtein distance distribution across the $67{,}161$ pairs:

| Distance $d_L$ | Pair Count |
| ---: | ---: |
| 3 | 7608 |
| 4 | 18252 |
| 5 | 24444 |
| 6 | 14688 |
| 7 | 2169 |

`run.py` emits the full JSON object containing `n`, `d`, `size`, `min_edit_distance`, `distance_distribution`, and the explicit `codewords` list, followed by the final exact-rational enclosure line `{"interval": ["367", "16384"]}`.
