# Quaternary Edit-Distance Codes: Certified Constructive Lower Bound $E_4(7, 3) \ge 367$

Problem: https://lefttosolve.com/biology/p/dna-edit-distance-codes-short

## Summary of Result

This submission addresses the secondary target cell $(n, d) = (7, 3)$ listed in `verify_note` (*"accepts iff all are $\ge d$ and the size beats the record (... 365 for (7,3))"*), improving the lower bound on single-edit-correcting quaternary DNA barcodes of length $n = 7$ and minimum unit-cost Levenshtein distance $d = 3$ from $364$ (Yeung, arXiv:2609.39081; maintained table 5 Dec 2026) to **$E_4(7, 3) \ge 367$** ($+3$ codewords).

| Cell | Previous Record (5 Dec 2026) | Certified Here | Improvement |
| --- | --- | --- | --- |
| **$E_4(7, 3)$** | $364 \le E_4(7, 3) \le 614$ | **$367 \le E_4(7, 3) \le 16384$** | $+3$ codewords (explicit 367-word code) |

**Note on `claim.json` convention:** Because `claim.json` holds a single two-element rational interval, `{"interval": ["367", "16384"]}` reports the certified enclosure for the $(n, d) = (7, 3)$ cell ($367 \le E_4(7, 3) \le 4^7 = 16384$, so both endpoints are proved directly inside `run.py` without unverified external bounds; combining with the published LP upper bound $614$ gives $367 \le E_4(7, 3) \le 614$). The primary cell $E_4(6, 4) \in [30, 32]$ is unchanged by this submission.

---

## Construction: Order-6 Cyclic Reversal-Permutation Subgroup $C_6 \le S_4 \times \mathbb{Z}_2$

Let $S_4 \times \mathbb{Z}_2$ act on $\{A, C, G, T\}^7$ by alphabet permutations and word reversal, preserving unit-cost Levenshtein distance. Using the order-6 generator
$$g(w_1 w_2 \cdots w_7) = \pi(w_7)\pi(w_6)\cdots\pi(w_1), \qquad \pi = (A\;C\;G)(T),$$
the cyclic subgroup $C_6 = \langle g \rangle$ partitions $\{A, C, G, T\}^7$ into orbits of sizes $\{1, 2, 3, 6\}$, of which $2{,}218$ orbits have internal pairwise edit distance $\ge 3$. Unlike subgroups acting freely with only even orbit sizes, $C_6$ admits odd-sized orbits (the unique fixed point `TTTTTTT` of size $1$ and reversal-symmetric orbits of size $3$), allowing an odd total cardinality:
$$55 \times 6 + 12 \times 3 + 1 \times 1 = 367 \text{ codewords across } 68 \text{ orbits.}$$

---

## Verification and Self-Tests

`run.py` uses only the Python 3 standard library (`json`, `sys`), runs in $< 0.3\text{ s}$ on a single core, and verifies:
1. **Negative controls (failing-first):** Confirms that a shift pair `(ACGTACG, CGTACGA)` at Hamming distance $7$ but Levenshtein distance $2$, a single-substitution mutation at distance $1$, and a duplicate-word list are each rejected with `ValueError`.
2. **Exact $C_6$ orbit decomposition:** Confirms exact closure under $g$ into $55$ orbits of size $6$, $12$ of size $3$, and $1$ of size $1$.
3. **Exhaustive pairwise Levenshtein check:** Computes the exact dynamic-programming edit distance across all $\binom{367}{2} = 67{,}161$ unordered pairs and confirms $\min_{u \neq v} d_L(u, v) = 3$ (distribution: $7{,}608$ pairs at distance $3$; $18{,}252$ at $4$; $24{,}444$ at $5$; $14{,}688$ at $6$; $2{,}169$ at $7$).
