#!/usr/bin/env python3
"""Certified constructive lower bound E_4(7, 3) >= 367 for quaternary edit-distance codes.

Exhibits 367 distinct DNA words of length 7 over {A, C, G, T} invariant under the order-6
subgroup C_6 = <(A C G) o reversal> of S_4 x Z_2 (68 orbits: 55 of size 6, 12 of size 3, 1 of size 1),
and verifies by exact dynamic programming that every unordered pair of distinct codewords
has unit-cost Levenshtein (insertion/deletion/substitution) distance at least 3.
"""
import json
import sys

N = 7
D_MIN = 3
ALPHABET = frozenset("ACGT")

CODEWORDS = (
    "AAAAGAC", "AAACAAA", "AAACGGG", "AAAGCCC", "AAATACG", "AAATGTT", "AACAATG", "AACATCT", "AACGTGA", "AACTGGC",
    "AACTTAG", "AAGAACC", "AAGCTAT", "AAGGCGG", "AAGTCAC", "AAGTTTA", "AATAAGT", "AATACTA", "AATCCAG", "AATCGCT",
    "AATCTTC", "AATGTCG", "ACAAAAT", "ACAACCG", "ACACCTT", "ACAGGGC", "ACAGTAG", "ACATTGA", "ACCCATC", "ACCCCCA",
    "ACCCGAG", "ACCGGCT", "ACCTAGG", "ACCTGTA", "ACGAGCA", "ACGCACT", "ACGCTTG", "ACGGATA", "ACGGTCC", "ACGTCGT",
    "ACTACGC", "ACTAGTT", "ACTCGGA", "ACTTCTG", "ACTTGCC", "ACTTTAT", "AGAAGCT", "AGACTGT", "AGAGAGA", "AGATAAC",
    "AGATCGG", "AGCACGA", "AGCCCTG", "AGCGAAT", "AGCGGGG", "AGCGTTC", "AGCTCCC", "AGGATTT", "AGGCCGC", "AGGCTCA",
    "AGGGCCT", "AGGTGCG", "AGTATCC", "AGTGCAA", "AGTTACA", "AGTTGGT", "ATAAATA", "ATACGAT", "ATAGCTG", "ATAGGCA",
    "ATATTCT", "ATCAGGT", "ATCATAA", "ATCCGCC", "ATCCTTT", "ATCTCAT", "ATGAAAG", "ATGACTC", "ATGCGTA", "ATGGGAC",
    "ATGTATT", "ATGTCCA", "ATGTTGC", "ATTACCT", "ATTATGG", "ATTCACG", "ATTGAGC", "ATTGTTA", "ATTTGAA", "CAAAGGT",
    "CAACTTT", "CAAGGAG", "CAAGTGC", "CAATAGA", "CACACAC", "CACCAGT", "CACGTAT", "CACTCCG", "CACTGAA", "CAGAAAA",
    "CAGACCT", "CAGATTG", "CAGCGAC", "CAGGGTA", "CAGTGGG", "CATAGCC", "CATCTGG", "CATTAAT", "CATTCGC", "CCAAGAA",
    "CCACCGG", "CCAGTCT", "CCATGCG", "CCATTTC", "CCCAGGG", "CCCCACG", "CCCGAAA", "CCCGCCC", "CCCTATT", "CCCTCGA",
    "CCGATAC", "CCGCCTA", "CCGCTGT", "CCGTAAG", "CCGTTCA", "CCTATGA", "CCTCCAT", "CCTCGTC", "CCTGAGT", "CCTGGCA",
    "CCTGTTG", "CGAACTC", "CGAATGG", "CGACAGC", "CGAGCGT", "CGAGTTA", "CGATGAT", "CGCAAAG", "CGCATCA", "CGCCCCT",
    "CGCCGGA", "CGCGGTT", "CGCTTAC", "CGGAAGT", "CGGGACA", "CGGGCTG", "CGGGGGC", "CGGTATC", "CGGTCAA", "CGTCATT",
    "CGTCGAG", "CGTGAAC", "CGTTAGG", "CGTTGTA", "CGTTTCT", "CTAAACG", "CTACCCA", "CTACGTG", "CTAGATC", "CTATCTT",
    "CTATGGC", "CTATTAG", "CTCAAGC", "CTCAGTA", "CTCCCTC", "CTCGACT", "CTCTTGT", "CTGCAAT", "CTGCTCC", "CTGGAGG",
    "CTGGTTT", "CTGTGCT", "CTTACAG", "CTTATTC", "CTTCGGT", "CTTCTAA", "CTTGCGA", "CTTTACC", "GAAAAAG", "GAAACGC",
    "GAAAGTA", "GAACCAT", "GAATCTG", "GAATGCC", "GACAGAT", "GACATTC", "GACCGTG", "GACCTAA", "GACGCAG", "GACTACT",
    "GAGAATT", "GAGCCCA", "GAGCTGC", "GAGGAAC", "GAGGGGT", "GAGTTCG", "GATACCG", "GATGACA", "GATGCTT", "GATTATC",
    "GATTCAA", "GATTTGT", "GCAAATC", "GCACCCC", "GCACGGT", "GCACTTA", "GCAGACG", "GCATAAA", "GCCAACA", "GCCATAG",
    "GCCCAAT", "GCCGTTT", "GCCTCAC", "GCGATCT", "GCGCGCG", "GCGGCAT", "GCGTACC", "GCGTGGA", "GCTCAGG", "GCTGTAA",
    "GCTTCCT", "GCTTGAG", "GGACTCG", "GGAGGTC", "GGAGTAT", "GGATCCA", "GGATTGC", "GGCATGT", "GGCCACC", "GGCGGAA",
    "GGCTAGA", "GGCTTTG", "GGGACCC", "GGGAGGG", "GGGCAAA", "GGGGCGA", "GGGTCTT", "GGGTGAC", "GGTAAGC", "GGTACAT",
    "GGTATTA", "GGTCTAC", "GGTGATG", "GGTGGCT", "GTAACAA", "GTAATTT", "GTAGCCT", "GTAGTGG", "GTATAGT", "GTCACTG",
    "GTCCCGA", "GTCGATA", "GTCGGGC", "GTCTAAG", "GTCTGTT", "GTCTTCA", "GTGACGT", "GTGCATC", "GTGCCAG", "GTGGGTG",
    "GTGTTAT", "GTTAGAC", "GTTCGCA", "GTTCTTG", "GTTGAAT", "GTTGTCC", "GTTTCGG", "TAAAACA", "TAAACTT", "TAACCCG",
    "TAACGTC", "TAAGAAT", "TAAGCGA", "TAAGTTG", "TAATTAC", "TACATGG", "TACCAAG", "TACCTCC", "TACGGCG", "TACTCTA",
    "TAGACAG", "TAGCATA", "TAGGTCT", "TAGTAGC", "TAGTGAT", "TATATAT", "TATCCGT", "TATCGAA", "TATGAGG", "TATGCAC",
    "TATTGTG", "TATTTCA", "TCAATGT", "TCACGCA", "TCAGCTC", "TCATACT", "TCATCAG", "TCCACCT", "TCCAGAC", "TCCATTA",
    "TCCCCGC", "TCCCGTT", "TCCGATG", "TCCGGGA", "TCCTTCG", "TCGAAGA", "TCGCTAA", "TCGGCCA", "TCGGTGG", "TCGTGTC",
    "TCTACAA", "TCTAGCG", "TCTCTCT", "TCTGACC", "TCTGGAT", "TCTTATA", "TCTTTGC", "TGAAGGC", "TGAATAA", "TGACCAC",
    "TGAGTCC", "TGATATG", "TGCAGTG", "TGCCTAT", "TGCGAGC", "TGCTCGT", "TGCTGCA", "TGGAAAC", "TGGACTA", "TGGCACG",
    "TGGCGGT", "TGGCTTC", "TGGGATT", "TGGGGAG", "TGGTTGA", "TGTAACT", "TGTACGG", "TGTCAGA", "TGTCGCC", "TGTGTGT",
    "TGTTCTC", "TGTTTAG", "TTAAGAG", "TTACATT", "TTACTGC", "TTAGGGT", "TTATCCC", "TTATGTA", "TTCAAAT", "TTCCACA",
    "TTCGCTT", "TTCGTAG", "TTCTATC", "TTCTGGG", "TTGAGTT", "TTGATCA", "TTGCCCT", "TTGGCGC", "TTGTAAA", "TTGTCTG",
    "TTTAATG", "TTTAGGA", "TTTCAAC", "TTTCCTA", "TTTGCCG", "TTTGGTC", "TTTTTTT",
)


def levenshtein_distance(a: str, b: str) -> int:
    """Exact unit-cost Levenshtein distance between equal-length strings a and b."""
    n = len(a)
    dp = list(range(n + 1))
    for i in range(1, n + 1):
        prev = dp[0]
        dp[0] = i
        ai = a[i - 1]
        for j in range(1, n + 1):
            cur = dp[j]
            c1 = cur + 1
            c2 = dp[j - 1] + 1
            c3 = prev + (0 if ai == b[j - 1] else 1)
            m = c1 if c1 < c2 else c2
            dp[j] = m if m < c3 else c3
            prev = cur
    return dp[n]


def verify_code(words, n, d_min):
    if len(words) != len(set(words)):
        raise ValueError("duplicate codeword detected")
    for w in words:
        if len(w) != n or not set(w).issubset(ALPHABET):
            raise ValueError(f"invalid codeword {w!r}")
    min_dist = n + 1
    dist_counts = {}
    m = len(words)
    for i in range(m):
        wi = words[i]
        for j in range(i + 1, m):
            d = levenshtein_distance(wi, words[j])
            if d < d_min:
                raise ValueError(f"edit distance violation: d_L({wi}, {words[j]}) = {d} < {d_min}")
            if d < min_dist:
                min_dist = d
            dist_counts[d] = dist_counts.get(d, 0) + 1
    return m, min_dist, dist_counts


def main():
    size, min_dist, dist_counts = verify_code(CODEWORDS, N, D_MIN)
    assert size == 367 and min_dist >= D_MIN
    trivial_ub = 4 ** N
    summary = {
        "n": N,
        "d": D_MIN,
        "size": size,
        "min_edit_distance": min_dist,
        "pairs_checked": size * (size - 1) // 2,
        "distance_distribution": {str(k): dist_counts[k] for k in sorted(dist_counts)},
        "codewords": list(CODEWORDS),
    }
    print(
        f"Verified E_4({N}, {D_MIN}) >= {size}: checked {summary['pairs_checked']} pairs, "
        f"exact min Levenshtein distance = {min_dist} >= {D_MIN}.",
        file=sys.stderr,
    )
    print(json.dumps(summary))
    print(json.dumps({"interval": [str(size), str(trivial_ub)]}))


if __name__ == "__main__":
    main()
