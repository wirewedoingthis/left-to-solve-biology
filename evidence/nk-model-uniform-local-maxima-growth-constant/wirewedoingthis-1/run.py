#!/usr/bin/env python3
"""Certified rational intervals for all three NK-model local-maxima growth constants.

Certifies in 100% pure Python stdlib exact integer/rational arithmetic (zero
floating-point arithmetic in any bound or verification step):

  1. Uniform K = 1 warm-up (lambda_1 on [0, 1], target width <= 1e-12):
     Exact degree-22 polynomial Collatz-Wielandt certificate expanded in the
     nonnegative degree-25 Bernstein basis on [0, 1] (26 rows).
     Certified width: ~2.40e-19 (4.17e6x tighter than 1e-12).

  2. Uniform K = 2 main target (lambda_2 on [0, 1]^2, target width <= 1e-6):
     Exact degree-12 two-triangle piecewise-polynomial Collatz-Wielandt
     certificate on [0, 1]^2 = Delta_1 U Delta_2, expanded in the nonnegative
     degree-16 barycentric Bernstein basis on each triangle (306 rows).
     Valid for the non-self-adjoint shift operator T_2 via positivity and
     Gelfand's spectral radius formula.
     Certified width: ~4.34e-9 (230x tighter than 1e-6).

  3. Gaussian K = 1 main target (lambda_G on R, target width <= 1e-6):
     Exact Q128 outward-rounded integer interval arithmetic in the orthonormal
     probabilist Hermite basis (N = 64):
       - Lower bound via outward-rounded Rayleigh quotient v^T T^(64) v / v^T v
         (valid since T_G is compact and self-adjoint on L^2(R, phi dx)).
       - Truncated upper bound u_64 via outward-rounded interval LDL^T
         factorization of (u_64 I - T^(64)) certifying every diagonal pivot
         strictly > 0 (Sylvester's criterion => lambda_1(T^(64)) < u_64).
       - Exact Parseval Hilbert-Schmidt Weyl tail:
           ||T_G - T^(64)||_2 <= ||T_G - T^(64)||_HS = sqrt(1/3 - sum_{j,k<64} T_{j,k}^2).
     Certified width: ~5.17e-16 (1.9e9x tighter than 1e-6).

Outputs a structured JSON summary of all three certified rational intervals on
the first stdout line, followed by the primary K = 2 uniform certified interval
{"interval": ["lo", "hi"]} on the final stdout line.
"""

from fractions import Fraction
import json
import math
import sys
import time


# ============================================================================
# 1. UNIFORM K = 1 ON [0, 1] — EXACT INTEGER BERNSTEIN COLLATZ-WIELANDT (d = 22)
# ============================================================================

NK1_D = 22
NK1_COEFFS = (
    1208925819614629174706176,
    -543218168742328268943380,
    -682918833281600965372628,
    172951573112515609213134,
    119915150837276474555712,
    39820264469527391284282,
    -20551321735052465276517,
    1319217343437150761387,
    414620874940863113838,
    -35001393941641873667,
    -9707219358847390292,
    -1465218731492778595,
    378101700053226581,
    -13069441049900593,
    -2346745771105591,
    118661076471769,
    20715319463980,
    1969372993270,
    -332464725518,
    4802791688,
    1633526990,
    -105750334,
    -1818478,
)


def certify_nk1_uniform():
    """Certify uniform K = 1 growth constant via exact Bernstein Collatz-Wielandt."""
    d = NK1_D
    big_d = d + 3
    if len(NK1_COEFFS) != d + 1:
        raise RuntimeError("NK1 coefficient count mismatch")

    # Clear denominators across exact closed-form integration of T_1((1-y)^k)(x):
    #   T_1((1-y)^k)(x) = 1/((k+1)(k+2)(k+3)) + x/((k+1)(k+2)) + x^2/(2(k+1))
    #                     - 2*x^(k+3)/((k+1)(k+2)(k+3))
    qi = 1
    for k in range(d + 1):
        qi = math.lcm(qi, 2 * (k + 1) * (k + 2) * (k + 3))
    qb = 1
    for r in range(big_d + 1):
        qb = math.lcm(qb, math.comb(big_d, r))

    # Scaled monomial coefficients of (T_1 h)(x) = (1/qi) * sum_{r=0}^D c_poly[r] x^r
    c_poly = [0] * (big_d + 1)
    for k, ak in enumerate(NK1_COEFFS):
        d3 = (k + 1) * (k + 2) * (k + 3)
        d2 = (k + 1) * (k + 2)
        d1 = 2 * (k + 1)
        c_poly[0] += ak * (qi // d3)
        c_poly[1] += ak * (qi // d2)
        c_poly[2] += ak * (qi // d1)
        c_poly[k + 3] += -2 * ak * (qi // d3)

    # Convert both h(x) and (T_1 h)(x) to exact degree-D Bernstein basis on [0, 1]
    ec = [0] * (big_d + 1)
    mc = [0] * (big_d + 1)
    for r in range(big_d + 1):
        f = c_poly[r] * (qb // math.comb(big_d, r))
        for j in range(r, big_d + 1):
            mc[j] += f * math.comb(j, r)
    for k, ak in enumerate(NK1_COEFFS):
        f = ak * qi * (qb // math.comb(big_d, k))
        for j in range(big_d - k + 1):
            ec[j] += f * math.comb(big_d - j, k)

    # Verify strict positivity of h in Bernstein basis and compute exact CW enclosure
    lo = None
    hi = None
    for j in range(big_d + 1):
        if ec[j] <= 0:
            raise RuntimeError(f"NK1 Bernstein coeff E[{j}] <= 0")
        if mc[j] < 0:
            raise RuntimeError(f"NK1 Bernstein coeff M[{j}] < 0")
        ratio = Fraction(mc[j], ec[j])
        if lo is None or ratio < lo:
            lo = ratio
        if hi is None or ratio > hi:
            hi = ratio

    # Independent cross-multiplied integer verification on every Bernstein row
    for j in range(big_d + 1):
        if lo.numerator * ec[j] > lo.denominator * mc[j]:
            raise RuntimeError(f"NK1 lower bound failed at row {j}")
        if hi.denominator * mc[j] > hi.numerator * ec[j]:
            raise RuntimeError(f"NK1 upper bound failed at row {j}")

    width = hi - lo
    if not (lo < hi and width <= Fraction(1, 10**12)):
        raise RuntimeError(f"NK1 width target failed: width={float(width):.3e}")
    return lo, hi, big_d + 1


# ============================================================================
# 2. UNIFORM K = 2 ON [0, 1]^2 — EXACT 2-TRIANGLE BARYCENTRIC BERNSTEIN CW (d = 12)
# ============================================================================

NK2_D = 12
# Entries (tri, a, b, coeff):
#   tri = 1 (Delta_1: x + y <= 1): basis x^a * (1 - x - y)^b
#   tri = 2 (Delta_2: x + y >= 1): basis (1 - x)^a * (1 - y)^b
NK2_TERMS = (
    (1, 0, 0, 10840327191818233368),
    (1, 0, 1, -16016573992348609541),
    (1, 0, 2, -497083170137437283),
    (1, 0, 3, 9460406669742550511),
    (1, 0, 4, -1416019530640720198),
    (1, 0, 5, -2311763573236455711),
    (1, 0, 6, 9591663581153282),
    (1, 0, 7, 470615496770817073),
    (1, 0, 8, 35636483708465088),
    (1, 0, 9, -33585203289337270),
    (1, 0, 10, -27129602145544398),
    (1, 0, 11, 11507513456408545),
    (1, 0, 12, -1306305908310751),
    (1, 1, 0, -3373592294064017080),
    (1, 1, 1, -2013853869014398590),
    (1, 1, 2, 5863402364962439273),
    (1, 1, 3, 4170466827714471516),
    (1, 1, 4, -6236651896539595794),
    (1, 1, 5, -959693874317431568),
    (1, 1, 6, 1723715861990599865),
    (1, 1, 7, 337094711091028842),
    (1, 1, 8, -132414473510176881),
    (1, 1, 9, -211234968552133414),
    (1, 1, 10, 87821940302853627),
    (1, 1, 11, -10149389338702727),
    (1, 2, 0, -3473248745047784335),
    (1, 2, 1, 1888769406852653212),
    (1, 2, 2, 8599361563234956991),
    (1, 2, 3, -6721691358973526849),
    (1, 2, 4, -3163530860550408197),
    (1, 2, 5, 2345216238811667736),
    (1, 2, 6, 1193128901627490813),
    (1, 2, 7, -175351861696948498),
    (1, 2, 8, -693018939970741847),
    (1, 2, 9, 289205343957628208),
    (1, 2, 10, -33694627551716271),
    (1, 3, 0, -827162180878098221),
    (1, 3, 1, 5102448342088104227),
    (1, 3, 2, -2625063285874635641),
    (1, 3, 3, -3721125767359322088),
    (1, 3, 4, 1085055142509972772),
    (1, 3, 5, 2073244348742542170),
    (1, 3, 6, 44747451035655282),
    (1, 3, 7, -1276345464876621839),
    (1, 3, 8, 534028090131850529),
    (1, 3, 9, -60327076327761601),
    (1, 4, 0, 1178347949213408459),
    (1, 4, 1, 44330553634574021),
    (1, 4, 2, -2256647261171334865),
    (1, 4, 3, -544674564457181106),
    (1, 4, 4, 2018907878201050805),
    (1, 4, 5, 406326476292277623),
    (1, 4, 6, -1470834626075742754),
    (1, 4, 7, 601106381703866242),
    (1, 4, 8, -57985110840685540),
    (1, 5, 0, 356535279799417718),
    (1, 5, 1, -678557071391207665),
    (1, 5, 2, -889255214252858181),
    (1, 5, 3, 1097744401365269705),
    (1, 5, 4, 541620402023453695),
    (1, 5, 5, -1107162490824934555),
    (1, 5, 6, 411313352196081806),
    (1, 5, 7, -16470514916304632),
    (1, 6, 0, -64198832760224159),
    (1, 6, 1, -424276085555440064),
    (1, 6, 2, 296728906338669227),
    (1, 6, 3, 390017722878866907),
    (1, 6, 4, -556723168139829897),
    (1, 6, 5, 149805032008001009),
    (1, 6, 6, 29376800439830145),
    (1, 7, 0, -95202632472083500),
    (1, 7, 1, 1024067399124413),
    (1, 7, 2, 177001918834365821),
    (1, 7, 3, -184882149283525859),
    (1, 7, 4, 3317905861348609),
    (1, 7, 5, 43616529744728509),
    (1, 8, 0, -13217593864274509),
    (1, 8, 1, 53207368470794629),
    (1, 8, 2, -35758598706066145),
    (1, 8, 3, -27128979688795166),
    (1, 8, 4, 30906979175587714),
    (1, 9, 0, 8613710201964720),
    (1, 9, 1, -1083145425116939),
    (1, 9, 2, -16487821266377793),
    (1, 9, 3, 14372065616717951),
    (1, 10, 0, 872995715563729),
    (1, 10, 1, -5213276261940302),
    (1, 10, 2, 4778843557891629),
    (1, 11, 0, -734566801602164),
    (1, 11, 1, 1056468343417253),
    (1, 12, 0, 110476052907230),
    (2, 0, 0, 18446744073709551616),
    (2, 0, 1, -9125373558072681088),
    (2, 0, 2, -8616881745223060683),
    (2, 0, 3, -955569282747863822),
    (2, 0, 4, 5741835483671431089),
    (2, 0, 5, 197563404332069166),
    (2, 0, 6, -1107352956763802673),
    (2, 0, 7, -191404274453012922),
    (2, 0, 8, 114813096785751779),
    (2, 0, 9, 36026028733434710),
    (2, 0, 10, 6426689961660909),
    (2, 0, 11, -11420870127886936),
    (2, 0, 12, 2044667107820112),
    (2, 1, 0, -2169673489391915629),
    (2, 1, 1, -6130000212427548944),
    (2, 1, 2, -4569522623182382254),
    (2, 1, 3, 9870423728076689231),
    (2, 1, 4, 902628232402503519),
    (2, 1, 5, -2539928611133820888),
    (2, 1, 6, -439394627813559783),
    (2, 1, 7, 300692491478581139),
    (2, 1, 8, 137757303542996799),
    (2, 1, 9, -2590742970809590),
    (2, 1, 10, -32424845228759680),
    (2, 1, 11, 6673639801117402),
    (2, 2, 0, -3756462715961166938),
    (2, 2, 1, -7445872388095715436),
    (2, 2, 2, 10547233186992102630),
    (2, 2, 3, 2202100291543311630),
    (2, 2, 4, -2637375967338091683),
    (2, 2, 5, -814658229705970813),
    (2, 2, 6, 312194628621005334),
    (2, 2, 7, 261161088256573026),
    (2, 2, 8, -49297444064963169),
    (2, 2, 9, -34921368098701779),
    (2, 2, 10, 9042740106874966),
    (2, 3, 0, -3156468097831931106),
    (2, 3, 1, 4862062232831381842),
    (2, 3, 2, 2164660946392053561),
    (2, 3, 3, -952907327610291572),
    (2, 3, 4, -825673515196506837),
    (2, 3, 5, 46024389477179049),
    (2, 3, 6, 331339941964965280),
    (2, 3, 7, -90397600811045027),
    (2, 3, 8, -17771247499161747),
    (2, 3, 9, 7319449814189316),
    (2, 4, 0, 911231498714203965),
    (2, 4, 1, 1482713300650114219),
    (2, 4, 2, 334538628465840156),
    (2, 4, 3, -568450624697887084),
    (2, 4, 4, -235179212149778988),
    (2, 4, 5, 343002548911870356),
    (2, 4, 6, -86816544840434761),
    (2, 4, 7, -10066607543958000),
    (2, 4, 8, 6026039677587918),
    (2, 5, 0, 483915817579880859),
    (2, 5, 1, 469839903807687582),
    (2, 5, 2, -226353401784700089),
    (2, 5, 3, -298693548751585521),
    (2, 5, 4, 268412634100433222),
    (2, 5, 5, -40247290376640391),
    (2, 5, 6, -20730541452013623),
    (2, 5, 7, 7172678137416356),
    (2, 6, 0, 115490610458954207),
    (2, 6, 1, -58926695896250593),
    (2, 6, 2, -196503438552473277),
    (2, 6, 3, 142149312738115739),
    (2, 6, 4, 17534880305419211),
    (2, 6, 5, -35349729776386133),
    (2, 6, 6, 8952079718604268),
    (2, 7, 0, -22761856979770226),
    (2, 7, 1, -91057887845155864),
    (2, 7, 2, 42095129823315519),
    (2, 7, 3, 47974628524998108),
    (2, 7, 4, -39578675810923092),
    (2, 7, 5, 9073137943349013),
    (2, 8, 0, -15151439639360040),
    (2, 8, 1, 10188892543231095),
    (2, 8, 2, 37960589524875005),
    (2, 8, 3, -31076214602871426),
    (2, 8, 4, 7250337028876621),
    (2, 9, 0, 1934107865555704),
    (2, 9, 1, 14408194557681011),
    (2, 9, 2, -16251082977617463),
    (2, 9, 3, 4444262937769896),
    (2, 10, 0, 2174187285098001),
    (2, 10, 1, -5088324671628688),
    (2, 10, 2, 1941344069927658),
    (2, 11, 0, -714471771609253),
    (2, 11, 1, 532530803684541),
    (2, 12, 0, 68967780742210),
)


def _add_p1x(poly, coeff, ay, ac, n, py):
    """Add coeff * (x + ay*y + ac)^n * y^py to 2D monomial table poly[i][j]."""
    for i in range(n + 1):
        for j in range(n - i + 1):
            k = n - i - j
            if ay == 0 and j > 0:
                continue
            if ac == 0 and k > 0:
                continue
            mult = math.factorial(n) // (math.factorial(i) * math.factorial(j) * math.factorial(k))
            poly[i][py + j] += coeff * mult


def _add_1my(poly, coeff, ay, ac, n, my, py):
    """Add coeff * (x + ay*y + ac)^n * (1 - y)^my * y^py to 2D monomial table poly."""
    for t in range(my + 1):
        w = coeff * math.comb(my, t) * (1 if (t % 2 == 0) else -1)
        _add_p1x(poly, w, ay, ac, n, py + t)


def _to_bern_d1(poly, big_d, qt):
    """Convert degree-D polynomial on Delta_1 = {x,y>=0, x+y<=1} to barycentric Bernstein."""
    out = []
    # Precompute qt // trinomial(D; p, q, D-p-q)
    scale = [
        [qt // (math.comb(big_d, p + q) * math.comb(p + q, p)) if p + q <= big_d else 0 for q in range(big_d + 1)]
        for p in range(big_d + 1)
    ]
    for i in range(big_d + 1):
        for j in range(big_d - i + 1):
            s = 0
            for p in range(i + 1):
                row_p = poly[p]
                sc_p = scale[p]
                ci = math.comb(i, p)
                for q in range(j + 1):
                    v = row_p[q]
                    if v:
                        s += v * sc_p[q] * ci * math.comb(j, q)
            out.append(s)
    return out


def _to_bern_d2(poly, big_d, qt):
    """Convert degree-D polynomial on Delta_2 = {x,y<=1, x+y>=1} via u=1-x, v=1-y."""
    qpoly = [[0] * (big_d + 1) for _ in range(big_d + 1)]
    for p in range(big_d + 1):
        for q in range(big_d - p + 1):
            val = poly[p][q]
            if not val:
                continue
            for r in range(p + 1):
                cr = val * math.comb(p, r) * (1 if (r % 2 == 0) else -1)
                for s in range(q + 1):
                    qpoly[r][s] += cr * math.comb(q, s) * (1 if (s % 2 == 0) else -1)
    return _to_bern_d1(qpoly, big_d, qt)


def certify_nk2_uniform():
    """Certify uniform K = 2 growth constant via exact 2-triangle barycentric Bernstein CW."""
    d = NK2_D
    big_d = d + 4
    expected_nb = (d + 1) * (d + 2)
    if len(NK2_TERMS) != expected_nb:
        raise RuntimeError("NK2 term count mismatch")

    # Exact common denominators for integration (qi) and barycentric Bernstein basis (qt)
    qi = 1
    for b in range(d + 1):
        for r in range(4):
            qi = math.lcm(qi, 6 * (b + r + 1))
        qi = math.lcm(qi, (b + 1) * (b + 2) * (b + 3) * (b + 4))
    qt = 1
    for p in range(big_d + 1):
        for q in range(big_d - p + 1):
            qt = math.lcm(qt, math.comb(big_d, p + q) * math.comb(p + q, p))

    s1 = [[0] * (big_d + 1) for _ in range(big_d + 1)]
    s2 = [[0] * (big_d + 1) for _ in range(big_d + 1)]
    hs1 = [[0] * (big_d + 1) for _ in range(big_d + 1)]
    hs2 = [[0] * (big_d + 1) for _ in range(big_d + 1)]

    for tp, aa, bb, cc in NK2_TERMS:
        if cc == 0:
            continue
        if tp == 1:
            # Exact action of T_2 on y^a * (1 - y - z)^b (supported on y + z <= 1)
            for r in range(4):
                c0 = cc * ((math.comb(3, r) * qi) // (6 * (bb + r + 1))) * (1 if (r % 2 == 0) else -1)
                _add_1my(s1, c0, 0, 1, 3 - r, bb + r + 1, aa)
                _add_1my(s2, c0, 0, 1, 3 - r, bb + r + 1, aa)
                _add_1my(s2, -3 * c0, 0, 0, 3 - r, bb + r + 1, aa)
            s1[bb + 4][aa] -= cc * ((3 * qi) // ((bb + 1) * (bb + 2) * (bb + 3) * (bb + 4)))
            # Exact monomial expansion of h on Delta_1: x^a * (1 - x - y)^b
            for i in range(bb + 1):
                for j in range(bb - i + 1):
                    tr = math.comb(bb, i + j) * math.comb(i + j, i)
                    hs1[aa + i][j] += cc * qi * tr * (1 if ((i + j) % 2 == 0) else -1)
        elif tp == 2:
            # Exact action of T_2 on (1 - y)^a * (1 - z)^b (supported on y + z >= 1)
            for r in range(4):
                c0 = cc * ((math.comb(3, r) * qi) // (6 * (bb + r + 1))) * (1 if (r % 2 == 0) else -1)
                _add_1my(s1, c0, 1, 1, 3 - r, aa, bb + r + 1)
                _add_1my(s2, c0, 1, 1, 3 - r, aa, bb + r + 1)
                _add_1my(s1, -3 * c0, 1, 0, 3 - r, aa, bb + r + 1)
                _add_1my(s2, -3 * c0, 1, 0, 3 - r, aa, bb + r + 1)
            c3 = cc * ((3 * qi) // ((bb + 1) * (bb + 2) * (bb + 3) * (bb + 4)))
            mm = bb + 4
            for t in range(aa + 1):
                wt = c3 * math.comb(aa, t) * (1 if (t % 2 == 0) else -1)
                for i in range(mm + 1):
                    for j in range(mm - i + 1):
                        k = mm - i - j
                        tr = math.comb(mm, i + j) * math.comb(i + j, i)
                        s2[i][j + t] += wt * tr * (1 if (k % 2 == 0) else -1)
            # Exact monomial expansion of h on Delta_2: (1 - x)^a * (1 - y)^b
            for i in range(aa + 1):
                for j in range(bb + 1):
                    hs2[i][j] += cc * qi * math.comb(aa, i) * math.comb(bb, j) * (1 if ((i + j) % 2 == 0) else -1)
        else:
            raise RuntimeError(f"invalid triangle id {tp}")

    mc = _to_bern_d1(s1, big_d, qt) + _to_bern_d2(s2, big_d, qt)
    ec = _to_bern_d1(hs1, big_d, qt) + _to_bern_d2(hs2, big_d, qt)
    tot = len(ec)
    if tot != (big_d + 1) * (big_d + 2):
        raise RuntimeError("NK2 Bernstein row count mismatch")

    lo = None
    hi = None
    for idx in range(tot):
        if ec[idx] <= 0:
            raise RuntimeError(f"NK2 Bernstein coeff E[{idx}] <= 0")
        if mc[idx] < 0:
            raise RuntimeError(f"NK2 Bernstein coeff M[{idx}] < 0")
        ratio = Fraction(mc[idx], ec[idx])
        if lo is None or ratio < lo:
            lo = ratio
        if hi is None or ratio > hi:
            hi = ratio

    # Independent cross-multiplied integer audit on every barycentric Bernstein row
    for idx in range(tot):
        if lo.numerator * ec[idx] > lo.denominator * mc[idx]:
            raise RuntimeError(f"NK2 lower bound failed at row {idx}")
        if hi.denominator * mc[idx] > hi.numerator * ec[idx]:
            raise RuntimeError(f"NK2 upper bound failed at row {idx}")

    width = hi - lo
    if not (lo < hi and width <= Fraction(1, 10**6)):
        raise RuntimeError(f"NK2 width target failed: width={float(width):.3e}")
    return lo, hi, tot


# ============================================================================
# 3. GAUSSIAN K = 1 — EXACT Q128 OUTWARD-ROUNDED HERMITE-GALERKIN + WEYL + LDL^T
# ============================================================================

Q128_BITS = 128
Q128_ONE = 1 << Q128_BITS

NK_GAUSS_N = 64
NK_GAUSS_UN_Q128 = 194219287596093593794093782684938358881
NK_GAUSS_VEC_Q128 = (
    340282366920938463463374607431768211456,
    119417930833354998656975202136495226880,
    -7621887612311243822657697044647378944,
    -12294169164134259517787561768886730752,
    1687200736284679813914877229963149312,
    2080808053420830570400128418959065088,
    -393837545546220861408256252996222976,
    -405262184355167599455225463147855872,
    94239167744959607554509845013987328,
    84444190880150419565559034209632256,
    -22878848698352967490617235040370688,
    -18313543370545250327282063692005376,
    5607823177110763282715150785708032,
    4078732972829241690922753116340224,
    -1383983986289664896143963432419328,
    -925889759052836650486738005786624,
    343338185201830775674955188142080,
    213233804497727406556894310957056,
    -85525099249336142347016479965184,
    -49668784773946736564456625537024,
    21375584756845310345075423707136,
    11676636995209879333035755700224,
    -5357468897696699604898152448000,
    -2766258928653681306522083131392,
    1345994652746859386964860207104,
    659650323922026453911467982848,
    -338871684568333999680908165120,
    -158198951871993579178930733056,
    85473426063288829145446875136,
    38130200485996074271464488960,
    -21594731413285753501375266816,
    -9231626641892407905538277376,
    5464095180073393407658033152,
    2244112834611444643946037248,
    -1384482378847998872362418176,
    -547541241710485154962604032,
    351244590263577999520563200,
    134050936536303715282321408,
    -89216773840517363501367296,
    -32923036792611104672972800,
    22686394522654351095234560,
    8109977988741343217713152,
    -5774822578082159502819328,
    -2003342410522210521317376,
    1471437787525688875548672,
    496184300919167050055680,
    -375278992164237869056000,
    -123205011767012062396416,
    95798177383414610526208,
    30666442979943771013120,
    -24475673475368534147072,
    -7650784702193964417024,
    6258546986840242520064,
    1912918948865336410112,
    -1602534750669185744896,
    -480747497805320290304,
    397142103762178932736,
    87915260112539746304,
    -301967636852476215296,
    -793059345102794653696,
    2665183848941727252480,
    4030936503415029628928,
    -71338028523789412728832,
    -186526807973415188692992,
)


def _cdiv(num, den):
    """Exact integer ceiling division for den > 0."""
    return -((-num) // den)


def _iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def _iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def _iv_neg(a):
    return (-a[1], -a[0])


def _iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = min(p1, p2, p3, p4) >> Q128_BITS
    hi = _cdiv(max(p1, p2, p3, p4), Q128_ONE)
    return (lo, hi)


def _iv_sqr(a):
    a0, a1 = a
    p0 = a0 * a0
    p1 = a1 * a1
    if a0 <= 0 <= a1:
        lo = 0
        hi = _cdiv(max(p0, p1), Q128_ONE)
    else:
        lo = min(p0, p1) >> Q128_BITS
        hi = _cdiv(max(p0, p1), Q128_ONE)
    return (lo, hi)


def _iv_div_pos(a, b):
    """Outward-rounded Q128 interval division a / b requiring strictly b[0] > 0."""
    b0, b1 = b
    if b0 <= 0:
        raise RuntimeError("interval division by non-positive denominator")
    a0, a1 = a
    # Four endpoint quotients cover every sign case of a0, a1 when b0 > 0
    s_a0 = a0 << Q128_BITS
    s_a1 = a1 << Q128_BITS
    lo = min(s_a0 // b0, s_a0 // b1)
    hi = max(_cdiv(s_a1, b0), _cdiv(s_a1, b1))
    return (lo, hi)


def _iv_mul_int(a, k):
    """Exact multiplication by nonnegative integer k."""
    return (a[0] * k, a[1] * k)


def _iv_div_int(a, k):
    """Outward-rounded division by positive integer k."""
    return (a[0] // k, _cdiv(a[1], k))


def _iv_sqrt(a):
    """Outward-rounded Q128 square root for a[0] >= 0."""
    a0, a1 = a
    if a0 < 0:
        raise RuntimeError("sqrt of negative interval")
    lo = math.isqrt(a0 << Q128_BITS)
    s1 = a1 << Q128_BITS
    hi = math.isqrt(s1)
    if hi * hi < s1:
        hi += 1
    return (lo, hi)


def _iv_atan_inv(m, terms):
    """Exact Q128 enclosure of atan(1/m) via alternating series (terms even)."""
    if terms % 2 != 0:
        raise ValueError("terms must be even")
    # Compute at extra 32-bit guard precision (Q160) then round outward to Q128
    guard = 32
    scale = 1 << (Q128_BITS + guard)
    m2 = m * m
    p_den = m
    s_lo = 0
    s_hi = 0
    for k in range(terms):
        den = (2 * k + 1) * p_den
        t_lo = scale // den
        t_hi = _cdiv(scale, den)
        if k % 2 == 0:
            s_lo += t_lo
            s_hi += t_hi
        else:
            s_lo -= t_hi
            s_hi -= t_lo
        p_den *= m2
    # Since terms is even, the first omitted term (k = terms) is positive, so:
    #   0 < remainder < 1 / ((2*terms + 1) * m^(2*terms + 1))
    rem_hi = _cdiv(scale, (2 * terms + 1) * p_den)
    s_hi += rem_hi
    return (s_lo >> guard, _cdiv(s_hi, 1 << guard))


def _iv_pi():
    """Exact Q128 enclosure of pi = 16*atan(1/5) - 4*atan(1/239)."""
    a5 = _iv_atan_inv(5, 40)
    a239 = _iv_atan_inv(239, 14)
    return _iv_sub(_iv_mul_int(a5, 16), _iv_mul_int(a239, 4))


def certify_nk_gauss_k1():
    """Certify Gaussian K = 1 growth constant via Q128 Hermite-Galerkin + Weyl + LDL^T."""
    n = NK_GAUSS_N
    if len(NK_GAUSS_VEC_Q128) != n:
        raise RuntimeError("NK Gaussian eigenvector length mismatch")

    # 1. Build exact outward-rounded Q128 Hermite-Galerkin matrix T^(64)
    pi_iv = _iv_pi()
    two_pi = _iv_mul_int(pi_iv, 2)
    s2pi = _iv_sqrt(two_pi)
    two_s2pi = _iv_mul_int(s2pi, 2)
    one_iv = (Q128_ONE, Q128_ONE)

    # A_r = (2r)! / (sqrt(2*pi) * r! * 2^(3r+1)) via A_0 = 1/(2*sqrt(2*pi)), A_r = A_{r-1}*(2r-1)/4
    a_tbl = [None] * (n + 1)
    a_tbl[0] = _iv_div_pos(one_iv, two_s2pi)
    for r in range(1, n + 1):
        a_tbl[r] = _iv_div_int(_iv_mul_int(a_tbl[r - 1], 2 * r - 1), 4)

    # S_k = 1 / sqrt(k!) via S_0 = 1, S_k = S_{k-1} / sqrt(k)
    s_tbl = [None] * n
    s_tbl[0] = one_iv
    for k in range(1, n):
        sk = _iv_sqrt((k << Q128_BITS, k << Q128_BITS))
        s_tbl[k] = _iv_div_pos(s_tbl[k - 1], sk)

    half_iv = (Q128_ONE >> 1, Q128_ONE >> 1)
    zero_iv = (0, 0)
    t_mat = [[zero_iv] * n for _ in range(n)]
    hs_sum = zero_iv
    for j in range(n):
        sj = s_tbl[j]
        for k in range(n):
            if j == 0 and k == 0:
                val = half_iv
            elif (j + k) % 2 == 0:
                val = zero_iv
            else:
                r = (j + k - 1) >> 1
                val = _iv_mul(_iv_mul(a_tbl[r], sj), s_tbl[k])
                if r & 1:
                    val = _iv_neg(val)
            t_mat[j][k] = val
            if val != zero_iv:
                hs_sum = _iv_add(hs_sum, _iv_sqr(val))

    # 2. Exact Parseval Hilbert-Schmidt Weyl tail: sqrt(1/3 - sum_{j,k<N} T_{j,k}^2)
    third_iv = (Q128_ONE // 3, _cdiv(Q128_ONE, 3))
    rem2 = _iv_sub(third_iv, hs_sum)
    if rem2[1] < 0:
        raise RuntimeError("Parseval HS remainder upper bound < 0")
    weyl_q128 = _iv_sqrt((0, max(0, rem2[1])))[1]

    # 3. Exact outward-rounded Rayleigh lower bound: lo(v^T T^(N) v / v^T v) <= lambda_1(T_G)
    v_iv = [(x, x) for x in NK_GAUSS_VEC_Q128]
    num = zero_iv
    den = zero_iv
    for i in range(n):
        vi = v_iv[i]
        den = _iv_add(den, _iv_sqr(vi))
        row_acc = zero_iv
        t_row = t_mat[i]
        for j in range(n):
            if t_row[j] != zero_iv:
                row_acc = _iv_add(row_acc, _iv_mul(t_row[j], v_iv[j]))
        num = _iv_add(num, _iv_mul(vi, row_acc))
    if den[0] <= 0:
        raise RuntimeError("zero eigenvector norm")
    lo_q128 = _iv_div_pos(num, den)[0]

    # 4. Exact outward-rounded interval LDL^T of (u_N * I - T^(N)) -> certifies all D_k.lo > 0
    un_iv = (NK_GAUSS_UN_Q128, NK_GAUSS_UN_Q128)
    l_mat = [[zero_iv] * n for _ in range(n)]
    d_vec = [zero_iv] * n
    min_pivot_q128 = None
    for k in range(n):
        acc = _iv_sub(un_iv, t_mat[k][k])
        lk = l_mat[k]
        for j in range(k):
            if lk[j] != zero_iv:
                acc = _iv_sub(acc, _iv_mul(_iv_sqr(lk[j]), d_vec[j]))
        if acc[0] <= 0:
            raise RuntimeError(f"LDL^T pivot D[{k}].lo <= 0: upper bound u_N not certified")
        d_vec[k] = acc
        if min_pivot_q128 is None or acc[0] < min_pivot_q128:
            min_pivot_q128 = acc[0]
        for i in range(k + 1, n):
            acc_l = _iv_neg(t_mat[i][k])
            li = l_mat[i]
            for j in range(k):
                if li[j] != zero_iv and lk[j] != zero_iv:
                    acc_l = _iv_sub(acc_l, _iv_mul(_iv_mul(li[j], lk[j]), d_vec[j]))
            l_mat[i][k] = _iv_div_pos(acc_l, acc)

    # 5. Combine u_N + Weyl tail for certified upper bound on lambda_1(T_G)
    hi_q128 = NK_GAUSS_UN_Q128 + weyl_q128
    lo = Fraction(lo_q128, Q128_ONE)
    hi = Fraction(hi_q128, Q128_ONE)
    width = hi - lo
    if not (lo < hi and width <= Fraction(1, 10**6)):
        raise RuntimeError(f"NK Gaussian width target failed: width={float(width):.3e}")
    return lo, hi, Fraction(weyl_q128, Q128_ONE), Fraction(min_pivot_q128, Q128_ONE)


def _fmt_frac(f):
    return f"{f.numerator}/{f.denominator}"


def _fmt_dec(f, digits=24, round_up=False):
    """Exact outward-rounded decimal display of positive Fraction f (floor or ceil)."""
    scale = 10**digits
    num = f.numerator * scale
    den = f.denominator
    q = _cdiv(num, den) if round_up else (num // den)
    s = f"{q:0{digits + 1}d}"
    return s[:-digits] + "." + s[-digits:]


def main():
    t0 = time.monotonic()

    # 1. Warm-up: Uniform K = 1
    t1 = time.monotonic()
    k1_lo, k1_hi, k1_rows = certify_nk1_uniform()
    print(
        f"[nk1-uniform] d={NK1_D} bern_rows={k1_rows} "
        f"[{_fmt_dec(k1_lo, 22, False)}, {_fmt_dec(k1_hi, 22, True)}] "
        f"width={float(k1_hi - k1_lo):.3e} elapsed={time.monotonic() - t1:.3f}s PASS",
        file=sys.stderr,
    )

    # 2. Primary target: Uniform K = 2 on [0, 1]^2
    t2 = time.monotonic()
    k2_lo, k2_hi, k2_rows = certify_nk2_uniform()
    print(
        f"[nk2-uniform] d={NK2_D} bern_rows={k2_rows} "
        f"[{_fmt_dec(k2_lo, 16, False)}, {_fmt_dec(k2_hi, 16, True)}] "
        f"width={float(k2_hi - k2_lo):.3e} elapsed={time.monotonic() - t2:.3f}s PASS",
        file=sys.stderr,
    )

    # 3. Secondary main target: Gaussian K = 1 (N = 64 Hermite-Galerkin)
    t3 = time.monotonic()
    g_lo, g_hi, g_weyl, g_minpiv = certify_nk_gauss_k1()
    print(
        f"[nk1-gaussian] N={NK_GAUSS_N} Q128 "
        f"[{_fmt_dec(g_lo, 20, False)}, {_fmt_dec(g_hi, 20, True)}] "
        f"width={float(g_hi - g_lo):.3e} weyl={float(g_weyl):.3e} "
        f"min_pivot={float(g_minpiv):.3e} elapsed={time.monotonic() - t3:.3f}s PASS",
        file=sys.stderr,
    )

    print(f"[certified] all 3 NK-model targets verified in {time.monotonic() - t0:.3f}s", file=sys.stderr)

    summary = {
        "uniform_k2_primary": {
            "degree": NK2_D,
            "bernstein_rows": k2_rows,
            "interval": [_fmt_frac(k2_lo), _fmt_frac(k2_hi)],
            "decimal": [_fmt_dec(k2_lo, 16, False), _fmt_dec(k2_hi, 16, True)],
        },
        "uniform_k1_warmup": {
            "degree": NK1_D,
            "bernstein_rows": k1_rows,
            "interval": [_fmt_frac(k1_lo), _fmt_frac(k1_hi)],
            "decimal": [_fmt_dec(k1_lo, 22, False), _fmt_dec(k1_hi, 22, True)],
        },
        "gaussian_k1": {
            "hermite_cutoff": NK_GAUSS_N,
            "interval": [_fmt_frac(g_lo), _fmt_frac(g_hi)],
            "decimal": [_fmt_dec(g_lo, 20, False), _fmt_dec(g_hi, 20, True)],
        },
    }
    print(json.dumps(summary, separators=(",", ":")))
    print(json.dumps({"interval": [_fmt_frac(k2_lo), _fmt_frac(k2_hi)]}))


if __name__ == "__main__":
    main()
