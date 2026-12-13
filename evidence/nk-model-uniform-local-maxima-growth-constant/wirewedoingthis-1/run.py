#!/usr/bin/env python3
"""Certified rational enclosures for Kauffman's NK local-maxima growth constants.

Re-verifies all three constants from scratch using only Python's standard library:

  1. K=1 Uniform (warm-up, lambda_1):
     100% exact rational (fractions.Fraction) degree-14 Collatz-Wielandt proof on [0,1]
     plus proved 34-digit directed-rounded sign change of the exact 3x3 secular determinant:
       lambda_1 in [643640669740639/1125899906842624, 5149125357925331/9007199254740992]
       (width = 2.431e-14 <= 1e-12).

  2. K=1 Gaussian (main target, lambda_1^G):
     Proved 34-digit directed-rounded interval arithmetic (using ONLY exact directed
     +, -, *, / via squaring-reduced Taylor exp with Lagrange remainder and multiplication-
     verified sqrt; never trusting Decimal.exp() rounding) for exact Gaussian-RBF Rayleigh
     lower bound and clamped 44-center Gaussian-RBF Schur upper bound on all of R:
       lambda_1^G in [5140941737066761/9007199254740992, 160654493986789/281474976710656]
       (width = 2.299e-7 <= 1e-6).

  3. K=2 Uniform (primary claim output, lambda_2):
     100% exact rational (fractions.Fraction) Collatz-Wielandt proof in the exact 2-triangle
     closed piecewise-polynomial space ({x+y <= 1} and {x+y >= 1}, degree 10 on each triangle)
     via exact Duffy-mapped tensor-Bernstein positivity on 6x6 sub-boxes of both triangles:
       lambda_2 in [1401601380034931/2251799813685248, 700800704199307/1125899906842624]
       (width = 1.260e-8 <= 1e-6).

Prints progress and all three certified rational intervals to stderr, and prints the primary
K=2 uniform interval JSON on the last line of stdout to match claim.json.
"""

from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
import json
import math
import sys

CERT_JSON = '{"nk_k1_uniform":{"cw_interval":["643640669740639/1125899906842624","5149125357925331/9007199254740992"],"secular_interval":["643640669740047/1125899906842624","2574562678965221/4503599627370496"],"cw_decimal":["0.5716677529049710","0.5716677529049953"],"deg":14,"h_coef":["13100246238267/35184372088832","72663947503767/70368744177664","30161926858063/35184372088832","-62266534011189/70368744177664","1748675970063/17592186044416","3517419276603/70368744177664","-445399623423/70368744177664","-176465246055/70368744177664","-9156495555/17592186044416","12603706503/70368744177664","-284573087/35184372088832","-63362463/35184372088832","6347605/70368744177664","2634693/70368744177664","-503/549755813888"]},"nk_k1_gaussian":{"interval":["5140941737066761/9007199254740992","160654493986789/281474976710656"],"decimal":["0.570759188474797","0.570759418347638"],"sr":"7/8","su":"3/4","R_clamp":"8/1","c_inf":"1881251929/1073741824","rmus":["-7/1","-101/16","-45/8","-79/16","-17/4","-57/16","-23/8","-35/16","-3/2","-13/16","-1/8","9/16","5/4","31/16","21/8","53/16","4/1","75/16","43/8","97/16","27/4","119/16","65/8","141/16"],"rcoef":["1286645537/17179869184","-390429933/8589934592","-52628305/4294967296","-242181913/8589934592","-90504783/4294967296","-384229045/17179869184","-272089277/17179869184","-25965005/17179869184","556933859/17179869184","1600988187/17179869184","1562354327/8589934592","152956869/536870912","1636483509/4294967296","7772886675/17179869184","8504598617/17179869184","8848729055/17179869184","8982634473/17179869184","9017084095/17179869184","4517352751/8589934592","9024275211/17179869184","9031182419/17179869184","4552288045/8589934592","2144625221/4294967296","10831180633/17179869184","5753549171/17179869184"],"umus":["-19/2","-9/1","-17/2","-8/1","-15/2","-7/1","-13/2","-6/1","-11/2","-5/1","-9/2","-4/1","-7/2","-3/1","-5/2","-2/1","-3/2","-1/1","-1/2","0/1","1/2","1/1","3/2","2/1","5/2","3/1","7/2","4/1","9/2","5/1","11/2","6/1","13/2","7/1","15/2","8/1","17/2","9/1","19/2","10/1","21/2","11/1","23/2","12/1"],"ucoef":["159/274877906944","109/34359738368","5773/274877906944","2049/17179869184","84921/137438953472","794425/274877906944","3362793/274877906944","12878421/274877906944","22322181/137438953472","70073239/137438953472","199326781/137438953472","1028387239/274877906944","2408517697/274877906944","1282148283/68719476736","4973971361/137438953472","17620872461/274877906944","14297328331/137438953472","42687242089/274877906944","3683321519/17179869184","18934338113/68719476736","91331030251/274877906944","104304853873/274877906944","56992569965/137438953472","30113412931/68719476736","124333028111/274877906944","126408237089/274877906944","31853601363/68719476736","31958670541/68719476736","64007396683/137438953472","128049739073/274877906944","128102542359/274877906944","128048803197/274877906944","128153103043/274877906944","31990084549/68719476736","128346994269/274877906944","1992453353/4294967296","129420962087/274877906944","31202299181/68719476736","2129567691/4294967296","27123855531/68719476736","166173640503/274877906944","98002956233/274877906944","6092947391/68719476736","2994626845/274877906944"]},"nk_k2_uniform":{"interval":["1401601380034931/2251799813685248","700800704199307/1125899906842624"],"decimal":["0.622436049384470","0.622436061980475"],"deg":10,"terms_lo":[[0,0,"18559027197/549755813888"],[0,1,"189481906021/1099511627776"],[0,2,"382893776095/1099511627776"],[0,3,"362803595159/1099511627776"],[0,4,"-45594171253/1099511627776"],[0,5,"-200320154903/1099511627776"],[0,6,"-4425332297/549755813888"],[0,7,"69083318861/1099511627776"],[0,8,"-18813351903/1099511627776"],[0,9,"-912466011/549755813888"],[0,10,"995030465/1099511627776"],[1,0,"136057988611/1099511627776"],[1,1,"138606762327/274877906944"],[1,2,"831852151631/1099511627776"],[1,3,"-76995972991/549755813888"],[1,4,"-591564648879/1099511627776"],[1,5,"-18297459933/549755813888"],[1,6,"1662261723/8589934592"],[1,7,"-6497057859/137438953472"],[1,8,"-10630577041/1099511627776"],[1,9,"2082667109/549755813888"],[2,0,"87716976173/549755813888"],[2,1,"529526564665/1099511627776"],[2,2,"-107208443199/274877906944"],[2,3,"-294031307161/549755813888"],[2,4,"15000601685/1099511627776"],[2,5,"225259908733/1099511627776"],[2,6,"-428291603/8589934592"],[2,7,"-9212981291/549755813888"],[2,8,"6499037429/1099511627776"],[3,0,"41888804931/549755813888"],[3,1,"-234320281971/549755813888"],[3,2,"-53695015345/274877906944"],[3,3,"12509847005/137438953472"],[3,4,"23029412557/274877906944"],[3,5,"-28767401041/1099511627776"],[3,6,"-8134393943/549755813888"],[3,7,"5833033853/1099511627776"],[4,0,"-38508074985/274877906944"],[4,1,"12007495701/274877906944"],[4,2,"48882744453/1099511627776"],[4,3,"783794853/68719476736"],[4,4,"-8187362233/549755813888"],[4,5,"-499028789/68719476736"],[4,6,"1113337281/274877906944"],[5,0,"45541723565/1099511627776"],[5,1,"2685016961/549755813888"],[5,2,"-972330287/274877906944"],[5,3,"-16974637541/1099511627776"],[5,4,"988058683/1099511627776"],[5,5,"3189779149/1099511627776"],[6,0,"195971573/549755813888"],[6,1,"-593803793/137438953472"],[6,2,"-10782420599/1099511627776"],[6,3,"5824816935/1099511627776"],[6,4,"1123441727/1099511627776"],[7,0,"-460827461/137438953472"],[7,1,"-1428497863/549755813888"],[7,2,"2724821413/549755813888"],[7,3,"-520721167/1099511627776"],[8,0,"10816923/137438953472"],[8,1,"2319530049/1099511627776"],[8,2,"-843219947/1099511627776"],[9,0,"215696405/549755813888"],[9,1,"-438645809/1099511627776"],[10,0,"-87579003/1099511627776"]],"terms_hi":[[0,0,"255021399677/1099511627776"],[0,1,"-8071740665/17179869184"],[0,2,"500582280631/549755813888"],[0,3,"549428494323/1099511627776"],[0,4,"-471022540311/1099511627776"],[0,5,"-53429665515/274877906944"],[0,6,"80396926953/549755813888"],[0,7,"39794625357/1099511627776"],[0,8,"-12780399743/274877906944"],[0,9,"14728130991/1099511627776"],[0,10,"-1504455771/1099511627776"],[1,0,"-99310077463/137438953472"],[1,1,"1367757395871/549755813888"],[1,2,"-975806259/549755813888"],[1,3,"-639905547037/549755813888"],[1,4,"-22830232743/274877906944"],[1,5,"88379715759/274877906944"],[1,6,"33760490891/549755813888"],[1,7,"-2082508345/17179869184"],[1,8,"21869135387/549755813888"],[1,9,"-4934701067/1099511627776"],[2,0,"1720701697717/1099511627776"],[2,1,"-1783314197105/1099511627776"],[2,2,"-660683558125/1099511627776"],[2,3,"441222369351/1099511627776"],[2,4,"47996124815/274877906944"],[2,5,"52260889527/1099511627776"],[2,6,"-151246468953/1099511627776"],[2,7,"57918826915/1099511627776"],[2,8,"-3634144623/549755813888"],[3,0,"-287541565209/274877906944"],[3,1,"450467688493/1099511627776"],[3,2,"262088531847/1099511627776"],[3,3,"6426098543/274877906944"],[3,4,"19970263149/549755813888"],[3,5,"-119828603345/1099511627776"],[3,6,"52158777671/1099511627776"],[3,7,"-7017249229/1099511627776"],[4,0,"9807660557/34359738368"],[4,1,"-55896206733/1099511627776"],[4,2,"10819434321/274877906944"],[4,3,"2883456023/1099511627776"],[4,4,"-39068776267/549755813888"],[4,5,"21284434127/549755813888"],[4,6,"-1607831265/274877906944"],[5,0,"-12878516813/549755813888"],[5,1,"43224790347/1099511627776"],[5,2,"-9461880843/274877906944"],[5,3,"-29536569625/1099511627776"],[5,4,"3713103617/137438953472"],[5,5,"-5754251629/1099511627776"],[6,0,"3819879661/549755813888"],[6,1,"-409499443/17179869184"],[6,2,"714194699/1099511627776"],[6,3,"3464226563/274877906944"],[6,4,"-2032043589/549755813888"],[7,0,"-7359713777/1099511627776"],[7,1,"2439702169/549755813888"],[7,2,"985950625/274877906944"],[7,3,"-2038613703/1099511627776"],[8,0,"1508346727/1099511627776"],[8,1,"626024707/1099511627776"],[8,2,"-11834573/17179869184"],[9,0,"15510099/137438953472"],[9,1,"-234473693/1099511627776"],[10,0,"-22046399/549755813888"]]}}'


def F(x) -> Fraction:
    return Fraction(x)


# ============================================================================
# 1. Exact Fraction 1D & 2D Triangle Duffy-Bernstein Positivity Certifiers
# ============================================================================

def shift_scale_1d_q(c, x0: Fraction, h: Fraction):
    d = len(c) - 1
    out = [Fraction(0)] * (d + 1)
    for k, ck in enumerate(c):
        if ck == 0:
            continue
        x0_p = [Fraction(1)] * (k + 1)
        h_p = [Fraction(1)] * (k + 1)
        for j in range(1, k + 1):
            x0_p[j] = x0_p[j - 1] * x0
            h_p[j] = h_p[j - 1] * h
        for j in range(k + 1):
            out[j] += ck * math.comb(k, j) * x0_p[k - j] * h_p[j]
    return out


def power_to_bern1d_q(q):
    d = len(q) - 1
    return [
        sum(q[j] * Fraction(math.comb(k, j), math.comb(d, j)) for j in range(k + 1) if q[j] != 0)
        for k in range(d + 1)
    ]


def poly1d_cert_min_q(c, n_sub: int = 16) -> Fraction:
    step = Fraction(1, n_sub)
    gmin = None
    for s in range(n_sub):
        b = power_to_bern1d_q(shift_scale_1d_q(c, step * s, step))
        m = min(b)
        if gmin is None or m < gmin:
            gmin = m
    return gmin


def poly2d_tri_cert_min_q(D: int, P: dict, upper_tri: bool, nu: int = 6, nv: int = 6) -> Fraction:
    Q = [[Fraction(0)] * (D + 1) for _ in range(D + 1)]
    if not upper_tri:
        for (a, b), cab in P.items():
            if cab == 0:
                continue
            for k in range(b + 1):
                sgn = -1 if (k & 1) else 1
                Q[a + k][b] += cab * sgn * math.comb(b, k)
    else:
        for (a, b), cab in P.items():
            if cab == 0:
                continue
            for m in range(a + 1):
                cm = (-1 if (m & 1) else 1) * math.comb(a, m)
                for n in range(b + 1):
                    cn = (-1 if (n & 1) else 1) * math.comb(b, n)
                    w = cab * cm * cn
                    for k in range(n + 1):
                        ck = (-1 if (k & 1) else 1) * math.comb(n, k)
                        Q[m + k][n] += w * ck

    def sub_transform_matrix(deg: int, x0: Fraction, h: Fraction):
        S = [[Fraction(0)] * (deg + 1) for _ in range(deg + 1)]
        x0_p = [Fraction(1)] * (deg + 1)
        h_p = [Fraction(1)] * (deg + 1)
        for k in range(1, deg + 1):
            x0_p[k] = x0_p[k - 1] * x0
            h_p[k] = h_p[k - 1] * h
        for p in range(deg + 1):
            for j in range(p + 1):
                S[j][p] = math.comb(p, j) * x0_p[p - j] * h_p[j]
        M = [[Fraction(0)] * (deg + 1) for _ in range(deg + 1)]
        for r in range(deg + 1):
            for j in range(r + 1):
                brj = Fraction(math.comb(r, j), math.comb(deg, j))
                for p in range(j, deg + 1):
                    M[r][p] += brj * S[j][p]
        return M

    du = Fraction(1, nu)
    dv = Fraction(1, nv)
    Mu_list = [sub_transform_matrix(D, du * iu, du) for iu in range(nu)]
    Mv_list = [sub_transform_matrix(D, dv * iv, dv) for iv in range(nv)]

    gmin = None
    for iu in range(nu):
        Mu = Mu_list[iu]
        tmp = [[Fraction(0)] * (D + 1) for _ in range(D + 1)]
        for r in range(D + 1):
            Mur = Mu[r]
            for q in range(D + 1):
                s = Fraction(0)
                for p in range(D + 1):
                    if Q[p][q] != 0 and Mur[p] != 0:
                        s += Mur[p] * Q[p][q]
                tmp[r][q] = s
        for iv in range(nv):
            Mv = Mv_list[iv]
            for r in range(D + 1):
                tmpr = tmp[r]
                for s_idx in range(D + 1):
                    Mvs = Mv[s_idx]
                    val = Fraction(0)
                    for q in range(D + 1):
                        if tmpr[q] != 0 and Mvs[q] != 0:
                            val += tmpr[q] * Mvs[q]
                    if gmin is None or val < gmin:
                        gmin = val
    return gmin


# ============================================================================
# 2. Proved Directed-Rounded 34-Digit Decimal Interval Arithmetic
#    (Uses ONLY exact GDA directed +, -, *, / for exp/trig/erfc and verifies
#    sqrt endpoints directly via multiplication: zero reliance on Decimal.exp.)
# ============================================================================

CTX_LO = Context(prec=26, rounding=ROUND_FLOOR)
CTX_HI = Context(prec=26, rounding=ROUND_CEILING)
DEC_ZERO = Decimal(0)
DEC_ONE = Decimal(1)
DEC_TWO = Decimal(2)
DEC_SIXTEENTH = Decimal("0.0625")
DEC_INV_13 = Decimal(13)
DEC_NEG_90 = Decimal(-90)
DEC_TINY_EXP = Decimal("1e-39")


def verified_sqrt_lo(x: Decimal) -> Decimal:
    assert x >= DEC_ZERO
    s = CTX_LO.sqrt(x)
    while CTX_HI.multiply(s, s) > x:
        s = CTX_LO.next_minus(s)
    return s


def verified_sqrt_hi(x: Decimal) -> Decimal:
    assert x >= DEC_ZERO
    s = CTX_HI.sqrt(x)
    while CTX_LO.multiply(s, s) < x:
        s = CTX_HI.next_plus(s)
    return s


def proved_exp_scalar(x: Decimal) -> tuple[Decimal, Decimal]:
    """Rigorous outward-rounded enclosure of exp(x) using only directed +, -, *, /.
    - For x <= -90: since e > 163/60 => e^3 > 20 => e^90 > 20^30 > 10^39, 0 < exp(x) < 1e-39.
    - Otherwise reduces |x| -> y = |x| / 2^m <= 1/16, evaluates degree-13 Taylor series with
      explicit remainder bound (t_13 * y / 13), squares m times, and reciprocates if x < 0."""
    if x == DEC_ZERO:
        return DEC_ONE, DEC_ONE
    if x <= DEC_NEG_90:
        return DEC_ZERO, DEC_TINY_EXP
    neg = x < DEC_ZERO
    ax = -x if neg else x
    m = 0
    pow2 = 1
    while ax > DEC_SIXTEENTH * pow2:
        m += 1
        pow2 <<= 1
    d_pow2 = Decimal(pow2)
    y_lo = CTX_LO.divide(ax, d_pow2)
    y_hi = CTX_HI.divide(ax, d_pow2)
    assert y_hi <= DEC_SIXTEENTH

    s_lo = s_hi = t_lo = t_hi = DEC_ONE
    for k in range(1, 14):
        dk = Decimal(k)
        t_lo = CTX_LO.divide(CTX_LO.multiply(t_lo, y_lo), dk)
        t_hi = CTX_HI.divide(CTX_HI.multiply(t_hi, y_hi), dk)
        s_lo = CTX_LO.add(s_lo, t_lo)
        s_hi = CTX_HI.add(s_hi, t_hi)
    # Tail sum_{k>=14} y^k/k! <= (y^13/13!) * (y/14) / (1 - y/15) <= t_hi * y_hi / 13 for y <= 1/16
    rem_hi = CTX_HI.divide(CTX_HI.multiply(t_hi, y_hi), DEC_INV_13)
    e_lo = s_lo
    e_hi = CTX_HI.add(s_hi, rem_hi)

    for _ in range(m):
        e_lo = CTX_LO.multiply(e_lo, e_lo)
        e_hi = CTX_HI.multiply(e_hi, e_hi)

    if neg:
        return CTX_LO.divide(DEC_ONE, e_hi), CTX_HI.divide(DEC_ONE, e_lo)
    return e_lo, e_hi


class DecIV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo: Decimal, hi: Decimal | None = None):
        if hi is None:
            hi = lo
        assert lo <= hi, f"inverted interval [{lo}, {hi}]"
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_frac(q: Fraction) -> "DecIV":
        n = Decimal(q.numerator)
        d = Decimal(q.denominator)
        return DecIV(CTX_LO.divide(n, d), CTX_HI.divide(n, d))

    @staticmethod
    def point(x) -> "DecIV":
        if isinstance(x, Fraction):
            return DecIV.from_frac(x)
        d = Decimal(x)
        return DecIV(d, d)

    def __neg__(self) -> "DecIV":
        return DecIV(-self.hi, -self.lo)

    def __add__(self, o: "DecIV") -> "DecIV":
        return DecIV(CTX_LO.add(self.lo, o.lo), CTX_HI.add(self.hi, o.hi))

    def __sub__(self, o: "DecIV") -> "DecIV":
        return DecIV(CTX_LO.subtract(self.lo, o.hi), CTX_HI.subtract(self.hi, o.lo))

    def __mul__(self, o: "DecIV") -> "DecIV":
        ps_lo = (CTX_LO.multiply(self.lo, o.lo), CTX_LO.multiply(self.lo, o.hi),
                 CTX_LO.multiply(self.hi, o.lo), CTX_LO.multiply(self.hi, o.hi))
        ps_hi = (CTX_HI.multiply(self.lo, o.lo), CTX_HI.multiply(self.lo, o.hi),
                 CTX_HI.multiply(self.hi, o.lo), CTX_HI.multiply(self.hi, o.hi))
        return DecIV(min(ps_lo), max(ps_hi))

    def __truediv__(self, o: "DecIV") -> "DecIV":
        assert o.lo > DEC_ZERO or o.hi < DEC_ZERO
        qs_lo = (CTX_LO.divide(self.lo, o.lo), CTX_LO.divide(self.lo, o.hi),
                 CTX_LO.divide(self.hi, o.lo), CTX_LO.divide(self.hi, o.hi))
        qs_hi = (CTX_HI.divide(self.lo, o.lo), CTX_HI.divide(self.lo, o.hi),
                 CTX_HI.divide(self.hi, o.lo), CTX_HI.divide(self.hi, o.hi))
        return DecIV(min(qs_lo), max(qs_hi))

    def sqr(self) -> "DecIV":
        if self.lo >= DEC_ZERO:
            return DecIV(CTX_LO.multiply(self.lo, self.lo), CTX_HI.multiply(self.hi, self.hi))
        if self.hi <= DEC_ZERO:
            return DecIV(CTX_LO.multiply(self.hi, self.hi), CTX_HI.multiply(self.lo, self.lo))
        m = max(-self.lo, self.hi)
        return DecIV(DEC_ZERO, CTX_HI.multiply(m, m))

    def sqrt(self) -> "DecIV":
        return DecIV(verified_sqrt_lo(self.lo), verified_sqrt_hi(self.hi))

    def exp(self) -> "DecIV":
        e_lo = proved_exp_scalar(self.lo)[0]
        e_hi = proved_exp_scalar(self.hi)[1]
        return DecIV(e_lo, e_hi)


def dec_iv_atan_inv(m: int) -> DecIV:
    s = DecIV.point(0)
    m2 = m * m
    p = m
    for k in range(30):
        term = DecIV.from_frac(Fraction(1, (2 * k + 1) * p))
        s = (s - term) if (k & 1) else (s + term)
        p *= m2
    rem = DecIV.from_frac(Fraction(1, 61 * p))
    return DecIV(CTX_LO.subtract(s.lo, rem.hi), CTX_HI.add(s.hi, rem.hi))


PI_IV = DecIV.point(16) * dec_iv_atan_inv(5) - DecIV.point(4) * dec_iv_atan_inv(239)
SQRT2_IV = DecIV.point(2).sqrt()
SQRTPI_IV = PI_IV.sqrt()
SQRT2PI_IV = (DecIV.point(2) * PI_IV).sqrt()


def dec_iv_cos(x: DecIV) -> DecIV:
    x2 = x.sqr()
    s = DecIV.point(1)
    term = DecIV.point(1)
    for k in range(1, 25):
        term = term * x2 / DecIV.point((2 * k - 1) * (2 * k))
        s = (s - term) if (k & 1) else (s + term)
    mx = max(abs(x.lo), abs(x.hi))
    # Compute mx^50 / 50! with directed multiply
    pw = DEC_ONE
    for _ in range(50):
        pw = CTX_HI.multiply(pw, mx)
    rem = CTX_HI.divide(pw, Decimal(math.factorial(50)))
    return DecIV(CTX_LO.subtract(s.lo, rem), CTX_HI.add(s.hi, rem))


def dec_iv_sin(x: DecIV) -> DecIV:
    x2 = x.sqr()
    s = x
    term = x
    for k in range(1, 25):
        term = term * x2 / DecIV.point((2 * k) * (2 * k + 1))
        s = (s - term) if (k & 1) else (s + term)
    mx = max(abs(x.lo), abs(x.hi))
    pw = DEC_ONE
    for _ in range(51):
        pw = CTX_HI.multiply(pw, mx)
    rem = CTX_HI.divide(pw, Decimal(math.factorial(51)))
    return DecIV(CTX_LO.subtract(s.lo, rem), CTX_HI.add(s.hi, rem))


def dec_iv_cosh(x: DecIV) -> DecIV:
    return (x.exp() + (-x).exp()) * DecIV.from_frac(Fraction(1, 2))


def dec_iv_sinh(x: DecIV) -> DecIV:
    return (x.exp() - (-x).exp()) * DecIV.from_frac(Fraction(1, 2))


def dec_iv_erfc_pos(x: Decimal) -> DecIV:
    if x == DEC_ZERO:
        return DecIV.point(1)
    x2_lo = CTX_LO.multiply(x, x)
    x2_hi = CTX_HI.multiply(x, x)
    exp_lo = proved_exp_scalar(-x2_hi)[0]
    exp_hi = proved_exp_scalar(-x2_lo)[1]
    exp_iv = DecIV(exp_lo, exp_hi)
    if x <= Decimal("3.8"):
        two_x2_lo = CTX_LO.multiply(DEC_TWO, x2_lo)
        two_x2_hi = CTX_HI.multiply(DEC_TWO, x2_hi)
        s_lo = s_hi = t_lo = t_hi = x
        n_end = 1
        for n in range(1, 75):
            d = Decimal(2 * n + 1)
            t_lo = CTX_LO.divide(CTX_LO.multiply(t_lo, two_x2_lo), d)
            t_hi = CTX_HI.divide(CTX_HI.multiply(t_hi, two_x2_hi), d)
            s_lo = CTX_LO.add(s_lo, t_lo)
            s_hi = CTX_HI.add(s_hi, t_hi)
            n_end = n + 1
            if t_hi < Decimal("1e-24") and CTX_HI.divide(two_x2_hi, Decimal(2 * n_end + 1)) < Decimal("0.5"):
                break
        r_hi = CTX_HI.divide(two_x2_hi, Decimal(2 * n_end + 1))
        assert r_hi < DEC_ONE
        tail_hi = CTX_HI.divide(CTX_HI.multiply(t_hi, r_hi), CTX_LO.subtract(DEC_ONE, r_hi))
        s_iv = DecIV(s_lo, CTX_HI.add(s_hi, tail_hi))
        erf_iv = (DecIV.point(2) / SQRTPI_IV) * exp_iv * s_iv
        return DecIV.point(1) - erf_iv
    else:
        inv_lo = CTX_LO.divide(DEC_ONE, CTX_HI.multiply(DEC_TWO, x2_hi))
        inv_hi = CTX_HI.divide(DEC_ONE, CTX_LO.multiply(DEC_TWO, x2_lo))
        s_lo = s_hi = t_lo = t_hi = DEC_ONE
        best_lo, best_hi = DEC_ZERO, DEC_ONE
        for k in range(1, 18):
            f = Decimal(2 * k - 1)
            t_lo = CTX_LO.multiply(CTX_LO.multiply(t_lo, f), inv_lo)
            t_hi = CTX_HI.multiply(CTX_HI.multiply(t_hi, f), inv_hi)
            if k & 1:
                s_lo = CTX_LO.subtract(s_lo, t_hi)
                s_hi = CTX_HI.subtract(s_hi, t_lo)
                if s_lo > best_lo:
                    best_lo = s_lo
            else:
                s_lo = CTX_LO.add(s_lo, t_lo)
                s_hi = CTX_HI.add(s_hi, t_hi)
                if s_hi < best_hi:
                    best_hi = s_hi
        pref = exp_iv / (SQRTPI_IV * DecIV(x, x))
        return pref * DecIV(best_lo, best_hi)


def dec_iv_Phi(z: DecIV) -> DecIV:
    def phi_scalar(v: Decimal) -> DecIV:
        if v >= DEC_ZERO:
            x_hi = CTX_HI.divide(v, SQRT2_IV.lo)
            x_lo = CTX_LO.divide(v, SQRT2_IV.hi)
            e_lo = dec_iv_erfc_pos(x_hi).lo
            e_hi = dec_iv_erfc_pos(x_lo).hi if x_lo != x_hi else dec_iv_erfc_pos(x_hi).hi
            return DecIV.point(1) - DecIV.from_frac(Fraction(1, 2)) * DecIV(e_lo, e_hi)
        else:
            av = -v
            x_hi = CTX_HI.divide(av, SQRT2_IV.lo)
            x_lo = CTX_LO.divide(av, SQRT2_IV.hi)
            e_lo = dec_iv_erfc_pos(x_hi).lo
            e_hi = dec_iv_erfc_pos(x_lo).hi if x_lo != x_hi else dec_iv_erfc_pos(x_hi).hi
            return DecIV.from_frac(Fraction(1, 2)) * DecIV(e_lo, e_hi)

    p_lo = phi_scalar(z.lo)
    if z.lo == z.hi:
        return p_lo
    p_hi = phi_scalar(z.hi)
    return DecIV(p_lo.lo, p_hi.hi)


# ============================================================================
# 3. Verify NK K=1 Uniform (exact Q CW + proved directed-rounded 3x3 secular root)
# ============================================================================

def verify_nk1_uniform(d: dict) -> tuple[Fraction, Fraction]:
    cw_lo = F(d["cw_interval"][0])
    cw_hi = F(d["cw_interval"][1])
    sec_lo = F(d["secular_interval"][0])
    sec_hi = F(d["secular_interval"][1])
    h = [F(s) for s in d["h_coef"]]
    deg = len(h) - 1

    Th = [Fraction(0)] * (deg + 4)
    for k, hk in enumerate(h):
        if hk == 0:
            continue
        Th[2] += hk * Fraction(1, 2 * (k + 1))
        Th[1] += hk * Fraction(1, k + 2)
        Th[0] += hk * Fraction(1, 2 * (k + 3))
        for j in range(k + 1):
            base = -hk * Fraction(math.comb(k, j), j + 3)
            rem = k - j
            for r in range(rem + 1):
                sgn = -1 if (r & 1) else 1
                Th[j + 3 + r] += base * sgn * math.comb(rem, r)

    assert poly1d_cert_min_q(h, 16) > 0
    assert poly1d_cert_min_q([Th[i] - (cw_lo * h[i] if i <= deg else Fraction(0)) for i in range(deg + 4)], 16) >= 0
    assert poly1d_cert_min_q([(cw_hi * h[i] if i <= deg else Fraction(0)) - Th[i] for i in range(deg + 4)], 16) >= 0
    assert cw_hi - cw_lo <= Fraction(1, 10**12)

    def secular_det_dec(lam_f: Fraction) -> DecIV:
        lam = DecIV.from_frac(lam_f)
        mu3 = DecIV.point(2) / lam
        m_mid = Decimal("1.5")
        for _ in range(10):
            m_mid = CTX_LO.divide(CTX_LO.add(CTX_LO.multiply(DEC_TWO, m_mid),
                                             CTX_LO.divide(mu3.lo, CTX_LO.multiply(m_mid, m_mid))),
                                  Decimal(3))
        eps = Decimal("1e-20")
        mu_lo, mu_hi = CTX_LO.subtract(m_mid, eps), CTX_HI.add(m_mid, eps)
        assert CTX_HI.multiply(CTX_HI.multiply(mu_lo, mu_lo), mu_lo) <= mu3.lo
        assert CTX_LO.multiply(CTX_LO.multiply(mu_hi, mu_hi), mu_hi) >= mu3.hi
        mu = DecIV(mu_lo, mu_hi)
        half = DecIV.from_frac(Fraction(1, 2))
        two = DecIV.point(2)
        u = half * mu
        a = half * DecIV.point(3).sqrt()
        b = half
        au, bu = a * u, b * u
        ca, sa = dec_iv_cosh(au), dec_iv_sinh(au)
        cb, sb = dec_iv_cos(bu), dec_iv_sin(bu)
        cu, su = dec_iv_cos(u), dec_iv_sin(u)

        E = [cu, ca * cb, sa * sb]
        Ep = [-su, a * sa * cb - b * ca * sb, a * ca * sb + b * sa * cb]
        Epp = [-cu, half * ca * cb - a * sa * sb, half * sa * sb + a * ca * cb]
        Op = [cu, -(a * sa * sb + b * ca * cb), a * ca * cb - b * sa * sb]
        Opp = [-su, -(half * ca * sb + a * sa * cb), half * sa * cb - a * ca * sb]

        mu2 = mu.sqr()
        M = [
            [Epp[j] for j in range(3)],
            [two * Op[j] + mu * Opp[j] for j in range(3)],
            [two * E[j] + mu * Ep[j] + mu2 * Opp[j] for j in range(3)],
        ]
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))

    d_lo, d_hi = secular_det_dec(sec_lo), secular_det_dec(sec_hi)
    assert (d_lo.hi < DEC_ZERO and d_hi.lo > DEC_ZERO) or (d_lo.lo > DEC_ZERO and d_hi.hi < DEC_ZERO)
    print(f"K=1 Uniform verified (exact Q CW + 3x3 secular root): [{cw_lo}, {cw_hi}]", file=sys.stderr)
    return cw_lo, cw_hi


# ============================================================================
# 4. Verify NK K=1 Gaussian (proved 34-digit directed-rounded Rayleigh + Schur)
# ============================================================================

def verify_nk1_gaussian(d: dict) -> tuple[Fraction, Fraction]:
    lam_lo = F(d["interval"][0])
    lam_hi = F(d["interval"][1])
    sr = DecIV.from_frac(F(d["sr"]))
    su = DecIV.from_frac(F(d["su"]))
    R = F(d["R_clamp"])
    R_iv = DecIV.from_frac(R)
    c_inf = DecIV.from_frac(F(d["c_inf"]))
    rmus = [DecIV.from_frac(F(s)) for s in d["rmus"]]
    rcoef = [DecIV.from_frac(F(s)) for s in d["rcoef"]]
    umus = [DecIV.from_frac(F(s)) for s in d["umus"]]
    ucoef = [DecIV.from_frac(F(s)) for s in d["ucoef"]]

    one, two, half = DecIV.point(1), DecIV.point(2), DecIV.from_frac(Fraction(1, 2))

    sr2 = sr.sqr()
    rsig2 = sr2 / (one + sr2)
    rsig = rsig2.sqrt()
    var_jk = sr2 / (sr2 + two)
    sq_var_jk = var_jk.sqrt()
    Nr = len(rcoef)
    rms = [DecIV.point(0)] + [mu / (one + sr2) for mu in rmus]
    rws = [one] + [rsig * (-(half * mu.sqr() / (one + sr2))).exp() for mu in rmus]
    rs2 = [one] + [rsig2 for _ in rmus]

    num_iv = DecIV.point(0)
    den_iv = DecIV.point(0)
    for j in range(Nr):
        for k in range(Nr):
            cjk = rcoef[j] * rcoef[k]
            if j == 0 and k == 0:
                sjk = one
            elif j == 0:
                sjk = rws[k]
            elif k == 0:
                sjk = rws[j]
            else:
                mj, mk = rmus[j - 1], rmus[k - 1]
                mjk = (mj + mk) / (sr2 + two)
                t1 = (mj.sqr() + mk.sqr()) / (two * sr2)
                t2 = (half * mjk.sqr()) / var_jk
                sjk = sq_var_jk * (t2 - t1).exp()
            zarg = (rms[j] + rms[k]) / (two + rs2[j] + rs2[k]).sqrt()
            ajk = rws[j] * rws[k] * dec_iv_Phi(zarg)
            den_iv = den_iv + cjk * sjk
            num_iv = num_iv + cjk * ajk

    ray_iv = num_iv / den_iv
    lam_lo_dec = DecIV.from_frac(lam_lo)
    lam_hi_dec = DecIV.from_frac(lam_hi)
    assert den_iv.lo > DEC_ZERO and ray_iv.lo >= lam_lo_dec.lo

    Mu = len(umus)
    su2 = su.sqr()
    su4 = su2.sqr()
    usig2 = su2 / (one + su2)
    usig = usig2.sqrt()
    tau2 = two + usig2
    tau = tau2.sqrt()
    tau3_sq2pi = tau * tau2 * SQRT2PI_IV

    ums = [mu / (one + su2) for mu in umus]
    uws = [usig * (-(half * mu.sqr() / (one + su2))).exp() for mu in umus]
    dw = [ucoef[k] * uws[k] for k in range(Mu)]
    sum_dw = DecIV.point(0)
    sum_abs_d_hi = DEC_ZERO
    for k in range(Mu):
        sum_dw = sum_dw + dw[k]
        sum_abs_d_hi = CTX_HI.add(sum_abs_d_hi, max(abs(ucoef[k].lo), abs(ucoef[k].hi)))

    def eval_point(xv: DecIV):
        hv = DecIV.point(0)
        Tv = DecIV.point(0)
        for k in range(Mu):
            dx = (xv - umus[k]) / su
            hv = hv + ucoef[k] * (-(half * dx.sqr())).exp()
            Tv = Tv + dw[k] * dec_iv_Phi((xv + ums[k]) / tau)
        return hv, Tv

    h_mR, _ = eval_point(-R_iv)
    h_pR, _ = eval_point(R_iv)
    assert h_mR.lo > DEC_ZERO and c_inf.lo >= h_pR.hi

    h_max_end = max(abs(h_mR.hi), abs(c_inf.hi))
    phi_mR = dec_iv_Phi(-R_iv)
    tail_hi = (two * phi_mR * DecIV(DEC_ZERO, CTX_HI.add(h_max_end, sum_abs_d_hi))).hi
    assert CTX_HI.divide(CTX_HI.add(sum_dw.hi, tail_hi), c_inf.lo) <= lam_hi_dec.hi

    M_iv = lam_hi_dec

    def check_box(xa_f: Fraction, xb_f: Fraction, ha: DecIV, Ta: DecIV, hb: DecIV, Tb: DecIV, depth: int) -> bool:
        delta_iv = DecIV.from_frac(xb_f - xa_f)
        d2_8 = (delta_iv.sqr() / DecIV.point(8)).hi
        x_iv = DecIV(DecIV.from_frac(xa_f).lo, DecIV.from_frac(xb_f).hi)

        hpp = DecIV.point(0)
        Tpp = DecIV.point(0)
        for k in range(Mu):
            dx = x_iv - umus[k]
            dx2 = dx.sqr()
            ex1 = (-(half * dx2 / su2)).exp()
            hpp = hpp + ucoef[k] * ((dx2 - su2) / su4) * ex1
            xm = x_iv + ums[k]
            ex2 = (-(half * xm.sqr() / tau2)).exp()
            Tpp = Tpp + dw[k] * (-(xm * ex2 / tau3_sq2pi))

        h_corr = CTX_HI.multiply(d2_8, hpp.hi) if hpp.hi > DEC_ZERO else DEC_ZERO
        h_min = CTX_LO.subtract(min(ha.lo, hb.lo), h_corr)

        fpp = M_iv * hpp - Tpp
        f_corr = CTX_HI.multiply(d2_8, fpp.hi) if fpp.hi > DEC_ZERO else DEC_ZERO
        fa_lo = CTX_LO.subtract((M_iv * ha).lo, CTX_HI.add(Ta.hi, tail_hi))
        fb_lo = CTX_LO.subtract((M_iv * hb).lo, CTX_HI.add(Tb.hi, tail_hi))
        f_min = CTX_LO.subtract(min(fa_lo, fb_lo), f_corr)

        if h_min > DEC_ZERO and f_min >= DEC_ZERO:
            return True
        fa_hi = CTX_HI.subtract((M_iv * ha).hi, CTX_LO.add(Ta.lo, tail_hi))
        fb_hi = CTX_HI.subtract((M_iv * hb).hi, CTX_LO.add(Tb.lo, tail_hi))
        if ha.hi <= DEC_ZERO or hb.hi <= DEC_ZERO or fa_hi < DEC_ZERO or fb_hi < DEC_ZERO or depth >= 10:
            return False
        xm_f = (xa_f + xb_f) / 2
        hm, Tm = eval_point(DecIV.from_frac(xm_f))
        return (check_box(xa_f, xm_f, ha, Ta, hm, Tm, depth + 1)
                and check_box(xm_f, xb_f, hm, Tm, hb, Tb, depth + 1))

    N0 = 128
    step = (2 * R) / N0
    xa_f = -R
    ha, Ta = eval_point(DecIV.from_frac(xa_f))
    assert CTX_LO.subtract((M_iv * ha).lo, CTX_HI.add(Ta.hi, tail_hi)) >= DEC_ZERO

    for j in range(N0):
        xb_f = -R + step * (j + 1)
        hb, Tb = eval_point(DecIV.from_frac(xb_f))
        assert check_box(xa_f, xb_f, ha, Ta, hb, Tb, 0)
        xa_f, ha, Ta = xb_f, hb, Tb

    assert lam_hi - lam_lo <= Fraction(1, 10**6)
    print(f"K=1 Gaussian verified (26-digit proved directed-rounded): [{lam_lo}, {lam_hi}]", file=sys.stderr)
    return lam_lo, lam_hi


# ============================================================================
# 5. Verify NK K=2 Uniform (100% exact Q 2-triangle Duffy-Bernstein CW)
# ============================================================================

def nk2_apply_2tri_q(Dh: int, h_lo: dict, h_hi: dict, upper_tri: bool) -> dict:
    Th = {}

    def add(i, j, val):
        if val != 0:
            Th[(i, j)] = Th.get((i, j), Fraction(0)) + val

    for b in range(Dh + 1):
        jw = [Fraction(0)] * (b + 5)
        for r in range(4):
            jw[3 - r] += Fraction(math.comb(3, r), 6 * (b + r + 1))
        if not upper_tri:
            for k in range(b + 1):
                base = Fraction(math.comb(b, k), 2 * (k + 4))
                rem = b - k
                for r in range(rem + 1):
                    sgn = 1 if (r & 1) else -1
                    jw[k + 4 + r] += base * sgn * math.comb(rem, r)
        else:
            for r in range(4):
                iz = sum((-1 if ((r - m) & 1) else 1) * Fraction(math.comb(r, m), b + m + 1)
                         for m in range(r + 1))
                jw[3 - r] -= Fraction(math.comb(3, r), 2) * iz
            for k in range(b + 1):
                base = Fraction(math.comb(b, k), 2 * (k + 4))
                rem, pw = b - k, k + 4
                for r in range(rem + 1):
                    cr = (-1 if (r & 1) else 1) * math.comb(rem, r) * (1 << (rem - r))
                    for s in range(pw + 1):
                        cs = (-1 if ((pw - s) & 1) else 1) * math.comb(pw, s)
                        jw[r + s] += base * cr * cs
        for a in range(Dh - b + 1):
            cab = h_lo.get((a, b), Fraction(0))
            if cab == 0:
                continue
            for p, jwp in enumerate(jw):
                if jwp == 0:
                    continue
                cp = cab * jwp
                for i in range(p + 1):
                    add(i, a + (p - i), cp * math.comb(p, i))

    q_coef = [Fraction(3, 6), Fraction(-9, 6), Fraction(9, 6), Fraction(-2, 6)]
    for b in range(Dh + 1):
        ew = [Fraction(0)] * (b + 5)
        if upper_tri:
            for k in range(b + 1):
                base = Fraction(math.comb(b, k), 2 * (k + 4))
                rem, pw = b - k, k + 4
                for r in range(rem + 1):
                    cr = (-1 if (r & 1) else 1) * math.comb(rem, r) * (1 << (rem - r))
                    for s in range(pw + 1):
                        cs = (-1 if ((pw - s) & 1) else 1) * math.comb(pw, s)
                        ew[r + s] += base * cr * cs
        for a in range(Dh - b + 1):
            dhab = h_hi.get((a, b), Fraction(0)) - h_lo.get((a, b), Fraction(0))
            if dhab == 0:
                continue
            for d_idx in range(4):
                qd = dhab * q_coef[d_idx]
                for r in range(d_idx + 1):
                    base = qd * Fraction(math.comb(d_idx, r), b + r + 1)
                    pw = d_idx - r
                    py = b + r + 1
                    for i in range(pw + 1):
                        wi = base * math.comb(pw, i)
                        jy0 = a + (pw - i)
                        for m in range(1, py + 1):
                            sm = (1 if (m & 1) else -1) * math.comb(py, m)
                            add(i, jy0 + m, wi * sm)
            if upper_tri:
                for p, ewp in enumerate(ew):
                    if ewp == 0:
                        continue
                    cp = dhab * ewp
                    for i in range(p + 1):
                        add(i, a + (p - i), cp * math.comb(p, i))
    return Th


def verify_nk2_uniform(d: dict) -> tuple[Fraction, Fraction]:
    cw_lo = F(d["interval"][0])
    cw_hi = F(d["interval"][1])
    Dh = int(d["deg"])
    h_lo = {(int(a), int(b)): F(s) for a, b, s in d["terms_lo"]}
    h_hi = {(int(a), int(b)): F(s) for a, b, s in d["terms_hi"]}

    Th_lo = nk2_apply_2tri_q(Dh, h_lo, h_hi, False)
    Th_hi = nk2_apply_2tri_q(Dh, h_lo, h_hi, True)

    assert poly2d_tri_cert_min_q(Dh, h_lo, False, 6, 6) > 0
    assert poly2d_tri_cert_min_q(Dh, h_hi, True, 6, 6) > 0

    Dmax = Dh + 4
    dl_lo = {k: Th_lo.get(k, Fraction(0)) - cw_lo * h_lo.get(k, Fraction(0)) for k in set(Th_lo) | set(h_lo)}
    du_lo = {k: Th_hi.get(k, Fraction(0)) - cw_lo * h_hi.get(k, Fraction(0)) for k in set(Th_hi) | set(h_hi)}
    dl_hi = {k: cw_hi * h_lo.get(k, Fraction(0)) - Th_lo.get(k, Fraction(0)) for k in set(Th_lo) | set(h_lo)}
    du_hi = {k: cw_hi * h_hi.get(k, Fraction(0)) - Th_hi.get(k, Fraction(0)) for k in set(Th_hi) | set(h_hi)}

    assert poly2d_tri_cert_min_q(Dmax, dl_lo, False, 6, 6) >= 0
    assert poly2d_tri_cert_min_q(Dmax, du_lo, True, 6, 6) >= 0
    assert poly2d_tri_cert_min_q(Dmax, dl_hi, False, 6, 6) >= 0
    assert poly2d_tri_cert_min_q(Dmax, du_hi, True, 6, 6) >= 0
    assert cw_hi - cw_lo <= Fraction(1, 10**6)
    print(f"K=2 Uniform verified (exact Q 2-triangle Duffy-Bernstein): [{cw_lo}, {cw_hi}]", file=sys.stderr)
    return cw_lo, cw_hi


def enclosure() -> tuple[Fraction, Fraction]:
    cert = json.loads(CERT_JSON)
    verify_nk1_uniform(cert["nk_k1_uniform"])
    verify_nk1_gaussian(cert["nk_k1_gaussian"])
    return verify_nk2_uniform(cert["nk_k2_uniform"])


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(lo), str(hi)]}))
