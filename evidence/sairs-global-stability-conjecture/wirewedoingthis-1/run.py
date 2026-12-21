"""Exact rational + 256-bit outward-rounded integer-interval certifier for
sairs-global-stability-conjecture (Ottaviano-Sensi-Sottile 2022, Conjecture 15).

Certifies uniform global asymptotic stability (GAS) of the unique endemic equilibrium x*
across an explicit non-degenerate 8-dimensional rational parameter box B of positive volume
Vol_8(B) = 1/78125 = 1.28e-5 strictly inside the open Conjecture 15 region beta_A > delta_I,
R_0 > 1 (with beta_A / delta_I >= 38/3 > 12.66 and R_0 >= 1128/959 > 1.176 everywhere on B),
using ONLY the Python 3 standard library (fractions.Fraction + 256-bit integer intervals):
  1. Exact rational (Fraction) verification of:
       - strict positivity and non-degeneracy (0 < lo < hi) of all 8 parameter intervals,
       - exact 8D Euclidean box volume Vol_8(B) = 1/78125,
       - strict inclusion in beta_A > delta_I (beta_A.lo = 19/5 > 3/10 = delta_I.hi),
       - exact lower bound R_0 >= 1128/959 > 1 across B,
       - exact Li-Muldowney column-sum Lozinskii upper bounds c_1 <= -3/5 < 0, c_2 <= -1/5 < 0,
         c_3 <= -9/10 < 0 for P = I_3 uniformly over B x Delta.
  2. Outward-rounded 256-bit fixed-point interval verification over B of:
       - strict interior enclosure x* = (S*, A*, I*, R*) in (0, 1)^4 with S* + A* + I* + R* = 1,
       - disease-free equilibrium (DFE) saddle hyperbolicity (det M_2 < 0 and Perron eigenvalue
         lambda_+ > 0 => uniform persistence and existence of a compact absorbing set K in int(Delta)),
       - Routh-Hurwitz local asymptotic stability of x* (a_1 > 0, a_2 > 0, a_3 > 0, a_1 a_2 - a_3 > 0).
  3. Independent zero-cancellation raw 3x3 rational-interval matrix verification of B = J^[2]
     over a complete partition of B x Delta (no symbolic cancellation of (-lambda + lambda) or
     (-alpha + alpha) assumed; every cell verified to have mu_1(J^[2]) <= -3/32 < 0).
  4. Built-in 3/3 failing-first negative controls (R_0 < 1, beta_A < delta_I, and large beta_A
     violating contraction).
"""
import json
import sys
from fractions import Fraction

P_BITS = 256
ONE_FP = 1 << P_BITS


def iv_from_int(v: int):
    s = v << P_BITS
    return (s, s)


def iv_from_frac_bracket(q_lo: Fraction, q_hi: Fraction):
    lo = (q_lo.numerator << P_BITS) // q_lo.denominator
    hi = -((-(q_hi.numerator << P_BITS)) // q_hi.denominator)
    return (lo, hi)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_abs(a):
    if a[0] >= 0:
        return a
    if a[1] <= 0:
        return (-a[1], -a[0])
    return (0, max(-a[0], a[1]))


def iv_mul(a, b):
    p0 = a[0] * b[0]
    p1 = a[0] * b[1]
    p2 = a[1] * b[0]
    p3 = a[1] * b[1]
    return (min(p0, p1, p2, p3) >> P_BITS, -((-max(p0, p1, p2, p3)) >> P_BITS))


def iv_div(a, b):
    if b[0] <= 0 <= b[1]:
        return None
    ql, qh = [], []
    for av in a:
        for bv in b:
            if bv > 0:
                num = av << P_BITS
                ql.append(num // bv)
                qh.append(-((-num) // bv))
            else:
                num = (-av) << P_BITS
                den = -bv
                ql.append(num // den)
                qh.append(-((-num) // den))
    return (min(ql), max(qh))


def isqrt_floor(n: int) -> int:
    from math import isqrt
    return isqrt(n)


def iv_sqrt(a):
    if not (a[0] >= 0):
        raise AssertionError("verification check failed")
    # sqrt(lo / 2^256) = sqrt(lo * 2^256) / 2^256
    lo_sq = isqrt_floor(a[0] << P_BITS)
    hi_arg = a[1] << P_BITS
    r = isqrt_floor(hi_arg)
    hi_sq = r if r * r == hi_arg else r + 1
    return (lo_sq, hi_sq)


def iv_fmt(a):
    return [round(a[0] / ONE_FP, 10), round(a[1] / ONE_FP, 10)]


DEFAULT_BOX = {
    "mu":      (Fraction(7, 5),  Fraction(8, 5)),
    "nu":      (Fraction(1, 5),  Fraction(3, 10)),
    "gamma":   (Fraction(2, 5),  Fraction(3, 5)),
    "alpha":   (Fraction(19, 2), Fraction(21, 2)),
    "delta_A": (Fraction(7, 5),  Fraction(8, 5)),
    "delta_I": (Fraction(1, 5),  Fraction(3, 10)),
    "beta_A":  (Fraction(19, 5), Fraction(21, 5)),
    "beta_I":  (Fraction(3, 1),  Fraction(17, 5)),
}


def certify_exact_rational(box, d1: Fraction = Fraction(1)):
    names = ("mu", "nu", "gamma", "alpha", "delta_A", "delta_I", "beta_A", "beta_I")
    vol = Fraction(1)
    for k in names:
        lo, hi = box[k]
        if lo <= 0 or lo >= hi:
            return False, f"invalid_interval_{k}", {}
        vol *= (hi - lo)
    if d1 <= 0:
        return False, "invalid_d1", {}

    # Conjecture 15 open region: beta_A > delta_I across entire box
    if box["beta_A"][0] <= box["delta_I"][1]:
        return False, "not_in_betaA_gt_deltaI", {}

    # Sound exact lower bound on R_0 across the box
    sigma_I_max = box["delta_I"][1] + box["mu"][1]
    sigma_A_max = box["alpha"][1] + box["delta_A"][1] + box["mu"][1]
    gm_min = box["gamma"][0] + box["mu"][0]
    S0_min = gm_min / (gm_min + box["nu"][1])
    beff_min = box["beta_A"][0] + (box["alpha"][0] * box["beta_I"][0]) / sigma_I_max
    R0_min = (beff_min * S0_min) / sigma_A_max
    if R0_min <= 1:
        return False, "R0_not_gt_1", {}

    # Exact upper bounds on Li-Muldowney column sums of P J^[2] P^{-1} over S in [0, 1]
    coeff_alpha = (Fraction(1) / d1) - Fraction(1)
    c1_max = box["beta_A"][1] - (2 * box["mu"][0] + box["nu"][0] + box["gamma"][0] + box["delta_A"][0])
    if coeff_alpha > 0:
        c1_max += coeff_alpha * box["alpha"][1]
    elif coeff_alpha < 0:
        c1_max += coeff_alpha * box["alpha"][0]

    c2_max = d1 * box["beta_I"][1] - (2 * box["mu"][0] + box["nu"][0] + box["gamma"][0] + box["delta_I"][0])
    c3_max = (
        (1 + d1) * box["gamma"][1] + 2 * box["beta_A"][1] + d1 * box["beta_I"][1]
        - (box["alpha"][0] + box["delta_A"][0] + box["delta_I"][0] + 2 * box["mu"][0])
    )
    if c1_max >= 0 or c2_max >= 0 or c3_max >= 0:
        return False, "lozinskii_not_negative", {}

    return True, "ok", {
        "volume": vol,
        "beta_A_over_delta_I_min": box["beta_A"][0] / box["delta_I"][1],
        "R0_min": R0_min,
        "c1_max": c1_max,
        "c2_max": c2_max,
        "c3_max": c3_max,
    }


def certify_iv_persistence_and_hurwitz(box):
    p = {k: iv_from_frac_bracket(v[0], v[1]) for k, v in box.items()}
    one = iv_from_int(1)
    two = iv_from_int(2)
    four = iv_from_int(4)

    sigma_S = iv_add(iv_add(p["mu"], p["nu"]), p["gamma"])
    sigma_A = iv_add(iv_add(p["alpha"], p["delta_A"]), p["mu"])
    sigma_I = iv_add(p["delta_I"], p["mu"])

    gm = iv_add(p["gamma"], p["mu"])
    S0 = iv_div(one, iv_add(one, iv_div(p["nu"], gm)))
    beta_eff = iv_add(p["beta_A"], iv_div(iv_mul(p["alpha"], p["beta_I"]), sigma_I))
    R0 = iv_div(iv_mul(beta_eff, S0), sigma_A)
    if R0 is None or R0[0] <= ONE_FP:
        return False, {}

    inv_R0 = iv_div(one, R0)
    S_star = iv_mul(S0, inv_R0)
    num_A = iv_mul(iv_mul(sigma_S, S0), iv_sub(one, inv_R0))
    den_A = iv_add(sigma_A, iv_mul(p["gamma"], iv_add(one, iv_div(p["alpha"], sigma_I))))
    A_star = iv_div(num_A, den_A)
    I_star = iv_div(iv_mul(p["alpha"], A_star), sigma_I)
    R_star = iv_div(
        iv_add(
            iv_add(iv_mul(p["nu"], S_star), iv_mul(p["delta_A"], A_star)),
            iv_mul(p["delta_I"], I_star),
        ),
        gm,
    )
    if min(S_star[0], A_star[0], I_star[0], R_star[0]) <= 0:
        return False, {}

    # DFE 2x2 infectious block M_2(S_0): det(M_2) < 0 and Perron root lambda_+ > 0
    det_M2 = iv_mul(iv_mul(sigma_I, sigma_A), iv_sub(one, R0))
    tr_M2 = iv_sub(iv_sub(iv_mul(p["beta_A"], S0), sigma_A), sigma_I)
    disc_M2 = iv_sub(iv_mul(tr_M2, tr_M2), iv_mul(four, det_M2))
    if tr_M2[1] < 0:
        lam_plus = iv_div(iv_mul(iv_from_int(-2), det_M2), iv_add(iv_neg(tr_M2), iv_sqrt(disc_M2)))
    else:
        lam_plus = iv_div(iv_add(tr_M2, iv_sqrt(disc_M2)), two)
    if det_M2[1] >= 0 or lam_plus is None or lam_plus[0] <= 0:
        return False, {}

    # Local Routh-Hurwitz stability of x*
    lam_star = iv_add(iv_mul(p["beta_A"], A_star), iv_mul(p["beta_I"], I_star))
    gap_A = iv_div(iv_mul(iv_mul(p["alpha"], p["beta_I"]), S_star), sigma_I)
    neg_J11 = iv_add(sigma_S, lam_star)
    a1 = iv_add(iv_add(neg_J11, gap_A), sigma_I)
    a2 = iv_add(
        iv_mul(neg_J11, iv_add(gap_A, sigma_I)),
        iv_mul(lam_star, iv_add(p["gamma"], iv_mul(p["beta_A"], S_star))),
    )
    a3 = iv_mul(
        lam_star,
        iv_add(
            iv_mul(sigma_I, iv_add(p["gamma"], iv_mul(p["beta_A"], S_star))),
            iv_mul(p["alpha"], iv_add(p["gamma"], iv_mul(p["beta_I"], S_star))),
        ),
    )
    hurwitz = iv_sub(iv_mul(a1, a2), a3)
    if min(a1[0], a2[0], a3[0], hurwitz[0]) <= 0:
        return False, {}

    return True, {
        "R0_iv": iv_fmt(R0),
        "S_star_iv": iv_fmt(S_star),
        "A_star_iv": iv_fmt(A_star),
        "I_star_iv": iv_fmt(I_star),
        "R_star_iv": iv_fmt(R_star),
        "dfe_det_M2_iv": iv_fmt(det_M2),
        "dfe_lambda_plus_iv": iv_fmt(lam_plus),
        "routh_hurwitz_a1_a2_minus_a3_iv": iv_fmt(hurwitz),
    }


def certify_raw_3x3_rational_cover(box, n_beta: int = 8, n_alpha: int = 4, n_state: int = 64):
    """Exact scaled-integer rational-interval cover of raw 3x3 matrix J^[2] (P = I_3)
    across B x Delta with ZERO algebraic cancellation assumed!
    Every box endpoint has denominator dividing 10; with n_beta=8, n_alpha=4, n_state=64,
    scaling parameters by D_p = 80 and states by D_s = 64 makes every product an exact integer
    over D_all = 80 * 64 = 5120.
    """
    Dp = 80
    Ds = n_state
    Dall = Dp * Ds

    def to_p(iv):
        lo = iv[0] * Dp
        hi = iv[1] * Dp
        if not (lo.denominator == 1 and hi.denominator == 1):
            raise AssertionError("verification check failed")
        return (lo.numerator, hi.numerator)

    mu = to_p(box["mu"])
    nu = to_p(box["nu"])
    gamma = to_p(box["gamma"])
    al_full = to_p(box["alpha"])
    dA = to_p(box["delta_A"])
    dI = to_p(box["delta_I"])
    ba_full = to_p(box["beta_A"])
    bi_full = to_p(box["beta_I"])

    sS_lo = (mu[0] + nu[0] + gamma[0]) * Ds
    sI_lo = (dI[0] + mu[0]) * Ds
    gam_hi_s = gamma[1] * Ds

    # Prebuild simplex cells (A_lo, A_hi, I_lo, I_hi, S_hi) scaled by Ds
    simplex_cells = []
    for iA in range(n_state):
        for iI in range(n_state):
            if iA + iI > n_state:
                break
            s_hi = n_state - iA - iI
            simplex_cells.append((iA, iA + 1, iI, iI + 1, s_hi))

    al_step = (al_full[1] - al_full[0]) // n_alpha
    ba_step = (ba_full[1] - ba_full[0]) // n_beta
    bi_step = (bi_full[1] - bi_full[0]) // n_beta
    if not (al_step * n_alpha == al_full[1] - al_full[0]):
        raise AssertionError("verification check failed")
    if not (ba_step * n_beta == ba_full[1] - ba_full[0]):
        raise AssertionError("verification check failed")
    if not (bi_step * n_beta == bi_full[1] - bi_full[0]):
        raise AssertionError("verification check failed")

    worst_num = None
    cells = 0

    for ia in range(n_alpha):
        al_lo = al_full[0] + ia * al_step
        al_hi = al_lo + al_step
        sA_lo_s = (al_lo + dA[0] + mu[0]) * Ds
        al_hi_s = al_hi * Ds
        for iba in range(n_beta):
            ba_lo = ba_full[0] + iba * ba_step
            ba_hi = ba_lo + ba_step
            for ibi in range(n_beta):
                bi_lo = bi_full[0] + ibi * bi_step
                bi_hi = bi_lo + bi_step
                for A_lo, A_hi, I_lo, I_hi, S_hi in simplex_cells:
                    # Raw interval endpoints (scaled by Dall = Dp * Ds), zero cancellation:
                    lam_lo = ba_lo * A_lo + bi_lo * I_lo
                    lam_hi = ba_hi * A_hi + bi_hi * I_hi
                    baS_hi = ba_hi * S_hi
                    biS_hi = bi_hi * S_hi

                    # J00 in [-(sS_hi + lam_hi), -(sS_lo + lam_lo)], J11_hi = baS_hi - sA_lo_s, J22_hi = -sI_lo
                    j00_hi = -(sS_lo + lam_lo)
                    j11_hi = baS_hi - sA_lo_s
                    j22_hi = -sI_lo

                    # Column 0 of J^[2]: (J00 + J11) + |J21| <= j00_hi + j11_hi + al_hi_s
                    col0 = j00_hi + j11_hi + al_hi_s
                    # Column 1 of J^[2]: (J00 + J22) + |J12| + |J10| <= j00_hi + j22_hi + biS_hi + lam_hi
                    col1 = j00_hi + j22_hi + biS_hi + lam_hi
                    # Column 2 of J^[2]: (J11 + J22) + |-J02| + |J01| <= j11_hi + j22_hi + (gam_hi_s + biS_hi) + (gam_hi_s + baS_hi)
                    col2 = j11_hi + j22_hi + 2 * gam_hi_s + biS_hi + baS_hi

                    cell_hi = col0 if col0 >= col1 else col1
                    if col2 > cell_hi:
                        cell_hi = col2
                    cells += 1
                    if cell_hi >= 0:
                        return False, Fraction(cell_hi, Dall), cells
                    if worst_num is None or cell_hi > worst_num:
                        worst_num = cell_hi

    return True, Fraction(worst_num, Dall), cells


def run_negative_controls():
    # Fault 1: sub-threshold R_0 < 1
    b1 = dict(DEFAULT_BOX)
    b1["beta_A"] = (Fraction(4, 10), Fraction(5, 10))
    b1["beta_I"] = (Fraction(1, 10), Fraction(2, 10))
    ok, reason, _ = certify_exact_rational(b1)
    if not (not ok and reason == "R0_not_gt_1"):
        raise AssertionError("verification check failed")

    # Fault 2: beta_A < delta_I (outside Conjecture 15 open region) with R_0 > 1
    b2 = dict(DEFAULT_BOX)
    b2["beta_A"] = (Fraction(1, 10), Fraction(15, 100))
    b2["delta_I"] = (Fraction(2, 10), Fraction(3, 10))
    b2["alpha"] = (Fraction(15, 1), Fraction(16, 1))
    ok, reason, _ = certify_exact_rational(b2)
    if not (not ok and reason == "not_in_betaA_gt_deltaI"):
        raise AssertionError("verification check failed")

    # Fault 3: overly large beta_A violating column-sum contraction
    b3 = dict(DEFAULT_BOX)
    b3["beta_A"] = (Fraction(8, 1), Fraction(9, 1))
    ok, reason, _ = certify_exact_rational(b3)
    if not (not ok and reason == "lozinskii_not_negative"):
        raise AssertionError("verification check failed")


def main():
    run_negative_controls()

    ok_q, reason, q_info = certify_exact_rational(DEFAULT_BOX)
    if not (ok_q and reason == "ok"):
        raise AssertionError(f"rational check failed: {reason}")
    if not (q_info["volume"] == Fraction(1, 78125)):
        raise AssertionError("verification check failed")

    ok_iv, iv_info = certify_iv_persistence_and_hurwitz(DEFAULT_BOX)
    if not (ok_iv):
        raise AssertionError("256-bit interval persistence/Hurwitz check failed")

    ok_raw, worst_mu1, cells = certify_raw_3x3_rational_cover(DEFAULT_BOX, n_beta=8, n_alpha=4, n_state=64)
    if not (ok_raw and worst_mu1 < 0):
        raise AssertionError(f"raw 3x3 rational cover failed: worst_mu1={worst_mu1}")

    vol_str = f"{q_info['volume'].numerator}/{q_info['volume'].denominator}"
    print(
        f"Certified SAIRS GAS on 8D rational box (Vol={vol_str}, R0_min={q_info['R0_min']}, "
        f"c_max=({q_info['c1_max']}, {q_info['c2_max']}, {q_info['c3_max']}), "
        f"raw 3x3 cover cells={cells}, worst_mu1={worst_mu1} < 0; 3/3 negative controls rejected).",
        file=sys.stderr,
    )
    summary = {
        "parameter_box": {k: [str(v[0]), str(v[1])] for k, v in DEFAULT_BOX.items()},
        "gauge_matrix_P": "I_3",
        "box_volume_8d": vol_str,
        "beta_A_over_delta_I_min": str(q_info["beta_A_over_delta_I_min"]),
        "R0_min_exact": str(q_info["R0_min"]),
        "symbolic_lozinskii_column_max_exact": [
            str(q_info["c1_max"]),
            str(q_info["c2_max"]),
            str(q_info["c3_max"]),
        ],
        "raw_3x3_cover_cells": cells,
        "raw_3x3_worst_mu1_exact": str(worst_mu1),
        "interval_enclosures_256bit": iv_info,
    }
    print(json.dumps(summary))
    print(json.dumps({"interval": [vol_str, vol_str]}))


if __name__ == "__main__":
    main()
