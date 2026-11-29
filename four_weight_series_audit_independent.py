#!/usr/bin/env python3
"""Independent exact audit of the four-weight Bernoulli entropy series.

Requires Python 3 and SymPy.  All algebraic checks use exact integers,
Rationals, and Gaussian rationals; no floating-point arithmetic is used.

This audits the 23 listed representative profiles and the all-orders
Taylor-coefficient argument.  It does NOT replace the separate SageMath
hyperplane-arrangement classification proof.
"""

from collections import defaultdict
from itertools import product
import sympy as sp

u, p = sp.symbols("u p", real=True)
k, j = sp.symbols("k j", integer=True, positive=True)
I = sp.I
z4, z9, eps = sp.symbols("z4 z9 eps")  # later interpreted as 4**(-k), 9**(-k), (-1)**k

REPRESENTATIVES = [
    (1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 1, 3),
    (1, 1, 2, 2), (1, 1, 1, 4), (1, 1, 2, 3),
    (1, 1, 2, 4), (1, 1, 3, 3), (1, 2, 2, 3),
    (1, 1, 2, 5), (1, 1, 3, 4), (1, 2, 3, 3),
    (1, 1, 3, 5), (1, 2, 3, 4), (1, 1, 3, 6),
    (1, 2, 3, 5), (1, 2, 3, 6), (1, 2, 4, 5),
    (1, 3, 3, 5), (1, 2, 3, 7), (1, 2, 4, 7),
    (1, 2, 4, 8), (1, 3, 5, 7),
]

ALPHAS = [
    sp.Integer(1), sp.Integer(-1),
    sp.Rational(1, 2), sp.Rational(-1, 2),
    sp.Rational(1, 3), sp.Rational(-1, 3),
    I, -I,
]

FAMILY_PROFILES = [
    [1, 5, 8, 15, 19, 22, 23],
    [2],
    [3, 13, 21],
    [4, 12],
    [6],
    [7, 17],
    [9, 11],
    [10, 18, 20],
    [14, 16],
]


def make_profile(weights):
    """Return the exact cardinality-count profile of a four-weight sum."""
    groups = defaultdict(list)
    for mask in range(16):
        total = sum(weights[i] for i in range(4) if mask & (1 << i))
        groups[total].append(mask)

    rows = []
    for masks in groups.values():
        rows.append(tuple(
            sum(1 for mask in masks if mask.bit_count() == r)
            for r in range(5)
        ))
    return tuple(sorted(rows))


def probability_polynomials(profile):
    """P_s(u)=16 q_s((1-u)/2), over QQ[u]."""
    result = []
    for counts in profile:
        expr = sp.expand(sum(
            counts[r] * (1-u)**r * (1+u)**(4-r)
            for r in range(5)
        ))
        result.append(sp.Poly(expr, u, extension=I))
    return result


def factor_aggregate(profile):
    """Find P_s=gamma_s prod_alpha(1-alpha*u)^m exactly.

    Return R_alpha(u)=sum_s m_{s,alpha} P_s(u).
    """
    aggregate = {
        alpha: sp.Poly(0, u, extension=I) for alpha in ALPHAS
    }

    for P in probability_polynomials(profile):
        remaining = P
        for alpha in ALPHAS:
            factor = sp.Poly(1-alpha*u, u, extension=I)
            multiplicity = 0
            while remaining.rem(factor).is_zero:
                remaining = remaining.quo(factor)
                multiplicity += 1
            if multiplicity:
                aggregate[alpha] += P * multiplicity

        # The chosen linear factors must account for all nonconstant terms.
        assert remaining.degree() == 0, (
            "Unexpected factor in P_s", P.as_expr(), remaining.as_expr()
        )
        assert remaining.LC() > 0

    return {a: q for a, q in aggregate.items() if not q.is_zero}


def alpha_power(alpha, r):
    """Exact expression for alpha**(2*k-r), for integer k."""
    if alpha == 1:
        return sp.Integer(1)
    if alpha == -1:
        return (-1)**r
    if alpha == sp.Rational(1, 2):
        return sp.Integer(2)**r * z4
    if alpha == sp.Rational(-1, 2):
        return (-1)**r * sp.Integer(2)**r * z4
    if alpha == sp.Rational(1, 3):
        return sp.Integer(3)**r * z9
    if alpha == sp.Rational(-1, 3):
        return (-1)**r * sp.Integer(3)**r * z9
    if alpha == I:
        return eps * I**(-r)
    if alpha == -I:
        return eps * (-I)**(-r)
    raise ValueError(alpha)


def extracted_T(aggregate):
    """Coefficient of u^(2k) in sum_s P_s(u) log(P_s(u)), k>=3."""
    expression = sp.Integer(0)
    for alpha, R in aggregate.items():
        for (r,), coefficient in R.terms():
            expression -= coefficient * alpha_power(alpha, r) / (2*k-r)
    return sp.factor(sp.simplify(expression))


D = k*(k-2)*(k-1)*(2*k-3)*(2*k-1)
FAMILY_FORMULAS = [
    32/(k*(2*k-1)),
    2*(4*k-7)*(8*k**2-19*k+12)/D
        - 12*z4*(6*k**3-7*k**2-3*k+2)/D,
    4*(4*k-9)*(4*k-5)/(k*(k-2)*(2*k-3)*(2*k-1))
        + 4*eps/(k*(k-2)),
    2*(32*k**3-140*k**2+194*k-87)/D
        + 6*z9*(16*k**3-12*k**2+2*k-3)/D,
    2*(32*k**3-132*k**2+178*k-81)/D
        - 6*z9*(32*k**3-48*k**2+7*k+3)/D,
    2*(32*k**3-140*k**2+191*k-84)/D
        + 4*eps/(k*(k-2)),
    2*(32*k**3-136*k**2+189*k-87)/D
        - 6*z9*(32*k**3-48*k**2+7*k+3)/D,
    2*(4*k-5)*(8*k-9)/(k*(k-1)*(2*k-3)*(2*k-1)),
    4*(16*k**2-36*k+21)/(k*(k-1)*(2*k-3)*(2*k-1)),
]


def poly_in_j(expr):
    return sp.Poly(sp.expand(expr.subs(k, j+3)), j)


def positive_coefficients(expr):
    poly = poly_in_j(expr)
    return all(c > 0 for c in poly.all_coeffs())


def audit_all_orders():
    profiles = [make_profile(w) for w in REPRESENTATIVES]
    assert len(set(profiles)) == 23

    aggregates = [factor_aggregate(profile) for profile in profiles]
    extracted = [extracted_T(a) for a in aggregates]

    for family_number, member_indices in enumerate(FAMILY_PROFILES, start=1):
        reference = aggregates[member_indices[0]-1]
        for profile_number in member_indices:
            assert aggregates[profile_number-1] == reference, (
                "Aggregate factor data differ within family",
                family_number, profile_number
            )
        difference = sp.factor(sp.simplify(
            extracted[member_indices[0]-1] - FAMILY_FORMULAS[family_number-1]
        ))
        assert difference == 0, (
            "All-orders formula mismatch", family_number, difference
        )

    # The following positive-coefficient polynomials certify each family.
    A2 = (4*k-7)*(8*k**2-19*k+12)
    B2 = 6*k**3-7*k**2-3*k+2
    P4 = 32*k**3-140*k**2+194*k-87
    Q4 = 16*k**3-12*k**2+2*k-3
    P5 = 32*k**3-132*k**2+178*k-81
    Q5 = 32*k**3-48*k**2+7*k+3
    P6 = 32*k**3-140*k**2+191*k-84
    P7 = 32*k**3-136*k**2+189*k-87

    certificates = [
        # Family 2: B2>0 and A2-B2>0, so correction/main < 6/4^k.
        B2, A2-B2,
        # Family 3: main term dominates the absolute alternating term.
        6*(2*(k-3)**2+4*(k-3)+1),
        # Family 4.
        P4, Q4,
        # Family 5: Q5<4P5, so correction/main < 12/9^k.
        P5, Q5, 4*P5-Q5,
        # Family 6: positive main term dominates its alternating term.
        P6, P6-2*(k-1)*(2*k-3)*(2*k-1),
        # Family 7: Q5<4P7, so correction/main < 12/9^k.
        P7, 4*P7-Q5,
        # Family 9 numerator.
        16*k**2-36*k+21,
    ]
    assert all(positive_coefficients(expr) for expr in certificates)

    # The remaining explicit factors in families 1 and 8 are positive
    # for k>=3; all common denominators are positive there.
    assert sp.factor((4*k-5)*(8*k-9)).subs(k, 3) > 0

    return profiles, aggregates, extracted


def midpoint_audit(profiles):
    """Exact midpoint bounds for H'' and H'''' over all profiles."""
    h2_records = []
    h4_records = []
    pair_set = set()

    for profile_number, profile in enumerate(profiles, start=1):
        R = sp.Rational(0)
        A = defaultdict(lambda: sp.Integer(0))
        q_polys = []

        for counts in profile:
            q = sp.expand(sum(
                counts[r] * p**r * (1-p)**(4-r)
                for r in range(5)
            ))
            q_polys.append(q)

            n = sum(counts)
            b = sum((r-2)*counts[r] for r in range(5))
            a = sum(((r-2)**2-1)*counts[r] for r in range(5))
            A[n] += a
            R += sp.Rational(b*b, n)

        A = {n: value for n, value in A.items() if value}
        assert sum(A.values()) == 0
        assert A.get(1, 0) >= 0
        assert A.get(1, 0) <= 6
        assert all(value <= 0 for n, value in A.items() if n > 1)
        assert max(sum(row) for row in profile) <= 6
        assert R >= 13

        # H''(1/2) = -[R - sum_{n>=2} c_n log n],
        # where c_n=-A_n and sum c_n=A_1<=6.
        h2_records.append((profile_number, R, A))

        B = sp.Rational(0)
        log_coeffs = defaultdict(lambda: sp.Rational(0))
        for q in q_polys:
            q0 = sp.simplify(q.subs(p, sp.Rational(1, 2)))
            q1 = sp.diff(q, p).subs(p, sp.Rational(1, 2))
            q2 = sp.diff(q, p, 2).subs(p, sp.Rational(1, 2))
            q3 = sp.diff(q, p, 3).subs(p, sp.Rational(1, 2))
            q4 = sp.diff(q, p, 4).subs(p, sp.Rational(1, 2))

            B -= (
                q4 + 4*q1*q3/q0 + 3*q2**2/q0
                - 6*q1**2*q2/q0**2 + 2*q1**4/q0**3
            )
            log_coeffs[int(16*q0)] -= q4

        # Since sum_s q_s''''=0, the log(16) terms cancel.
        assert sum(log_coeffs.values()) == 0
        C2 = sp.Integer(0)
        C3 = sp.Integer(0)
        for n, coefficient in log_coeffs.items():
            if n == 1:
                continue
            elif n == 2:
                C2 += coefficient
            elif n == 3:
                C3 += coefficient
            elif n == 4:
                C2 += 2*coefficient
            elif n == 6:
                C2 += coefficient
                C3 += coefficient
            else:
                raise AssertionError(("Unexpected midpoint mass", n))

        C2, C3 = int(C2), int(C3)
        pair_set.add((C2, C3))
        assert B <= -128
        h4_records.append((profile_number, B, C2, C3))

    expected_pairs = {
        (240, -144), (-192, 144), (48, 0), (-96, 48),
        (96, -48), (48, -48), (0, 0), (-48, 0),
    }
    assert pair_set == expected_pairs, pair_set

    # For each pair, (C2 log 2 + C3 log 3)/48 is one of
    # log(32/27), log(27/16), log 2, log(3/4), log(4/3),
    # log(2/3), 0, -log 2; all are <1.
    # Thus H''''(1/2) < -128 + 48 = -80.
    return h2_records, h4_records, pair_set


def main():
    profiles, aggregates, extracted = audit_all_orders()
    h2_records, h4_records, pairs = midpoint_audit(profiles)

    print("INDEPENDENT FOUR-WEIGHT SERIES AUDIT")
    print("Distinct profiles reconstructed:", len(profiles))
    print("High-order coefficient families:", len(FAMILY_PROFILES))
    print("All nine T_k formulas verified symbolically:", True)
    print("All positivity certificates have positive j-coefficients:", True)
    print("All midpoint H'' inequalities verified exactly:", len(h2_records))
    print("All midpoint H'''' inequalities verified exactly:", len(h4_records))
    print("Fourth-derivative logarithmic coefficient pairs:", sorted(pairs))
    print("Uniform midpoint bounds:")
    print("  H''(1/2) < -1")
    print("  H''''(1/2) < -80")
    print("Conclusion for listed profiles: every even entropy coefficient is negative.")
    print("This script does not certify the Sage arrangement enumeration.")


if __name__ == "__main__":
    main()
