#!/usr/bin/env python3
"""Exact midpoint-curvature certificate for the four-weight profiles.

Requirements: Python 3 only (standard library).
Run: python four_weight_uniform_curvature_audit.py

This independently rebuilds the 23 representative entropy profiles and
checks an exact rational lower bound for -H''(1/2).  Combined with the
all-orders sign audit in four_weight_series_audit_independent.py, it yields
H''(p) < -26/5 on the whole interval 0 < p < 1.

This file does not perform the separate exhaustive four-weight geometry
classification; that is audited by four_weight_geometry_audit_pure_python.py.
"""

from collections import defaultdict
from fractions import Fraction as F
from math import factorial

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


def profile_from_weights(weights):
    groups = defaultdict(lambda: [0] * 5)
    for mask in range(16):
        total = sum(weights[i] for i in range(4) if mask & (1 << i))
        groups[total][mask.bit_count()] += 1
    return tuple(sorted(tuple(row) for row in groups.values()))


def midpoint_data(profile):
    """Return R and c_n=-A_n for n>=2, using exact fractions/integers."""
    R = F(0)
    A = defaultdict(int)
    for row in profile:
        n = sum(row)
        b = sum((r - 2) * row[r] for r in range(5))
        a = sum(((r - 2) ** 2 - 1) * row[r] for r in range(5))
        R += F(b * b, n)
        A[n] += a

    A = {n: a for n, a in A.items() if a}
    assert sum(A.values()) == 0
    assert 0 <= A.get(1, 0) <= 6
    assert all(a <= 0 for n, a in A.items() if n >= 2)
    c = {n: -a for n, a in A.items() if n >= 2}
    assert sum(c.values()) == A.get(1, 0)
    assert set(c).issubset({2, 3, 4, 6})
    return R, c


def exp_taylor_lower(x, degree):
    """Exact partial sum; for x>0 it is strictly below exp(x)."""
    return sum((x ** j) / factorial(j) for j in range(degree + 1))


def main():
    profiles = [profile_from_weights(w) for w in REPRESENTATIVES]
    assert len(set(profiles)) == 23

    # Exact elementary log bounds, certified by rational Taylor estimates.
    assert exp_taylor_lower(F(7, 10), 3) == F(12013, 6000)
    assert exp_taylor_lower(F(7, 10), 3) > 2
    assert exp_taylor_lower(F(11, 10), 5) == F(36015101, 12000000)
    assert exp_taylor_lower(F(11, 10), 5) > 3
    assert exp_taylor_lower(F(9, 5), 6) == F(7542629, 1250000)
    assert exp_taylor_lower(F(9, 5), 6) > 6

    # Also certify e^(5/3)<6.  For t_n=(5/3)^n/n!, ratios
    # t_(n+1)/t_n <= 5/18 for n>=5, so the tail from n=5 is
    # bounded by a geometric series.
    x = F(5, 3)
    partial_through_4 = sum(x**j / factorial(j) for j in range(5))
    t5 = x**5 / factorial(5)
    exp_upper = partial_through_4 + t5 / (1 - F(5, 18))
    assert partial_through_4 == F(10009, 1944)
    assert t5 == F(625, 5832)
    assert exp_upper == F(133867, 25272)
    assert exp_upper < 6

    # Therefore log(2)<7/10, log(3)<11/10, log(4)<7/5,
    # log(6)<9/5, and log(6)>5/3.
    log_upper = {2: F(7, 10), 3: F(11, 10),
                 4: F(7, 5), 6: F(9, 5)}

    records = []
    for index, profile in enumerate(profiles, start=1):
        R, c = midpoint_data(profile)
        lower_bound = R - sum(c[n] * log_upper[n] for n in c)
        assert lower_bound >= F(26, 5), (index, R, c, lower_bound)
        records.append((index, R, c, lower_bound))

    assert min(record[3] for record in records) == F(26, 5)
    assert records[0][3] == F(26, 5)

    # A sharper comparison identifies the exact worst profile.
    # Profile 1 is the all-equal weight profile: -H''(1/2)=16-6 log(6).
    assert records[0][1] == 16
    assert records[0][2] == {6: 6}
    assert records[0][3] == F(26, 5)
    # Every other profile has a rational lower certificate at least 61/10.
    assert min(record[3] for record in records[1:]) == F(61, 10)
    assert all(record[3] >= F(61, 10) for record in records[1:])
    # Since log(6)>5/3, 16-6 log(6)<6<61/10.

    print("FOUR-WEIGHT UNIFORM CURVATURE AUDIT")
    print("Representative profiles:", len(profiles))
    print("All midpoint invariants verified exactly: True")
    print("Exact logarithm bounds verified by rational Taylor estimates: True")
    print("All profiles except equal weights: -H''(1/2) > 61/10")
    print("Equal weights: -H''(1/2) = 16 - 6 log(6)")
    print("Sharp uniform curvature modulus: 16 - 6 log(6) =",
          float(16 - 6 * __import__('math').log(6)))
    print("Combined with the all-orders coefficient signs:")
    print("  H''(p) <= -16 + 6 log(6) for every 0 < p < 1")
    print("  Equality is attained at equal weights and p=1/2.")
    print("NOTE: exhaustive classification is certified by the separate geometry audit.")

    print("\nCompact exact certificate table:")
    print("profile | R | c2 | c3 | c4 | c6 | rational lower bound")
    for index, R, c, lower in records:
        print(index, R, c.get(2, 0), c.get(3, 0),
              c.get(4, 0), c.get(6, 0), lower, sep=" | ")


if __name__ == "__main__":
    main()
