"""Exact tests of folding, opposite-residue filling, and signed arc identities."""

from math import isqrt, ceil
from fractions import Fraction as F
from collections import Counter
import sympy as sp


def fold(x):
    return min(x % 1, (-x) % 1)


def discrepancy(xs, ys):
    assert len(xs) == len(ys)
    return max(abs(x - y) for x, y in zip(sorted(xs), sorted(ys)))


# Units of 10^-6 turns. Synthetic shifts made deliberately large relative
# to a mesh gap; each class moves two points, in disjoint intervals.
a = F(23, 100)
unit = F(1, 10**6)
left, right, fill, intervals = [], [], [], []
for p in range(100):
    for i, j in [(-24, -14), (-12, -3)]:
        s, t = [fold(p * a + h * unit) for h in (i, j)]
        intervals.append(sorted([s, t]))
        left.append(s)
        right.append(t)
    for h in list(range(0, 26, 2)) + [6, 14, 14, 24]:
        fill.append(fold(-p * a + h * unit))
intervals.sort()
assert all(y < z for (_, y), (z, _) in zip(intervals, intervals[1:]))
assert discrepancy(left + fill, right + fill) == 2 * unit
assert discrepancy(left, right) == 10 * unit
# Omit one background class, including the two self-opposite boundaries.
for residue in range(100):
    sparse = [x for j, x in enumerate(fill) if j // (len(fill) // 100) != residue]
    assert discrepancy(left + sparse, right + sparse) > 2 * unit
print(len(intervals), "disjoint folded movements,", len(fill), "common copies")
print("max cost 2 units versus 10 unfilled; 100 single-class omissions detected")


def add(X, Y, s=1):
    Z = X.copy()
    for x in Y:
        Z[x] += s * Y[x]
    return Z


def D(X, a):
    return add(X, Counter({(x + a) % 1: v for x, v in X.items()}), -1)


def delta(x):
    return Counter([x % 1])


def arc(s, t):
    return add(delta(t), delta(s), -1)


def decompose(m, a, c, u):
    def e(p):
        return -c / p + u / p**3

    def y(p):
        return p * a + e(p)

    indices = [p for p in range(-m, m + 1) if abs(p) >= 2]
    X = Counter(y(p) % 1 for p in indices)
    E = arc(y(m) + a, y(-m))
    L = arc(y(-2) + a, y(2))
    for p in indices:
        if p in (-m, 2):
            continue
        assert e(p) > e(p - 1)
        L = add(L, arc(y(p - 1) + a, y(p)))
    assert D(X, a) == add(L, E)
    return X, L, E


n = 0
for m in (2, 3, 4, 17, 101):
    for alpha, beta in [(a, a), (a, F(233, 1000)), (F(1, 4), F(1, 4))]:
        X, A, U = decompose(m, alpha, F(7, 50), F(1, 200))
        Y, B, V = decompose(m, beta, F(7, 50), F(1, 250))
        lhs = D(D(add(X, Y, -1), alpha), beta)
        rhs = add(D(add(A, U), beta), D(add(B, V), alpha), -1)
        assert lhs == rhs and lhs != add(rhs, D(V, alpha))
        n += 1
print(n, "finite two-difference identities, all dropped-endpoint controls detected")

p, q, h, ell, c, d, k, w = sp.symbols("p q h ell c d k w")
R = h * p - ell * q
assert (
    sp.cancel(
        ell * p * q * (w - c / p + d / q)
        - (h * w * p**2 + (-R * w - c * h + d * ell) * p + c * R)
    )
    == 0
)
assert sp.cancel((w - c / p + c / (p - k)) * p * (p - k) - w * p * (p - k) - c * k) == 0
assert (
    sp.cancel((w - c / (p + ell) + c / p) * p * (p + ell) - w * p * (p + ell) - c * ell)
    == 0
)
print("three symbolic signed polynomial identities: OK")

# First allowed N and the preceding integer, including non-integral 3/L.
for C in (F(1, 100000), F(127, 321), F(6, 5), F(3)):
    L = min(F(1, 10000), C / 12000)
    M = ceil(3 / L)
    n0 = isqrt(M**5 - 1) + 1
    assert (n0 - 1) ** 2 < M**5 <= n0**2 < (M + 1) ** 5 and n0 * L > 100
    j = isqrt(n0 * L.denominator // (16 * L.numerator))
    j += 16 * L * j * j < n0
    for residue in range(100):
        lo = j + (residue - j) % 100
        hi = n0 + 1 - (n0 + 1 - residue) % 100
        assert M < lo < hi and 1 <= 16 * L * lo**2 / n0 < 2
        assert L * hi / n0 - F(1, 2 * hi) > L / 2
    assert 2 * F(22, 7) * (900 + F(1, 1000)) * L < C / 2
    print("threshold: C =", C, "M =", M, "first N =", n0)
