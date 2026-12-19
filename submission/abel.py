"""Exact homogeneous-prefix model for (3), plus constants on the full prior."""

from sympy import Rational as Q, symbols, Poly, diff, expand, prod, binomial, integrate
from flint import arb, ctx

x, s, v = symbols("x s v")
A = Q(16, 9)
orders = range(2, 8)
nodes = [1] + [1 - (A - 1) / (p * p - 1) for p in orders]
P = prod((x - u) ** 2 for u in nodes)
D = 2 * len(nodes)
assert min(nodes) > Q(1, 2)
# Beta(j+1/2,3/2)/pi = Catalan(j)/(2*4^j)
moments = [binomial(2 * j, j) / (2 * (j + 1) * 4**j) for j in range(D + 1)]
W = Poly(P.subs(x, s + (A - s) * v), v)
G = expand((s - A) * sum(b * W.nth(j) for j, b in enumerate(moments)))
# Forward check by ordinary monomial integration, with no beta weights.
F = 2 * integrate(expand(diff(G, s).subs(s, x + (A - x) * v**2)), (v, 0, 1))
assert G.subs(s, A) == 0 and expand(F - P) == 0
assert -G.subs(s, 0) > Q(1, 12 * 4**D)
# Disk about 1: use the actual Taylor coefficients as a separate bound.
terms = Poly(diff(G, s).subs(s, s + 1), s).terms()
bound = sum(abs(t) * 2**j for (j,), t in terms)
assert 2 * bound < (D + 1) * 3**D
for u in nodes:
    assert F.subs(x, u) == diff(F, x).subs(x, u) == 0
    single = expand(P / (x - u) ** 2) * (x - u)
    assert single.subs(x, u) == 0 and diff(single, x).subs(x, u) != 0
    assert (P / (x - u) ** 2).subs(x, u) != 0
print("degree", D, "exact prefix orders", list(orders), "and grazing: round-trip OK")
print("center -G(0) =", -G.subs(s, 0))
print("actual Taylor majorant / allowed bound:", float(2 * bound / ((D + 1) * 3**D)))
print(len(nodes), "single-root and", len(nodes), "missing-root controls detected")

ctx.prec = 130
a = arb(16) / 9
b = (a - 1).sqrt()
pi = arb.pi()
angle = (arb(3) / 4).acos()
assert 0.7227 < angle < 0.7228 and 3.14159 < pi < 3.14160
for slope in (arb("0.23"), arb("0.2301")):
    H = (slope * pi - angle) / (2 * b)
    assert abs(H) < 0.0004
    print("boundary H:", H)

r1 = 1 / (2 * b)
r2 = 1 / b + 1 / (4 * b**3)
assert r1 < 0.57 and r2 < 1.51
k = arb(4) / 3
u = arb("0.002")
m1 = (k + r1) * u + k * u
m2 = (k + 2 * r1 + r2) * u + 2 * (k + r1) * u + 4 * k * u
t = arb(1) / 2
low = (a - 1) * t.sqrt() / ((a - t) * (a - t).sqrt()) - m2
high = 1 / b + m2
assert m1 < 0.007 and m2 < 0.03 and 0.34 < low < high < 1.2
assert (t / (a - t)).sqrt() - m1 > 0.61
assert (1 / b + m2) / (1 / b - m2) < 1.1
assert 1 / (2 * pi * high) > arb(1) / 8 and 1 / (2 * pi * low) < t
assert 108 / pi < 40 and 1800 * pi / 12000 < t
print("turn curvature bounds:", low, high)
print("scaled envelope derivative bounds:", 1 / (2 * pi * high), 1 / (2 * pi * low))
print("main sorted-error fraction at most", 1800 * pi / 12000)
