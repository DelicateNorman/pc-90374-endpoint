"""Sample actual linear-profile mesh crossings with ball arithmetic, without listing N orders."""

from flint import arb, ctx

ctx.prec = 420
A = arb(16) / 9
b = (A - 1).sqrt()
pi = arb.pi()
L = arb(1) / 10000
M = 30000


def check(N, J):
    assert J**5 <= N**2 < (J + 1) ** 5
    slope = arb(23) / 100 + L / N
    H = (pi * slope - (arb(3) / 4).acos()) / (2 * b)
    B = (1 - 2 * H * (A - 2)) / b
    c = 1 / (2 * pi * B)
    assert abs(H) < arb("0.0004") and J > M + 99

    def correction(p):
        # w=sin(t).  Iterate only to propose a bracket. Test both sides
        # using the derivative of the original linear-profile turn.
        def turn_prime(w):
            return w * (1 - 2 * H * (A - 2 + 2 * w * w)) / (b * b + w * w).sqrt()

        w = 1 / (B * p)
        for _ in range(11):
            w = ((b * b + w * w).sqrt() / (p * (1 - 2 * H * (A - 2 + 2 * w * w)))).mid()
        eps = arb("1e-90")
        assert p * turn_prime(w - eps) < 1 < p * turn_prime(w + eps)
        W = arb(w, eps)
        assert 0 < W < arb("0.7")
        t = W.asin()
        X = 1 - W * W
        T = (X.sqrt() / A.sqrt()).acos() + 2 * H * (X * (A - X)).sqrt()
        e = (p * (T - pi * slope) - t) / pi
        assert -arb(1) / 2 < p * e < -arb(1) / 8
        return e

    def v(p):
        return L * p / N + correction(p)

    def bracket(p, target):
        # Use only the leading term to *guess* a location.
        start = N * (target + (target * target + 4 * L * c / N).sqrt()) / (2 * L)
        idx = int(((start + p) / 100).mid().floor().unique_fmpz())
        q = 100 * idx - p
        # The derivative test and the following strict inequalities certify it.
        assert J < q < q + 100 <= N + 1 and (p + q) % 100 == 0
        assert 16 * L * q * q >= N
        lo, hi = v(q), v(q + 100)
        assert lo < target < hi
        assert hi - lo < 900 * L / N
        return (hi - lo) * N / L

    ratios = []
    for p in range(M, M + 100):
        target = -v(p)
        assert 0 < target < L / 4 and p <= J
        ratios.extend([bracket(p, arb(0)), bracket(p, target)])
    # In particular, 0 and 50 each pair with themselves.
    print("N =", N, "J =", J, len(ratios), "certified brackets; all 100 classes")
    print(
        "sampled N*gap/L, min and max (rounded):",
        min(map(float, ratios)),
        max(map(float, ratios)),
    )


check(10**15, 10**6)
check(10**20, 10**8)
