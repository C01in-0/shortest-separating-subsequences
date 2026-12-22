"""Rational upper Laplace transforms for the cost of a binary reset bridge."""

from fractions import Fraction as Q
from functools import cache
from math import log


@cache
def pre_pgf(k, mask, z):
    stop = 1 << k
    full = 2 * stop - 2
    zero = mask << 1
    one = full ^ zero

    @cache
    def run(x, y):
        if (x | y) & stop:
            return Q(1)
        shift = (x | y) << 1
        nx = x | (shift & zero) | ((x << 1) & full)
        ny = y | (shift & one) | ((y << 1) & full)
        loops = int(nx == x) + int(ny == y)
        total = Q(0)
        if nx != x:
            total += run(nx, y)
        if ny != y:
            total += run(x, ny)
        return z * total / (2 - loops * z)

    value = run(1, 0)
    run.cache_clear()
    return value


@cache
def upper_laplace(z, cutoff=10):
    final_pgf = z / (2 - z)
    result = Q(0)
    for k in range(cutoff + 1):
        average = sum(pre_pgf(k, mask, z) for mask in range(1 << k)) / (1 << k)
        result += average * final_pgf / (1 << (k + 1))
    return result + (z / 2) ** (cutoff + 2) / (1 - z / 2)


def log_bounds(x, terms=32):
    """Enclose log(x) by exact rational atanh series after factor-two reduction."""
    def log_near_one(value):
        a = (value - 1) / (value + 1)
        assert 0 <= a <= Q(1, 3)
        lo = 2 * sum(a ** (2 * i + 1) / (2 * i + 1) for i in range(terms))
        hi = lo + 2 * a ** (2 * terms + 1) / ((2 * terms + 1) * (1 - a * a))
        return lo, hi

    power = 0
    while x < 1:
        x *= 2
        power -= 1
    while x >= 2:
        x /= 2
        power += 1
    lo, hi = log_near_one(x)
    lo2, hi2 = log_near_one(Q(2))
    return lo + power * (lo2 if power >= 0 else hi2), hi + power * (hi2 if power >= 0 else lo2)


BRIDGE_DENSITY = Q(1, 6) - Q(1, 10**6)


def exact_negative(alpha, delta, z):
    g = upper_laplace(z)
    # Ceiling before taking logs keeps all five verifications small.
    scale = 10 ** 14
    g_rounded_up = Q((g.numerator * scale + g.denominator - 1) // g.denominator, scale)
    v = BRIDGE_DENSITY
    # At most delta*N edge starts; each edge removes at most two bridges.
    return (-alpha * log_bounds(z)[0] + (v - 2 * delta) * log_bounds(g_rounded_up)[1]
            + delta * log_bounds(3 * v / delta)[1])


CERTIFICATES = [
    (Q(51, 100), Q(215, 10**6), Q(942, 1000)),
    (Q(52, 100), Q(141, 10**6), Q(954, 1000)),
    (Q(107, 200), Q(62, 10**6), Q(970, 1000)),
    (Q(54, 100), Q(44, 10**6), Q(974, 1000)),
    (Q(56, 100), Q(3, 10**6), Q(994, 1000)),
]


if __name__ == "__main__":
    # Fixed rational certificates. For each, D(alpha) >= 1/3 + delta.
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--explore", action="store_true")
    args = parser.parse_args()
    if args.explore:
        for a in [.51, .52, .535, .54, .56]:
            best = (0, None)
            for j in range(910, 1000, 2):
                z = Q(j, 1000)
                g = upper_laplace(z)
                lo, hi = 0.0, .0005
                for _ in range(30):
                    d = (lo + hi) / 2
                    v = float(BRIDGE_DENSITY)
                    rate = -a * log(z) + (v - 2 * d) * log(g) + d * log(3 * v / d)
                    if rate < 0:
                        lo = d
                    else:
                        hi = d
                if lo > best[0]:
                    best = lo, j
            print(a, best, flush=True)
    else:
        for alpha, delta, z in CERTIFICATES:
            bound = exact_negative(alpha, delta, z)
            assert bound < 0
            print(f"alpha={alpha}, delta={delta}, z={z}, "
                  f"certified rate coefficient <= {float(bound):.9g}")
