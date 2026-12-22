"""Exact binary hit counts by a fixed stencil, with a finite-size comparison."""
from collections import defaultdict
from math import exp, erfc, pi, sqrt


class Poly(dict):
    """Sparse integer bivariate polynomial, key = (u degree, v degree)."""
    def __add__(self, other):
        out = defaultdict(int, self)
        for k, v in other.items():
            out[k] += v
        return Poly({k: v for k, v in out.items() if v})

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        out = defaultdict(int)
        for (i, j), a in self.items():
            for (k, l), b in other.items():
                out[i+k, j+l] += a*b
        return Poly({k: v for k, v in out.items() if v})


def stencil():
    one, u, v = (Poly({k: 1}) for k in [(0, 0), (1, 0), (0, 1)])
    a = (one-u)*(one-v) - (u+u)*v*v
    b = u*v*v*(one-v)*(u+u-one)
    c = u*(one+v)
    d = -u*(one-v)*(u+u-one)
    h = one-(u+u)*(u+u)*v*v
    return (one-u-u)*(h*a*a-b*b), h*a*c-b*d, a*d-b*c


def hit_rows(m_max, n_max):
    """Yield the integers H[m,0:n_max+1] for m from 0 through m_max."""
    q, p, r = stencil()
    constant = q.pop((0, 0))
    assert constant == 1
    depth = 1 + max(i for i, j in q)
    width = 1 + n_max
    rows = [[0]*width for _ in range(depth)]
    roots = [1]  # sqrt(1-4z) = 1 - 2z - 2z² - 4z³ - ...
    for j in range(1, min(m_max, n_max)//2 + 1):
        roots.append(roots[-1]*(4*j-6)//j)
    for m in range(m_max+1):
        row = rows[m % depth] = [0]*width
        for (i, j), h in p.items():
            if i == m and j < width:
                row[j] += h
        for (i, j), h in r.items():
            delta = m-i
            if 0 <= delta and delta % 2 == 0 and j+delta < width:
                row[j+delta] += h*roots[delta//2]
        terms = [(rows[(m-i) % depth], j, -h) for (i, j), h in q.items() if i <= m]
        for n in range(width):
            row[n] += sum(h*prev[n-j] for prev, j, h in terms if j <= n)
        yield row


RHO = (4-1/sqrt(3))/6
SIGMA = sqrt((103-62/sqrt(3))/108)
OFFSET = (14-6/sqrt(3))/9
THIRD = (2443-1383/sqrt(3))/972


def compare(limit=512):
    from finite_check import exhaustive, series
    direct, literal = exhaustive(9), series(24)
    assert limit >= 24
    sizes = [n for n in (32, 64, 128, 256, 512, 1024, 2048) if n <= limit]
    errors = {n: [0.0]*4 for n in sizes}
    prev = None
    for m, row in enumerate(hit_rows(limit, limit)):
        if m <= 24:
            for n in range(25):
                assert row[n] == literal[m, n]
                if max(m, n) <= 9:
                    assert row[n] == direct[m, n]
        for n in sizes:
            if m > n:
                continue
            hits = row[n]
            first = hits - (2*prev[n] if m else 0)
            assert 0 <= first <= hits <= 1 << (n+m)
            probability = hits / (1 << (n+m))
            point = first / (1 << (n+m))
            z = (m-RHO*n)/(SIGMA*sqrt(n))
            w = z + 0.5/(SIGMA*sqrt(n))
            phi = lambda x: exp(-x*x/2)/sqrt(2*pi)
            cdf = lambda x: erfc(-x/sqrt(2))/2
            a = OFFSET/SIGMA
            b = THIRD/(6*SIGMA**3)
            corrected = cdf(w) + phi(w)*(b*(1-w*w)-a)/sqrt(n)
            mass = phi(z)/(SIGMA*sqrt(n))
            refined = mass*(1+(a*z+b*(z**3-3*z))/sqrt(n))
            diffs = (probability-cdf(z), probability-corrected, point-mass, point-refined)
            errors[n] = [max(old, abs(d)) for old, d in zip(errors[n], diffs)]
        prev = row
    print("N,max_cdf,max_cdf_corrected,max_mass,max_mass_corrected")
    for n in sizes:
        print(n, *(format(x, ".10g") for x in errors[n]), sep=",")


if __name__ == "__main__":
    import sys
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    compare(*map(int, sys.argv[1:]))
