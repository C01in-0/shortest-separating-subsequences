"""Check the exact finite-target law by enumerating all small word pairs."""

from collections import Counter
from itertools import product
from math import comb


def series(limit):
    """Coefficients count hits by source length, including all later prefixes.

    Substitute x=2u and y=2v in the bivariate probability generating
    function, then divide by 1-2u to count all source extensions.
    Eliminating Psi_1 using C=(1-bz/(1-z)) Psi_infty gives

        u(1+v-Z) / ((1-2u)((1-u)(1-v)-2uv^2+uv^2 Z)),

    where Z=(1-v)(2u-1) sum_{j>=0} binom(2j,j) (uv)^(2j).
    """
    numerator = Counter({(1, 0): 1, (1, 1): 1})
    base = Counter({(0, 0): 1, (0, 1): -1, (1, 0): -1,
                    (1, 1): 1, (1, 2): -2})
    for j in range(limit//2+1):
        for a, b, multiplier in [(0, 0, -1), (1, 0, 2),
                                 (0, 1, 1), (1, 1, -2)]:
            i, k = 2*j + a + 1, 2*j + b
            value = multiplier * comb(2*j, j)
            numerator[i, k] -= value
            base[i, k+2] += value
    denominator = base.copy()
    for (i, k), value in base.items():
        denominator[i+1, k] -= 2*value
    assert denominator.pop((0, 0)) == 1
    hits = {}
    for m in range(limit+1):
        for n in range(limit+1):
            hits[m, n] = numerator[m, n] - sum(
                weight * hits[m-i, n-k] for (i, k), weight in denominator.items()
                if i <= m and k <= n)
    return hits


def exhaustive(limit):
    """Use the definition of a shortest absent subsequence, without arches."""
    words = [[''.join(bits) for bits in product('01', repeat=k)]
             for k in range(limit+2)]
    subseqs = {'': {''}}
    for k in range(1, limit+1):
        for w in words[k]:
            old = subseqs[w[:-1]]
            subseqs[w] = old | {s + w[-1] for s in old}
    shortest = {}
    for target, present in subseqs.items():
        for candidates in words[1:]:
            absent = set(candidates) - present
            if absent:
                shortest[target] = absent
                break
    return {(m, n): sum(not subseqs[source].isdisjoint(shortest[target])
                        for source in words[m] for target in words[n])
            for m in range(limit+1) for n in range(limit+1)}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    limit = 9
    counts = series(limit)
    direct = exhaustive(limit)
    for pair, value in direct.items():
        assert value == counts[pair], (pair, value, counts[pair])
    print(f'{len(direct)} coefficient checks passed on '
          f'{(2**(limit+1)-1)**2:,} binary word pairs.')
