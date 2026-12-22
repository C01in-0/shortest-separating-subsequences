"""Check the bridge generating function by three finite calculations.

Run with no arguments, or give the path to variance-output.txt to compare
all conditional moments with the independent prefix-set enumeration.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import re
import sys


def coefficients(n):
    """First and second raw moments of the wait for k short outputs.

    Set y^2=2z in twice the short-arch generating function. The result is
    sum_k z^k psi_k(x), where psi_k is conditional on exactly k short arches.
    Clearing the denominator gives
       (2-x) psi_k = x psi_{k-1}
          - (x-1) sum_{i<k} c_i x^(2i+1) psi_{k-1-i},
    with c_i from (4-2zx^2)^(-1/2). Apply x d/dx once and twice at x=1.
    """
    c = [Q(comb(2*i, i), 2**(3*i+1)) for i in range(n)]
    first, second = [Q(0)], [Q(0)]
    for k in range(1, n+1):
        first.append(first[-1] + 2 - sum(c[:k]))
        loss = sum(c[i] * (4*i + 3 + 2*first[k-1-i]) for i in range(k))
        second.append(second[-1] + 2 + 2*(first[k-1] + first[k]) - loss)
    return list(zip(first, second))


def lag_moments(n):
    """Propagate mass and its weighted moments through the lag transitions."""
    infinite = None
    law = {infinite: (Q(1), Q(0), Q(0))}
    result = []
    for k in range(n+1):
        assert sum(row[0] for row in law.values()) == 1
        result.append(tuple(sum(row[i] for row in law.values()) for i in (1, 2)))
        if k == n:
            break
        nxt = {}

        def add(lag, probability, wait, square):
            a, b, c = nxt.get(lag, (0, 0, 0))
            nxt[lag] = (
                a + probability*mass,
                b + probability*(mean + wait*mass),
                c + probability*(second + 2*wait*mean + square*mass),
            )

        for d, (mass, mean, second) in law.items():
            add(1, Q(1, 2), 1, 1)
            if d is infinite:
                add(infinite, Q(1, 2), 2, 6)
            else:
                for g in range(1, d+1):
                    add(d-g+2, Q(1, 2**(g+1)), g, g*g)
                add(1, Q(1, 2**(d+1)), d+1, (d+1)**2)
        law = nxt
    return result


def explicit_moments(n):
    """List the legal words and match them all against each source bit."""
    @lru_cache(maxsize=None)
    def wait(words):
        if '' in words:
            return Q(0), Q(0)
        changes = []
        for bit in '01':
            tails = frozenset(w[1:] if w[0] == bit else w for w in words)
            if tails != words:
                changes.append(wait(tails))
        count = len(changes)
        mean = (Q(2) + sum(u for u, v in changes))/count
        second = (4*mean - 2 + sum(v for u, v in changes))/count
        return mean, second

    result = []
    for k in range(n+1):
        first = second = Q(0)
        for labels in product('01', repeat=k):
            words = {'0'}
            for a in labels:
                words = {w + c for w in words for c in (a, w[-1])}
            u, v = wait(frozenset(w[1:] for w in words))
            first += u
            second += v
        result.append((first / 2**k, second / 2**k))
    return result


def check_transcript(path, moments):
    text = Path(path).read_text(encoding='utf-8-sig')
    rows = re.findall(r'k=\s*(\d+)\s+E\[U\|k\]=([0-9/]+)\s+E\[U\^2\|k\]=([0-9/]+)', text)
    assert [(int(i), (Q(u), Q(v))) for i, u, v in rows] == list(enumerate(moments))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    moments = coefficients(14)
    assert moments == lag_moments(14)
    assert moments[:9] == explicit_moments(8)
    print('Exact agreement: series and lag chain through k=14, explicit languages through k=8.')
    if len(sys.argv) == 2:
        check_transcript(sys.argv[1], moments)
        print('All 30 conditional moments agree with the prefix-set transcript.')
