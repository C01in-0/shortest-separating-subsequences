"""Reproduce the interval counts and test all three witness routines (Section 2)."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod
from random import Random

from intervals import adaptive_witness, checkpoints, interval_witness, intervals
from witness import BUDGET_REACHED, shortest_witness


def language(groups):
    strings = {""}
    for group in groups:
        strings |= {s + c for s in strings for c in group}
    return strings


def check_witness(v, result, candidates):
    if not candidates:
        assert result is None
        return
    w, indices = result
    assert w in candidates and len(w) == min(map(len, candidates))
    assert indices and 1 <= indices[0] and indices[-1] <= len(v)
    assert all(i < j for i, j in zip(indices, indices[1:]))
    assert w == "".join(v[i - 1] for i in indices)


def mean_area(m, n, q):
    """Exact expected area for equal hit probabilities 1/q, without simulation."""
    def loss(t, k):
        return Fraction(sum((t - a) * comb(k, a) * (q - 1)**(k - a)
                            for a in range(min(k + 1, t))), q**k)
    return loss(m, n) + (n * loss(m - 1, n - 1) if n else 0)


def check_pair(v, u, alphabet, source, target, h, counts):
    n, m = len(u), len(v)
    candidates = source - target
    bounds, area = intervals(v, u, alphabet)
    assert bool(area) == bool(candidates)
    cuts = checkpoints(bounds, area, n)
    assert sum(bounds[i][1] - bounds[i][0] for i in cuts[1:-1]) <= m + n + 1
    assert max(b - a for a, b in zip(cuts, cuts[1:])) <= 1 + area // (m + n + 1)
    for solver in (interval_witness, adaptive_witness, shortest_witness):
        check_witness(v, solver(v, u, alphabet), candidates)
    if candidates:
        d = min(map(len, candidates))
        limit = area // (n + 1)
        answer = shortest_witness(v, u, alphabet, max_layers=limit)
        assert (answer is BUDGET_REACHED) == (limit < 1 + d - h)
        if limit == 0:
            counts["direct"] += 1
        elif answer is BUDGET_REACHED:
            counts["switch"] += 1
        else:
            counts["layers"] += 1
            check_witness(v, answer, candidates)
    else:
        counts["contained"] += 1
    return area


def words(alphabet, k):
    return ["".join(c) for c in product(alphabet, repeat=k)]


def absent_length(target, q, n):
    sizes = Counter(map(len, target))
    return next(k for k in range(1, n + 2) if sizes[k] < q**k)


def ordinary(alphabet, bound):
    counts = Counter()
    q = len(alphabet)
    strings = [s for k in range(bound + 1) for s in words(alphabet, k)]
    langs = {s: language(s) for s in strings}
    for n in range(bound + 1):
        targets = words(alphabet, n)
        h = {u: absent_length(langs[u], q, n) for u in targets}
        expected = [mean_area(m, n, q) for m in range(bound + 1)]
        for v in strings:
            total = sum(check_pair(v, u, alphabet, langs[v], langs[u], h[u], counts)
                        for u in targets)
            assert Fraction(total, len(targets)) == expected[len(v)]
    print(alphabet, sum(counts.values()), dict(counts), flush=True)


def waiting(v, n, hit):
    """Distribution of min(S,n+1) by convolving geometric waiting times."""
    weights = Counter({0: Fraction(1)})
    for c in v:
        p = hit[c]
        out = Counter()
        for k, mass in weights.items():
            for j in range(k + 1, n + 1):
                out[j] += mass * p
                mass *= 1 - p
            out[n + 1] += mass
        weights = out
    return weights


def by_waits(v, n, hit):
    total = 0
    for i in range(len(v)):
        front, back = waiting(v[:i], n, hit), waiting(v[i:], n, hit)
        for x, px in front.items():
            for y, py in back.items():
                total += px * py * (max(0, min(x, n) + min(y, n) - n) + (y > n))
    return total


def classes():
    counts = Counter()
    weights = {"0": 1, "1": 2, "01": 3}
    hit = {c: Fraction(sum(w for g, w in weights.items() if c in g), 6)
           for c in "01"}
    for n in range(6):
        targets = list(product(weights, repeat=n))
        langs = {u: language(u) for u in targets}
        h = {u: absent_length(langs[u], 2, n) for u in targets}
        for v in (s for m in range(6) for s in words("01", m)):
            source = language(v)
            total = 0
            for u in targets:
                area = check_pair(v, u, "01", source, langs[u], h[u], counts)
                total += area * prod(weights[g] for g in u)
            assert Fraction(total, 6**n) == by_waits(v, n, hit)
    print("classes", sum(counts.values()), dict(counts), flush=True)


def longer():
    rng = Random(884219)
    for n in [3, 7, 32, 128, 513]:
        v = "0" * n
        u = "0" * (n - 1) + "1"
        assert intervals(v, u)[1] == n
        assert intervals(v, "1" * n)[1] == n*n
        assert adaptive_witness(v, u) == (v, list(range(1, n + 1)))
        assert adaptive_witness(v, "1" * n)[0] == "0"
    for _ in range(180):
        m, n = rng.randrange(2, 150), rng.randrange(2, 150)
        v = "".join(rng.choices("012", k=m))
        u = rng.choices(("0", "1", "2", "01", "012"), k=n)
        def length(w):
            if w is None:
                return None
            s, positions = w
            assert s == "".join(v[i - 1] for i in positions)
            assert all(a < b for a, b in zip(positions, positions[1:]))
            groups = iter(u)
            assert not all(any(c in group for group in groups) for c in s)
            return len(s)
        assert len({length(f(v, u, "012"))
                    for f in (shortest_witness, interval_witness, adaptive_witness)}) == 1
    print("Longer instances passed.")


if __name__ == "__main__":
    ordinary("0", 10)
    ordinary("01", 7)
    ordinary("abc", 4)
    classes()
    longer()
    for n in (256, 1024, 4096):
        h = mean_area(n // 2, n, 2)
        print(f"N={n}, E[area]={float(h):.3f}, E[area]/(m(N+1))={h*2/(n*(n+1))*100.:.3f}%")
