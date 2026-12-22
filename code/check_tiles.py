"""Exhaustive language comparison and deterministic stress cases for tiles.py."""
from collections import Counter
from functools import lru_cache
from itertools import product
from random import Random
from tiles import Solver, lookup


@lru_cache(maxsize=None)
def language(x):
    out = {""}
    for a in x:
        out |= {w + a for w in out}
    return out


def reference(x, y):
    """Independent check using explicit last occurrences, uncompressed."""
    M = min(len(x), len(y) + 1) + 1
    row = [M] * (len(y) + 1)
    for a in x:
        new = [1]
        last = -1
        for j, b in enumerate(y):
            if b == a:
                last = j
            new.append(min(row[j+1], row[last] + 1 if last >= 0 else 1))
        row = new
    return row


def check(solver, x, y, brute):
    M = min(len(x), len(y) + 1) + 1
    if brute:
        wanted = [min(map(len, language(x) - language(y[:j])), default=M)
                  for j in range(len(y)+1)]
    else:
        wanted = reference(x, y)
    got = solver.profile(x, y)
    assert got == wanted, (x, y, solver.B, got, wanted)
    path = solver.solve(x, y)
    if wanted[-1] == M:
        assert path is None
        return
    assert path and len(path) == wanted[-1] and path == sorted(set(path))
    assert 1 <= path[0] and path[-1] <= len(x)
    target = iter(y)
    assert not all(x[p-1] in target for p in path), (x, y, path)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    total = Counter()
    for alphabet, limit in [("01", 7), ("012", 4)]:
        words = ["".join(w) for i in range(limit+1) for w in product(alphabet, repeat=i)]
        solvers = [Solver(b, alphabet) for b in (2, 4, 8)]
        for t, (x, y) in enumerate(product(words, repeat=2)):
            check(solvers[t % len(solvers)], x, y, True)
        print(alphabet, "exhaustive pairs", len(words)**2, flush=True)
        for solver in solvers:
            total.update(solver.stats)
    R = Random(20261213)
    count = 0
    for alphabet in ("01", "012"):
        for B in (1, 2, 4, 8, 16):
            solver = Solver(B, alphabet)
            cases = [("0"*r+"1", "0"*(r-1)+"1") for r in (7, 19, 53, 127)]
            cases += [("0"*10000+"1", "0"*3), ("01"*2, "0"*10000+"11"),
                      ("1"*41, "1"*40), ("01"*50, "10"*50),
                      ("0"*99+"1", "0"*99+"1"), ("100"*63, "0"*32+"1"*89)]
            for _ in range(30):
                cases.append(tuple("".join(R.choices(alphabet, k=R.randrange(1, 97)))
                                   for i in range(2)))
            for x, y in cases:
                check(solver, x, y, False)
            count += len(cases)
            total.update(solver.stats)
    print("additional cases", count)
    print(dict(sorted(total.items())))
    print("local table", lookup.cache_info())
    assert total["squares"] == total["input_split"] + total["output_split"] + total["accepted"]
    for k in ("input_split", "output_split", "clipped_accepted", "interior", "exterior"):
        assert total[k] > 0


if __name__ == "__main__":
    main()
