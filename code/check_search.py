"""Compare the complete search with explicit languages and an independent budget oracle."""
from collections import Counter
from itertools import product
from check_tiles import language
from separator import search


def embeds(w, y):
    stream = iter(y)
    return all(c in stream for c in w)


def smallest_missing_length(y, alphabet):
    k = 1
    while all("".join(z) in language(y) for z in product(alphabet, repeat=k)):
        k += 1
    return k


def test(alphabet, limit):
    words = ["".join(z) for r in range(limit + 1) for z in product(alphabet, repeat=r)]
    absent = {y: smallest_missing_length(y, alphabet) for y in words}
    counts = Counter()
    for x, y in product(words, repeat=2):
        diff = language(x) - language(y)
        distance = min(map(len, diff), default=None)
        m, n = len(x), len(y)
        # A state qualifies if the full prefix cannot finish earlier
        # and the full suffix cannot start later. Test by direct embeddings.
        area = sum((j == 0 or not embeds(x[:i], y[:j-1])) and
                   not embeds(x[i:], y[j:]) for i in range(m) for j in range(n+1))
        for b in (1, 2, 4, 8):
            branch, witness = search(x, y, alphabet, b)
            counts[branch] += 1
            if distance is None:
                assert not area and branch == "contained" and witness is None
                continue
            cap = (m*n + b*b - 1) // (b*b)
            cost = (n+1)*(1 + distance - absent[y])
            expected = ("layers" if cost <= min(area, cap) else
                        "intervals" if area <= cap else "tiles")
            assert area and branch == expected, (x, y, b, branch, expected)
            w, path = witness
            assert len(w) == distance and w in diff and path == sorted(set(path))
            assert path[0] >= 1 and path[-1] <= m
            assert w == "".join(x[i-1] for i in path)
    print(alphabet, len(words)**2, "pairs", dict(counts), flush=True)
    assert all(counts[k] for k in ("layers", "intervals", "tiles", "contained"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test("01", 7)
    test("012", 4)
