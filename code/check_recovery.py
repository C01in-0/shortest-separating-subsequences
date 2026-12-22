"""Check the checkpoint and midpoint paths of Section 2 against a full table."""

from collections import Counter
from itertools import product
from math import comb
from random import Random
import sys

from intervals import interval_witness, intervals


def full_table(v, u):
    """Keep all states, including failure, without pruning or checkpoints."""
    m, n = len(v), len(u)
    # Explicit occurrence lists permit arbitrary sets of letters at a position.
    positions = {c: [j for j, group in enumerate(u, 1) if c in group] + [n + 1]
                 for c in set(v)}
    table = [[0] + [m + 1] * (n + 1)]
    for c in v:
        prev = table[-1]
        row = prev.copy()
        occ = iter(positions[c])
        dest = next(occ)
        for j in range(n + 1):
            if j == dest:
                dest = next(occ)
            row[dest] = min(row[dest], prev[j] + 1)
        table.append(row)
    return table


def audit(v, u, counts):
    m, n = len(v), len(u)
    table = full_table(v, u)
    blocks, splits = [], []

    def record(frame, event, value):
        if event != "return":
            return
        name = frame.f_code.co_name
        if name in ("recover", "midpoint"):
            args = frame.f_locals
            box = tuple(args[k] for k in ("a", "b", "x", "y"))
            if name == "recover":
                blocks.append(box)
            else:
                splits.append((*box, args["mid"], value))

    previous = sys.getprofile()
    try:
        sys.setprofile(record)
        answer = interval_witness(v, u)
    finally:
        sys.setprofile(previous)

    bounds, area = intervals(v, u)
    counts["pairs"] += 1
    if table[m][n + 1] > m:
        assert answer is None and not area and not blocks and not splits
        counts["containment"] += 1
        return bounds

    word, indices = answer
    assert len(word) == len(indices) == table[m][n + 1]
    assert indices == sorted(set(indices)) and 1 <= indices[0] <= indices[-1] <= m
    assert word == "".join(v[i - 1] for i in indices)

    # Replay the chosen positions and compare each prefix to its full-table optimum.
    path = [0]
    j = paid = 0
    for i, c in enumerate(v, 1):
        if paid < len(indices) and indices[paid] == i:
            assert j <= n
            while j < n and c not in u[j]:
                j += 1
            j += 1
            paid += 1
        assert table[i][j] == paid
        assert j == n + 1 or bounds[i][0] <= j < bounds[i][1]
        path.append(j)
    assert j == n + 1
    for a, b, x, y in blocks:
        assert (path[a], path[b]) == (x, y)
        assert x <= y and 0 <= a < b <= m
        counts["equal endpoints"] += (x == y)
        counts["starts at failure"] += (x == n + 1)
    assert Counter(box for box in blocks if box[2] < box[3] and box[1] - box[0] > 1) == (
        Counter(s[:4] for s in splits))
    work = 0
    for a, b, x, y, mid, z in splits:
        assert mid == (a + b) // 2 and path[mid] == z
        work += (b - a) * (y - x)
        counts["one-column advance"] += (y == x + 1)
    spacing = 1 + area // (m + n + 1)
    assert work <= 3 * spacing * (n + 1)
    counts["midpoint calls"] += len(splits)
    counts["midpoint cells"] += work
    counts["max block height"] = max(counts["max block height"],
                                     max(b - a for a, b, _, _ in blocks))
    return bounds


def words(size):
    return ["".join(w) for w in product("01", repeat=size)]


def columns(counts):
    """Check the distribution at every column, including column zero."""
    for n in range(8):
        targets = words(n)
        for m in range(8):
            for v in words(m):
                hist = [Counter() for _ in range(n + 1)]
                for u in targets:
                    bounds = audit(v, u, counts)
                    for j in range(n + 1):
                        hist[j][sum(lo <= j < end for lo, end in bounds)] += 1
                for j in range(n + 1):
                    shift = int(j > 0)
                    size = n - shift
                    expected = Counter()
                    for hits in range(size + 1):
                        expected[max(0, m - shift - hits)] += (1 << shift) * comb(size, hits)
                    assert hist[j] == expected
                    counts["column laws"] += 1


def main():
    counts = Counter()
    columns(counts)
    print("Binary words through length 7", dict(counts))
    counts.clear()
    rng = Random(320166)
    for n in (0, 1, 2, 7, 16, 63, 128, 257):
        for m in (0, 1, n // 2, n, n + 1, 2 * n + 3):
            for _ in range(4):
                v = "".join(rng.choices("01", k=m))
                u = rng.choices(["0", "1", "01"], k=n)
                audit(v, u, counts)
        for v, u in [("0" * (n + 1), "0" * n), ("0" * n, "1" * n),
                     ("01" * (n + 2), ["01"] * n)]:
            audit(v, u, counts)
    print("Longer, boundary and set-valued cases", dict(counts))


if __name__ == "__main__":
    main()
