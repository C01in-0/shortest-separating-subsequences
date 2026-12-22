"""Count actual layer and interval visits for Theorems 1 to 3."""

from inspect import getsourcelines
from itertools import product
from math import comb
from random import Random

from intervals import _solve, adaptive_witness, interval_witness
import sys

from witness import shortest_witness


def subsequences(word):
    found = {""}
    for c in word:
        found |= {z + c for z in found}
    return found


def main():
    # The line below is reached once per target state, before the reachability test.
    lines, start = getsourcelines(shortest_witness)
    visit, = [start + i for i, line in enumerate(lines)
              if line.strip() == "end, tag = row[j - a]"]
    filename = shortest_witness.__code__.co_filename
    counts = [0, 0]

    def trace(frame, event, arg):
        if event == "line" and frame.f_lineno == visit:
            counts[0 if frame.f_locals["cost"] is None else 1] += 1
        return trace

    def enter(frame, event, arg):
        if frame.f_code.co_name == "scan" and frame.f_code.co_filename == filename:
            return trace
        return None

    words = [["".join(bits) for bits in product("01", repeat=k)] for k in range(8)]
    language = {v: subsequences(v) for layer in words for v in layer}
    pairs = failures = visits = 0
    previous = sys.gettrace()
    try:
        sys.settrace(enter)
        for n, targets in enumerate(words):
            for m, sources in enumerate(words):
                finite = 0
                for u in targets:
                    h = next(k for k in range(1, n + 2)
                             if sum(len(z) == k for z in language[u]) < 2**k)
                    for v in sources:
                        pairs += 1
                        diff = language[v] - language[u]
                        counts[:] = [0, 0]
                        answer = shortest_witness(v, u)
                        first, recovery = counts
                        if not diff:
                            assert answer is None and first == recovery == 0
                            continue
                        finite += 1
                        d = min(map(len, diff))
                        assert answer[0] in diff and len(answer[0]) == d
                        assert first == (n + 1) * (1 + d - h)
                        assert first <= recovery <= 3 * first
                        visits += first
                expected = 2**m * sum(comb(n, j) for j in range(min(m, n + 1)))
                assert finite == expected
                failures += finite
    finally:
        sys.settrace(previous)
    print(f"{pairs} pairs, {failures} noncontainments, {visits} initial state visits")


def compare_scans():
    # The branch for an empty layer budget is tested even if a witness exists.
    def location(f, stmt):
        lines, start = getsourcelines(f)
        line, = [start + i for i, x in enumerate(lines) if x.strip() == stmt]
        return line

    layer = location(shortest_witness, "end, tag = row[j - a]")
    interval = location(_solve, "cell = row[j - bounds[i][0]]")

    def trace(frame, event, arg):
        if event == "line":
            if frame.f_code.co_name == "scan" and frame.f_lineno == layer:
                if frame.f_locals["cost"] is None:
                    visits[0] += 1
            elif frame.f_code.co_name == "_solve" and frame.f_lineno == interval:
                visits[1] += 1
        return trace

    def enter(frame, event, arg):
        if frame.f_code.co_name in ("scan", "_solve"):
            return trace
        return None

    def fits(v, u):
        groups = iter(u)
        return all(any(c in t for t in groups) for c in v)

    def full_grid(v, u):
        # Minimum length on all suffix pairs. len(v)+1 denotes infinity.
        row = [len(v) + 1] * (len(u) + 1)
        for c in reversed(v):
            old = row[:]
            keep = 1
            for j in range(len(u), -1, -1):
                row[j] = min(old[j], keep)
                if j and c in u[j - 1]:
                    keep = 1 + old[j]
        return row[0] if row[0] <= len(v) else None

    rng = Random(238913)
    previous = sys.gettrace()
    for _ in range(320):
        n, m = rng.randrange(60), rng.randrange(70)
        v = "".join(rng.choices("01", k=m))
        u = rng.choices(["0", "1", "01"], k=n)
        d = full_grid(v, u)
        h, seen = 1, set()
        for group in u:
            seen.update(group)
            if len(seen) == 2:
                seen.clear()
                h += 1
        area = sum(1 for i in range(m) for j in range(n + 1)
                   if (not j or not fits(v[:i], u[:j-1])) and not fits(v[i:], u[j:]))
        layers = 0 if d is None else (n + 1) * (1 + d - h)
        for f in (interval_witness, adaptive_witness):
            visits = [0, 0]
            try:
                sys.settrace(enter)
                result = f(v, u)
            finally:
                sys.settrace(previous)
            assert d == (len(result[0]) if result is not None else None)
            budget = 0 if f is interval_witness else area // (n + 1) * (n + 1)
            assert visits == [min(layers, budget), area if layers > budget else 0]
    print("Interval and adaptive trace counts agree on 320 set-valued targets.")


if __name__ == "__main__":
    main()
    compare_scans()
