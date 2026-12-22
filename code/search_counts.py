"""Regenerate paired initial state counts for Table 1 (no timing)."""

import csv
from pathlib import Path
from random import Random
from statistics import mean, stdev

from intervals import intervals
from slack import separator


def count(v, u):
    """Measure interval sizes and count layers from the exact directed distance."""
    d = separator(v, u)
    _, area = intervals(v, u)
    assert (d is None) == (area == 0)
    if d is None:
        return 0, 0, 0
    # The binary shortest absent length is the number of complete arches plus one.
    h, start = 1, 0
    for i, c in enumerate(u):
        if c != u[start]:
            h += 1
            start = i + 1
    assert d >= h
    width = len(u) + 1
    layers = width * (1 + d - h)
    adaptive = layers if layers <= area else area + width * (area // width)
    return layers, area, adaptive


def main():
    rng = Random(20261213)
    path = Path(__file__).resolve().parents[1] / "data" / "search-counts.csv"
    output = []
    for n in (1024, 4096, 16384):
        for m in (n // 2, 535 * n // 1000, 57044 * n // 100000):
            rows = []
            for t in range(128):
                v = format(rng.getrandbits(m), f"0{m}b")
                u = format(rng.getrandbits(n), f"0{n}b")
                rows.append(count(v, u))
                output.append([n, m, t, *rows[-1]])
            cols = [*zip(*rows), [w - l for l, h, w in rows]]
            print(n, m, "  ".join(f"{mean(c):.1f} ({stdev(c)/len(c)**.5:.1f})"
                                  for c in cols), flush=True)
    header = ["N", "m", "replicate", "layers", "intervals", "adaptive"]
    if path.exists():
        with path.open(newline="") as f:
            saved = csv.reader(f)
            assert next(saved) == header
            assert output == [list(map(int, r)) for r in saved]
        print(len(output), "rows agree with the archive.")
    else:
        with path.open("x", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(output)


if __name__ == "__main__":
    main()
