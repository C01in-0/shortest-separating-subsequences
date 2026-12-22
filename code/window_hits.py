"""Reproduce the critical-window hit frequencies using the exact binary scanner.

From the archive root run: python code/window_hits.py --output window-replay.csv
Each size uses a separately seeded stream. Within a size all coordinates use
prefixes of the same source word and the same target for each replicate.
"""
import argparse
import csv
from fractions import Fraction
from math import isqrt, sqrt
from pathlib import Path
from random import Random
from statistics import NormalDist

from phase_check import minimum_source_prefix


RHO_LOWER = Fraction(7707081770822657, 13510798882111488)
RHO_UPPER = Fraction(2569050163433131, 4503599627370496)
RHO_CENTER = (RHO_LOWER + RHO_UPPER) / 2
SIGMA_CENTER = Fraction(7914, 10000)
COORDINATES = tuple(Fraction(j, 2) for j in range(-4, 5))
SIZES_AND_SEEDS = ((1024, 202611301), (16384, 202611302))
TRIALS = 4096


def wilson_offsets(hits, trials):
    """Distances from the sample fraction to the two 95% Wilson endpoints."""
    z = 1.959963984540054
    p = hits / trials
    factor = 1 + z * z / trials
    center = (p + z * z / (2 * trials)) / factor
    radius = z * sqrt(p * (1 - p) / trials + z * z / (4 * trials**2)) / factor
    return p - (center - radius), center + radius - p


def simulate(size, seed):
    scale = SIGMA_CENTER * isqrt(size)
    assert isqrt(size)**2 == size
    lengths = [int((RHO_CENTER * size + z * scale) // 1) for z in COORDINATES]
    source_size = max(lengths)
    rng = Random(seed)
    hits = [0] * len(lengths)
    for _ in range(TRIALS):
        target = format(rng.getrandbits(size), f"0{size}b")
        source = format(rng.getrandbits(source_size), f"0{source_size}b")
        first = minimum_source_prefix(source, target)
        for i, length in enumerate(lengths):
            hits[i] += first <= length

    rows = []
    for length, count in zip(lengths, hits):
        coordinate = (length - RHO_CENTER * size) / scale
        minus, plus = wilson_offsets(count, TRIALS)
        residual = 100 * (count / TRIALS - NormalDist().cdf(float(coordinate)))
        rows.append([size, length, f"{float(coordinate):.9f}", TRIALS, count,
                     f"{count/TRIALS:.9f}", f"{minus:.9f}", f"{plus:.9f}",
                     f"{residual:.6f}", f"{100*minus:.6f}", f"{100*plus:.6f}"])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    samples = [simulate(n, seed) for n, seed in SIZES_AND_SEEDS]
    fields = ("N", "m", "z", "trials", "hits", "p", "minus", "plus",
              "residual", "lowerpp", "upperpp")
    with args.output.open("w", newline="", encoding="ascii") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["nominal_z"] + [f"{field}{j+1}" for j in range(len(samples))
                                         for field in fields])
        for i, z in enumerate(COORDINATES):
            writer.writerow([float(z)] + [item for sample in samples for item in sample[i]])


if __name__ == "__main__":
    main()
