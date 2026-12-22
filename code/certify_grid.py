"""Reproduce simultaneous 99.9% confidence bounds for five limit-shape values.

Compile sample_blocks.cpp to sample_blocks.exe (or sample_blocks on POSIX).
Use --draw only for the original acquisition of iid fair input bits. Omitting
it replays the existing corpus, with no repeated-testing interpretation.
"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from math import log
from pathlib import Path
import secrets
import subprocess


DIRECTORY = Path(__file__).resolve().parent
CORPUS = DIRECTORY.parent / "data" / "grid-fair-bits.bin"
BLOCK = 2000
REPETITIONS = 8192
FAMILY_FAILURE = Q(1, 1000)
BET = Q(3, 4)
# These 25 tests were set using a separate exploratory sample.
TESTS = {
    Q(51, 100): (1334, 1336, 1338, 1340, 1342),
    Q(52, 100): (1298, 1300, 1302, 1304, 1306),
    Q(107, 200): (1254, 1256, 1258, 1260, 1262),
    Q(54, 100): (1240, 1242, 1244, 1246, 1248),
    Q(56, 100): (1192, 1194, 1196, 1198, 1200),
}


def evidence(column, alpha):
    numerator, denominator = 1, 1
    log_e = 0.0
    for value, count in Counter(column).items():
        factor = 1 + BET * (Q(value, BLOCK) - 1 / alpha)
        numerator *= factor.numerator ** count
        denominator *= factor.denominator ** count
        log_e += count * log(factor)
    return numerator, denominator, log_e


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draw", action="store_true")
    args = parser.parse_args()
    size = REPETITIONS * ((4 * BLOCK + 7) // 8)
    if args.draw:
        with CORPUS.open("xb") as output:
            output.write(secrets.token_bytes(size))
    if CORPUS.stat().st_size != size:
        raise ValueError("incorrect corpus length")

    binary = DIRECTORY / "sample_blocks.exe"
    if not binary.exists():
        binary = DIRECTORY / "sample_blocks"
    budgets = sorted({k for options in TESTS.values() for k in options})
    data = subprocess.check_output([str(binary), str(CORPUS), str(BLOCK),
                                    *map(str, budgets)], text=True)
    rows = [tuple(map(int, row.split())) for row in data.splitlines()]
    if len(rows) != REPETITIONS or any(len(row) != len(budgets) for row in rows):
        raise ValueError("incorrect response dimensions")
    observations = dict(zip(budgets, zip(*rows)))
    threshold = sum(map(len, TESTS.values())) / FAMILY_FAILURE
    for alpha, choices in TESTS.items():
        passing = []
        for budget in choices:
            values = observations[budget]
            assert budget <= min(values) and max(values) <= 3 * BLOCK
            assert 1 + BET * (Q(budget, BLOCK) - 1 / alpha) > 0
            num, den, log_e = evidence(values, alpha)
            reject = num * threshold.denominator >= den * threshold.numerator
            print(f"alpha={float(alpha):.3f} k={budget} "
                  f"mean={sum(values) / len(values):.5f} log_e={log_e:.5f} reject={reject}")
            if reject:
                passing.append(budget)
        if passing:
            k = min(passing)
            print(f"99.9% simultaneous confidence upper bound: D({alpha}) <= {alpha * k / BLOCK} "
                  f"= {float(alpha * k / BLOCK):.8f}")


if __name__ == "__main__":
    main()
