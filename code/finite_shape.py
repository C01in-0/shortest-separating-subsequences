"""Exact finite-block lower and upper certificates for the separation shape.

Run with Python 3.10+. The block expectation and its probability generating
function are rational. The optional displayed logarithmic upper bound is a
floating-point rendering of the exact multiplicative certificate also printed.
"""

import argparse
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import log


def subsequence(pattern, word):
    remaining = iter(word)
    return all(letter in remaining for letter in pattern)


@cache
def maximal_patterns(words):
    kept = []
    for word in sorted(set(words), key=lambda item: (-len(item), item)):
        if word and not any(subsequence(word, other) for other in kept):
            kept.append(word)
    return tuple(kept)


def pattern_set(word, length):
    return maximal_patterns(tuple("".join(word[i] for i in choice)
                                  for choice in combinations(range(len(word)), length)))


@cache
def step(patterns, bit):
    return maximal_patterns(tuple(word[1:] if word[0] == bit else word
                                  for word in patterns))


@cache
def hitting_stats(patterns, z):
    """Return E[T] and E[z^T] for covering all remaining patterns."""
    if not patterns:
        return Fraction(0), Fraction(1)
    loops = 0
    mean_sum = Fraction(0)
    pgf_sum = Fraction(0)
    for bit in "01":
        updated = step(patterns, bit)
        if updated == patterns:
            loops += 1
        else:
            next_mean, next_pgf = hitting_stats(updated, z)
            mean_sum += next_mean
            pgf_sum += next_pgf
    return (2 + mean_sum) / (2 - loops), z * pgf_sum / (2 - z * loops)


def block_stats(block, budget, z):
    """Unconditional rational E[F(block,budget)] and E[z^F(block,budget)]."""
    means, pgfs = Fraction(0), Fraction(0)
    for word in product("01", repeat=block):
        mean, pgf = hitting_stats(pattern_set(word, budget), z)
        means += mean
        pgfs += pgf
    return means / (2 ** block), pgfs / (2 ** block)


@cache
def strictly_before(patterns, full):
    """Probability that every pattern finishes strictly before the full word."""
    if not full:
        return Fraction(0)
    if not patterns:
        return Fraction(1)
    loops = 0
    total = Fraction(0)
    for bit in "01":
        remaining = full[1:] if full[0] == bit else full
        updated = step(patterns, bit)
        if updated == patterns and remaining == full:
            loops += 1
        else:
            total += strictly_before(updated, remaining)
    return total / (2 - loops)


def exact_synchronizing_budget(block):
    """Mean shortest source subsequence reaching the full greedy endpoint."""
    total = Fraction(0)
    for bits in product("01", repeat=block):
        word = "".join(bits)
        for k in range(block):
            total += strictly_before(pattern_set(word, k), word)
    return total / 2 ** block


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--block", type=int, default=4)
    parser.add_argument("--grid", type=int, default=4)
    parser.add_argument("--t", type=Fraction, default=Fraction(1, 2))
    parser.add_argument("--slope", type=int, default=2)
    parser.add_argument("--tilt", type=Fraction,
                        help="rational slope tilt w=z^c, superseding --slope")
    parser.add_argument("--z", type=Fraction, default=Fraction(5, 4))
    parser.add_argument("--endpoint", action="store_true",
                        help="compute only the upper bound on the saturation budget")
    args = parser.parse_args()
    block, grid, t, slope, z = args.block, args.grid, args.t, args.slope, args.z
    if args.endpoint and block >= 1:
        upper = exact_synchronizing_budget(block) / block
        print(f"t_* <= {upper} = {float(upper):.12g}")
        return
    if block < 1 or grid < 1 or block % grid or (t * block).denominator != 1:
        parser.error("grid must divide block, and t times block must be integral")
    if not (0 <= t <= 1 and 0 <= slope <= 3 and 1 < z < 2):
        parser.error("require 0 <= t <= 1, 0 <= slope <= 3, and 1 < z < 2")

    tilt = args.tilt if args.tilt is not None else z ** slope
    if not 1 <= tilt <= z ** 3:
        parser.error("the tilt must lie between 1 and z cubed")
    grid_budgets = range(0, block + 1, block // grid)
    budgets = sorted(set(grid_budgets) | {int(t * block)})
    stats = {k: block_stats(block, k, z) for k in budgets}
    for k in budgets:
        mean, pgf = stats[k]
        print(f"k={k}: E[F]={mean}, E[z^F]={pgf}")

    moment_sum = sum(stats[k][1] / tilt ** k for k in grid_budgets)
    certificate = tilt ** int(block * t + block // grid) * moment_sum
    lower = stats[int(t * block)][0] / block
    upper = log(certificate) / (block * log(z))
    print(f"Lower certificate: f({t}) >= {lower}")
    print(f"Upper certificate: {z}^[{block} f({t})] <= {certificate}")
    print(f"Upper bound with the geometric caps: {min(upper, 3 * float(t), 2):.12g}")


if __name__ == "__main__":
    main()
