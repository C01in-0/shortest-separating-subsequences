"""Compute rational bounds for the threshold in the binary two-word model."""

import argparse
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache


def next_ends(ends_zero, ends_one, position_mask, zero_labels, one_labels):
    """Updated set for each possible source bit; the other set is retained."""
    advances = (ends_zero | ends_one) << 1
    next_zero = ends_zero | (advances & zero_labels) | (
        (ends_zero << 1) & position_mask
    )
    next_one = ends_one | (advances & one_labels) | (
        (ends_one << 1) & position_mask
    )
    return next_zero, next_one


def short_cost(k, zero_labels):
    """Mean time to finish k short arches, given the incoming bit 0.

    Bit i of each reachable set represents the prefix length i.
    Bit i (1 <= i <= k) of zero_labels marks label 0 at step i.
    """
    terminal = 1 << k
    position_mask = (terminal << 1) - 2
    one_labels = position_mask ^ zero_labels

    @lru_cache(maxsize=None)
    def remaining(ends_zero, ends_one):
        if (ends_zero | ends_one) & terminal:
            return 0

        next_zero, next_one = next_ends(
            ends_zero, ends_one, position_mask, zero_labels, one_labels
        )

        # Multiply the first-step equation by 2; move self-loops to the left.
        numerator = 2
        changing_moves = 0
        if next_zero != ends_zero:
            numerator += remaining(next_zero, ends_one)
            changing_moves += 1
        if next_one != ends_one:
            numerator += remaining(ends_zero, next_one)
            changing_moves += 1
        if changing_moves == 1:
            return numerator
        if changing_moves == 2:
            return Fraction(numerator, 2)
        raise ArithmeticError("a nonterminal state has no legal extension")

    cost = remaining(1, 0)
    remaining.cache_clear()
    return cost


def certificate(cutoff):
    partial = Fraction(0)
    for k in range(cutoff + 1):
        labels = 1 << k
        mean_short = sum(short_cost(k, mask << 1) for mask in range(labels))
        mean_short = Fraction(mean_short, labels)
        partial += (mean_short + 2) * Fraction(1, 2 * labels)
        print(f"k={k:2}  F_k={mean_short}  S_k={partial}", flush=True)

    tail = Fraction(1, 2 ** (cutoff + 1))
    lower = (partial + tail * (mean_short + 4)) / 6
    upper = (partial + tail * (mean_short + 5)) / 6
    return lower, upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cutoff", type=int, nargs="?", default=14)
    args = parser.parse_args()
    if args.cutoff < 0:
        parser.error("cutoff must be nonnegative")

    lower, upper = certificate(args.cutoff)
    print(f"lower = {lower}")
    print(f"upper = {upper}")
    print(f"width = {upper - lower}")
    for label, value in (("lower", lower), ("upper", upper)):
        decimal_value = Decimal(value.numerator) / Decimal(value.denominator)
        print(f"{label} (decimal, rounded) = {decimal_value:.16f}")


if __name__ == "__main__":
    main()
