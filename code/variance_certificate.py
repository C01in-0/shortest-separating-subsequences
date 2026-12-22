"""Certify the critical-window variance of the binary two-word model."""

import argparse
from fractions import Fraction
from functools import lru_cache

from bridge_certificate import next_ends


def short_moments(k, zero_labels):
    """First two raw hitting-time moments for one fixed list of short labels."""
    terminal = 1 << k
    position_mask = (terminal << 1) - 2
    one_labels = position_mask ^ zero_labels

    @lru_cache(maxsize=None)
    def remaining(ends_zero, ends_one):
        if (ends_zero | ends_one) & terminal:
            return 0, 0
        next_zero, next_one = next_ends(
            ends_zero, ends_one, position_mask, zero_labels, one_labels
        )
        strict = 0
        mean_sum = 0
        second_sum = 0
        if next_zero != ends_zero:
            mean_sum, second_sum = remaining(next_zero, ends_one)
            strict += 1
        if next_one != ends_one:
            mean, second = remaining(ends_zero, next_one)
            mean_sum += mean
            second_sum += second
            strict += 1

        # Move self-loops to the left in both first-step equations.
        if strict == 1:
            mean = 2 + mean_sum
            return mean, 4 * mean - 2 + second_sum
        if strict == 2:
            mean = Fraction(2 + mean_sum, 2)
            return mean, Fraction(4 * mean - 2 + second_sum, 2)
        raise ArithmeticError("a nonterminal state has no legal extension")

    result = remaining(1, 0)
    remaining.cache_clear()
    return result


def certificate(cutoff):
    """Enumerate the finite part once, then bound the two infinite tails."""
    source_mean = Fraction(0)
    a = b = c = Fraction(0)
    for k in range(cutoff + 1):
        labels = 1 << k
        mean_sum = second_sum = 0
        for mask in range(labels):
            mean, second = short_moments(k, mask << 1)
            mean_sum += mean
            second_sum += second
        mean_u = Fraction(mean_sum, labels)
        second_u = Fraction(second_sum, labels)
        if k == 0:
            assert (mean_u, second_u) == (0, 0)
        if k == 1:
            # The two label choices give Geom(1/2) and a constant one.
            assert (mean_u, second_u) == (Fraction(3, 2), Fraction(7, 2))

        # Add an independent geometric wait with mean 2 and second moment 6.
        mean_w = mean_u + 2
        second_w = second_u + 4 * mean_u + 6
        mean_l = 2 * k + 4
        weight = Fraction(1, 2 * labels)
        source_mean += weight * mean_w
        a += weight * second_w
        b += weight * mean_w * mean_l  # W and L are independent given K.
        c += weight * (mean_l ** 2 + 2)
        print(f"k={k:2}  E[U|k]={mean_u}  E[U^2|k]={second_u}", flush=True)

    # The threshold certificate bounds the remaining mean by F_s+4 and F_s+5.
    tail = Fraction(1, 2 ** (cutoff + 1))
    rho_lower = (source_mean + tail * (mean_u + 4)) / 6
    rho_upper = (source_mean + tail * (mean_u + 5)) / 6
    # Conditional on K>s, K-s has mean 2 and variance 2.
    # Dominate W by the waiting time for a prescribed word of length K+1.
    h = tail * (4 * ((cutoff + 3) ** 2 + 2) + 2 * (cutoff + 3)
                + rho_upper ** 2 * ((2 * cutoff + 8) ** 2 + 10))
    lower = (a - 2 * rho_upper * b + rho_lower ** 2 * c) / 6
    upper = (a - 2 * rho_lower * b + rho_upper ** 2 * c + h) / 6
    print(f"rho lower = {rho_lower}\nrho upper = {rho_upper}")
    print(f"A = {a}\nB = {b}\nC = {c}\nH = {h}")
    print(f"sigma^2 lower = {lower}\nsigma^2 upper = {upper}")
    return lower, upper


def outward_decimal(value, places, upper):
    """Directed rounding to a fixed number of decimal places using integers."""
    scale = 10 ** places
    units, remainder = divmod(value.numerator * scale, value.denominator)
    if upper and remainder:
        units += 1
    whole, digits = divmod(abs(units), scale)
    sign = "-" if units < 0 else ""
    return f"{sign}{whole}.{digits:0{places}d}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cutoff", type=int, nargs="?", default=14)
    args = parser.parse_args()
    if args.cutoff < 0:
        parser.error("cutoff must be nonnegative")

    lower, upper = certificate(args.cutoff)
    print(f"sigma^2 lower (rounded down) = {outward_decimal(lower, 6, False)}")
    print(f"sigma^2 upper (rounded up) = {outward_decimal(upper, 6, True)}")


if __name__ == "__main__":
    main()
