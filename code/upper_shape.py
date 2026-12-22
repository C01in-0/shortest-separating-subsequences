"""Exact renewal certificate for the upper bound on D(107/200)."""

import argparse
from fractions import Fraction
from itertools import combinations, product


def cycle_means(cap):
    """Return expected source usage, target advance, and retained letters."""
    half = Fraction(1, 2)
    # At the initial tie, accept a bit. A positive gap closes the cycle
    # at cost one; a zero gap leaves the candidates one letter apart.
    rows = Fraction(1)
    source = Fraction(1)
    retained = half
    reach = half
    for spread in range(1, cap + 1):
        rows += reach
        if spread == cap:
            # Wait for the cheaper symbol (mean two source bits), then reset.
            source += 2 * reach
            retained += reach
        else:
            source += reach
            # Cheaper symbol resets at cost one. Dearer with positive gap
            # resets at spread+1; dearer with zero gap continues at no cost.
            retained += reach * (half + Fraction(spread + 1, 4))
            reach /= 4
    # Conditional on accepting a row, its target advance has mean two.
    return source, 2 * rows, retained


def check_rows(max_rows=6):
    """Compare the two candidates with literal enumeration of row witnesses."""
    checked = 0
    for n in range(1, max_rows + 1):
        for symbols in product((0, 1), repeat=n):
            for gaps in product((0, 1), repeat=n):
                # The update distinguishes a positive gap from an empty gap.
                target = ""
                ends = []
                candidate = [1, 1]
                costs = []
                for bit, gap in zip(symbols, gaps):
                    target += str(1 - bit) * gap + str(bit)
                    ends.append(len(target))
                    cost = candidate[bit]
                    costs.append(cost)
                    candidate[bit] = cost + 1
                    if gap:
                        candidate[1 - bit] = cost + 1
                    else:
                        candidate[1 - bit] = min(candidate[1 - bit], cost + 1)

                best = [n + 1] * n
                for size in range(1, n + 1):
                    for indices in combinations(range(n), size):
                        at = 0
                        for i in indices:
                            at = target.index(str(symbols[i]), at) + 1
                            if at != ends[i]:
                                break
                        else:
                            last = indices[-1]
                            best[last] = min(best[last], size)
                assert costs == best, (symbols, gaps, costs, best)
                checked += n
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="also check all row endpoints through six rows")
    args = parser.parse_args()
    points = {}
    for cap in (2, 3):
        source, target, retained = cycle_means(cap)
        alpha, upper = source / target, retained / target
        points[cap] = alpha, upper
        print(f"h={cap}: E[source]={source}, E[target]={target}, "
              f"E[retained]={retained}, point=({alpha},{upper})")

    alpha = Fraction(107, 200)
    left, left_upper = points[3]
    right, right_upper = points[2]
    assert left < alpha < right
    weight = (alpha - left) / (right - left)
    bound = (1 - weight) * left_upper + weight * right_upper
    print(f"D({alpha}) <= {bound} = {float(bound):.6f}")
    print(f"excess above 1/3 <= {bound - Fraction(1, 3)}")
    if args.check:
        print(f"checked {check_rows()} row endpoints")


if __name__ == "__main__":
    main()
