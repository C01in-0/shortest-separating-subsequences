"""Exhaustive tests against literal source and target subsequence sets."""

from fractions import Fraction
from itertools import combinations, product
from math import prod

from finite_shape import block_stats, exact_synchronizing_budget, pattern_set, step


def words(maximum):
    return ["".join(bits) for length in range(maximum + 1)
            for bits in product("01", repeat=length)]


def traces(word):
    return {"".join(word[i] for i in indices)
            for size in range(len(word) + 1)
            for indices in combinations(range(len(word)), size)}


def right_arches(word):
    end = len(word)
    reversed_arches = []
    while end:
        start = end - 1
        while start >= 0 and word[start] == word[end - 1]:
            start -= 1
        if start < 0:
            break
        reversed_arches.append(word[start:end])
        end = start
    return word[:end], list(reversed(reversed_arches))


def advance(pattern, at, segment):
    for bit in segment:
        if bit == pattern[at]:
            at += 1
    return at


def check_defects():
    checks = 0
    for target in words(8):
        rest, arches = right_arches(target)
        full_patterns = traces(target)
        pairs = [traces(arch) for arch in arches]
        for pattern in words(len(arches) + 3):
            if pattern in full_patterns:
                continue
            excess = len(pattern) - 1 - len(arches)
            position = advance(pattern, 0, rest)
            defects = 0
            for arch, possible in zip(arches, pairs):
                after = advance(pattern, position, arch)
                pair = pattern[position] + pattern[after]
                defects += pair in possible
                position = after
            assert defects <= excess
            checks += 1
    return checks


def main():
    num_checks = 0
    targets = {target: traces(target) for target in words(6)}
    for source in words(5):
        all_subseqs = traces(source)
        for k in range(len(source) + 1):
            required = {word for word in all_subseqs if len(word) == k}
            initial = pattern_set(source, k)
            for target, target_subseqs in targets.items():
                pending = initial
                for bit in target:
                    pending = step(pending, bit)
                assert (not pending) == (required <= target_subseqs)
                num_checks += 1
    print(f"Passed {num_checks} source/budget/target comparisons")

    z = Fraction(5, 4)
    for n in range(1, 6):
        assert block_stats(n, n, z) == (2 * n, (z / (2 - z)) ** n)
        first_mean = 3 - Fraction(1, 2 ** (n - 1))
        assert block_stats(n, 1, z)[0] == first_mean
        assert block_stats(n, 0, z) == (0, 1)
    assert exact_synchronizing_budget(2) == Fraction(7, 4)
    print("Passed closed-form moments at endpoint budgets and the two-bit pair rule")

    for n in range(1, 4):
        cost = Fraction(0)
        for bits in product("01", repeat=n):
            source = "".join(bits)
            patterns = traces(source)
            for misses in product(range(n + 1), repeat=n):
                # The n-th and all later failures in one constant run are
                # indistinguishable to patterns of lengths at most n.
                target = "".join(str(1 - int(bit)) * count + bit
                                 for bit, count in zip(bits, misses))[:-1]
                mass = prod(Fraction(1, 2 ** min(count + 1, n))
                            for count in misses) / 2 ** n
                cost += mass * min(map(len, patterns - traces(target)))
        assert cost == exact_synchronizing_budget(n)
    print("Passed independent exhaustive geometric-run endpoint costs for b=1,2,3")
    print(f"Passed {check_defects()} exhaustive near-shortest defect extractions")


if __name__ == "__main__":
    main()
