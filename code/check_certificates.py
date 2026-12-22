"""Independent exhaustive checks for the numerical-bound algorithms."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from pathlib import Path
import subprocess
import tempfile

from defect_certificate import pre_pgf


def literal_cost(x, y, k):
    result = 0
    for choice in combinations(range(len(x)), k):
        at = 0
        for i in choice:
            found = y.find(x[i], at)
            at = len(y) if found < 0 else found + 1
        result = max(result, at)
    return result


def check_sampler():
    binary = Path(__file__).resolve().parent / "sample_blocks.exe"
    if not binary.exists():
        binary = binary.with_suffix("")
    count = 0
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "test.bin"
        for b in range(1, 4):
            nbytes = (4 * b + 7) // 8
            cases = range(1 << (4 * b))
            path.write_bytes(b"".join(code.to_bytes(nbytes, "little") for code in cases))
            raw = subprocess.check_output([str(binary), str(path), str(b), *map(str, range(b + 1))],
                                          text=True)
            for code, row in zip(cases, raw.splitlines(), strict=True):
                bits = f"{code:0{4*b}b}"[::-1]
                values = [literal_cost(bits[:b], bits[b:], k) for k in range(b + 1)]
                assert values == list(map(int, row.split()))
                count += len(values)
    return count


def literal_prefix_language(labels):
    paths = {""}
    for label in labels:
        paths = {path + letter for path in paths for letter in (label, path[-1:] or "0")}
    return tuple(sorted(paths))


def literal_pgf(language, z):
    @cache
    def visit(remaining):
        if "" in remaining:
            return Q(1)
        loops, following = 0, Q(0)
        for bit in "01":
            after = tuple(sorted({word[1:] if word[0] == bit else word for word in remaining}))
            if after == remaining:
                loops += 1
            else:
                following += visit(after)
        return z * following / (2 - loops * z)
    return visit(language)


if __name__ == "__main__":
    print(f"Passed {check_sampler()} exact endpoint comparisons.")
    pgfs = 0
    for k in range(6):
        for labels in product("01", repeat=k):
            mask = sum(1 << i for i, bit in enumerate(labels) if bit == "0")
            words = literal_prefix_language(labels)
            for z in [Q(9, 10), Q(99, 100)]:
                assert pre_pgf(k, mask, z) == literal_pgf(words, z)
                pgfs += 1
    print(f"Passed {pgfs} exact rational Laplace transform comparisons.")
