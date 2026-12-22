"""Check row profiles and one-based optimal paths independently of tile lookups."""
from itertools import product
from random import Random
from rows import RowSolver
from check_tiles import check


def run(alphabet, B, limit, seed):
    solver = RowSolver(B, alphabet)
    words = ["".join(w) for i in range(limit+1) for w in product(alphabet, repeat=i)]
    for x, y in product(words, repeat=2):
        check(solver, x, y, True)
    R = Random(seed)
    for i in range(1, 181):
        if i % 3 == 0:
            x, y = "0"*i+"1", "0"*(i-1)+"1"
        elif i % 3 == 1:
            x = y = "0"*i
        else:
            x = "".join(R.choices(alphabet, k=i))
            y = "".join(R.choices(alphabet, k=R.randrange(1, 200)))
        check(solver, x, y, False)
    print(alphabet, B, "keys", solver.keys, "with flags", solver.keys*3*len(alphabet))
    print("exhaustive pairs", len(words)**2, "additional cases", 180)
    print(dict(sorted(solver.stats.items())), flush=True)
    for event in ("jump_above_B", "merges", "interior", "exterior"):
        assert solver.stats[event] > 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run("01", 6, 7, 123)
    run("012", 5, 4, 234)
