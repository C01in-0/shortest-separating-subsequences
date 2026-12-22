"""Three-way directed search on ordinary words. Positions start at one."""
from intervals import intervals, _solve
from tiles import Solver, PAD
from witness import shortest_witness, BUDGET_REACHED


def search(source, target, alphabet="01", width=4):
    """Return (branch, result). A result is (word, indices) or None on containment.

    The width is a power of two. The tile branch executes the recurrence
    with memoized lookups. See the paper for the word-RAM implementation.
    """
    if not isinstance(width, int) or width <= 0 or width & (width - 1):
        raise ValueError("width must be a positive power of two")
    if PAD in alphabet:
        raise ValueError("'.' is reserved for padding")
    if not isinstance(source, str) or not isinstance(target, str):
        raise TypeError("source and target must be strings")
    bounds, area = intervals(source, target, alphabet)
    if not area:
        return "contained", None
    size = width * width
    cap = (len(source) * len(target) + size - 1) // size
    passes = min(area, cap) // (len(target) + 1)
    if passes:
        result = shortest_witness(source, target, alphabet, max_layers=passes)
        if result is not BUDGET_REACHED:
            return "layers", result
    if area <= cap:
        return "intervals", _solve(source, target, alphabet, bounds, area)
    positions = Solver(width, alphabet).solve(source, target)
    return "tiles", ("".join(source[i-1] for i in positions), positions)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source")
    parser.add_argument("target")
    parser.add_argument("--alphabet", default="01")
    parser.add_argument("--width", type=int, default=4)
    opts = parser.parse_args()
    name, answer = search(opts.source, opts.target, opts.alphabet, opts.width)
    print(name, answer)
