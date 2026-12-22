"""Return a shortest directed separator and its source positions (Section 2)."""

from itertools import product
from slack import next_table


# A bounded layer search may stop without an answer. None means containment.
BUDGET_REACHED = object()


def validate(v, u, alphabet):
    letters = set(alphabet)
    if not letters or len(letters) != len(alphabet) or not letters.issuperset(v):
        raise ValueError("Specify a nonempty alphabet and a source over it.")
    for group in u:
        if not group or not letters.issuperset(group):
            raise ValueError("Each target position must allow a nonempty set of letters.")


def target_table(u, alphabet):
    """One target position can accept several letters but consumes only one."""
    n = len(u)
    table = [None] * (n + 1)
    row = dict.fromkeys(alphabet, n + 1)
    table[n] = row
    for i in range(n - 1, -1, -1):
        row = row.copy()
        for c in u[i]:
            row[c] = i + 1
        table[i] = row
    return table


def shortest_witness(v, u, alphabet="01", *, max_layers=None):
    """Return a shortest witness and 1-based indices or None on containment.

    u is a word or a sequence of nonempty strings of allowed letters.
    With a pass limit, return BUDGET_REACHED if more layers are needed.
    """
    validate(v, u, alphabet)
    m, n = len(v), len(u)
    i = 0
    for c in u:
        if i < m and v[i] in c:
            i += 1
    if i == m:
        return None

    source = next_table(v, alphabet)
    target = target_table(u, alphabet)
    h = [0] * (n + 2)
    for j in range(n, -1, -1):
        h[j] = 1 + min(h[target[j][c]] for c in alphabet)

    positions = []

    def scan(a, b, lo, hi, cost):
        """Target states [a,b], source positions (lo,hi]. cost=None finds e."""
        width = b - a + 1
        missing = (hi + 1, None)
        row = [missing] * width
        row[0] = (lo, None)
        cap = m - h[0] if cost is None else cost
        if cost is None and max_layers is not None:
            cap = min(cap, max_layers - 1)
        for layer in range(cap + 1):
            following = [missing] * width
            for j in range(a, b):
                end, tag = row[j - a]
                if end > hi:
                    continue
                for c in alphabet:
                    new = source[end][c]
                    dest = target[j][c]
                    if new > hi or dest > b:
                        continue
                    step = 1 + h[dest] - h[j]
                    if layer + step > cap:
                        continue
                    cells = following if step else row
                    if new >= cells[dest - a][0]:
                        continue
                    saved = tag
                    if cost == 0:
                        saved = j  # Predecessor for the single zero-cost layer.
                    elif cost is not None and step and layer == cost // 2:
                        saved = (j, dest, new)
                    cells[dest - a] = (new, saved)

            if row[-1][0] <= hi:
                if cost is None:
                    return layer
                if layer == cost:
                    if cost:
                        return row[-1][1]
                    j, reverse = b, []
                    while j != a:
                        end, j = row[j - a]
                        reverse.append(end)
                    positions.extend(reversed(reverse))
                    return
            row = following
        if cost is None and max_layers is not None:
            return BUDGET_REACHED
        raise AssertionError("Infeasible reconstruction interval")

    def report(a, b, lo, hi, cost):
        split = scan(a, b, lo, hi, cost)
        if cost:
            j, dest, pos = split
            left = cost // 2
            report(a, j, lo, pos - 1, left)
            positions.append(pos)
            report(dest, b, pos, hi, cost - left - 1)

    excess = scan(0, n + 1, 0, m, None)
    if excess is BUDGET_REACHED:
        return excess
    report(0, n + 1, 0, m, excess)
    return "".join(v[i - 1] for i in positions), positions


def all_subsequences(word):
    language = {""}
    for c in word:
        language |= {s + c for s in language}
    return language


def check(alphabet, size):
    words = ["".join(p) for k in range(size + 1) for p in product(alphabet, repeat=k)]
    languages = {s: all_subsequences(s) for s in words}
    for v in words:
        for u in words:
            candidates = languages[v] - languages[u]
            result = shortest_witness(v, u, alphabet)
            if not candidates:
                assert result is None, (v, u, result)
                continue
            w, indices = result
            assert w in candidates and len(w) == min(map(len, candidates)), (v, u, w)
            assert all(1 <= i <= len(v) for i in indices)
            assert all(i < j for i, j in zip(indices, indices[1:]))
            assert w == "".join(v[i - 1] for i in indices)
    print(f"{alphabet}, lengths 0 to {size}: {len(words) ** 2:,} ordered pairs passed")


if __name__ == "__main__":
    check("01", 7)
    check("abc", 4)
    for n in (3, 4, 17, 64, 257):
        target = "0" * (n - 1) + "1"
        assert shortest_witness("0" * n, target) == ("0" * n, list(range(1, n + 1)))
        assert shortest_witness("0" * (n - 2) + "11", target) == ("11", [n - 1, n])
    print("The two families in the introduction passed.")
