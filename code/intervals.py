"""Shortest directed separators. See Section 2 for the area and layer bounds."""

from witness import BUDGET_REACHED, shortest_witness, target_table, validate


def intervals(v, u, alphabet="01"):
    """Return half-open target intervals, including the empty last row, and the area."""
    validate(v, u, alphabet)
    m, n = len(v), len(u)
    # right[i] = min(F_i,n) + 1. Row m has no unfinished state.
    right = [1] * (m + 1)
    j = 0
    for i in range(1, m):
        while j < n and v[i - 1] not in u[j]:
            j += 1
        if j < n:
            j += 1
        right[i] = j + 1
    # B_i is the first state from which selecting the suffix gives failure.
    bounds = [(n + 1, n + 1)] * (m + 1)
    j = n
    area = 0
    for i in range(m - 1, -1, -1):
        while j and v[i] not in u[j - 1]:
            j -= 1
        bounds[i] = (j, max(j, right[i]))
        area += bounds[i][1] - j
        if j:
            j -= 1
    return bounds, area


def checkpoints(bounds, area, n):
    """Save a light residue class, plus the two ends."""
    m = len(bounds) - 1
    b = 1 + area // (m + n + 1)
    totals = [0] * b
    for i, (left, stop) in enumerate(bounds):
        totals[i % b] += stop - left
    r = min(range(b), key=totals.__getitem__)
    return [0, *range(r or b, m, b), m]


def _solve(v, u, alphabet, bounds, area):
    if not area:
        return None
    m, n = len(v), len(u)
    target = target_table(u, alphabet)
    cuts = checkpoints(bounds, area, n)
    unreachable = (m + 1, None)
    sink = n + 1

    # A pair stores minimum cost and target state at the preceding cut.
    row, failed = [(0, 0)], unreachable
    parents = []
    for start, end in zip(cuts, cuts[1:]):
        for i in range(start, end):
            lo, stop = bounds[i + 1]
            following = [unreachable] * (stop - lo)
            for j in range(*bounds[i]):
                cell = row[j - bounds[i][0]]
                cost, origin = cell
                if origin is None:
                    continue
                if lo <= j < stop and cost < following[j - lo][0]:
                    following[j - lo] = cell
                k = target[j][v[i]]
                if k == sink:
                    if cost + 1 < failed[0]:
                        failed = (cost + 1, origin)
                elif lo <= k < stop and cost + 1 < following[k - lo][0]:
                    following[k - lo] = (cost + 1, origin)
            row = following
        parents.append(([origin for _, origin in row], failed[1]))
        row = [(cost, lo + t) if origin is not None else unreachable
               for t, (cost, origin) in enumerate(row)]
        if failed[1] is not None:
            failed = (failed[0], sink)
    assert failed[0] <= m

    ends = [sink]
    for k in range(len(parents) - 1, -1, -1):
        previous, failure_origin = parents[k]
        j = ends[-1]
        origin = failure_origin if j == sink else previous[j - bounds[cuts[k + 1]][0]]
        assert origin is not None and origin <= j
        ends.append(origin)
    ends.reverse()
    assert ends[0] == 0

    def midpoint(a, b, x, y, mid):
        """Find a minimum-cost path's state at mid and release both rows."""
        cells = [unreachable] * (y - x + 1)
        cells[0] = (0, None)
        for i in range(a, b):
            if i == mid:
                cells = [(cost, x + t) for t, (cost, _) in enumerate(cells)]
            nxt = cells.copy()  # Skip v[i], including at the sink.
            for j in range(x, y):
                cost, tag = cells[j - x]
                if cost > m:
                    continue
                dest = target[j][v[i]]
                if dest <= y and cost + 1 < nxt[dest - x][0]:
                    nxt[dest - x] = (cost + 1, tag)
            cells = nxt
        assert cells[-1][0] <= m and cells[-1][1] is not None
        return cells[-1][1]

    positions = []

    def recover(a, b, x, y):
        if x == y:
            return
        if b == a + 1:
            assert target[x][v[a]] == y
            positions.append(b)
            return
        mid = (a + b) // 2
        z = midpoint(a, b, x, y, mid)
        recover(a, mid, x, z)
        recover(mid, b, z, y)

    for k, a in enumerate(cuts[:-1]):
        recover(a, cuts[k + 1], ends[k], ends[k + 1])
    assert len(positions) == failed[0]
    return "".join(v[i - 1] for i in positions), positions


def interval_witness(v, u, alphabet="01"):
    """Use only the interval algorithm. None denotes containment."""
    bounds, area = intervals(v, u, alphabet)
    return _solve(v, u, alphabet, bounds, area)


def adaptive_witness(v, u, alphabet="01"):
    """Use at most the interval area in initial layer visits before switching to interval search."""
    bounds, area = intervals(v, u, alphabet)
    limit = area // (len(u) + 1)
    if limit:
        result = shortest_witness(v, u, alphabet, max_layers=limit)
        if result is not BUDGET_REACHED:
            return result
    return _solve(v, u, alphabet, bounds, area)
