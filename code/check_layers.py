"""Compare all layered bridge states with explicit omitted-index subsets."""

from itertools import combinations, product


def start(bridges, index):
    if index == len(bridges):
        return index, ()
    return index, (0,) * len(bridges[index])


def consume(bridges, state, bit):
    index, lengths = state
    if index == len(bridges):
        return state
    new_lengths = tuple(
        progress + (word[progress] == bit)
        for word, progress in zip(bridges[index], lengths)
    )
    if any(progress == len(word) for word, progress in zip(bridges[index], new_lengths)):
        return start(bridges, index + 1)
    return index, new_lengths


def dominates(left, right):
    if left[0] != right[0]:
        return left[0] > right[0]
    return all(a >= b for a, b in zip(left[1], right[1]))


def skip(bridges, state):
    return start(bridges, min(len(bridges), state[0] + 1))


def close(bridges, states):
    for budget in range(1, len(states)):
        candidate = skip(bridges, states[budget - 1])
        if dominates(candidate, states[budget]):
            states[budget] = candidate
        else:
            assert dominates(states[budget], candidate)


def explicit(bridges, omitted, source):
    state = start(bridges, 0)
    for bit in source:
        while state[0] in omitted:
            state = skip(bridges, state)
        state = consume(bridges, state, bit)
    while state[0] in omitted:
        state = skip(bridges, state)
    return state


def check(bridges, source, states, depth):
    n = len(bridges)
    families = [set() for _ in range(n + 1)]
    for budget in range(n + 1):
        for omitted in combinations(range(n), budget):
            families[budget].add(explicit(bridges, omitted, source))
        if budget:
            families[budget].update(families[budget - 1])
        assert states[budget] in families[budget]
        assert all(dominates(states[budget], other) for other in families[budget])
    checked = n + 1
    if len(source) < depth:
        for bit in "01":
            advanced = [consume(bridges, state, bit) for state in states]
            close(bridges, advanced)
            checked += check(bridges, source + bit, advanced, depth)
    return checked


if __name__ == "__main__":
    # Includes nonsingleton languages whose partial-prefix vectors can
    # differ even at an equal current bridge index and source time.
    menu = (("0",), ("1",), ("00", "01"), ("100", "111"), ("001", "010", "011"))
    count = 0
    for n in range(5):
        for bridges in product(menu, repeat=n):
            states = [start(bridges, 0)] * (n + 1)
            close(bridges, states)
            count += check(bridges, "", states, depth=5)
    print(f"Passed {count:,} budget-state comparisons.")
