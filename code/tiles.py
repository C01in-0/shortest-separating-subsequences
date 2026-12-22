"""Semantic model for the packed tile and witness algorithms, Python 3.10+.

For inspection the model materializes edges, memoizes normalized requests on
demand and batches the decisions into one integer. The proof uses edge trees,
direct tabulation including a queried coordinate, and a single shared B.
"""
from collections import Counter
from functools import lru_cache
from packed_trace import Witness

PAD = "."  # distinct from every real letter


def parameters(B, k):
    width = 3 * ((B // k).bit_length() - 1)
    return width, k << width


def encode(B, values, vertical):
    """Normalized differences as packed remainders and unary quotients."""
    z = values[::-1] if vertical else values
    k = len(z)
    width, limit = parameters(B, k)
    assert z[-1] - z[0] <= limit
    low = unary = 0
    for i in reversed(range(k - 1)):
        diff = z[i + 1] - z[i]
        assert diff >= 0
        quotient, rem = divmod(diff, 1 << width)
        low |= rem << (i * width)
        unary = ((unary << 1) | 1) << quotient
    assert low.bit_length() <= 2 * B and unary.bit_length() <= 2 * k
    return low, unary


def decode(B, k, code, vertical):
    width, _ = parameters(B, k)
    low, unary = code
    z = [0]
    for i in range(k - 1):
        assert unary
        quotient = (unary & -unary).bit_length() - 1
        unary >>= quotient + 1
        z.append(z[-1] + (quotient << width) + (low & ((1 << width) - 1)))
        low >>= width
    assert not unary and not low
    return tuple(reversed(z)) if vertical else tuple(z)


@lru_cache(maxsize=8192)
def lookup(B, alphabet, x, y, codes, bases):
    """Only the clipped bases are in the key. Track the winning input origin."""
    k = len(x)
    _, limit = parameters(B, k)
    edges = [
        tuple((bases[t] + v, t) for v in decode(B, k, code, t != 0))
        for t, code in enumerate(codes)
    ]
    top, left, *last = edges
    right = [[] for _ in range(1 + len(alphabet))]
    decisions = 0
    for r, a in enumerate(x):
        old = (left[r],) + top
        carry = {c: side[r] for c, side in zip(alphabet, last)}
        row = []
        for j, b in enumerate(y):
            if b != PAD:
                carry[b] = old[j]
            winner = old[j + 1]
            if a != PAD and carry[a][0] + 1 < winner[0]:
                val, origin = carry[a]
                winner = val + 1, origin
                decisions |= 1 << (r * k + j)
            row.append(winner)
        right[0].append(old[-1])
        for t, c in enumerate(alphabet, 1):
            right[t].append(carry[c])
        top = tuple(row)
    out = []
    for t, edge in enumerate([top] + right):
        vals = tuple(v for v, _ in edge)
        if max(vals) - min(vals) > limit:
            return None
        base, origin = edge[-1] if t else edge[0]
        offset = base - bases[origin]
        assert 0 <= offset <= limit + k
        out.append((origin, offset, encode(B, vals, t != 0)))
    return tuple(out), decisions


class Solver(Witness):
    def __init__(self, B=4, alphabet="01"):
        assert B >= 1 and not B & (B - 1)
        assert alphabet and PAD not in alphabet
        assert len(set(alphabet)) == len(alphabet)
        self.B = B
        self.thin = B ** 2
        self.alphabet = alphabet
        self.stats = Counter()

    def profile(self, x, y, records=None):
        """Final row with finite integer sentinel. Pad even tiny cases in this model."""
        a, s, B = len(x), len(y), self.B
        M = min(a, s + 1) + 1
        if not a:
            return [M] * (s + 1)
        if not s:
            return [1]
        assert set(x + y) <= set(self.alphabet)
        x += PAD * (-a % B)
        y += PAD * (-s % B)
        stats = self.stats

        def square(h, l, top, left):
            k = len(top)
            stats["squares"] += 1
            _, limit = parameters(B, k)
            sides = (top,) + left
            if any(abs(z[0] - z[-1]) > limit for z in sides):
                stats["input_split"] += 1
            else:
                bases = [min(z) for z in sides]
                order = sorted(range(len(sides)), key=bases.__getitem__)
                clipped = [0] * len(sides)
                H = 2 * limit + k + 1
                cut = False
                for p, q in zip(order, order[1:]):
                    gap = bases[q] - bases[p]
                    cut |= gap > H
                    clipped[q] = clipped[p] + min(gap, H)
                codes = tuple(encode(B, z, t != 0) for t, z in enumerate(sides))
                answer = lookup(B, self.alphabet, x[h:h+k], y[l:l+k], codes, tuple(clipped))
                if answer is not None:
                    stats["accepted"] += 1
                    stats["clipped_accepted"] += int(cut)
                    desc, bits = answer
                    out = tuple(
                        tuple(bases[o] + offset + v for v in decode(B, k, code, t != 0))
                        for t, (o, offset, code) in enumerate(desc)
                    )
                    assert all(0 <= v <= M for seq in out for v in seq)
                    if records is not None:
                        records.append((h, l, k, k, bits))
                    return out[0], out[1:]
                stats["output_split"] += 1
            t = k // 2
            assert t
            nw, nr = square(h, l, top[:t], tuple(z[:t] for z in left))
            ne, upper = square(h, l+t, top[t:], nr)
            sw, sr = square(h+t, l, nw, tuple(z[t:] for z in left))
            se, lower = square(h+t, l+t, ne, sr)
            return sw + se, tuple(u + v for u, v in zip(upper, lower))

        front = [(M,) * B] * (len(y) // B)
        for h in range(0, len(x), B):
            edge = tuple(M if i == 0 else 1 for i in range(h, h+B))
            left = (edge,) + ((0,) * B,) * len(self.alphabet)
            for t, top in enumerate(front):
                front[t], left = square(h, t*B, top, left)
        return [1] + [v for block in front for v in block][:s]
