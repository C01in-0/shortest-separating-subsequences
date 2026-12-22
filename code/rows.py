"""Direct table for all valid small row keys, with the shared witness routine."""
from itertools import product
from collections import Counter
from packed_trace import Witness


def shapes(n, room):
    if n == 1:
        yield (0,)
        return
    for gap in range(room+1):
        for tail in shapes(n-1, room-gap):
            yield (0,) + tuple(gap+t for t in tail)


class RowSolver(Witness):
    def __init__(self, B=6, alphabet="01"):
        assert B >= 1 and alphabet and len(set(alphabet)) == len(alphabet)
        self.B = B
        self.alphabet = alphabet
        self.stats = Counter()
        self.thin = B
        self.w = max(1, (len(alphabet)-1).bit_length())
        self.width = (self.w+1)*B+1
        self.meta = [None] * (1 << self.width)
        self.trans = [None] * (1 << self.width)
        self.keys = 0
        for size in range(1, B+1):
            for letters in product(alphabet, repeat=size):
                word = "".join(letters)
                for values in shapes(size, B-size):
                    code = self.encode(word, values)
                    assert self.meta[code] is None
                    self.meta[code] = (word, values, size, values[-1], word[0])
                    self.keys += 1
                    self.trans[code] = self.build(word, values)

    def encode(self, word, values):
        """Leading one, letter, then (unary gap, letter) for each later cell."""
        code = 1
        for t, (c, val) in enumerate(zip(word, values)):
            if t:
                code = (code << (val-values[t-1]+1)) | 1
            code = (code << self.w) | self.alphabet.index(c)
        assert code.bit_length() <= self.width
        return code

    def build(self, word, v):
        table = {}
        for c in self.alphabet:
            h = word.find(c, 1)
            if h < 0:
                h = len(v)
            tail = []
            mask = 0
            last = None
            for i in range(h, len(v)):
                if word[i] == c:
                    last = v[i-1]
                tail.append(min(v[i], last+1))
                if last+1 < v[i]:
                    mask |= 1 << i
            offset = tail[0] if tail else 0
            second = self.encode(word[h:], [u-offset for u in tail]) if tail else 0
            # flag = min(base - H, 2). At 1 the prefix can tie.
            for flag in (0, 1, 2):
                first = self.encode(word[:h], [min(t, int(flag == 0)) for t in v[:h]])
                take = mask
                for i in range(h):
                    if 1-flag < v[i]:
                        take |= 1 << i
                table[c, flag] = first, offset, second, last, take
        return table

    @staticmethod
    def merge(left, right, gap):
        k = right.bit_length()-1
        return (((left << (gap+1)) | 1) << k) | (right ^ (1 << k))

    def profile(self, x, y, records=None):
        B = self.B
        s = len(y)
        z = min(len(x), s+1)+1
        row = [(z, self.encode(y[i:i+B], [0]*len(y[i:i+B]))) for i in range(0, s, B)]
        for i, c in enumerate(x):
            current = []
            prev, H, start = z, 0, 0
            for base, code in row:
                _, _, size, span, first_letter = self.meta[code]
                if first_letter == c:
                    H = prev
                assert H <= base
                flag = min(2, base-H)
                first, offset, second, end, take = self.trans[code][c, flag]
                if records is not None:
                    records.append((i, start, 1, size, take))
                self.stats["lookup"] += 1
                self.append(current, min(base, H+1), first)
                if second:
                    self.append(current, base+offset, second)
                    H = base+end
                prev = base+span
                start += size
            row, z = current, 1
            assert len(row) <= 1+2*(2*s+2)//B
        assert "".join(self.meta[code][0] for base, code in row) == y
        return [z] + [base+v for base, code in row for v in self.meta[code][1]]

    def append(self, current, base, code):
        assert self.meta[code] is not None
        if current:
            old, oldcode = current[-1]
            gap = base-old-self.meta[oldcode][3]
            assert gap >= 0
            self.stats["jump_above_B"] += int(gap > self.B)
            weight = (self.meta[oldcode][2] + self.meta[code][2]
                      + base + self.meta[code][3] - old)
            if weight <= self.B:
                merged = self.merge(oldcode, code, gap)
                assert self.meta[merged] is not None
                current[-1] = old, merged
                self.stats["merges"] += 1
                return
        current.append((base, code))
