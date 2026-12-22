"""Profile splitting and reverse traversal shared by the two solvers."""


class Witness:
    # The implementations specify their thin-rectangle cutoff and profile routine.
    def solve(self, x, y):
        """Return one-based increasing source indices, or None for containment."""
        a, s = len(x), len(y)
        if not a:
            return None
        if not s:
            return [1]
        if min(a, s) > self.thin:
            self.stats["cut"] += 1
            mid = a // 2
            infinity = a + 1

            def finite(w, z):
                M = min(len(w), s + 1) + 1
                return [infinity if v == M else v for v in self.profile(w, z)]

            P = [0] + finite(x[:mid], y)
            Q = finite(x[mid:][::-1], y[::-1])[::-1] + [0]
            best, j = min((p + q, t) for t, (p, q) in enumerate(zip(P, Q)))
            if best >= infinity:
                return None
            self.stats["exterior" if j in (0, s+1) else "interior"] += 1
            L = self.solve(x[:mid], y[:j-1]) if j else []
            R = self.solve(x[mid:], y[j:]) if j <= s else []
            assert L is not None and R is not None and len(L) + len(R) == best
            return L + [mid + i for i in R]
        records = []
        d = self.profile(x, y, records)[-1]
        if d == min(a, s+1) + 1:
            return None
        i, j, result = a, s, []
        for h, l, rows, cols, bits in reversed(records):
            while h < i <= h+rows and l < j <= l+cols:
                index = (i-h-1)*cols + (j-l-1)
                if (bits >> index) & 1:
                    result.append(i)
                    while j and y[j-1] != x[i-1]:
                        j -= 1
                    j -= 1
                i -= 1
            if j <= 0:
                break
        if j == 0:
            assert i > 0
            result.append(i)
        assert j <= 0 and len(result) == d
        return result[::-1]
