"""Directed shortest separating subsequence by excess over ambient absence."""
from itertools import product


def next_table(s, alphabet):
    m = len(s)
    result = [None] * (m+1)
    row = {c:m+1 for c in alphabet}
    result[m] = row
    for i in range(m-1,-1,-1):
        row = row.copy()
        if s[i] in row:
            row[s[i]] = i+1
        result[i] = row
    return result


def separator(v, u):
    """Return minimum length present in v, absent from u (None if none)."""
    n,m = len(v),len(u)
    alphabet = sorted(set(v))
    if not alphabet:
        return None
    sn=next_table(v,alphabet)
    tn=next_table(u,alphabet)
    i=0
    for c in v:
        i=tn[i][c]
        if i==m+1:
            break
    else:
        return None
    h=[0]*(m+2)
    for j in range(m,-1,-1):
        h[j]=1+min(h[tn[j][c]] for c in alphabet)
    layer=[n+1]*(m+2)
    layer[0]=0
    for e in range(n-h[0]+1):
        following=[n+1]*(m+2)
        for j in range(m+1):
            if layer[j]>n:
                continue
            for c in alphabet:
                s=sn[layer[j]][c]
                if s>n:
                    continue
                after=tn[j][c]
                extra=1+h[after]-h[j]
                assert extra in (0,1)
                table=(layer,following)[extra]
                table[after]=min(s,table[after])
        if layer[-1]<=n:
            return h[0]+e
        layer=following
    raise AssertionError("full v separates")


def explicit(v,u):
    def embeds(w,s):
        chars=iter(s)
        return all(x in chars for x in w)
    return min((len(w) for mask in product([False,True],repeat=len(v)) if not embeds(w:="".join(c for c,b in zip(v,mask) if b),u)), default=None)


if __name__=="__main__":
    for alphabet,maxlen in [("01",6),("abc",4)]:
        words=["".join(p) for i in range(maxlen+1) for p in product(alphabet,repeat=i)]
        for v in words:
            for u in words:
                assert separator(v,u)==explicit(v,u),(v,u)
        print(alphabet,maxlen,len(words)**2)
