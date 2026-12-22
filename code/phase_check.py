"""Check the binary arch language against explicit deletion subsequences."""
from itertools import product
from random import Random


def reverse_arches(u):
    i=len(u)
    blocks=[]
    while i:
        last=u[i-1]
        j=i-1
        while j>=0 and u[j]==last:
            j-=1
        if j<0:
            break
        blocks.append((u[j],i-j-1))
        i=j
    blocks.reverse()
    return u[:i],blocks


def minimum_source_prefix(source,target):
    """Return first prefix hitting some ambient shortest absent word, or infinity."""
    n=len(source)
    inf=n+1
    next_pos=[[inf]*(n+2) for _ in range(2)]
    for i in range(n-1,-1,-1):
        b=int(source[i])
        next_pos[b][i]=i+1
        next_pos[1-b][i]=next_pos[1-b][i+1]
    remainder,blocks=reverse_arches(target)
    val=[next_pos[c][0] if str(c) not in remainder else inf for c in (0,1)]
    for a,length in blocks:
        c=int(a)
        newer=[inf,inf]
        newer[c]=next_pos[c][min(val)]
        if length==1:
            newer[1-c]=next_pos[1-c][val[1-c]]
        val=newer
    return min(val)


def greedy(w,s):
    i=0
    for c in w:
        i=s.find(c,i)
        if i<0:return len(s)+1
        i+=1
    return i


def audit():
    words=["".join(w) for k in range(7) for w in product("01",repeat=k)]
    total=0
    for u in words:
        k=1
        while True:
            short=["".join(w) for w in product("01",repeat=k)]
            absent=[w for w in short if greedy(w,u)>len(u)]
            if absent:break
            k+=1
        for v in words:
            assert minimum_source_prefix(v,u)==min(greedy(w,v) for w in absent)
            total+=1
    print("explicit source prefix vs independent absence oracle",total)
    rng=Random(874639)
    N=100000
    ratios=[]
    for _ in range(12):
        u=format(rng.getrandbits(N),f"0{N}b")
        v=format(rng.getrandbits(N),f"0{N}b")
        ratios.append(minimum_source_prefix(v,u)/N)
    print("independent source/target pairs:",len(ratios),"N",N,"mean first prefix ratio",sum(ratios)/len(ratios),"range",min(ratios),max(ratios))


if __name__=="__main__":
    audit()
