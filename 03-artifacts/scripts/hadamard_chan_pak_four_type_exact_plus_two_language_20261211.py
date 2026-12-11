"""Symbolic alphabet extension for the tournament +2 port ladder."""
from collections import Counter
from functools import lru_cache
from itertools import permutations
from pathlib import Path
from runpy import run_path

ctx=run_path(str(Path(__file__).with_name(
    'hadamard_chan_pak_unbounded_genuine_ports_symbolic_prefix_20261211.py')))
B,R,E,fix,sub=(ctx[k] for k in ('B','R','E','fix','sub'))
alpha=(2,3,10,11)
alltypes=15
def allowed(v,enter):
    if v==-1:
        return alltypes
    i=fix.index(v)
    return sum(1<<j for j,k in enumerate(alpha) if ((k>>i)&1)!=enter)
tags=tuple(sorted({(allowed(a,True),allowed(b,False))
                   for a in (-1,)+fix for b in (-1,)+fix
                   if allowed(a,True) and allowed(b,False)}))
def tensor(rev):
    def arc(a,b):
        if a==-1 or b==-1:
            return True
        return (0 if rev else 1) in B[a] if b==E else b in B[1 if rev else 0] if a==E else b in B[a]
    @lru_cache(None)
    def gap(a,b):
        q=Counter()
        for s in sub:
            rr=tuple(int(i in s) for i in R)
            if s and not arc(s[-1],b):
                continue
            if (arc(a,s[0]) if s else arc(a,b)):
                q[rr+(0,)*len(tags)]+=1
            first,last=allowed(a,True),alltypes if s else allowed(b,False)
            if first and last:
                q[rr+tuple(int(tag==(first,last)) for tag in tags)]+=1
        return q
    out=Counter()
    for w in permutations(fix):
        W=(-1,)+w+(-1,)
        D={(0,)*(5+len(tags)):1}
        for a,b in zip(W,W[1:]):
            C=Counter()
            for i,x in D.items():
                for j,y in gap(a,b).items():
                    C[tuple(s+t for s,t in zip(i,j))]+=x*y
            D=C
        for k,v in D.items():
            if all(k[:5]):
                out[k]+=v
    return out

lo,hi=tensor(False),tensor(True)
result={k:hi[k]-lo[k] for k in lo.keys()|hi.keys() if hi[k]!=lo[k]}
expect={}
for use_x in (0,1):
    for use_y in (0,1):
        expect[(1,)*5+tuple(use_x*(tag==(5,12))+use_y*(tag==(3,15))
                            for tag in tags)]=2
assert result==expect
print(len(lo),len(hi),result)
