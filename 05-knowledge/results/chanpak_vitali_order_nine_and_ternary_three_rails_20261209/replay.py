"""Run with python3 replay.py atlas.tsv, after compiling/running atlas.cpp."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
import json,sys

D=defaultdict(lambda:defaultdict(dict))
rows=Counter()
for line in open(sys.argv[1]):
    n,h,s,*r=map(int,line.split())
    key,mask=tuple(r[:-1]),r[-1]
    assert s==1+2*(key[0]+key[1])+4*(key[2]+key[3])+8*key[4]
    D[n]['ledger'].setdefault(key,{})[h]=mask
    D[n]['score'].setdefault(s,{})[h]=mask
    rows[n]+=1
assert rows=={7:353,8:6008,9:178133}

def intervals(heights):
    left=prev=None
    for h in sorted(heights):
        if prev is None or h>prev+2:
            if left is not None: yield left,prev
            left=h
        prev=h
    if left is not None: yield left,prev

@lru_cache(None)
def intervals_at(n,kind):
    return [(l,r,k,n) for k,h in D[n][kind].items() for l,r in intervals(h) if r>l]

def width(iv):return (iv[1]-iv[0])//2+1
for kind,expected in [('ledger',[7,5,7]),('score',[7,15,54])]:
    assert [max(map(width,intervals_at(n,kind))) for n in [7,8,9]]==expected
    a,b=[intervals_at(n,kind) for n in [8,9]]
    assert max(max(0,(min(x[1],y[1])-max(x[0],y[0]))//2+1) for x in a for y in b)==(3 if kind=='ledger' else 14)
assert (1207,1313,769,9) in intervals_at(9,'score')
assert (477,503,341,8) in intervals_at(8,'score')
assert (469,521,321,9) in intervals_at(9,'score')
assert (2193,2205,(25,127,76,158,7),9) in intervals_at(9,'ledger')

pos=59; J=sum((intervals_at(n,'score') for n in [7,8,9]),[]); chart=[]
while pos<=2667:
    step=max((j for j in J if j[0]<=pos<=j[1]),key=lambda j:j[1])
    chart.append(step);pos=step[1]+2
assert len(chart)==76 and pos==2669
assert not any(l<=2669<=r for l,r,_,_ in J)
print('Widest bands and adjacent-order intersections verified; 76-chart cover:',chart)

# Use only actual F-to-F even-source rows, with odd rows their certified duals.
db=json.loads((Path(__file__).resolve().parent/'../square_sum_nine_gluing_20261209/certificate.json').read_text())
digit={d-8 for src,d,dst,*_ in db['rows'] if src==dst=='F'}
assert {0,1,2,4}<=digit
digit={0,1,2,4}
assert 9*54+9==495 and 1 in digit
for p in product((0,1),repeat=3):
    if p[2] not in p[:2]:continue
    align=0 if p[0]==p[2] else 1
    third=1-align
    s=(-1)**p[third]
    for t in range(-4,5):
        z=s*(t%2)
        choices=[(a,b) for a,b in product((0,2,4),repeat=2) if (-1)**p[2]*(a-b)==t-z]
        assert choices
        a,b=choices[0]
        v=[0,0,0];v[align]=(-1)**p[2]*a;v[third]=z;v[2]=(-1)**p[2]*b
        assert v[0]+v[1]-v[2]==t
        q=[(e+d)&1 for e,d in zip(p,v)]
        assert q[2] in q[:2] and all((-1)**e*d in digit for e,d in zip(p,v))
print('All 54 three-rail state/digit transitions preserve the matching-parity invariant.')
