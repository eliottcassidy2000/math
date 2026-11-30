#!/usr/bin/env python3
"""Run ./profiles first and pipe the output to this independent decoder check."""
from collections import Counter
from itertools import combinations
from math import gcd
import sys


def norm(d):
    r=d%65
    return min(r,65-r)


def bit(d):
    return 1<<(norm(d)-1)


def mask(S):
    b=0
    for i,j in combinations(S,2):
        x=bit(i-j)
        assert not (b&x)
        b|=x
    return b


def mult(a,m):
    return sum(bit(a*d) for d in range(1,33) if m>>(d-1)&1)


profiles={}
for line in sys.stdin:
    if not line.startswith('witness'): continue
    _,s,*words=line.split()
    S=[tuple(map(int,w.rstrip(',').split(','))) for w in words]
    profiles.setdefault(int(s),[]).append(dict(zip((mask(t) for t in S),S)))
assert sum(map(len,profiles.values()))==220
assert [len(profiles[i]) for i in (1,5,13)]==[8,4,2]
for s,Xs in profiles.items():
    for X in Xs: assert (sum(X)|bit(s)|bit(2*s))==(1<<32)-1
# Representatives normalize a local shift by a unit, independently at each cell.
P=[(s,tuple(sorted(X))) for s in (1,5,13) for X in profiles[s]]
allowed=[]
for i,(s,X) in enumerate(P):
    for j,(t,Y) in enumerate(P):
        for a in range(1,33):
            if gcd(a,65)!=1 or norm(a*s)==t: continue
            bad=bit(t+a*s)|bit(t-a*s)
            for x in X:
                y=mult(a,x)
                if y in Y and not y&bad:
                    allowed.append((i,j,a,x,y))
assert len(allowed)==72
assert {(i,j) for i,j,*r in allowed}=={(12,13),(13,12)}
print('14 normalized local profiles; 72 admissible directed affine types, all crossing the same pair')

V=list(combinations(range(5),2))
E={(i,j) for i,j in combinations(range(10),2) if not set(V[i])&set(V[j])}
out=[set() for _ in V]
for i,j in combinations(range(10),2):
    x,y=(j,i) if (i,j) in E else (i,j)
    out[x].add(y)
assert list(map(len,out))==[6,5,4,3,6,5,4,5,4,3]
for start in range(10):
    reached={start}
    for _ in range(9): reached|=set.union(*(out[v] for v in reached))
    assert len(reached)==10
B=[[2 if i==j else 1 if i//10!=j//10 else
    5 if tuple(sorted((i%10,j%10))) in E else 0 for j in range(50)] for i in range(50)]
assert all(sum(r)==57 for r in B)
assert all(sum(B[i][k]*B[k][j] for k in range(50))+B[i][j]==65+56*(i==j)
           for i in range(50) for j in range(50))

# Choose the 4:6 Petersen cut. The only omissions are the three same-shore edges.
cut=sorted((i,j) for i,j in E if (i<4)!=(j<4))
assert len(cut)==12
assert all(any(all((u in removed or v in removed or ((x>>u)^(x>>v))&1) for u,v in E)
                   for x in range(1024)) == (False) for removed in combinations(range(10),2))
assert any(all(u in {0,1,2} or v in {0,1,2} or ((x>>u)^(x>>v))&1 for u,v in E) for x in range(1024))
assert max(sum((x>>i&1)!=(x>>j&1) for i,j in E) for x in range(1024))==12
colors=[0]*10
def edge_color(i):
    if i==len(cut): return []
    u,v=cut[i]
    for c in (1,2,4):
        if c&(colors[u]|colors[v]): continue
        colors[u]^=c; colors[v]^=c
        tail=edge_color(i+1)
        if tail is not None: return [c.bit_length()-1]+tail
        colors[u]^=c; colors[v]^=c
    return None

S=[(0,2,5,42,61),(0,8,20,38,49),(0,1,15,22,32)]
assert any(set(X)==set(map(mask,S)) for X in profiles[13])
g=[set() for _ in range(650)]
def add(i,x,j,y):
    u,v=i*65+x%65,j*65+y%65
    assert u!=v
    g[u].add(v)
    g[v].add(u)
for i in range(10):
    for x in range(65): add(i,x,i,x+(13 if i<4 else 26))
for (i,j),c in zip(cut,edge_color(0)):
    for x in range(65):
        for delta in S[c]: add(i,x,j,x+delta)
assert Counter(map(len,g))=={17:260,12:390}
assert all((v in g[u])+len(g[u]&g[v])<=1 for u,v in combinations(range(650),2))
print('50-address quotient exact; 650-site partial block, 4550 edges, girth at least five')
print('Unfilled high-valency interfaces:',sorted(E-set(cut)))
