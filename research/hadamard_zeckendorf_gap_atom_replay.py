"""Check depth-H atomic cylinder dynamics and the marked prime alias."""
from collections import Counter
from math import isqrt

H = 14
P = 1 << 160
A = (isqrt(5*P*P)-P)//2
left, right = 0, -1
pins = {}
for h in range(1,H+1):
    n = (1<<h)-1
    d,b = divmod(n*A,P)
    assert b > n and P-b > n
    pins[h] = (d,b)

def contains(h,r):
    return h in (left,right) or r % (1<<h) == pins[h][0]

def mass(pairs,H):
    return Counter({p:n for p,n in pairs.items() if n})

incremental = Counter({(left,right):1})
for h in range(1,H+1):
    incremental = Counter({p:2*n for p,n in incremental.items()})
    addr,b = pins[h]
    r = sorted([(pins[j][1],j) for j in range(1,h) if contains(j,addr)] + [(0,left),(P,right)])
    i = next(i for i,(cut,_) in enumerate(r) if cut>b)
    a,z = r[i-1][1],r[i][1]
    incremental[a,z] -= 1
    incremental[a,h] += 1
    incremental[h,z] += 1
    brute = Counter()
    for addr in range(1<<h):
        cuts = [left] + sorted([j for j in range(1,h+1) if contains(j,addr)],key=lambda j:pins[j][1]) + [right]
        brute.update(zip(cuts,cuts[1:]))
    assert incremental == brute
    assert len(brute) == 2*h+1
    assert sum(brute.values()) == (1 << (h+1))-1

def triangle(row):
    readings, signs = [], []
    while len(row)>1:
        readings.extend(row)
        diff = [b-a for a,b in zip(row,row[1:])]
        signs.extend((d>0)-(d<0) for d in diff)
        row = list(map(abs,diff))
    return readings + row, signs

g, s = triangle([2,3,5,7,11])
b, t = triangle([2,3,5,7,431])
assert s==t and all((x-y)%105==0 for x,y in zip(g,b))
assert (g[-1],b[-1]) == (1,421)
assert all(431 % i for i in range(2,isqrt(431)+1))
print("14 exact cylinder depths; all-prime apex 1 versus 421")
