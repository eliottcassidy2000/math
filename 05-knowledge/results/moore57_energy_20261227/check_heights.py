"""All-order physical profiles at H <= 255 and finite inputs to HEIGHTS.md."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"04-computation"/"experiments"))
import torus_56_moore as census

H,carry,mul,poly=census.H,census.carry,census.mul,census.poly
mixed=set()
for mask in range(1,511):
    T=[2,4,1,16,32,8]
    for k,(i,j) in enumerate(product(range(3),range(3,6))):
        if mask>>k&1:
            i,j=j,i
        T[i]|=1<<j
    z=poly(T)
    if H(z)<18:
        mixed.add(z)
assert mixed=={(1,6,1)}
print("nonuniform cross profiles below 18",sorted(mixed))

S=census.compute(255)
def read(z,u):
    return sum(x*pow(u,i,71) for i,x in enumerate(z))%71

def step(z,n):
    for i in range(n):
        z=carry(z)
    return z

def physical(z):
    return z in S[H(z)]

def fiber(t,d):
    lo,hi=(t-1)*2**d,(t+1)*2**d
    assert hi<=256
    return [(h,z,step(z,d)) for h in range(lo+1,hi,2)
            for z in sorted(S[h]) if step(z,d) in S[t]]

for h in range(1,256,2):
    for z in S[h]:
        assert H(z)==h
        if h<=43:
            assert physical(carry(z))==(h not in (13,15,41,43) and z!=(1,3,3,1))
for t,dmax in [(29,3),(35,2),(57,2),(71,1)]:
    for d in range(1,dmax+1):
        hits=fiber(t,d)
        print("target, depth, hits",t,d,hits)
        assert hits==([(115,(1,11,19,2),(1,24,2))] if (t,d)==(57,1) else [])
for h in [15,29,57,71,113]:
    print("height, input profiles, output profiles",h,sorted(S[h]),sorted(set(map(carry,S[h]))))
assert all(not physical(carry(z)) for h in (15,57,71,113) for z in S[h])

p=(1,6,1)
for i in range(3):
    p=mul(p,(1,1))
assert H(p)==459
print("exceptional chain",[(H(step(p,i)),step(p,i)) for i in range(4)])
assert [physical(step(p,i)) for i in (1,2,3)]==[False,False,True]

def signatures(points):
    groups=defaultdict(list)
    for h in range(1,256,2):
        for z in sorted(S[h]):
            groups[h,tuple(read(z,u) for u in points)].append(z)
    return groups

print("profiles",sum(len(S[h]) for h in range(1,256,2)))
for points in [(56,),(56,14),(56,15)]:
    G=signatures(points)
    duplicates=[(k,L) for k,L in G.items() if len(L)>1]
    print("points, signatures, first collision",points,len(G),duplicates[:1])
    if len(points)>1:
        assert not duplicates
    else:
        assert duplicates[0]==((87,(66,)),[(1,13,13,1),(1,43)])
P=mul((1,1),(1,12,1))
Q=poly((16,5,17,7,170,79,31,111))
assert P==(1,13,13,1) and Q==(1,43)
assert physical(carry(P)) and not physical(carry(Q))
for z in (P,Q):
    print("polynomial, 56,14,-15,carry,physical",z,read(z,56),read(z,14),
          sum(x*(-15)**i for i,x in enumerate(z)),carry(z),physical(carry(z)))
