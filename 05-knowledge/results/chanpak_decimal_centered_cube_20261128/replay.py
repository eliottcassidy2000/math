"""Exact controls for the centered cubic clock and edge-triple comparison."""
from itertools import combinations, permutations

def v2(n):
    assert n
    return (abs(n) & -abs(n)).bit_length() - 1

checks = 0
for k in range(1, 19):
    for u in range(1, 256, 2):
        delta = (1 << k) * u
        gaps = [(sigma+delta)**3 - (sigma-125*delta) for sigma in (-1, 1)]
        assert ((1+delta)**3-(-1+delta)**3) - 2 == 6*delta**2
        assert min(map(v2, gaps)) == (2*k if k < 7 else 15 if k == 7 else k+7)
        checks += 1

mod = 2**15
u = 1
seen = set()
while u not in seen:
    seen.add(u)
    nxt = -125*u % 256
    for sign in (-1,1):
        assert (sign+128*u)**3 % mod == (sign+128*nxt) % mod
    u = nxt
assert u == 1 and len(seen) == 64

def lift(sign, u, r):
    n = 2**r
    q = lambda v: 1+sign*3*v+128*v*v
    both = [v for v in (u, u+n) if q(v) % (2*n) == 0]
    assert len(both) == 1
    return both[0]
roots = [1, 1]
for r in range(1, 128):
    roots = [lift(sign, u, r) for sign,u in zip((1,-1),roots)]
    assert sum(roots) == 2**(r+1)
assert [u % 4 for u in roots] == [1,3]

edges = list(combinations(range(5),2))
index = {p:i for i,p in enumerate(edges)}
def arc(t, i, j):
    return i < j if (t >> index[tuple(sorted((i,j)))]) & 1 == 0 else i > j
def regular(t):
    return all(sum(arc(t,i,j) for j in range(5) if i!=j)==2 for i in range(5))
def act(t,g):
    z=0
    for i,j in edges:
        p,q=g[i],g[j]
        if arc(t, i, j) != (p<q):
            z |= 1 << index[tuple(sorted((p,q)))]
    return z

ts = [t for t in range(1024) if not regular(t)]
regs = [t for t in range(1024) if regular(t)]
assert len(ts) == 1000 and len(regs) == 24
assert {act(regs[0],g) for g in permutations(range(5))} == set(regs)
g5 = (1,2,3,4,0)
for g,n,m in ((g5,0,0),((1,2,0,3,4),16,1),((1,0,2,3,4),0,64)):
    assert sum(act(t,g)==t for t in ts) == n
    assert sum({i,j}=={g[i],g[j]} for i,j in edges)**3 == m
# Count 5 on four vertices with just the arc 3->0 reversed from the order.
assert sum(all((p[i]<p[i+1]) != ({p[i],p[i+1]}=={0,3}) for i in range(3))
           for p in permutations(range(4))) == 5
print(f"{checks} midpoint checks, {len(seen)} clock phases, 254 Hensel lifts, and orbit split passed")
