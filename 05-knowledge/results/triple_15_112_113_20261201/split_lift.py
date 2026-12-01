"""Check the projection from the split unit circle and the lifted 15-cycle."""
from itertools import combinations

p = 113
units = set(range(1, p))
inv = lambda a: pow(a, -1, p)
rotations = {1, 15, 98, 112}
factors = {frozenset(t*h % p for h in rotations) for t in units}
assert len(factors) == 28 and set.union(*(set(d) for d in factors)) == units
for steps in factors:
    t = min(steps)
    assert set(steps) == {t, -t % p, 15*t % p, -15*t % p}
    assert (t*inv(15*t) - 15*t*inv(t)) % p == -30 % p

points = [(0,0),(1,1),(2,2),(7,70),(43,92),(91,77),(81,90),(23,72),(18,29),(105,10)]
expected = set()
for i in range(5):
    expected |= {tuple(sorted(pair)) for pair in
                 [(i,(i+1)%5), (i,i+5), (i+5,5+(i+2)%5)]}
edges = {(i,j) for i,j in combinations(range(10),2)
         if (points[i][0]-points[j][0])*(points[i][1]-points[j][1]) % p == 1}
assert len({u for u,v in points}) == 10 and edges == expected and len(edges) == 15

periods = [(8,7),(-7,8),(-8,-7),(7,-8)]
assert all((m+15*n)%p==0 for m,n in periods)
assert {(m-15*n)%p for m,n in periods} == {14,16,p-14,p-16}
steps = [1]*8 + [15]*7
u, v = 0, 0
seen = set()
for _ in range(p):
    for a in steps:
        assert (u,v) not in seen
        seen.add((u,v))
        u, v = (u+a)%p, (v+inv(a))%p
assert len(seen)==1695 and (u,v)==(0,0)
print("28 grids. Induced Petersen: 15 of 45 pairs. Shortest odd quotient cycle lifts to length 1695.")
