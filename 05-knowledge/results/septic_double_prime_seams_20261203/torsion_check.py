"""Exact group-image partitions on Mazur's rational torsion list."""
from collections import Counter, defaultdict
from itertools import permutations
from math import gcd, lcm, prod


groups = [(i,) for i in (1,2,3,4,5,6,7,8,9,10,12)] + [(2,i) for i in (2,4,6,8)]
bounds = [21,13,9,7,5,5,3,3,2,2,2,9,5,3,2]
selected = {5,7,9,13,21}


def image(group, multiplier):
    factors = [a // gcd(a,multiplier) for a in group]
    return tuple(a for a in factors if a>1) or (1,)


def automorphisms(rows):
    return sum(all((rows[i] >> j & 1) == (rows[s[i]] >> s[j] & 1)
                   for i in range(5) for j in range(5))
               for s in permutations(range(5)))


if __name__ == "__main__":
    for p, target in [(2,8),(3,11),(5,13),(7,14),(11,15)]:
        fibers = defaultdict(set)
        limits = defaultdict(list)
        for group, bound in zip(groups,bounds):
            sig = tuple(prod(image(group,m*p)) for m in (2,7))
            im = image(group,p)
            assert lcm(*sig) == prod(im)
            fibers[sig].add(im)
            limits[im].append(bound)
        assert len(fibers)==target and all(len(s)==1 for s in fibers.values())
        if p==2:
            assert {g[0]:max(v) for g,v in limits.items()} == {1:21,2:7,3:9,4:3,5:5,6:2,7:3,9:2}
        print(p, len(fibers))
    assert Counter(image(g,2) for g,b in zip(groups,bounds) if b in selected) == {(1,):3,(2,):2,(3,):2,(5,):1}
    assert [g for g in groups if prod(g)%3==0 and prod(gcd(i,2) for i in g)==4] == [(2,6)]
    assert [automorphisms(g) for g in [(14,28,24,16,1),(14,28,8,16,5)]] == [1,1]
