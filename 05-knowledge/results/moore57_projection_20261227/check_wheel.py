"""Exact local controls for WHEEL.md, no enumeration of projections."""
from itertools import permutations, product
from math import comb

for x, y, r in [(7, 9, 1), (-8, -8, -1)]:
    assert 17*x+16 == 15*y
    assert y*y-y == 72 and pow(y,35,71) == r%71
    assert (2*y-1+32*(2*x+1))%71 == 0
    assert (-2*r+38*(2*x+1))%71 == 0


def edge(a, b, c=1):
    return tuple(c*(int(i==a)-int(i==b))%71 for i in range(56))


def test(w):
    assert all(sum(bool(t) for t in u)==2 and sum(u)%71==0 for u in w)
    covered = sum(any(col) for col in zip(*w))
    bad = [i for i,(u,v) in enumerate(zip(w,w[1:]+w[:1]))
           if sum(a!=b for a,b in zip(u,v))!=2]
    return covered,bad


for c in range(1,71):
    assert test([edge(i,0,c) for i in range(1,56)]) == (56,[])
assert test([edge(i%2+1 if i<54 else 3,0) for i in range(55)]) == (4,[])
assert test([edge(i,i+1,(-1)**i) for i in range(55)]) == (56,[54])
print("70 scalar stars pass; three-leaf example misses 52 slots; path fails only last comparison")
print("directed and wheel comparisons", comb(53,2)*2*comb(56,2), comb(53,2)*110)

# Independent exhaustive tree test on six vertices. Generate trees from all
# length-four Prufer words. Fix the first edge to remove cyclic rotations.
def tree(w):
    available = set(range(6))
    t = []
    for i,a in enumerate(w):
        leaf = min(available-set(w[i:]))
        t.append({a,leaf})
        available.remove(leaf)
    return t+[available]


n = good = 0
for w in product(range(6),repeat=4):
    t = tree(w)
    yes = any(all(a&b for a,b in zip((t[0],)+p,p+(t[0],))) for p in permutations(t[1:]))
    assert yes == bool(set.intersection(*t))
    n += 1
    good += yes
assert (n,good)==(1296,6)
print("six-slot labelled trees",n,"with cyclic edge list",good)

assert 17*17*56+16**2-16*15-15**2 == 71*15**2
assert [n for n in range(52,194) if n%71==52] == [52,123]
assert 42+4*14+51 > 123
assert 19+33 == 52 and 19*5+33*3 == 194
assert 2968*52==154336 and 2968*52+92*142 == 167400
print("binary energy", 2968*52, "first unexcluded larger score", 2968*52+92*142)
