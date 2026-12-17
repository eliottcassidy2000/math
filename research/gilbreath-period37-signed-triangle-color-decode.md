# Period-37 signed triangles: exactly eighteen color collisions

Build the signed, colored complete double graph on antipodal direction pairs as in the [switch-graph construction](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md). A triangle chooses one of the two edges at each of its three pairs. A positive triangle has even sheet-switch parity and lifts to two triangles. A negative one lifts to one six-cycle.

**Exact readout.** The unordered triple of edge colors always determines the switch parity. Among the 6,528 signed triangles, 6,492 are determined uniquely by their color triple. The other 36 triangles occur in 18 double fibers, all negative. In each double fiber the two triangles have disjoint vertex sets. The 18 exceptional triples form one Frobenius orbit. Consequently no mark is needed to distinguish the two lift types; one bit, queried only for one of the 18 exceptional triples, is both necessary and sufficient to locate a triangle.

This differs slightly from the two-color result. There the color pair always locates the negative digon. Here the three-color read still preserves the lift geometry, but can forget the physical location. This is an exact signed-cover instance of separating the *type* of a gluing from its *address*.

## Short exact replay

Use the binary field operations in the [37-direction certificate](https://github.com/eliottcassidy2000/math/blob/35dc82992bdc584e1b274030b123fc946877355f/research/gilbreath-prime-37-sharp-nine-parity-bits-via-missing-cubic-coset.md). The color is the power-511 label, not its logarithm. This directly computes all 8 sheet choices for each of the 816 base triangles and checks the fibers, including a named collision.

```python
from itertools import combinations, product
from collections import Counter,defaultdict
t=[Pw(z,i)[1] for i in range(37)]
a={}
for i,j in combinations(range(1,19),2):
    inv=Pw((m(t[i],t[j]),0),q-2)[0]
    a[i,j]=[Pw((m(t[k],inv),0),511)[0] for k in (j-i,i+j)]
families=defaultdict(list)
for i,j,k in combinations(range(1,19),3):
    for x,y,zbit in product(range(2),repeat=3):
        key=tuple(sorted((a[i,j][x],a[j,k][y],a[i,k][zbit])))
        assert len(set(key))==3
        families[key].append(((i,j,k),x^y^zbit))
assert Counter(tuple(Counter(s for tri,s in F)[j] for j in range(2))
               for F in families.values()) == {(1,0):3264,(0,1):3228,(0,2):18}
double={c for c,F in families.items() if len(F)==2}
assert all(not set(families[c][0][0]) & set(families[c][1][0]) for c in double)
c=(9029,110526,221120)
assert families[c]==[((1,2,11),1),((6,16,18),1)]
orbit=set()
while c not in orbit:
    orbit.add(c)
    c=tuple(sorted(m(x,x) for x in c))
assert orbit==double
```

This is a finite theorem on the auxiliary register, not a statement about prime-gap height.
