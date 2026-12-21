# Hamilton cycles in the Paley(27) minority torus come in 77 chiral pairs

The directed graph on the 27 vertices is the Cartesian cube of the directed triangle, by the [cubical coordinate proof](https://github.com/eliottcassidy2000/math/blob/9f3a720df2c3ba117b374ecae3e3f6c551e22b5d/research/hardy-paley27-minority-cubical-torus-and-liftable-symmetries.md). Its graph symmetry group is G=F3³⋊S3; the subgroup respecting the full Paley tournament is G⁺=F3³⋊A3. [Shannon counted](https://github.com/eliottcassidy2000/math/blob/a0fb52b194d74317cdd920598c834bb6b5b2a1b2/research/shannon-paley27-minority-ternary-cube-hamiltonian-translation-orbits.md) 462 translation orbits of directed Hamilton cycles. **The induced S3 action on those 462 orbits is free.** Thus there are exactly 77 orbits under G and 154 under G⁺. In this precise sense every cycle is chiral: all 77 orbits split, including those with repeated or equal winding coordinates.

## A coordinate permutation cannot be a Hamilton rotation

A symmetry f of a directed Hamilton cycle acts as a rotation on 27 vertices. Its order is a power of three, and any nonidentity such rotation acts without fixed vertices. Write f(x)=P x+a for a coordinate permutation P. Transpositions are excluded by order. If P is a three-cycle then f³ translates by (sum a)(1,1,1), so f has order at most nine. Rotation by k positions with order dividing nine requires 3|k. Each step along the cycle increases the sum of coordinates by 1 modulo three. Thus sum a≡k≡0 modulo three. But the image of I−P is precisely the plane sum a=0, so f has a fixed vertex: contradiction. Hence every stabilizer consists entirely of translations. The argument is also valid for the p-fold Cartesian product of the directed p-cycle for any odd prime p: a nonidentity p-power coordinate permutation is a p-cycle, its affine lift has order at most p², and p^(p−2)|k forces sum a=0.

## Integer winding classes

A Hamilton cycle lifts in the integer cubical grid to a path of displacement (3a,3b,3c) with a+b+c=9, each positive. Direct matching enumeration gives these unordered windings:

| Winding | Cycles | Graph symmetry orbits | Tournament symmetry orbits |
|---|---:|---:|---:|
| (1,2,6) | 54 | 1 | 2 |
| (1,3,5) | 756 | 6 | 12 |
| (1,4,4) | 648 | 4 | 8 |
| (2,2,5) | 1188 | 8 | 16 |
| (2,3,4) | 8532 | 56 | 112 |
| (3,3,3) | 324 | 2 | 4 |

The missing positive partition (1,1,7) is impossible without enumeration: an individual direction can supply at most 2 edges in each of its nine length-three coordinate fibers, or there would be a short closed cycle. So any winding coordinate is at most 6. When three winding numbers differ, the two orientations of their order distinguish the paired G⁺ classes within a G orbit. A tie removes this test, but not the splitting. This is an explicit test that homology and geometry retain different information; these are cycles in a special subgraph, not a census for the full tournament.

## Replay

```python
from itertools import product
from collections import Counter
V=list(product(range(3),repeat=3))
layers=[[x for x in V if sum(x)%3==t] for t in range(3)]
def step(x,i):return tuple((u+(j==i))%3 for j,u in enumerate(x))
def match(L):
    def gen(k,used,m):
        if k==9:
            yield dict(m);return
        x=L[k]
        for i in range(3):
            y=step(x,i)
            if y not in used:
                yield from gen(k+1,used|{y},m+[(x,y)])
    return list(gen(0,set(),[]))
M=list(map(match,layers))
assert list(map(len,M))==[42,42,42]
C=Counter(); S=Counter()
def plus(x,y):return tuple((a+b)%3 for a,b in zip(x,y))
lines=[(1,1,1),(1,2,0),(1,0,2),(0,1,2)]
for a,b,c in product(*M):
    P=a|b|c
    x=(0,0,0)
    for k in range(1,28):
        x=P[x]
        if x==(0,0,0): break
    if k!=27: continue
    h=tuple(sorted(sum(step(x,i)==P[x] for x in V)//3 for i in range(3)))
    C[h]+=1
    S[h]+=1+2*sum(all(P[plus(x,d)]==plus(P[x],d) for x in V) for d in lines)
assert dict(C)=={(1,2,6):54,(1,3,5):756,(1,4,4):648,
                 (2,2,5):1188,(2,3,4):8532,(3,3,3):324}
assert [S[h]//162 for h in sorted(S)]==[1,6,4,8,56,2]
```
