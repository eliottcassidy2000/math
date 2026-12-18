# The first triangle/pentagon palette alias in the full outer-chord cap

In the [outer-chord square-sum cap](https://github.com/eliottcassidy2000/math/blob/3fffed48d1241db25c861033f597778558eedfd2/research/riemann-outer-chord-cap-affine-odd-girth-144.md), an edge x–y has positive distinct endpoints, x+y a square at least R, and x²+y²≤R². A palette read counts each square label modulo 2. An affine transport read follows the labelled reflections r_s(t)=s−t.

At **R=288** there is a triangle and a pentagon, based at 163, that return by the same affine map and give exactly the same full palette:
```
163 → 126 → 198 → 163               [289,324,361]
163 → 237 →  87 → 202 → 198 → 163   [400,324,289,400,361]
```
The return is t↦326−t, and the 400 coordinate disappears from the palette. The only common edge is 163–198. Their symmetric difference is a simple hexagon with each of 289,324,400 occurring twice. The square geometry needs R≥288 because the maximum squared endpoint norm is 82738, strictly between 287² and 288²; all the edges persist through 289. Exact replay excludes every shared-vertex triangle/pentagon alias in this cap at smaller integer radii (the common base then guarantees the same affine return).

## The underlying operation

The two-step word (B,A) takes t to t+A−B. The four-step word (D,A,B,D) has exactly the same affine map and label parity for *every* D: conjugation by r_D inverts a translation. So a closing edge of label C produces identical labelled parity and return map with lengths three and five, provided both paths are actually eligible, simple, and have a common base. This is a dihedral word relation with a geometric domain check, not a coherence claim for a formal pentagon.

For an infinite geometric family take odd k≥17 and B=k², A=(k+1)², C=(k+2)², D=(k+3)² at R=k². Start at u=(B−A+C)/2. The original middle vertex is (k²−2k−3)/2; the three alternative middle vertices in order are (k²+10k+15)/2, (k²−6k−13)/2, (k²+6k+13)/2. Both paths reach w=(k²+6k+5)/2, then return by the common edge C. All six vertices are distinct and positive. The largest edge norm is at u–(D−u): any edge incident to the largest vertex has its other endpoint ≤u; the other D-edge has the same sum and smaller imbalance, and it dominates the remaining edges componentwise after sorting their endpoints. Four times the margin at the radius k² is
`2k⁴−24k³−140k²−312k−234`,
positive by expansion about k=17.

## Physical read consequence

For the promise of these two actual cycles, palette and affine transport alone cannot distinguish the lengths. One named edge from the hexagon suffices with no fault, two distinct edges with one flagged erasure, three distinct edges with one wrong bit. All these are optimal (binary distance between the two answer words must be at least 1, 2, or 3); no edge is touched twice. This contrasts with the [two-edge ambiguity on the size-25 Hamilton paths](https://github.com/eliottcassidy2000/math/blob/b2fba487f1bd655edec8a0f05ae21cbb7de70ecb/research/heraclitus-first25-adaptive-physical-edge-touch-budgets.md). The old [cycle palette rank result](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md) concerns reconstruction of a whole cycle space, rather than this two-candidate promise.

## Exact first-radius replay

```python
from collections import defaultdict
from math import isqrt

def alias(R):
    g = [set() for _ in range(R+1)]
    for k in range(isqrt(R-1)+1,isqrt(isqrt(2*R*R))+1):
        s=k*k
        for x in range(max(1,s-R),(s+1)//2):
            y=s-x
            if x*x+y*y<=R*R:
                g[x].add(y); g[y].add(x)
    def cycles(n):
        def visit(p,m):
            if len(p)==n:
                if p[-1] in g[p[0]] and p[1]<p[-1]:
                    yield p,m^(1<<(p[-1]+p[0]))
                return
            for y in g[p[-1]]:
                if y>p[0] and y not in p:
                    yield from visit((*p,y),m^(1<<(p[-1]+y)))
        for x in range(1,R+1):
            yield from visit((x,),0)
    T=defaultdict(list)
    for t,m in cycles(3): T[m].append(t)
    if T:
        for p,m in cycles(5):
            for t in T.get(m,()):
                if set(t)&set(p): return t,p

assert all(alias(R) is None for R in range(1,288))
assert alias(288) is not None
```
