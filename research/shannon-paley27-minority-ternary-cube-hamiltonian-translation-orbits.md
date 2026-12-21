# Paley(27) minority cover is the directed ternary cube: 11,502 Hamilton cycles

The [three-state signed minority matching cover](https://github.com/eliottcassidy2000/math/blob/b707fdea8b76fdc7e29a4d6e360b29353f96711b/research/riemann-paley27-three-state-signed-matching-transfer.md) has a stronger global identification. Its arcs on (t,r,a) in F3^3 add exactly
```
(1,0,0), (1,1,-1), (1,-1,-1).
```
These are linearly independent (determinant a nonzero element of F3). Therefore the directed minority graph is *exactly the Cartesian product of three directed 3-cycles*, with the three generators as the new basis. This isolates a regular degree-three spanning digraph inside Paley(27); it is not the full tournament.

## Exact Hamiltonian count

Each Hamilton cycle chooses a perfect matching between each pair of consecutive trace layers, and their three-fold composition is a 9-cycle on the first layer. Conversely every such triple yields one unrooted directed Hamilton cycle. There are exactly 42 single-layer perfect matchings. The full census is:
```
number of sheet-equivariant layer matchings among the three    0     1    2   3
Hamilton cycles                                             8424  2592  432  54
total = 11502.
```
Only 54 are the simple-base lifts previously counted. All other cycles require at least one symmetry-breaking layer despite living inside the same fixed Cayley structure.

## Translation stabilizers and geometry

Translations form C3^3, acting on the 11,502 directed Hamilton cycles. The stabilizer of a directed Hamilton cycle embeds into the cyclic group of its rotations of order27; since the translation group has exponent3, the stabilizer is trivial or a single order-three line. A nonzero stabilizer translates along the Hamilton cycle by 9 or 18 steps, so must have zero trace. Its four possible lines in generator coordinates are:
* the all-ones line <(1,1,1)>, equal to the original sheet direction, fixing 54 cycles;
* the three difference lines <e_i-e_j>, each fixing 144 cycles.

The sheet line count is the 54 three-equivariant matchings. For a difference line, quotient by e1-e2. Two generators project onto x, the third onto y, giving the directed C3□C3 with two named x-arc flavors. A cycle cover of the underlying torus chooses x or y at each vertex; in-degree one says the x-choice indicator is constant on each diagonal x+y mod3. The two constant indicator words give three disjoint triangles, and the six nonconstant words give Hamiltonian 9-cycles: three use three x-arcs, three use six. A lift is connected iff the number of first-flavor x-arcs is nonzero modulo3, since the total displacement is that multiple of e1-e2. The respective flavor counts are 2³−2=6 and 2⁶−(1+20+1)=42. Thus each difference line fixes 3×6+3×42=144.

No cycle can be fixed by two distinct lines (the stabilizer is cyclic). Hence exactly 486 Hamilton cycles have a nontrivial translation stabilizer and 11,016 have trivial stabilizer. There are 486/9+11016/27=462 translation orbits.

## Exact finite census verifier

```python
from itertools import product
from collections import Counter
M=[]
def rec(i,p,used):
    if i==9: M.append(tuple(p));return
    r,a=divmod(i,3)
    for s in range(3):
        j=3*s+(a-int(s!=r))%3
        if j not in used: rec(i+1,p+[j],used|{j})
rec(0,[],set())
assert len(M)==42
def equiv(p):
    return all(p[3*r+(a+1)%3]==3*(p[3*r+a]//3)+(p[3*r+a]+1)%3
               for r in range(3) for a in range(3))
def tr(i,w):
    t,j=divmod(i,9);r,a=divmod(j,3)
    return 9*((t+w[0])%3)+3*((r+w[1])%3)+(a+w[2])%3
lines=[(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
H=Counter();F=Counter();S=Counter()
for a,b,c in product(M,repeat=3):
    q=tuple(c[b[a[i]]] for i in range(9))
    i=q[0];n=1
    while i: i=q[i];n+=1
    if n!=9: continue
    H[sum(map(equiv,(a,b,c)))]+=1
    ps=(a,b,c)
    P=tuple(9*((i//9+1)%3)+ps[i//9][i%9] for i in range(27))
    fixed=[w for w in lines if all(tr(P[i],w)==P[tr(i,w)] for i in range(27))]
    F.update(fixed);S[len(fixed)]+=1
assert H=={0:8424,1:2592,2:432,3:54}
assert F==dict(zip(lines,[54,144,144,144]))
assert S=={0:11016,1:486}
```

## Structural comparisons

The cubic ternary tree and the degree-two versus degree-three Moore transition suggested retaining individual generator directions: the minority cover actually is a product of *three* degree-one directed odd cycles, and its undirected graph has degree six. The 42 matching bank gives the same number as the prior Paley(7) edge-face incidence count, but the definitions differ. The simple-base 54 lifts are only one of four stabilizer lines, matching the marked-symmetry versus abstract subgroup distinction in the Heisenberg and automorphism-tower work. The complete cycle count is directly a Hamiltonian transfer calculation in the spirit of Chan–Pak, but it is not a proof about Hamiltonian path counts of full tournaments or the Chan–Pak conjecture.
