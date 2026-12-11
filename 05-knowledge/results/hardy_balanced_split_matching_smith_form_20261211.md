# Every Smith factor of the balanced-split/matching seam

The [Petersen–Golay two-port note](hardy_petersen_golay_duad_matching_binary_charts_20261211.md) identifies a 15×15 cross product of two binary charts. Its complete Smith form is nine 2's, one 8, and five zeros. Here is a generalization and a lattice proof. The construction makes no claim of a Golay extension at larger order.

Let n=2m≥4. Use unordered balanced splits of the n vertices as the common column set. Let D have rows indexed by edges with a 1 when both endpoints are on the same side; let S have rows indexed by perfect matchings with a 1 when all its edges cross. If B is the usual edge×matching incidence, then
```
D Sᵀ = 2^(m−2) (J − B).
```
If an edge belongs to the matching, the joint condition is impossible. Otherwise its endpoints are on two different matching edges, and imposing equal sides removes one binary choice from the m independently selectable orientations; quotienting by side reversal removes another.

Write R = binom(n,2)−n+1. Then:
* B has R unit Smith factors.
* J−B has R−1 units and one factor n−2.
* D Sᵀ has R−1 factors 2^(m−2) and one factor (n−2)·2^(m−2).

All further factors are zero (with the usual rectangular dimensions). In particular at six axes the factor 8 has a distinct source from the nine factors 2: it is the global vertex-degree constraint after the common overlap factor is removed.

## Lattice proof

Let A be unsigned vertex-by-edge incidence, and K=ker(A:ℤ^E→ℤ^n). Let W be the integral span of differences of perfect matchings. Each W column lies in K. For any four distinct vertices, changing the pairing on those four while keeping a perfect matching on their complement gives an alternating four-edge difference. Conversely, over any field, a cochain x annihilating those differences has
```
x_ij + x_0k = x_ik + x_0j      (0,i,j,k distinct).
```
Fix vertex 0. The relation makes x_ij−x_0i−x_0j independent of the pair i,j≠0 (the graph on pairs joined when they share a vertex is connected). Thus the annihilator consists exactly of arbitrary base-edge readings x_0i and one free common constant. Such a cochain has the same sum on every matching: set u_i=x_0i for i≠0, u_0=−c, and x_ij=u_i+u_j+c. The matching sum is Σu_i+mc. No division by 2 is used.

The modular rank of W is therefore |E|−n over every field, including F₂; its rational rank is the same. Its nonzero Smith factors are all units. Since A has rational rank n (its row relation requires u_i+u_j=0 for each pair), K has the same rational rank as W; both are saturated, so W=K.

Now let L={y∈ℤ^E: Ay=t·1 for some integer t}. It is saturated, and its degree map onto ℤ is surjective because a matching has t=1. For B and for J−B the column differences generate K, while each individual column has degree respectively 1 and n−2. The image lattices are exactly the preimages of ℤ and (n−2)ℤ in L. This proves the two Smith assertions and hence the scaled one.

## Entry check

Exhaustive checks at n=4,6,8,10 verified all 18, 225, 2,940 and 42,525 entries, respectively. Here is the direct enumeration, independent of the lattice proof:

```python
from itertools import combinations
def match(a):
    if not a:
        yield ()
    else:
        i = a[0]
        for j in a[1:]:
            for t in match(tuple(k for k in a if k not in (i,j))):
                yield ((i,j),)+t
for n in (4,6,8,10):
    v = tuple(range(n))
    m = n//2
    parts = [set(p)|{0} for p in combinations(v[1:],m-1)]
    for i,j in combinations(v,2):
        for t in match(v):
            k = sum((i in p)==(j in p) and
                    all((a in p)!=(b in p) for a,b in t) for p in parts)
            assert k == 2**(m-2) * ((i,j) not in t)
```
