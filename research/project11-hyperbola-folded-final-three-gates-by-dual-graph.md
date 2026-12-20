# The last three folded gates are dual to a two-distance graph

[Euler's final-gate relation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/21cbff1a30b9b4f98b5ae2c6ea2696a1007d430c/research/euler-project11-folded-final-gate-tetrahedral-relation.md) gives the last jump. The two preceding jumps also have a closed form. On a folded circle with n≥5 positions and d vertex orbits under the odd residual clock, the last three complement-rank increments are **d, 1, d−1**, independently of n. The four-position circle replaces the first increment by d/2, while retaining the other two.

## Missing faces turn the end of the filtration into a graph

Write L=2^n−1 and take caps T≥2(L−7). Every face of size ≤n−3 is then admitted, because its complement has at least three bits and the smallest possible value of three distinct bits is 7. Until the final facet cap 2(L−1), no facet is admitted. The Alexander dual therefore has every vertex and only edges; its edges are precisely the pairs whose complements are not admitted. A pair of circular distance k has smallest rotated binary value 1+2^k (put its shorter gap at the bottom), so it is missing precisely when

    1+2^k < L−floor(T/2).

In the stated range the missing distances are initially 1 and 2, then only 1, then none. Distance 2 is opposite when n=4. This uses the same incidence data as [the initial folded graph](https://github.com/eliottcassidy2000/math/blob/96263700e5dbac0ca0768305d656272ef728bf19/research/project11-hyperbola-folded-graph-through-first-cubic.md), but on the complements of omitted faces.

For clarity, the homology identification here is equivariant: use the augmented chain complex of the full simplex, which is acyclic. Its relative chain basis modulo admitted faces is the list of missing faces. Complementing a missing face turns its boundary into the coboundary of the dual face, over characteristic two where permutation signs disappear. The relative degree associated to H_i of the admitted complex is i+1, so the dual cohomology degree is n−i−3. Taking invariants commutes with these identifications because the residual clock has odd order. Thus if the dual quotient graph has E edge orbits, d vertex orbits and c components, the final phases have just

    β_(n−4)=E−d+c,    β_(n−3)=c−1.

This argument explains why equal counts of missing faces alone would be insufficient: one needs their named endpoints to compute components.

## Three final jumps

For n≥5, each still-missing distance contributes d edge orbits. While distance 1 remains, the quotient graph is connected. Once neither distance remains, there are d isolated vertex orbits. The table records the reduced invariant Betti groups and the change in complement rank at the cap in its first column.

| Included cap | Missing distances | Nonzero reduced Betti group | Rank increment at gate |
|---|---|---|---|
| 2(L−7) through <2(L−5) | 1,2 | β_(n−4)=d+1 | — |
| 2(L−5) | 1 | β_(n−4)=1 | d |
| 2(L−3) | none, dual vertices remain | β_(n−3)=d−1 | 1 |
| 2(L−1) | proper-face complex complete | β_(n−2)=1 | d−1 |

A group of dimension zero in the table is absent. The rank increments follow from the change of `(chain dimension − total Betti dimension)/2`: the three steps add respectively d, d and d face orbits. At n=4 the first missing-distance graph has d+d/2 edges because distance 2 is opposite; the first rank jump is d/2 and the later steps agree. At n=3 there are only the two already known gates.

Multiplying the listed caps by the [fold rescaling factor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/07b29dacf92b64f5ac0fd212802ec7a562cdebf2/research/euler-project11-dyadic-fold-exact-degree-rescaling.md) gives the exact original degree dates. For the full folded five-clock, d=1, the last three caps 52,56,60 raise the rank by 1,1,0. The final no-read step is Euler's facet relation. The preceding rank-one step is different: it removes the sole dual cycle, even when the d−1 top-minus-one classes it leaves are absent.

This is an exact marked rank calculation in the finite pure block, not a claim of integral descent.
