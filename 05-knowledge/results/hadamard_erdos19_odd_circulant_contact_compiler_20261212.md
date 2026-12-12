# Saturated odd hubs: prescribe the contact offsets, not the reflections

This extends Euler's saturated triple chart to all odd uniformities and gives a way to choose the underlying incidence graph. Let r≥3 be odd and L even. For any r distinct residues D_j in Z/L (indexed by centered residues j mod r) satisfying sum_j D_j=1 in Z/L, there is a linear r-uniform hypergraph on N=rL sites with two partitions into large edges. Red i meets exactly blue i−D_j for j in the index set. Every edge uses an actual self-reflecting chart, no site is private, and the 2L odd edges use precisely L colors, saturating the two-fixed-points-per-color budget.

## Construct the two partitions

Use red centers ri and blue centers rℓ+1. Let j run from −(r−1)/2 to +(r−1)/2, and let s(j) be the centered representative of j−1 modulo r. Choose antisymmetric sequences a_(−j)=−a_j and b_(−j)=−b_j with a_0=b_0=0 in Z/L. Set
```
red i:  {ri+j+r a_j : j centered mod r}
blue ℓ: {rℓ+1+s+r b_s : s centered mod r}.
```
Either family partitions all labels: each residue mod r occurs once per hub. The displayed antisymmetries give the ordinary reflection in each hub about its center. The contact offset i−ℓ is
```
D_j = (1+s(j)−j)/r + b_s(j) − a_j .
```
The carries are zero except for the wrap j=−(r−1)/2, where the carry is one. Hence their sum is one.

Conversely the free coordinates of a and b generate all vectors of sum zero in (Z/L)^r. Each a variable generates an elementary difference along the involution j→−j; each b variable generates one along j→2−j. The union of those difference edges is connected because composition translates by 2, a unit modulo r. Equivalently the fixed centers 0 and 1 are the ends of an alternating path on the r addresses. Send the desired zero-sum vector through this path by cumulative sums, or along any spanning tree. Thus the one sum condition suffices over every Z/L, without division by r or a field hypothesis.

Distinct D_j enforce linearity: two hubs in opposite partitions can share at most one label. Their intersection graph is connected iff the differences D_j−D_k generate Z/L, by two-step movement between red indices. Color hubs by twice the center in Z/N. Red and blue colors differ already modulo r, and in each bank each color repeats exactly twice, at antipodal centers; those hubs are disjoint by partition. Reflection mates stay in their own hub, so coloring ordinary edges by endpoint sums completes the chart even if all allowed ordinary edges are present.

## Arbitrarily high odd uniformity with girth at least six

Take E_i=i+2r i² for i=0,…,r−1, and let L be any power of two greater than twice E_(r−1). Nonzero ordered differences are distinct mod L: reduction modulo 2r of the *integer* differences identifies i−j in [−(r−1),r−1], and then the quotient identifies i+j. L>2E_(r−1) prevents wrap collisions between those signed differences. Add one common offset t to all E_i to arrange sum(E_i+t)=1 mod L; this is possible since r is invertible modulo L. The difference E_1−E_0=1+2r is odd and hence generates Z/L, ensuring connectivity. Distinct nonzero ordered differences prohibit 4-cycles in the bipartite contact graph. The girth is exactly six: any three distinct offsets a,b,c produce the simple cycle with alternating red/blue indices 0, −a, b−a, b−a−c, b−c, −c, 0. The closure uses commutativity of the offset additions, so this circulant mechanism cannot give girth greater than six at degree at least three. With the smallest such L the board has O(r^4) sites. All 2L hubs are still odd and every one of the L colors supplies two fixed centers.

In particular one can demand girth six and high uniformity simultaneously; the contention between fixed points need not come from short cycles or private leaves. This is a family of exact endpoint-sum charts, not a classification of unrestricted hypergraphs.
