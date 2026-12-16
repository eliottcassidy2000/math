# One-way incidences are forced in the conditional Moore-57 projective seam

In the [114-site equality case](https://github.com/eliottcassidy2000/math/blob/bc6e4a4bd018e3ac1c31fa4a06c701844c0f98d2/research/moore57-perfect-coloring-distance-projective-plane-seven.md), **at least 6,174 unordered exterior pairs have exactly 41 shortest paths**, not 40 or 42. Among pairs sharing a Steiner neighbor, at most **75,117** have 42 shortest paths. This is a necessary condition under Moore-57 existence and the plane equality, not a construction.

## A polarity defect on each Steiner star

The 57 antiflags adjacent to a given Steiner vertex label a bijection pi from plane points to plane lines, with p not on pi(p). Form its 57-by-57 matrix M(p,q)=1 iff p lies on pi(q). Its diagonal is zero; its row and column sums are eight. Both MMᵀ and MᵀM equal 7I+J by the projective plane condition. In particular M commutes with its transpose.

Let H=M−Mᵀ, and let L count the directed incidences with no converse, i.e. the unordered pairs with exactly one incidence. Then
```
 L = 456 − trace(M²) = (1/2) sum H(p,q)².
```
It is even. We prove **L≥18** for every such marked bijection, not just on average.

Let U be the support of the rows of H, with m vertices. A nonzero row has t plus and t minus entries, 1≤t≤4, since M is balanced. Every such row contributes t to L. As HM=MH, every row of HM is supported in U. On the other hand it is the signed sum of 2t different rows of M, each of size eight, and any two rows of M meet just once. Thus at least
```
 16t − 2 binom(2t,2) = 18t − 4t²
```
positions have multiplicity one and cannot cancel. To see the bound, a position of multiplicity k≥2 contributes k at most 2 binom(k,2) to the non-singleton incidences. Consequently m is at least 14, 20, 18, 8 when a row of type t=1,2,3,4 is present.

Suppose L≤16. If no t=1 row is present, then m≤8, and t=4 is impossible since eight neighbors require at least nine support vertices; t=2 and t=3 contradict the preceding bounds. Thus m≥14. Now t=2 or 3 is still impossible, and t=4 would cost at least m+3≥17. Every row on U has one plus and one minus. The directed one-way incidences therefore split into directed cycles, with m=L.

Two rows two steps apart on such a cycle agree outside U by HM=MH. A parity orbit of the cycle is therefore a collection of rows sharing the same outside set; that set has size at most one since distinct projective rows meet once. If its size is one, any three of the rows would need three disjoint seven-sets inside U. If its size is zero, any three would need three eight-sets inside U meeting pairwise at one, whose union has size at least 21. Both are impossible when m≤16. Hence parity orbits have size at most two, and all cycles have length four. This forces m=16 when m≥14.

For directed four-cycles the nonzero eigenvalues of H are ±2i. The rational subspaces im H and ker H are invariant under M, because M commutes with H. On the centered part of ker H, M is real symmetric with eigenvalues ±sqrt(7), so the trace there is zero by rationality. On im H, centered M has eigenvalue modulus sqrt(7); its imaginary parts are ±1 from H, hence its real parts are ±sqrt(6). The trace on this rational space is again zero. Thus trace(M) would equal eight, from the constant vector. This contradicts its zero diagonal and completes the proof.

## Back to shortest paths

On a single Steiner star, an unordered pair of distinct antiflags has 40 plus the number of crossed point-line incidences as its number of length-three walks in the exterior, by the [named third-power ledger](https://github.com/eliottcassidy2000/math/blob/9b590438d1debc8d7cf60f70f09cc0268ddd77e2/research/fermat-moore57-projective-seam-external-spectrum-and-short-cycles.md). These are shortest paths because the two vertices share their Steiner vertex outside the induced exterior, and cannot be adjacent or share an exterior neighbor. One-way incidences therefore give at least 18 such pairs with 41 paths per star. Mutual incidences give at most (456−18)/2=219 pairs with 42 paths. Two blocks share at most one Steiner vertex by the Moore girth. Multiply by 343 to obtain the two bounds.

This upgrades the aggregate variance target to a defect forced on each individual marked resolution, in the same spirit as the [two labeled contact matrices](https://github.com/eliottcassidy2000/math/blob/c8a1b3a94e953e260b35a001855eaec1e82f79a7/research/littlewood-moore57-projective-antiflag-local-cycle-and-signed-ledger.md). The exact minimum L for an anti-incidence bijection is not claimed.
