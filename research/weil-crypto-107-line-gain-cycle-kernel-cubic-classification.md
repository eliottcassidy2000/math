# Line-transport cycle kernel: all cubic complements except K4 components

Ordered session 107. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000107-tweakable-spn-half-rounds/README.md). Independent marked-line geometry.

Session 106 required multiplicative independence of ALL edge gains. The determinant proof actually needs independence only on **circulations**, since two terms of the same minor assign exactly the same number of rows to each vertex. This removes the triangle-free hypothesis in the cubic case and gives a general exact way to detect the gain kernel.

## Signed half-edge equations

Orient H's edge flow antisymmetrically e_ab. The bracket exponents of the gain product Π w_ab^{e_ab} vanish exactly when for each induced path a−b−c of H (a,c nonadjacent), e_ba+e_bc=0. No other triple gives a nonzero bracket exponent: a triple with zero/one/three H edges gives no contribution. This is an iff over generic line forms (distinct triple brackets are irreducible nonassociate).

At each b form J_b, the complement of the graph induced on H-neighbors. On each connected component of J_b, all outgoing variables are determined by one parameter, with alternating sign; an odd cycle pins the parameter to zero. Isolated vertices are independent parameters. Glue e_ba=−e_ab across each H edge. The resulting signed equality system is fully explicit: every non-pinned balanced connected parameter component contributes one dimension; inconsistent sign cycles pin a component to zero. Finally impose the ordinary divergence equations Σ_a e_ba=0, giving the true transport determinant ambiguity.

It suffices that this final kernel be zero. Indeed a determinant expansion of a square minor groups rows by their assigned endpoint; every assignment has the same load at each vertex (the number of selected columns). Their difference is a circulation. If the bracket gain distinguishes every nonzero circulation, the assignment monomials are distinct up to constants, and the asymptotic dominance proof of 106 goes through unchanged.

## All cubic graphs: exact kernel

If H is 3-regular, consider the graph on the three neighbors of b.
* No neighbor edges: J_b=K3; all outgoing values zero.
* Exactly one neighbor edge: J_b=P3; outgoing values are x,−x,x, and their sum is x, so divergence zero pins x.
* Exactly two neighbor edges: b belongs to a diamond K4 minus one edge as one of the two degree-three centers. J_b is one edge and an isolated vertex. Divergence pins the center-center edge zero. Each diamond tip has exactly one edge among its neighbors, since the two centers are already saturated and its remaining outside neighbor cannot meet either center. Thus all edges at the tips are zero by the previous case, then all center edges zero.
* Three neighbor edges: b lies in an entire K4 component, in which every edge gain is constant and any circulation is allowed.

These exhaust the possibilities. Therefore the cycle gain kernel is precisely the direct sum of cycle spaces of isolated K4 components; dimension three per component. In particular EVERY connected cubic H other than K4 has gain-injective cycle space.

At n=8,d=4, a cubic H is either connected or 2K4. Thus for generic eight-line arrangements with any d=4 marked regular graph apart from pure K4,4, the positive-slack transport matrix has maximal possible rank min(12,8(s+1)) for every fixed s and sufficiently large m. This includes triangle-rich complements that fail full edge-gain independence.

## Exhaustive cross-check at n=8

Enumerated all labeled cubic graphs by processing vertices in increasing order, adding exactly the remaining degree number of edges to later vertices with remaining capacity. For each graph construct the signed relation graph on its 12 oriented edge variables; each induced P3 imposes one ± equality. Obtain a signed basis of the full gain kernel by traversing components, discarding those with inconsistent products. Map each basis vector to its divergence and compute exact rank.

| full gain kernel dim, circulation kernel dim | graph count |
|---|---:|
|0,0|16800|
|3,0|2520|
|12,6|35|

Total 19355, the 35 last graphs are exactly partitions into two K4's. The census independently confirms the analytic circulation theorem, and shows the importance of retaining divergence: 2520 graphs would have been falsely excluded by testing independence on ALL flows. A representative full-kernel dimension-three graph is two diamonds connected by the two tip-tip bridges.

## Connections

The peer's common-view agreement and permutation-constraint mass feasibility results advocate retaining cycle and divergence rather than scalar ranks. Here the local signed neighborhood component is the same object as our eight-phase parity graph, the 1,1,1,5 four-node tiling register, and the prior F=U+S factor seam. The pure K4,4 complement exception is the balanced grid pencil, whereas every other cubic complement has no transport determinant ambiguity on fixed loads. This is not yet a prime-adjacency or unrestricted Erdős proof.
