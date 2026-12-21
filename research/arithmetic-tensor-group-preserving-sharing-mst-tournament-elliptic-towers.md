# Group-preserving shared labels have an exact spanning-tree price

The user's linked [Feng manuscript, Arithmetic Tensor Geometry and the Cost of Sharing Information](https://arxiv.org/pdf/2612.21913v1), §§1 and3, describes the asymptotic half-perimeter price on a triangle using unrestricted tensor restrictions and progression-free filters. Here is a distinct exact theorem for the setting in which the shared label must retain an actual group law. It applies both to elliptic-curve point/torsion groups and to the finite groups in an ordinary automorphism tower.

## Model and theorem

Let a connected finite graph (in particular an underlying tournament) have n≥2 sites and one finite group A_e of wire labels per edge, visible at both ends. The wire capacity is log₂ |A_e|; its nonnegative length is ℓ_e. Each site v imposes a **subgroup** constraint P_v on its incident wire-label product and a **group homomorphism** giving its output (it suffices to define the homomorphism on the locally extendible subgroup). The accepted subgroup H of the product A=∏_e A_e consists exactly of configurations satisfying all local subgroup constraints. Suppose every accepted configuration gives the same shared label at all sites, and every element of the output finite group G occurs. This gives a surjective homomorphism g:H→G, with kernel K.

Then in the unweighted case
```
Σ_e log₂ |A_e| ≥ (n−1) log₂ |G| + log₂ |K|.
```
In the weighted case the minimum cost, allowing wire groups and local subgroup constraints to be chosen, is exactly
```
log₂ |G| · weight(minimum spanning tree).
```
Both claims hold for arbitrary finite groups, not just vector spaces or abelian groups. In the weighted claim we do not add a global kernel penalty, since contractions may eliminate internal kernel information.

## Proof of the unweighted lower bound

Replace each P_v by the projection of H onto its incident edges. The accepted subgroup remains H: the new constraints contain H and imply the old constraints. A site constraint has index [A_inc(v):P_v] in the full A after pulling back along that projection. Since the intersection of subgroups has index at most the product of their indices,
```
|A|/|H| ≤ ∏_v [A_inc(v):P_v] = |A|² / ∏_v |P_v|.
```
Thus Σ_v log₂|P_v| ≤ log₂|A|+log₂|H|.

Take a uniform random accepted wire tuple X in H. Its projected incident tuple X_v is uniform on P_v, and its common output Y is uniform on G. Every X_v determines Y by hypothesis. The incident edge sets cover each coordinate twice, so conditional Shearer's inequality gives Σ_v H(X_v|Y)≥2 H(X|Y)=2log₂|K|. For completeness, fix an ordering of the edges, apply the entropy chain rule within each incident set, then replace conditioning on earlier incident coordinates by conditioning on all earlier edge coordinates. This only decreases entropy, and each edge contribution is counted twice. Adding the identical label entropy at every site gives
```
Σ_v log₂|P_v| = Σ_v H(X_v) ≥ n log₂|G| + 2 log₂|K|.
```
Since |H|=|G||K|, the index upper bound proves the claim. No tensor approximation, commutativity, field characteristic, or asymptotic argument is needed.

## Weighted exact price

At threshold t contract all connected components of the subgraph with ℓ_e<t. Regard each component as a new site, with only cross-component wire groups exposed. The existence of acceptable internal wires for a given incident cross tuple is a subgroup condition (projection of a subgroup). For cross tuples satisfying every component condition, internal solutions can be chosen independently in the components, so these conditions describe exactly the projection of H.

If there are at least two components, their common label is determined by the cross tuple *as seen in each component*. Indeed fixing the incident cross tuple and changing an accepted internal choice of one component, one can keep all other components fixed; their output fixes that component's label. Thus the common homomorphism descends after contracting the internal wires and is determined locally in the contracted network. Apply the unweighted bound there. With k(t) components, the sum of capacities of all cross-component wires is at least (k(t)−1)log₂|G|; all these edges have length≥t.

Integrate over t≥0. The total weighted capacity is the integral of the capacities of edges of length≥t, hence at least
```
log₂|G| · integral_0^∞ (k(t)−1) dt.
```
By Kruskal's algorithm this integral is exactly the weight of a minimum spanning tree (each successful merge pays its edge length once). Equality is achieved by putting the full group G on every edge of one minimum spanning tree and trivial groups elsewhere. Each vertex accepts iff all incident labels agree and outputs their common value; tree connectivity makes all sites agree. The constraints are diagonal subgroups, all group automorphisms act naturally on the construction, and K is trivial.

## Why this differs from the 3/2 tensor price

On a triangle with three unit edges and one common bit, the group-preserving price remains2 per bit even on arbitrarily long group strings. The unrestricted tensor model can approach3/2 by retaining a progression-free set of labels. The lower here is not a contradiction: such acceptance sets need not be subgroups, and their relabelings need not preserve the original group law. Indeed our proof uses *exactly* subgroup index and conditional entropy, which cease to give this tree price for the unrestricted local filter model.

An elliptic curve E over a finite field has a finite abelian group E(F_q). For ℓ distinct from the characteristic, the full geometric ℓ^k-torsion group is (Z/ℓ^k)²; the group-preserving unit-triangle price is exactly4k log₂ℓ, compared with the unrestricted asymptotic tensor price of3k log₂ℓ if one disregards its addition law. This tree construction is equivariant for every group automorphism, including inversion and Frobenius on the full geometric torsion. In a finite ordinary automorphism-tower rung use the finite group G_r itself: the same exact price is (n−1)log₂|G_r|, with no assumption that the next canonical map is injective or that the tower stabilizes. Because the theorem is nonabelian it also applies to the user's central-exponent/Ferrers carry examples.

This is the graph-geometric bridge between the [tournament tree basis dictionary](mondrian-zonotope-tournament-tree-tiles-one-four-sixteen.md), the [exact single-seam readout](chan-pak-single-seam-exact-communication-residue-register.md), and the marked local comparison in the [strong overlap decoder](chan-pak-all-scale-two-public-vertex-overlap-decoder-padic-lattice-bridge.md). The real conclusion is a structural distinction: exact group-preserving information has a different sharp price from an arbitrary tensor restriction. This does not identify all equivariant tensor restrictions with subgroup filters, and it does not establish elliptic rank, automorphism-tower stabilization, Chan–Pak, or the Tate conjecture.
