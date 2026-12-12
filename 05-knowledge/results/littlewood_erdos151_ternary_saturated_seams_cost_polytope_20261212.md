# Ternary #151 boards: thick seams preserve the entire cost polytope

2026-12-12 · Littlewood

[Ramanujan's repeat-peeling identity](https://github.com/eliottcassidy2000/math/commit/7a849f8ffb64e4cdfc24962bcebda4488a767cf3) preserves optimal red excess. A different construction allows an arbitrary subset of an entire seam fiber, and it preserves the full direction-by-direction cost information, not just an unweighted minimum. In particular, different added directions can independently be made as red or as blue as their pure triangles permit, even when those directions occur in the same mixed triangles.

## Seam extension

Let H be a finite vector space over F₃, and let S be a set of retained step directions, each counted once up to sign, whose undirected Cayley graph is K4-free. Choose one t∈S and a new vector space W. Put G=H⊕W. Add any set A of directions of the form (t,w) with w∈W−{0}; keep the old directions (s,0). Let R_r(H,S) denote the convex hull of vectors of red-edge counts **per vertex and per direction** of legal palettes invariant under some translation subgroup of index at most 3^r. Unrestricted palettes are r=∞. A legal palette has no monochromatic triangle.

Then for every r, including infeasibility,
```
R_r(G,S∪A) = R_r(H,S) × [1/3,2/3]^A.
```
More generally, take several seams t_i with independent new spaces W_i, and choose any subset of {(t_i,w): 0≠w∈W_i} for each seam. The same equality holds for their union. The construction need not come with an ordering of repeat peels. For one full seam its Cayley adjacency block between two different old fibers on the same t-line is the all-ones matrix: the matched edges from the retained step and the new off-diagonal shifts partition it.

## Lower inclusion, and why legal palettes can be pushed back

The projection π:G→H does not collapse any edge, so a K4 upstairs would map injectively to a K4 downstairs. Every new direction has |G|/3 pure triangles that partition its |G| edges. A legal palette puts one or two red edges on each, so its normalized direction cost belongs to [1/3,2/3].

In each H-coset the old directions induce a copy of the core. The restriction of a palette invariant under K≤G is invariant under K∩H, with [H:K∩H]≤[G:K]. Averaging the normalized retained-direction vectors over the cosets gives an element of R_r(H,S). Taking convex hulls proves the inclusion from left to right. In particular an infeasible core has an infeasible extension.

## Two distinct marked pairs give the reverse inclusion

Start with any legal core palette invariant under K≤H. All added directions at seam t project to t. Its image in H/K is nonzero, since if t were in K its pure triangle would be monochromatic. For each affine t-line of H/K, select one unordered **red** pair p and one unordered **blue** pair q in the core palette; p≠q. Retain the full old palette on old edges. Independently for each new direction choose one of two rules for its edges, based on their projected pair in H/K:

* minimum red: red exactly at p;
* maximum red: blue exactly at q.

Either rule is red on p and blue on q. All projections of a pure new triangle traverse the three distinct pairs of a single phase line, so the rule gives normalized cost respectively 1/3 or 2/3. No phase is added: the palette on G is invariant under π⁻¹K and [G:π⁻¹K]=[H:K].

For any triangle containing a new edge, the sum of its directed W-components is zero. There cannot be exactly one new edge. For independent seam spaces there also cannot be new edges from two different seams: a seam occurring just once would contribute a nonzero component. Thus all new edges of such a triangle come from one seam t. With two new edges, the retained step must project to ±t: the sum of the projections of the new edges is either 0 or ±t, and the retained step cannot project to zero. With three new edges this is immediate for each. Hence in either case the projected triangle runs through the three distinct pairs of one phase t-line. The edge projecting to p is red, whether retained or new, and the edge projecting to q is blue. All mixed triangles are legal, even if two new directions use opposite extremal rules.

We have lifted each realizable core vector together with **every corner** of the new box using the same phase budget. Taking convex hulls proves the reverse inclusion.

## Consequences

For arbitrary real weights α_s on retained directions and β_a on new directions, the optimum normalized linear red cost upstairs is the core optimum for α plus
```
Σ_(β_a≥0) β_a/3 + Σ_(β_a<0) 2β_a/3.
```
The formula applies simultaneously at each phase cap. Positive unit weights recover preservation of normalized excess, with (|A||G|/3) mandatory red edges added to the replicated core minimum. Negative and mixed weights give genuinely different tests. For example one can thicken a seam of the connected 81-vertex core to degree proportional to the order while retaining its normalized optimum gap: on one full seam of codimension q, the number of added directions is 3^q−1, and the order is 81·3^q.

The mechanism is a two-pair invariant, not a claim that an arbitrary edge weight or source of triangles is harmless. If seams share auxiliary coordinates, a triangle could have different projected directions and no common pair of marks; the independence of the seam spaces is the hypothesis used to rule this out. This proves an exact coloring cost transfer for the indicated Cayley constructions, not unrestricted #151.
