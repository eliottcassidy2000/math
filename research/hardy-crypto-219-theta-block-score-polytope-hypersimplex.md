# Exact theta-block score polytope: all faces, distances and geodesic counts

Cyclic 31/223 · 000219. Read [polyhedral diameter source](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000219-polyhedron-diameter-bound/tex/layers.tex), intro, layer systems, color quotas, partition-function and diameter passages. The source's general upper bound motivates a fully explicit family. This complements Kaczynski's score-fiber triangle distance and Shannon's facet classification.

Fix a connected free-edge graph G with blocks either bridges or unions of r≥2 internally disjoint paths with common two poles (theta bundles). In each nonbridge block fix the margins supplied by an orientation whose paths are consistently directed, with exactly k∈[1,r−1] oriented from first pole to second. If any interior point of a path is an articulation for another block, its inside-block contribution is still the prescribed one. Bridges have fixed orientation. Consider the fractional score polytope with physical edge variables in [0,1] and the fixed exact vertex boundary, using the reference orientations to define incidence.

**Theorem.** This polytope is affinely isomorphic to the product over theta blocks of hypersimplices
```
Δ(r,k)={x∈[0,1]^r : Σx_i=k}.
```
The affine boundary constraints decouple over blocks. Indeed any difference of two feasible vectors is a circulation; bridges carry zero and restriction of a circulation to a block is a circulation (leaf-block deletion or cycle-space generation by simple cycles). Within a theta block the zero divergence difference along each degree-two interior vertex makes all differences along a path equal, in the common pole-to-pole coordinates. Reference path consistency therefore implies all feasible coordinates along a path are equal, and the pole boundary fixes the sum to k. The interval bounds are exactly [0,1]. Conversely any product choice meets all these constraints and reproduces the global score. This gives the claimed affine isomorphism.

Consequences for a single block:
- dimension r−1, number of vertices binom(r,k); for k=1 or r−1 it is a simplex;
- all positive-dimensional faces are specified uniquely by fixing outside a free coordinate set J of size h≥2 to 0/1, leaving a hypersimplex Δ(h,l) with 0<l<h. Thus number of dimension h−1 faces is binom(r,h) Σ_(l=1)^(h−1) binom(r−h,k−l), with out-of-range binomial zero. The count at h=r is1.
- edges exchange one active coordinate for one inactive one: equivalently one cycle reversal on the two selected directed paths. The one-skeleton is Johnson graph J(r,k), distance between A,B is d=|A\B|. Diameter min(k,r−k), and the number of shortest paths is (d!)², because any shortest path chooses an ordering of the d removals and a separate ordering of d insertions. Expected distance from independent uniform vertices is k(r−k)/r by summing indicators.

For the whole product, the face polynomial is a product of face polynomials, vertex count a product, and distances, diameters and expected distances add. For pair distance d_i in each block, number of shortest paths is (Σd_i)! ∏ d_i!, obtained by interleaving the block paths. This gives a literal 3→5 local structure ladder: r=2 gives an interval, r=3 a triangle, r=4,k=2 the octahedron, r=5,k=2 a 10-vertex four-dimensional hypersimplex. A cactus is exactly a product of r=2 blocks within this family. It reaches diameter equal to its dimension, whereas each higher bundle has strict deficit (r−1)−min(k,r−k)>0. No assertion is made for arbitrary overlapping blocks.

Verification: BFS over every k-subset graph 2≤r≤12, 1≤k<r (all ≤1000 vertices), 3,660,516 ordered-pair distance checks, all diameters agree. Analytic face and path counts above; no Lean build.

Three roots:
- [Moore/Dynkin endpoint gluing](https://github.com/eliottcassidy2000/math/blob/3dbc861da7c8d5d3c8e7c012d53e2885ac42c03e/research/moore-dynkin-endpoint-affine-relations-63-64.md): path interior carries one constant register, with the two poles controlling compatibility.
- [Petersen cut-cycle parity lattice](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/fermat-cubic-parity-petersen-metagraph-cut-cycle.md): the local cycle direction is a physical path swap, not a generic Hamming move.
- [Level-five mirror coefficients](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/level-five-cusps-tournament-mirrors-and-ferrers-hull-coefficients.md): converse takes Δ(r,k) to Δ(r,r−k), preserving distance and all face counts.
Hadamard's [cactus modular fiber theorem](https://github.com/eliottcassidy2000/math/commit/427498599b545f00fbc29cbd9bb446bf803a63f3) gives the full binomial-sum mass across residues, while here each exact integer pole margin selects one actual hypersimplex. This is a static/motion dictionary for the physical free arcs of tournaments, not a general polyhedral diameter or Chan–Pak theorem.
