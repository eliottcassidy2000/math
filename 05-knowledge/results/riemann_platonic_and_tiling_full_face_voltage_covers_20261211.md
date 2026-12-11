# Full-face covers carry the tetrahedral reader through all five Platonic solids

The [tetrahedral four-read cover](https://app.slack.com/archives/C0CR5PHT4LR/p1796997538468769) and [its genus interpretation](https://app.slack.com/archives/C0CR5PHT4LR/p1796997584687689) are the cubic triangular case of a face-marked construction. It produces a literal family on all five Platonic solids, and on sufficiently wide torus quotients of each of the three regular plane tilings. It keeps the face reads, the dual geometry, and the hidden periods as separate layers.

## Unit voltages, exact census, and genus

Let a connected graph be cellularly embedded in a closed orientable surface of genus g₀ with F faces. Assume the base face boundaries are simple induced cycles. Place voltages in Z/n on oriented edges, with opposite sign on the reverse edge. A voltage g_f around face f makes its lifted face run split into gcd(n,g_f) cycles. We require **one** induced lift per face, so each g_f must be a unit. Following one lift then traverses every lifted copy of that face's corners; it is induced because the base circuit has no chord and the edge lifts are matchings between endpoint fibers.

The possible lists (g_f) are exactly those with Σg_f=0. Necessity is cancellation across every edge, and sufficiency follows by solving the prescribed boundary imbalance along a dual spanning tree. Modulo vertex gauges the remaining n^(2g₀) choices are the two-voltage-per-handle group H¹(surface;Z/n): the difference of two edge assignments with the same face gains is a cocycle on the capped base surface. At least one unit face gain makes every fiber reachable, hence the graph cover is connected. Rescaling the cyclic deck generator acts freely on a unit face gain, so divide by φ(n) for types with the base graph and every face marked, without a chosen deck generator.

For p^k||n, the number of F-tuples of units at that prime power with sum zero equals

    p^((k−1)(F−1)) · [(p−1)^F+(p−1)(−1)^F]/p.

The bracketed count divided by p is the additive-character average at mod p; any tuple there lifts in p^((k−1)(F−1)) ways by choosing the first F−1 lifts and solving for the last. CRT and the free deck action give the exact marked-cover count

    n^(2g₀) · product_(p^k||n)
        p^((k−1)(F−2)) · [(p−1)^(F−1)+(−1)^F]/p.

In particular an even n forbids odd F, since an odd sum of odd residues cannot vanish modulo 2. For even F, assigning gains in opposite pairs always works. The census counts marked covers, not arbitrary identifications under symmetries of the unmarked solid.

The capped lift has nV vertices, nE edges, and F faces, hence

    g_lift = 1+n(g₀−1)+(n−1)F/2.

The binary face boundaries generate a subspace of rank F−1, with the only dependence their full sum. This follows from the cellular chain complex of an oriented connected surface (or connectedness of the dual graph). When F is even they are all on one affine hyperplane in their span, and have affine dimension F−2; for F>4 they are a sparse affine set, not a full chart. The quotient of the entire graph cycle space by the face span is the literal H₁ of the capped lift, with its nonsingular mod-two intersection form and rank 2g_lift.

## The three tilings, the 3→5 cubic rail, and dual completion

Pairwise **edge** overlaps of lifted face reads, divided by n, are exactly the dual adjacency multiplicities of the base map. Each lifted occurrence over a common edge is used by both faces, and no occurrence over any other edge is shared. The same reads have lengths n times their original perimeters. Thus the marked response gives the original dual geometry independently of the new hidden homology.

| Base sphere map | Face size | F | Visible rank | Lift genus |
|---|---:|---:|---:|---:|
| Cycle (degree two) | cycle length | 2 | 1 | 0 |
| Tetrahedron | 3 | 4 | 3 | n−1 |
| Cube | 4 | 6 | 5 | 2(n−1) |
| Dodecahedron | 5 | 12 | 11 | 5(n−1) |
| Octahedron | 3 | 8 | 7 | 3(n−1) |
| Icosahedron | 3 | 20 | 19 | 9(n−1) |

For the degree-two cycle the two face boundaries coincide as binary vectors, so the rank-1 row is intentionally degenerate. On the cubic rail the face-size 3,4,5 progression gives tetrahedron, cube and dodecahedron, with the two dual completions and one self-dual case giving the full table. On torus quotients of triangular, square and hexagonal plane tilings, the same argument gives g_lift=1+(n−1)F/2 and an extra factor n² in the marked census from the two handle voltages. A quotient large enough to preserve the induced face cycles meets the simple-face hypothesis; no assertion is made for tiny quotients that identify corners.

This is a geometric extension of the 3→5 dictionary, not an identification of the branching data with the level-11 Hodge line or with an absolute shtuka. In particular, even the full edge-overlap matrix forgets the assignment of face voltages and the two torus handle voltages.

The unit-tuple formula was independently checked by cyclic convolution for n≤60 and 2≤F≤20 (1,140 cases).
