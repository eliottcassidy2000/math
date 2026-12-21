# Five packed layers: exact two-erasure rank over every odd prime field

In [Riemann's tetrahedral test](https://github.com/eliottcassidy2000/math/blob/c58ec4d99c7968904399470d355db54490842c25/research/riemann-recaman-packed-layers-two-erasure-k4-exact.md), four layers carry no generator surviving arbitrary two matching deletions over F₃, but one over F₅. With five layers (underlying K₅), the sharp ranks are **three for p=3,5,7 and four for every p≥11**.

Use the six-dimensional circulation space V of K₅. Deleting any pair of edges leaves a connected graph, so its circulation space V_ef has codimension two. For a quotient V/W, every surviving graph still surjects exactly if W+V_ef=V for every e,f. In coordinates this is equivalent to the two evaluations on W being independent. With a row basis of W, its ten columns must therefore be nonzero and pairwise projectively distinct. This gives the rank-four ceiling, and rules it out at p=3,5,7, where P¹(F_p) has strictly fewer than ten points.

## Explicit optimal witnesses

Orient edges a_i from i to i+1 and b_i from i to i+2 mod five. Columns b_i may be any five k-vectors B_i, and setting a_i=C−B_i−B_(i−1) makes the five conservation equations identities. Conversely every circulation has this form, so (B_0,…,B_4,C) are linear coordinates. The following are full row-rank kernels W; as usual one may take any quotient coordinates to produce actual shift labels (each linear functional on the cycle space is the restriction of an edge functional).

| Field | B_0,…,B_4 | C |
|---|---|---|
| F₃ | (0,2,0), (1,1,2), (0,1,1), (1,1,1), (2,2,0) | (0,0,2) |
| F₅ | (1,3,2), (1,3,0), (0,2,0), (2,0,1), (3,1,2) | (0,1,0) |
| F₇ | (1,0,4), (0,5,1), (5,6,0), (1,2,3), (0,2,4) | (3,5,4) |
| all p≥11 | (0,3), (−2,2), (2,0), (1,−3), (−2,1) | (1,0) |

The first three B columns already give rank three in each small field (their integer determinants are −2, 4, −106). Normalize the ten columns by their first nonzero coordinate to check that all ten are distinct. For the last witness, the set of absolute pair determinants is {1,2,3,4,5,6,7,8,9,10,14,16}. Thus the same integral circulation template works in *every* field of prime characteristic at least eleven.

## Ternary symmetry census

Among all 33,880 ternary 3-planes W≤V, exactly **415** pass. There are **seven** S₅-orbits, with sizes 5,30,40,40,60,120,120. Here the quotient basis is not marked; the count is of kernels. Replay: enumerate the RREF 3×6 matrices over F₃ in (B_0,…,B_4,C) coordinates, append the five a columns using the formula above, and keep precisely the row spaces whose ten normalized columns are defined and different. To compute the orbits, permute the five layers, moving each edge column and reversing its sign when the chosen edge orientation is reversed; row-reduce the resulting 3×10 matrices to identify equivalent kernels. Applying this to the retained matrices gives the listed orbits (their sizes sum to 415).

Thus adding one layer removes the tetrahedral ternary obstruction and makes room for **three** robust ternary generator coordinates. The next jump, from three to four, first occurs at eleven. This is a packing and erasure theorem for the marked layer model, not an ordinary-Aut simulation.
