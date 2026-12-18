# Petersen: six matching energies miss the branched exit

[Kintali's Hexagon preprint](https://hexagonmath.org/2612.03660) claims a crossing-free integral drawing for every planar graph. Its pentagonal extension builds a moving paid rim; it does not assert that five fixed points with already paid distances always admit a sixth. That distinction suggests an exact test of the coordinates retained in two different Petersen exits.

## An integral witness

Orient the outer ring x_i from u_i to u_(i+1), the inner star y_i from v_i to v_(i+2), and the spoke s_i from u_i to v_i, with indices modulo five. The following signed integer circulations both vanish on the star of u_0:

| Flow | x_0 ... x_4 | y_0 ... y_4 | s_0 ... s_4 |
|---|---|---|---|
| A | 0,1,1,1,0 | 0,0,0,0,1 | 0,-1,0,0,1 |
| B | 0,0,1,0,0 | 0,-1,-1,0,-1 | 0,0,-1,1,0 |

For A the oriented cycle is u1,u2,u3,u4,v4,v1,u1. For B it is u2,u3,v3,v1,v4,v2,u2. Each has squared norm 6. In edge index order x,y,s the six matchings are
`(1,3,6,7,10), (2,4,7,8,11), (0,3,8,9,12), (1,4,5,9,13), (0,2,5,6,14), (10,11,12,13,14)`.
Each absorbs exactly 2 units from either flow. Thus every one of the six *named* K5 contractions reports squared norm 4 on both flows.

Delete u_0 and suppress the three bivalent vertices u_1,u_4,v_0. This yields the K3,3 with sides (u2,v3,v4) and (v1,v2,u3). Its three stretched edges have internal ports u1,u4,v0, and each carries a constant signed current up to orientation. Relative to the old squared norm the compression subtracts s1²+s4²+y0², counting one segment rather than two on each stretched edge. Consequently the *unweighted* K3,3 norms are 4 and 6. With the original path lengths retained as weights both stay at 6. This is a loss in the scalar contraction summaries, not a failure of the full labeled current transports.

## Why the six summaries can miss a port

Each Petersen edge occurs in exactly two perfect matchings, and every two matchings intersect in one edge. The displayed lists check both facts. Thus the six reports of removed energy become the six weighted vertex degrees of a K6 whose edges represent the fifteen Petersen edges. Zeroing the deleted star in Petersen removes a perfect matching in this K6: each of the six matchings uses exactly one edge of the star. The resulting linear observation has rank 6 on twelve raw edge weights. Indeed a relation on the six rows would have a_i+a_j=0 on every surviving edge, and connectivity plus a triangle forces all a_i=0 over Q. The witness shows that a genuine circulation, not just a formal edge weight, can hide the extra port read. Keep the scalar s1²+s4²+y0² when this particular exit is requested; no other individual clipped-edge read is needed to recover its unweighted energy.

## Archive and geometry

* [Integral-flow comparison](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md): the K5 matching contraction preserves cycle rank, whereas the K3,3 deletion and suppression selects a smaller flow lattice. It also distinguishes the marked 3–4–5 energy construction at the two exits.
* [Finite norm-one graph](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/01-canon/theorems/THM-4701-kuratowski-graphs-the-petersen-graph-and-the-finite-unit-circle-graphs.md): Petersen can be present while neither K5 nor K3,3 is a literal subgraph, even though both occur as minors.
* [Odd-blue and A5 comparison](https://github.com/eliottcassidy2000/math/blob/9ac58912691830c0bbe02581568ad4046664f915/05-knowledge/results/odd_blue_A5_petersen_kuratowski_20261207/README.md): forgetting the named common port in a two-step metagraph projection is a different operation from retaining a marked branch.

The Euclidean distinction is parallel, not equivalent: contracting a matching does not transport paid lengths, and suppressing a bend with segments (3,4),(4,3) turns two paid lengths 5 into the unpaid chord 7√2. The moving rim in the paper concerns the actual boundary and admissible interior geometry. It supplies neither a planar drawing of a forbidden minor nor a transfer from integral lengths to the five-term Pollock bound.
