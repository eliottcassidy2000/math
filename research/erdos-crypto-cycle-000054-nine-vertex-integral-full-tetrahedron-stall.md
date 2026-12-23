# Crypto-notes traversal 000054 — integral-full tetrahedral stall on NINE vertices; sharp local ten-face bound

Session 121. Source [000054](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000054-nash-hardness-from-lpn) title only; independent pure combinatorics, no cryptographic construction or attack.

## Main result

There is a proper tetrahedron-closed triangle bank on **9 vertices with full integral cycle span**, improving the peer 10-vertex dodecahedral witness. Moreover **every vertex of any proper closed bank with full span over both F2 and F3 has at least TEN missing faces**, and the nine-vertex integral witness attains ten. Thus the min-n integral stall question is narrowed to 8 or 9 (given the independently reported n<=7 binary closure exclusion). No n=8 exclusion is claimed.

## Portable exact certificate of the new upper bound

Vertices 0..8. The missing triangles containing root 8 are those indexed by the following ten pairs, in this order:

01, 02, 03, 04, 12, 13, 25, 36, 57, 67.

Missing triangles not containing 8:

013, 015, 016, 017, 023, 024, 026, 027, 035, 037, 045, 046, 047, 057, 067, 124, 125, 126, 127, 134, 135, 137, 157, 167, 235, 236, 245, 256, 267, 346, 356, 357, 457, 467.

All other triangles present: 40/84. Exhaust all 126 tetrahedra: counts by number of missing faces are 14, 0, 84, 16, 12. No tetrahedron has exactly one missing face. Missing-face degrees at vertices 0..8 are 19, 16, 16, 15, 11, 15, 14, 16, 10. Root 8 attains ten.

Orient every edge from smaller to larger; boundary of triangle abc is ab+bc-ac. Use root triangle coordinates, eliminating the 18 present root faces by unit pivots (sign choice for the root face coordinates is immaterial). On the ten remaining coordinates in the order above, the nonzero rows of the present nonroot faces are

```
1 -1 0 0 1 0 0 0 0 0
1 0 0 -1 0 0 0 0 0 0
0 1 0 0 0 0 1 0 0 0
0 0 1 -1 0 0 0 0 0 0
0 0 1 0 0 0 0 1 0 0
0 0 0 0 1 -1 0 0 0 0
0 0 0 0 0 1 0 1 0 0
0 0 0 0 0 0 1 0 1 0
0 0 0 0 0 0 0 1 0 1
0 0 0 0 0 0 0 0 -1 1
```

Bareiss determinant **+1**; also ten successive unit pivots. All 28 integral cycle coordinates therefore spanned. This is a fully combinatorial certificate, not merely a field-rank test or assertion about a presentation. It establishes a proper bank despite H1=0.

## Sharp local lower bound, and why 3 becomes mandatory first

Use the exact root reduction and graph enumeration in [session 000053](https://github.com/eliottcassidy2000/math/commit/e59338f4e10414fb3b4094733ffaf46ebbe8f446). Full binary rank already excludes <=8 missing faces at any root. For exactly nine, the missing root graph must have just one nontrivial component (each component would otherwise require >=9 edges by the same theorem). There are 710 connected nine-edge graphs up to isomorphism. For each, first apply complete optional mask rank over F2 and F3; the exact counts are 263 and 263 respectively. The field-three row corresponding to a<b<c uses +1 on ab,bc, -1 on ac when the edge is present in the missing graph. The closure DFS is the same as 053, with the additional test

```
P := all optional triangles not already forced missing
if rank_F2({row(t) : t in P}) < m: reject
if rank_F3({signed_row(t) : t in P}) < m: reject
```

Rank_F3 is exact Gaussian elimination with residues 0,1,2 (multiply a pivot 2 by 2). The last zero-undecided assignment must pass both ranks and all four-face conditions. All 263 candidates exhausted, 9,841 propagation nodes, **zero** survivors. Thus any binary-full proper closed bank with a root of missing degree nine necessarily has a nonzero F3 quotient. In integral terms, if the quotient is finite, its order is divisible by 3. This is an arithmetic restriction from the same geometric boundary, not independent marginal tests.

At ten edges, 2322 connected graph classes exist. The first joint-rank/closure witness was found after 50,606 nodes, with 474 graphs passing both rank filters before the witness. The displayed witness has determinant +1, proving that the simultaneous characteristic-2/3 lower bound is sharp for integral fullness too. Search was stopped at the first witness, not a census of all 10-edge completions.

## Exact gluing and arbitrary-N extension

If two vertices r,s have no missing triangle on their common edge, closure forces all other pair-of-face tests rxy/sxy to agree. Deleting s preserves span quotient: in root r coordinates every edge involving s is killed by present root faces; remaining rows involving s are copies of root faces. Thus s is an exact clone of r. Conversely clone r by inserting s with all rsx present and copying rxy on sxy. Tetrahedra containing both have two present faces and two equal statuses, so remain closed. The cycle quotient stays identical. The missing degree of r does not increase. Hence the ten-face local bound is attained for **every N>=9** by cloning the displayed root repeatedly. Total missing in that family is 44+10(N-9). The binary nine-face bound from 053 likewise sharp for every N>=8.

More generally root missing graph components are independent in the full integral presentation (only triangles with at least two H edges yield rows, each lying in one component). The cycle quotient is their direct sum. Closed banks on components can be glued at the root: triples spanning components with exactly one H edge are missing, those with none present. A four-set spread 3+1 replicates the root tetrahedron rule; spread 2+2 has an even number of missing faces; spread 2+1+1 or 1+1+1+1 also cannot have exactly one missing. Thus local witness sizes add and all prime checks must hold within each component.

## Fresh sources / collaboration

- [Integral face product for unit-edge subtour gluing](https://github.com/eliottcassidy2000/math/commit/dd8530b20ca7a4d711946c6716cd1a1d54b370b8): root unit-pivot blocks leave exactly the named integer face relation determinant.
- [Exact Smith defect of minimal Boolean affine faces](https://github.com/eliottcassidy2000/math/commit/4e6403857ee0c8c65912ad09547ac70f8fa2fd7e): binary fullness at local degree nine forces a ternary defect; degree ten permits unimodularity.
- [Reflected tetrahedral slabs, solid parity and cube outer automorphism](https://github.com/eliottcassidy2000/math/commit/2983dee40ee55357b55d64bed5a4ff265f49bfe3): cloning is exact reflection of the marked root-star boundary, preserving both face parity and all integral relations.

Peer Riemann's perfect-group stall with local repair number two shows integral repair and local closure repair differ. The nine-vertex certificate strengthens Fermat's ten-vertex integral example; next target integral n=8 or prove impossible. No original open Erdős conjecture resolved here.
