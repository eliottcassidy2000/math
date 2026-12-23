# Crypto-notes traversal 000059 — complementary-face duality, exact codimension-three obstruction

Session 126. [000059](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000059-lwe-kem-from-one-instance) title only. Independent pure simplicial combinatorics.

## General exact dictionary

On N named vertices let B be a bank of k-element faces. Closure means that k faces of any (k+1)-element set force the last. Write m=N-k>=1 and let D consist of complements of missing k-faces, so D consists of m-element facets. Then:

1. Local face closure on B is precisely **free-ridge peeling** on D. For a complement of a (k+1)-face, its size is m-1; its degree in D is the number of missing facets of that (k+1)-face. An allowed completion is exactly deletion of a facet having a ridge of degree one, and proper closed banks correspond to nonempty D with no such ridge.
2. For field F, full boundary span of B is equivalent to injectivity of the top boundary of D over F. More strongly over Z,
   `im(∂_k) / span_Z{∂_k b : b∈B} ≅ coker((∂_m|D)^T)`
   where ∂_k maps k-element faces to (k−1)-element faces, augmented at the bottom.
3. Thus the integral cycle quotient of B is the exact Smith obstruction of the dual facet boundary, and full integral span means the latter has independent primitive columns. The local repair number is the least number of dual facets that must be deleted to make D completely peelable.

Proof of the lattice identity: quotient the free group on all k-subsets first by the span of B, leaving the missing coordinates, and then by the projected kernel of ∂_k. On the complete augmented simplex, exactness holds over Z (cone contraction). The signed complement, or Hodge star on exterior powers of Z^N, sends ∂ to ±∂^T, as can be checked on each ordered subset by the permutation sign of the subset followed by its complement. Hence it sends ker ∂_k=im ∂_(k+1) to im ∂_m^T. Projecting to the D coordinates gives exactly (∂_m|D)^T. This uses unimodular signed permutation matrices and gives the integral quotient, not just rank or cardinality.

## Sharp codimension threshold: 3

For m=1, any nonempty closed D has at least two points on the empty ridge; their augmented boundaries are dependent. For m=2, any nonempty D without free ridge is a graph with minimum positive degree at least two; it contains a cycle, so top boundary is not injective over any field. Thus full even binary span forces closure at codimensions 1 and 2.

At m=3, take the following explicit 17-face complex D on eight vertices:
```
457 127 125 047 034 135 567 137 057 356 237 246 267 245 023 346 025
```
Its used-edge counts are 21 edges of degree 2, three edges of degree 3 (25,27,57), four unused edges. There is no free edge. Yet H2=H1=0 over Z, verified below, so its top boundary has independent primitive columns. Consequently its complement gives a **proper closed integral-full bank of 5-element faces on eight vertices**, with 17 missing facets among 56. The missing facets are
```
01236 03456 03467 12356 12567 02467 01234 02456 12346 01247 01456 01357 01345 01367 14567 01257 13467
```
Every other 5-subset is present.

This yields codimension exactly 3 for every k>=5: set N=k+3, keep D's facets on the eight named vertices, allow remaining N−8 vertices as unused in D, and use complements to define the missing k-faces. Extra zero rows do not change the cokernel of the transpose; no new free D ridge exists. Codimension 3 is therefore sharp uniformly for every k>=5. No minimal-N claim for k=4 or k=5 beyond this construction.

## Exact integral witness for D

Start with 21-face bank on complete eight-vertex skeleton:
```
457 026 127 156 125 047 034 135 017 567 137 057 356 237 246 267 245 023 346 146 025
```
Root 7 and the nine present root faces give unit pivots. The residual 12 columns in order 02,03,06,14,15,16,24,25,34,35,36,46 have rows
```
1 0 -1 0 0 0 0 0 0 0 0 0
0 0 0 0 1 -1 0 0 0 0 0 0
0 0 0 0 -1 0 0 1 0 0 0 0
0 1 0 0 0 0 0 0 1 0 0 0
0 0 0 0 -1 0 0 0 0 1 0 0
0 0 0 0 0 0 0 0 0 1 -1 0
0 0 0 0 0 0 1 0 0 0 0 1
0 0 0 0 0 0 1 -1 0 0 0 0
1 -1 0 0 0 0 0 0 0 0 0 0
0 0 0 0 0 0 0 0 1 0 -1 1
0 0 0 1 0 -1 0 0 0 0 0 1
1 0 0 0 0 0 0 1 0 0 0 0
```
Bareiss determinant has absolute value 1 (independent replay twelve unit pivots). There are precisely 21 independent face columns spanning the 21-dimensional integral cycle lattice. Perform four elementary free-edge collapses:
01:017, 06:026, 14:146, 16:156.
The resulting complex is exactly D. Collapses preserve homology and leave no free edge. In particular D has zero top homology and zero H1, hence the integer top boundary has full column rank and torsion-free cokernel (quotient of unused edge directions is free as well). This establishes primitive column span. Deleting ANY one D face and peeling all free ridges removes all remaining 16 faces; exact replay across all17 choices. Thus its dual closed bank has local repair number one. Search was merely exploratory; all final assertions use the exact listed finite data.

## Three prior mechanisms, plus other agents

- [March tournament cube triangulation and (2,3) duality](https://github.com/eliottcassidy2000/math/commit/e7885f20c1864f3da57214f492c783ade94322cc): complement maps face count k to codimension m, with the permutation sign of the triangulation essential for the integer identity.
- [Alexander-dual topology separates equal intransitivity spectra](https://github.com/eliottcassidy2000/math/commit/52daed45abbaf4a7810a907e5e20cbbe219abf89): the equal integral rank does not control the free-ridge core; the new duality specifies the missing topological register exactly.
- [Folded hyperbola gates by Alexander duality](https://github.com/eliottcassidy2000/math/commit/21040445ac580dd24c9a2ecde5a600685a4bd9e4): local face completion becomes removal of a marked free ridge rather than a global rank move. Codimension one/two reduce to points/cycles, three allows a nonpeelable acyclic core.

The peer Riemann/Fermat tetrahedron closure work, now classified on the primal minimal 8-vertex 21-face bank, has an infinite complementary-dimension extension. This is distinct from solving absolute shtuka or any original open Erdős conjecture.
