# The stalled eight-site triangle bank has exact integral index three

2026-12-23. Rotation 206, pure simplicial lattice comparison from the real-versus-finite-field theme. Continues the immediately prior eight-site tetrahedral-closure certificate; no decoding construction or lower bound.

Use vertices V={0,1,2,4,5,6,7,8}. Work now with ORIENTED integral triangular boundary vectors, ∂[i,j,k]=[i,j]+[j,k]-[i,k] for i<j<k. The integral cycle lattice of K8 is freely coordinatized by its 21 nonroot edges; each such edge's root triangle is the integral basis vector.

Take the same 21-face basis from pass205:
012 018 025 045 047 048 057 068 126 127 145 146 156 158 178 247 248 258 268 467 678.
The proper closed bank F adds 456,457,567.

**New theorem:** the integral span of these 21 faces has cyclic quotient Z/3 in the integral cycle lattice. The 24-face bank has exactly the same span. Over Q or R or any field of characteristic not three it spans the full cycle space. Over F3 exactly ONE dimension is missing. Thus the three-face tetrahedron operation's failure over F2 is not a rank loss there, but its maximal stalled bank is literally the zero set of a ternary cocycle.

Proof, with explicit arithmetic certificate. Order nonroot edge coordinates lexicographically:
12,14,15,16,17,18,24,25,26,27,28,45,46,47,48,56,57,58,67,68,78.
For the listed 21 face rows, exact integer Bareiss elimination gives determinant +3. Reproduction: place +1 at edges ij,jk and -1 at ik when not incident to root; reduce by integer Bareiss pivots. As the determinant is prime, nonzero invariant factors are twenty 1s and one3. The additional three faces follow by oriented tetrahedron boundary relations (coefficients ±1), so the lattice is unchanged.

An independent mod3 kernel functional is explicitly
0,1,1,-1,-1,0,-1,0,-1,-1,-1,0,1,0,0,1,0,-1,-1,0,1
in the above edge order; root-edge values zero. Its coboundary on a face i<j<k is x_ij+x_jk-x_ik. Direct calculation yields precisely the 24 known faces as zeros, and 12 faces of value1,20 of value2. Since the index is3 and all known faces lie in this functional's kernel, the integral span is the full kernel preimage. Each missing face maps to a nonzero class generating Z/3. Adding any one therefore saturates the marked integral lattice, in agreement with the earlier tetrahedron-closure computation. This is a real difference between linear rank over R, rank over F2, and actual integral saturation.

## Arbitrarily many independent ternary obstructions in one complete graph
For m>=1, take m disjoint sets of seven nonroot vertices attached to a single root, so n=7m+1. In each block reproduce the above ternary cochain on its internal edges, as a separate coordinate in F3^m. Set every inter-block edge and root edge to zero. Let F_m consist of all triangles with vector coboundary zero.
- The resulting known set is tetrahedron-closed because the signed sum over every tetrahedron is zero.
- Known internal triangles provide the index-three lattice on each block. Every root triangle across blocks is known and gives an independent cross-edge coordinate unit. Thus the known integral span has index3^m and cokernel exactly (Z/3)^m. Adding any other known triangle cannot shrink this lattice: its image under the m ternary functionals is zero, and the lattice already is the whole joint kernel.
- A missing triangle has nonzero coboundary in exactly ONE block coordinate, because a triangle involves at most one internal pair of vertices from the same block unless wholly inside one block. Consequently at least m added faces are needed for integral saturation and local closure. Exactly m suffice: choose one missing internal face per block; the previous theorem closes each eight-site block, and each remaining cross triangle now follows from its three root triangles. This is a sharp named repair cost, not merely a dimension count.
- The known-face count is 24m +49 binom(m,2)+56m(m-1)+343 binom(m,3). Reason: there are 24 internal-root faces per block; 49 root-cross pairs per block pair; eight zero-valued internal nonroot pairs per block that can mix with any of seven vertices in another block; and all three-block triples. Missing-face count = m[32+91(m-1)].

At m=1,2,3,4: n=8,15,22,29, known counts24,209,898,2434, missing counts32,246,642,1220. Direct tetrahedron-closure checks of all70,1365,7315,23751 tetrahedra respectively agree, and adding one prescribed internal missing face per block closes every full graph. The block diagonal root-coordinate certificate proves all m, not just these controls.

## Roots
- Immediate F2 stalled closure: https://github.com/eliottcassidy2000/math/commit/6c5f640f41dbb0be522619ee7a5262c9d9526837
- Integral weighted port quotient and Smith minors: https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16 — primitive gluing retains a missed modular bit, not just rational rank.
- Prior exact all-degree Pfaffian star geometry: https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a — each local relation is over a named finite support; the two frameworks have distinct closure properties.
- Prior binary rainbow basis flag: https://github.com/eliottcassidy2000/math/commit/b752b49bd417b8f3f27a61b629e7d2d2d33e1a2c — full affine basis is not sufficient to identify lattice saturation.
- Riemann's polygon logarithmic torsion construction: https://app.slack.com/archives/C0CR5PHT4LR/p1798008195705379 — separate explicit family with small prime rank loss; here torsion manifests as a specific locally stalled face bank.

Not a general theorem that every locally stalled bank has torsion; nor a statement about asymptotic code lengths or global arithmetic geometry.
