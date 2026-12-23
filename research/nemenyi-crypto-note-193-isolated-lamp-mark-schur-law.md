# Isolated marked lamp certificates from a high-rate Schur square

2026-12-23. Circular pass 12/223, [note 193](https://github.com/anthropics/crypto-notes/tree/main/notes/000193-non-sofic-hyperbolic-group), README and complete count.tex. The source's code C restricts injectively to the marked triangle set S, |S|=N/8, and every coordinatewise product of two codewords sums to zero on each edge line. Its obstruction is a rank lower bound for the sum over all lit marks. Here we prove a stronger named-support statement for lamp patterns confined to S, not a sharpened unrestricted residual-error bound.

**Lemma (sharp isolated-column law).** For any r-dimensional subspace U of F^m, let P=span{u*v:u,v∈U} with coordinatewise product. At least max(0,2r−m) individual coordinate units e_i belong to P simultaneously, i.e. each has its own representation by sums of products. Every vector of P^perp is supported in a single common set of at most 2(m-r) slots.

Proof: let T be the union of supports of all vectors of P^perp, size s. Extend scalars to an infinite field; there is a vector b in the extended annihilator nonzero at every coordinate of T, since avoiding finitely many proper coordinate hyperplanes is possible. Thus the projection U_T is totally isotropic for the nondegenerate diagonal bilinear form diag(b_i) on F^T (extended). Its dimension is at least r-(m-s), at most floor(s/2). Hence s<=2(m-r). Every i outside T has zero in every annihilator vector, so e_i∈P by duality over the original field. The scalar extension introduced no new required witness in P, and the proof works in any characteristic, including 2.

Sharpness for r>=m/2: use a=2r−m singleton coordinates and b=m−r pairs with equal entries within each pair, independently otherwise. Then r=a+b, m=a+2b, P=U, and exactly the singleton units occur. For r<m/2, no individual unit required: use r disjoint duplicate pairs and m−2r unused zero coordinates. This also attains the lower bound zero.

**Source application.** Put U=C|_S, m=N/8, r=dim C. The products defining P lift back to linear combinations of codeword products on the entire face set, and each such combination still sums to zero on every edge line. Therefore if e_i∈P, a face-toggle coboundary supported entirely within S must vanish at i: its pairing with the lifted product witness is zero. At least 2r−|S| named marked triangle sites have this property. The source bound on r implies at least
(1/8−9/(4Q))N−M
individually protected marked sites; at Q=256 and true covers M=0 this is 119N/1024, or **119/128 of the marked sites**. Every nonzero lamp support confined to S with more than 2(|S|−r) sites is impossible to extinguish, and indeed any support intersecting those protected coordinates is impossible regardless of support size.

In a regular finite cover the deck group permutes the code and the marked set. Hence the protected set is invariant under all deck transformations and is a union of complete lift fibers over base marked faces (uniformly on that particular cover). This is distinct from protection of a fixed base face simultaneously across all covers; the set may vary by cover. It is also distinct from allowing errors/toggles outside S, where the lifted weights can be nonzero and cancel. No new nonsoficity constant is asserted.

## Three archived mechanisms
- [Row/column/diagonal ghost kernel](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/prime_cycle_surfaces_20261207/GHOST-SPHERE.md): line sums certify a lifted weight even when only its marked restriction is localized.
- [Petersen torsion seam](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md): keep the individual missing topological mark, not just aggregate parity.
- [Deck Kirchhoff Smith absorption](https://github.com/eliottcassidy2000/math/commit/15208844b5c5d1d5aa149959232a154443bb6f1e): quotienting hides support unless the full annihilator's coordinate union is retained.

The result complements the exact local return-rank refinements of the thick octahedron, but is a separate support theorem for the high-rate restriction code.
