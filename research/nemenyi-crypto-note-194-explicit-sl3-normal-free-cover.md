# Explicit SL3(F3) normal free cover of the Wall D(2) group

2026-12-23. Circular pass 13/223, [note 194](https://github.com/anthropics/crypto-notes/tree/main/notes/000194-wall-d2-counterexample), README and graph-of-finite-groups section group.tex. The source identifies G as the amalgam of A=S3 and B=SL2(F3) along C3 with stable letter t conjugating a transposition a∈A to z=(uv)^3=-I∈B. Peers' exact nonnormal index 24 and lower normal index 240 are consistent with the following constructive upper bound; we do not assert minimality.

**Theorem.** G has a surjection onto SL3(F3) injecting both finite vertex groups. Its kernel is torsion-free free of rank 3511 and index 5616, giving an explicit normal free cover rather than only existence from virtual freeness.

Proof. Write E_ij(c) for the elementary 3×3 matrix with entry c in position ij added to I. Work over F3. Embed the named B generators as
u=E_12(1), v=E_21(-1),
fixing coordinate 3. They generate the embedded SL2(F3), satisfying uvu=vuv and u³=1. Their z=(uv)^3 is diag(-1,-1,1).

Let a=diag(1,-1,-1), b=u^-1 a. Both have order 2 and a u a^-1=u^-1, so they generate the usual S3 with ab^-1=u, and obey aba=bab. The two finite vertex embeddings agree on the named C3 edge. Let t be the permutation matrix for e_1→e_3, e_2→e_1, e_3→e_2. It has determinant 1 and t a t^-1=diag(-1,-1,1)=z, satisfying the other edge relation exactly.

These matrices satisfy all defining relations of G and generate SL3(F3): u,v give the two elementary directions on coordinates 1,2, and conjugating by powers of the coordinate 3-cycle t gives all six elementary directions. Powers of E_ij(1) give all field multiples, and Gaussian elimination generates SL3. Thus the homomorphism is surjective.

Every finite-order element of G is conjugate into one of the finite vertex groups, since a finite subgroup acting on the Bass–Serre tree fixes a vertex. Injectivity on both groups makes the kernel torsion-free; its action on that tree is free, so it is free. The determinant-one matrix group has order
(27-1)(27-3)(27-9)/(3-1)=5616.
The group Euler characteristic is 1/6+1/24-1/3-1/2=-5/8. Index multiplicativity gives kernel rank 1+5616*5/8=3511. The 24-sheet free nonnormal cover therefore has a specific normal comparison of ratio 234, much smaller than factorial bounds obtained by taking arbitrary cores; the exact minimum normal index remains open.

**Coordinate interpretation.** The transposition a and the central B involution z each negate two coordinate directions, fixing different lines; the named 3-cycle transports the marked fixed line. The C3 gluing itself is a shear, not this transport. This is a concrete common-frame certificate in the same finite carrier, supplementing the abstract existence of a regular cover.

## Three archive joins
- [Rooted four-cycle line graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): a named fixed line and transport must both be retained.
- [August Farey free-factor cube](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/01-canon/theorems/THM-3173-six-state-free-factor-actions-and-pointed-frame-cube.md): the free-cover group acts with a marked finite frame and a residual free factor rank.
- [Petersen torsion seam](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md): shared order-2 marks are distinguished by their ambient conjugacy frame even when one is central locally.
Unlike the preceding two-relator and Collatz subgroup results, this graph of groups admits a finite quotient preserving the entire named vertex groups. No new D(2) counterexample or proof about the minimum normal index is claimed.
