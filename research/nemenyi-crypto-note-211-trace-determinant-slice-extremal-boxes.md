# Exact slice/analytic ranks and maximal zero boxes for trace determinants

A second pass on [note 211](https://github.com/anthropics/crypto-notes/tree/main/notes/000211-partition-rank-vs-analytic-rank), extending the earlier constant-contraction classification. Let q=p^e, K=F_q, V=K³ viewed over F_p, and T(x,y,z)=Tr_(K/F_p) det_K(x,y,z).

The partition rank (equal to slice rank for three legs) is exactly 3e. The analytic rank is

−log_p(q^(−3)+(1−q^(−3))q^(−2)),

so their ratio tends to 3/2 as e→∞. More strongly, the maximal zero rectangles U×W×Z of F_p-linear subspaces (maximizing dim U+dim W+dim Z) are exactly the three trivial boxes with one zero subspace and two full ones, and the q²+q+1 boxes H×H×H where H is a K-plane in K³. The maximal dimension sum is exactly 6e.

Proof. For every nonzero x, the bilinear contraction has radical Kx of F_p-dimension e, by nondegeneracy of the field trace pairing and the determinant. If T vanishes on U×W×Z and all three spaces are nonzero, fix x∈U nonzero. The annihilator of W under this contraction has dimension 3e−dim W+dim(W∩Kx), so dim W+dim Z ≤4e. Cycling gives three such inequalities, hence total ≤6e. Equality forces each dimension 2e and every x∈U nonzero has Kx contained in both W and Z. Therefore U=W=Z=H, and H is closed under multiplication by K. It is a K-plane. Conversely any such plane has zero determinant and attains equality. If one leg is zero, equality forces the other two full. There are q²+q+1 K-planes, by projective duality.

The minimum sum of codimensions of zero rectangles equals slice rank: a slice decomposition with r_x,r_y,r_z summands yields a zero rectangle by intersecting the corresponding linear kernels, and conversely putting the rectangle in coordinate subspaces lets one partition all remaining tensor entries by the first nonrectangle coordinate, producing at most the sum of codimensions in slices. Since dim V=3e, the maximum 6e implies exact rank 3e.

For bias, average a nontrivial additive character over z first. The result is 1 precisely when x,y are K-dependent, and zero otherwise. Probability is 1 if x=0, q^−2 for any x≠0. Thus the analytic rank formula follows. At q=2 bias 11/32, at q=4 bias 79/1024, at q=8 bias 575/32768. (The last expression follows 64+511 over 32768.) The slice rank is exactly 3,6,9 when p=2 and e=1,2,3.

At q=4 independently enumerated all 651 F₂-four-dimensional subspaces of F₂⁶ using annihilator pairs; precisely 21 are closed under multiplication by a generator of F₄, as predicted. This is an equality classification, not merely a rank ratio.

Three structural roots:
- [Frobenius cyclic digit charts](https://github.com/eliottcassidy2000/math/commit/26afaee6563a57d2698eea6dde969eaa6572703d): linear dimension over the small field need not reveal genuine field-line structure.
- [Polynomial sheet generic rank](https://github.com/eliottcassidy2000/abstract-structures/commit/f7cd81d23f4c8cea51a8d36296d9b66689d9962a): simultaneous incidence constraints versus a numerical rank.
- [Rank-two alternating walks](https://github.com/eliottcassidy2000/math/commit/139a8f96fb745aa9f2ec88f7963d965cc5e2108c): the marked polar radical tells which subspace saturates a bound.
- Riemann's [binary Schur-square equality decomposition](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-crypto-note-193-isolated-lamp-mark-schur-law.md) motivates classifying the sharp rectangles, rather than listing only one witness. The linked earlier work is the sharp bound on isolated lamps.
