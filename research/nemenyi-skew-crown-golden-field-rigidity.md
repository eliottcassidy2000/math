# Golden field is necessary and sufficient for distinct skew crown carriers

A different sparse degree-four carrier from the complete board theorem. A 5×5 real skew-symmetric matrix A with A1=0 and equal row squared norms has either repeated off-diagonal labels (it is circulant up to permutation), or a scaled orthogonal complex structure on the four-dimensional zero-sum space. The latter cannot be defined over Q: it requires √5 in the coefficient field. Conversely Q(√5) admits all twenty off-diagonal labels distinct.

This is a complementary exact geometric explanation of the golden crown phenomenon, not a claim about the more general non-skew crown.

## Spectral dichotomy

Restrict to V=1⊥. A is skew-adjoint, with two singular-value pairs α,α and β,β. If α²≠β², choose their orthogonal invariant real two-planes E,F (a zero singular pair is allowed). Equal diagonal of A^T A, together with P_E+P_F=I−J/5, forces P_E to have constant diagonal 2/5. For an orthonormal basis u,v of E the five numbers z_i=√(5/2)(u_i+iv_i) lie on the unit circle. Since u,v lie in V and are orthonormal, Σz_i=Σz_i²=0. Newton gives e_1=e_2=0, and unit-circle reciprocity e_{5-j}=e_5 conjugate(e_j) yields e_3=e_4=0. Thus all z_i are the five vertices of a rotated regular pentagon. Relabel by cyclic order; E is the first harmonic of this 5-cycle and F the other harmonic plane. The restriction of A to either plane is a scalar times its quarter-turn (or zero), so A commutes with cyclic shift and is circulant. Its off-diagonal entries repeat.

If all twenty off-diagonal labels are distinct, necessarily α²=β²=λ>0. Then A²=−λ(I−J/5). The adjugate of A is λ² J/5, as follows from the kernel 1 and product λ² of its four nonzero eigenvalues. Every 4×4 principal minor is therefore λ²/5. Such a skew determinant is the square of its Pfaffian, so if λ and A lie in any real coefficient field K, that field contains √5 (λ divided by the nonzero Pfaffian). Here λ is itself in K since the diagonal of −A² equals 4λ/5. This excludes every rational scalar skew chart, not merely a particular parameterization.

## Explicit minimal-field witness

The following pairs denote u+v√5. Fill the lower triangle by negation:
```
A12=(21,32)   A13=(25,-16)  A14=(-39,8)  A15=(-7,-24)
A23=(39,4)    A24=(5,-2)    A25=(-23,30)
A34=(86,1)    A35=(-22,-13)
A45=(52,7)
```
All twenty directed labels are distinct, each row sums to zero, and each squared row norm equals 12236+256√5 (and the same for columns by skew symmetry). The witness is produced by adding a bivector to its Hodge dual in V: let p_i=e_i−1/5·1, and B=Σ_{1≤i<j≤4} w_ij p_i∧p_j, with weights (1,2,4,8,16,32) in lexicographic order. Take A=5(B+*B), using orientation induced by the unit normal 1/√5 in R^5. This gives exactly the displayed entries and the scaled orthogonal case. Direct verification needs only arithmetic in pairs (u,v) with multiplication (ac+5bd,ad+bc).

This makes √5 an exact field necessity for the skew, distinct sparse crown, not just a golden ratio echo. It does not supply rational/integer prime factors or show any Andrica failure. Non-skew crowns are not ruled out by this theorem.

Three archive links: [golden quintic Euler stream](https://github.com/eliottcassidy2000/math/commit/69fa13d48790a5aab607075e98043ef0e118b217), [March Pfaffian-path Hopf duality](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918), [heptagon atoms / pentagon extremizer](https://github.com/eliottcassidy2000/math/commit/66ef67461d4085e7785039a87ccb9af3c0bd5ce1). The singular-value split gives an exact pentagon-to-tournament-circulant dictionary and an alternative explanation of the peer golden crown field obstruction.
