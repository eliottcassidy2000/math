# Rank-two equal-energy crown matrices reduce to planar tight frames

The golden crown obstruction need not assume either skew symmetry or orthogonality. Let A be a real n×n matrix of rank two with zero diagonal, no zero off-diagonal entries, zero row/column sums and equal row/column squared norm C>0. Then, after choosing real planar vectors z_i, A is a common scalar times a diagonally signed skew area matrix:
[
A_{ij}=k\sigma_j\det(z_i,z_j),\quad \sigma_j\in\{\pm1\},
quad\sum z_i=\sum\sigma_i z_i=0,\quad
\sum z_i z_i^T=I_2,\quad ||z_i||^2=2/n.
]
In particular, for n=5 every such matrix is circulant up to relabeling and a global scalar (hence labels repeat). This excludes rank two even for non-isometric crowns.

## Proof of the classification

Factor A=X Y^T with both n×2 factors full rank, rows x_i,y_i. Zero diagonal implies y_i=t_i Jx_i where J is the planar quarter-turn and t_i nonzero (no off-diagonal zeros implies both rows nonzero). Zero margins imply Σx_i=Σy_i=0. Put U=Σx_ix_i^T positive definite, and z_i=U^{-1/2}x_i so Σz_i z_i^T=I_2. Up to an overall choice of sign of J,
A_ij=√det(U)·t_j det(z_i,z_j).

Set c=C/det(U). Equal column norm yields t_i²||z_i||²=c. Thus w_i=t_i z_i/√c has norm one. Put V=Σw_iw_i^T, with trace n. Equal row norm now says z_i^T adj(V)z_i=1. Since z_i is collinear with w_i this gives
[
||z_i||^2=1/(w_i^T\operatorname{adj}(V)w_i).
]
Summing, Cauchy–Schwarz and the trace identity give
[
2=\sum ||z_i||^2
\ge \frac{n^2}{\sum w_i^T\operatorname{adj}(V)w_i}
=\frac{n^2}{2\det V}\ge2.
]
The final bound uses trace V=n. Equality forces V=(n/2)I, all ||z_i||²=2/n, and |t_i| constant. The two zero-sum conditions reduce to Σz_i=Σσ_i z_i=0, establishing the classification.

## The five-crown consequence

Write ζ_i for normalized unit complex coordinates of z_i. The tight-frame and zero-sum identities say Σζ_i=Σζ_i²=0. For n=5, Newton and unit-circle reciprocal symmetry force the first four elementary symmetric coefficients to vanish; the ζ_i form a regular pentagon. The sign condition means the positive and negative sign groups separately sum to zero. No nonempty proper subset of a regular pentagon sums to zero (divide by one vertex and use irreducibility of Φ5), hence all σ_i agree. The area matrix is a skew 5-cycle circulant and labels repeat. Rank one was already impossible: a product x_i y_i=0 on the diagonal forces some zero row or column.

For n=6 the same normalized unit-circle argument yields e1=e2=e4=e5=0, so the six points are two regular triples (possibly coincident). Inside either triple the six directed areas have equal magnitude; even arbitrary column signs cannot make six distinct labels. Thus for n=5 or 6 a distinct crown of this kind needs rank at least three. This is an exact lower rank threshold independent of coefficient field. It does not exclude rank three or four non-isometric constructions.

Three archive roots: [right-frame audit / sevenfold cyclotomic minimum](https://github.com/eliottcassidy2000/math/commit/fb065abda66fc7cc8861e46b9f389506340b728d), [tiling-square triangular decomposition](https://github.com/eliottcassidy2000/math/commit/e5b53d4cdac0b9d702c65c38f382ecffd22dfc18), [marked rank-two matrix gain chart](https://github.com/eliottcassidy2000/math/commit/d7bf6cb8cb6f81787f7345867af82c630d4d6ea5). The planar Jensen equality is the missing link from row/column energies to the polygon/tournament skeleton. No actual prime-gap inference follows.
