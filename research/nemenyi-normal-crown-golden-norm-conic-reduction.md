# Rational normal five-crowns reduce to a golden norm conic

Consider a real or rational normal 5×5 matrix A (A^TA=AA^T), zero diagonal, zero row/column sums and equal row/column squared norms, with all twenty directed off-diagonal labels distinct. The earlier [rank-two theorem](nemenyi-rank-two-crown-tight-frame-rigidity.md) and [scaled orthogonal obstruction](nemenyi-orthogonal-crown-golden-field-obstruction.md) leave the normal non-isometric branch. It has a concrete reduction: a rational candidate must arise from five rational points of equal nonzero norm on x²−5y²=C summing to zero in both coordinates, plus the unique (up to sign and global scale) complementary skew rotation.

## Spectral reduction

On V=1⊥, a real normal matrix decomposes orthogonally into real eigenlines and conjugate rotation planes. Rank three, if not symmetric, has one complex pair a±ib and one nonzero real eigenvalue c, with a fourth zero eigenvalue. Trace forces c=−2a≠0, and the diagonal of the symmetric part forces the complex plane's projection diagonal equal to twice the squared coordinate of the c-eigenvector. Equal squared row norm then forces that eigenvector's five coordinate magnitudes equal. A nonzero such vector cannot sum to zero over an odd number of coordinates. Thus rank three cannot give distinct labels (the symmetric alternative repeats).

For rank four, if all eigenvalues are real then A is symmetric. If there are two complex pairs of different squared moduli, equal row energies force both plane projections constant 2/5; the regular pentagon argument makes A circulant. If their squared moduli agree, A is scaled orthogonal, which over Q was excluded. The only remaining spectral type is a±ib, b≠0, plus real c,d. If c=d, trace gives c=−a and zero diagonal forces the constant projection pentagon again (a=0 would give lower rank).

Take c≠d with real orthonormal eigenvectors u,v. For each coordinate i, zero diagonal and constant energy impose two linear equations on u_i²,v_i²:
[
(c-a)u_i^2+(d-a)v_i^2=-4a/5,
]
[
(c^2-a^2-b^2)u_i^2+(d^2-a^2-b^2)v_i^2=C_0-4(a^2+b^2)/5,
]
where C_0 is the common energy. If the determinant were nonzero, both eigenvectors would have constant coordinate magnitudes, impossible for five zero-sum coordinates. The determinant is (d−c)((c−a)(d−a)+b²). Hence
[
(c-a)(d-a)=-b^2.
]

## Golden conic

Write A=S+T for its commuting symmetric and skew parts, W=ker(T)∩V, F=im(T), each two-dimensional. All are rational for rational A, and a is rational (half the trace of S on F). Let P=I−J/5, R=S−aP. Then R is rank two symmetric supported on W, with determinant on W equal to −b², trace −4a, and constant diagonal −4a/5. The metric determinants satisfy det G_W det G_F=5 up to squares, while the skew bilinear matrix G_F T has square determinant det G_F · b². Thus the induced symmetric form G_W R has determinant squareclass −5. Rational diagonalization of a rank-two form gives
[
R=\kappa(xx^T-5yy^T)
]
for nonzero rational κ and independent rational vectors x,y∈V. Since the diagonal is constant, x_i²−5y_i²=C=−4a/(5κ) for every i. If C=0, rationality forces all coordinates zero, impossible. Consequently the five z_i=x_i+√5 y_i have common nonzero norm and Σz_i=0. Dividing by any one z_i gives five norm-one elements of Q(√5) summing to zero.

Conversely take independent rational x,y with zero sums and x_i²−5y_i²=C≠0. Put R=xx^T−5yy^T, a=−5C/4, W=span(x,y), F=W⊥∩V. Define b²=5 det G_W>0 using the x,y basis. On the rational two-plane F a rational skew-adjoint T with determinant b² exists because det G_F·b² is a rational square (the product of metric determinants has squareclass5). Set T=0 on W and 1, A=aP+R+T. Then A normal, zero-diagonal and zero margins. On W, R²+4aR−b²I=0 by its trace and determinant, so
[
A^TA=(a^2+b^2)P-2aR.
]
Its diagonal is constant, as desired. This construction does not guarantee distinct off-diagonal entries; checking distinctness on a rational norm conic configuration is the remaining task.

Example repeated-label rational branch: x=(2,2,2,−3,−3), y=(0,0,0,1,−1), norm C=4; then a=−5, b²=300. Take T on the first-three zero-sum plane with cyclic skew entries ±10, zero on the last two indices. The resulting A=20Π−5(J−I) for Π a disjoint 3-cycle and 2-cycle permutation matrix has zero margins and diagonal and energy300, with only off-diagonal labels −5,15. The branch is therefore nonempty over Q but this example cannot carry distinct factors.

Archive roots: [simplex/cuboid binomial inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf), [level-by-level signed descent correction](https://github.com/eliottcassidy2000/math/commit/04fd3a640f2d33167df266d6856caa875916fa45), [eight-plane normal chart](https://github.com/eliottcassidy2000/math/commit/3e5e9988e4de75d0c53e77ff8b7be78612ff3277). The exact rational norm-conic target is a constructive alternative to the irrational orthogonal golden chart, not a prime-gap or Fermat-prime proof.
