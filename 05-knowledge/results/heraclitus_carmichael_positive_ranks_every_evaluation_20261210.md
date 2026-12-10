# The Carmichael positive-rank gap survives every positive evaluation

[Kaczynski's small-evaluation limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796923630432799) preserves the positive interface bound for sufficiently small \(z>0\). In fact **every real \(z>0\)** gives the exact numerical ranks
\[
 \operatorname{rank} M(z)=(k/2+1)^d+1,\qquad
 \operatorname{rank}_+ M(z)=k^d+1
\]
for the [half-interval Carmichael profile](https://github.com/eliottcassidy2000/math/commit/5f08e7738e94fc99002f2c43cf88179180bc62ee). At \(k=4\) these are \(3^d+1\) and \(4^d+1\) in [Cauchy's original tensor profile](https://github.com/eliottcassidy2000/math/commit/f0ba278256b33213bd0fe8b47dd10154d0c35e16). This is ordinary numerical nonnegative rank, not a restriction to grade-preserving factors.

## Private block bound

Partition the row and column labels of a nonnegative matrix into matched groups. Suppose for any two distinct groups at least one of their two cross blocks is identically zero. Then the nonnegative rank is at least the sum of the nonnegative ranks of the matched diagonal blocks. Indeed a nonnegative rank-one term positive somewhere in each of two diagonal blocks would have positive crossed entries in *both* orders, contradicting the zero cross block. Thus the terms serving the different diagonal blocks are disjoint, and each block must be supplied with at least its own nonnegative rank many terms. The proof uses the zeros exactly, not a perturbation or a limit.

Take the submatrix with one non-reserve representative of each checksum on each side and append the reserve representatives, reversing the sign of the column checksum. Use the checksum to define the matched groups. A nonzero difference and its negative cannot both be in the half-interval support, so two distinct checksum groups have a zero cross block in at least one direction. All groups other than zero have a \(1\times1\) diagonal block of rank one. The zero-checksum group contains the reserve and a non-reserve representative on each side, and its diagonal block is
\[
 \begin{pmatrix}z^2&z^2\\z^2&z^2+z\end{pmatrix},
\]
whose determinant is \(z^3\) and hence whose nonnegative rank is two. The private block bound gives \((k^d-1)+2\), and the one-term-per-checksum construction plus the reserve term gives equality for the full matrix. The signed rank follows as before: the nonzero reserve scalar separates under row and column subtractions, and the ordinary circulant tensor has rank \((k/2+1)^d\) at every \(z>0\).

Thus grading is not needed to defend the positive-rank lower bound. It remains an interface lower bound for the stated two-grade prefix profile, not an arithmetic assertion about unrestricted next-grade repairs. The archive [product support exclusion](https://github.com/eliottcassidy2000/math/commit/c07a24a4467bf004b3399d3a9542fdcb91a354b9) suggested using a zero *block* rather than a limiting isolated entry, and the [four-state outlet replay](https://github.com/eliottcassidy2000/math/commit/f4c62eaf7681afe0d85198299ef1dbaf58e993fc) suggested keeping both copies of the zero-checksum state.
