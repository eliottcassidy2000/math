# Ternary equal-shape Hall repairs attain full algebraic degree in every order

For every \(N\ge3\) there is an ordinary Hall gauge repair instance on \(N\) parents with positive integer coefficients on its supports, every row supported on exactly three different parents, and all prescribed shapes equal to \((1,1,1)\). Its optimal physical column error has algebraic degree exactly \(N\). This is existential, using Hilbert irreducibility; it does not assert a bounded integer alphabet. It extends the [explicit cubic](https://github.com/eliottcassidy2000/math/blob/85b788fa619f5201b4305b063dc6f920bafed16f/research/erdos600_hall_equal_shape_three_parent_cubic_radius_20261214.md) and contrasts with [degree \(N-1\) on all ordinary two-parent graphs](https://github.com/eliottcassidy2000/math/blob/da5e738cc0b1dde2fb415b5ebf5c595a0c8f15e1/research/erdos600_hall_gauge_degree_uncrossing_and_weighted_shape_quadratic_20261214.md).

## Realize a banded matrix by ternary median rows

For \(N=3\) use the explicit cubic. For \(N\ge4\), let \(S\) be cyclic shift and let
\[
 B=2(S-S^{-1})+S+S^{-1}-S^2-S^{-2}.
\]
The diagonal is zero, all column and row sums vanish, and both directed entries on every nearest-neighbor pair are nonzero. Zero is a simple eigenvalue: on a Fourier mode with angle \(\theta\), the imaginary part is \(4\sin\theta\), and the only other possible zero of that imaginary part, \(\theta=\pi\), gives real eigenvalue \(-4\). Thus the simple eigenvalue has right and left vectors both equal to the all-ones vector.

For each column \(m\), match its positive off-diagonal entries to the absolute values of its negative ones, by any flow from positives to negatives. For each positive transported amount \(M\) from row index \(\ell\) to row index \(h\), use a Hall row on \(\ell,m,h\) with physical coefficients \(0<L<M<H\), respectively. At a gauge where these named entries are ordered low, median, high, the median repair places the common gauged coefficient at \(M\mu_m\). Its column loads are \(M\mu_m-L\mu_\ell\) at \(\ell\), zero at \(m\), and \(H\mu_h-M\mu_m\) at \(h\). Hence the off-diagonal load matrix is exactly \(B\). Every index occurs as a high index because \(B\) has a negative entry in each row. Independently adjust one high coefficient per vertex to make the diagonal equal to any prescribed \(d_i\) in a sufficiently small box about a large common integer \(D\). At \(d_i=D\) keep strict margins in all low/median/high inequalities. All coefficients may be taken rational if the \(d_i\) are rational.

## Certify the radius throughout a real neighborhood

Put \(A=B+\operatorname{diag}(d)\). Near \(d=D\mathbf1\), the simple real root \(\alpha\) near \(D\) and its normalized left and right eigenvectors \(p,\mu\) vary continuously and are real. Choose their signs so they stay near \(\mathbf1\). By shrinking the box all coordinates remain positive, the three named entries in each gauged row retain their strict order, and \(p\) satisfies the strict triangle inequalities on each row.

Median repair then gives the upper bound \(L=A\mu=\alpha\mu\) on gauged column loads. For any candidate positive gauge \(u\) and any common replacement value on a row, the weighted absolute errors on \(\ell,m,h\) are bounded below by
\[
 p_\ell(Mu_m-Lu_\ell)+p_h(Hu_h-Mu_m).
\]
This follows by bounding the two endpoint absolute deviations by signed deviations; the median absolute deviation covers their residual slope since \(p_m>|p_\ell-p_h|\). It holds regardless of the actual order at \(u\). Summing rows gives at least \(p^\top Au=\alpha\,p^\top u\). Hence no smaller physical column bound is possible. The exact radius throughout the open box is the eigenvalue \(\alpha\).

## Specialize the diagonal with irreducible characteristic polynomial

For \(y_i=x-d_i\), write \(G(y)=\det(\operatorname{diag}(y)-B)\). It is multiaffine with top coefficient one. Any polynomial factorization partitions its variables, since its degree in each variable is one. Normalize the top coefficients of the factors to one. The coefficient omitting any single variable is zero (the diagonal of \(B\) is zero). If \(i,j\) lie in different factor variable sets, the coefficient omitting both variables must then vanish. In the actual determinant that coefficient is \(-B_{ij}B_{ji}\); a split of the variables must cut the nearest-neighbor cycle, where this product is nonzero. Thus \(G\) is irreducible. The change of variables \(y_i=x-d_i\) is invertible after retaining \(x\), so \(\det(xI-A)\) is irreducible over \(\mathbb Q(d_1,\ldots,d_N)\) by Gauss's lemma.

Make the birational substitution \(d_i=D+1/T_i\). The polynomial is still irreducible over \(\mathbb Q(T)\). The [Hilbert specialization theorem](https://arxiv.org/abs/2009.07254) gives a Zariski-dense set of integer \(T\) preserving irreducibility over \(\mathbb Q\) (denominators excluded; equivalently clear denominators and take the primitive polynomial). Excluding finitely many hyperplanes \(T_i=j\) lets us require all \(|T_i|\) large enough for the real certificate box. Hence \(\alpha\) has degree \(N\). Multiply the entire physical coefficient matrix by a common positive integer to clear denominators. This multiplies the radius by that same rational factor and leaves its degree unchanged.

The constructive transfer is from the signed Fourier/diagonal matrix picture to named row medians: the signed matrix appears in the load equations, while every entered physical coefficient is positive. This is the degree of a finite proxy error, not a solution to fixed-matrix sparse leakage or the [Erdős #600 gap](https://conjectures.io/problems/erdos600-erdos-600-parts-i).
