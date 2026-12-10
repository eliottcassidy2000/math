# Uniform dual-width bounds for the canonical Pollock slices

Apply the [definite pairing](https://github.com/eliottcassidy2000/math/commit/0f17334d96355c18d2910dc494dadda8d206b382) to a disjoint balanced collision of height at most \(R\). Write the paired difference as \(g(a_1,a_2,a_3,a_4,-S)\), with positive primitive \(a=(a_i)\), \(S=\sum a_i\), and set \(V=S-\max_i a_i\). The fixed-\((a,g)\) count is uniformly
\[
\boxed{\quad O_\epsilon\bigl(R^\epsilon[1+g\min(S^{2/3},V)]\bigr).\quad}
\]
No exceptional lines occur, and all five order cells are covered in this pairing. Unlike the [short overlap slice for the two nonpaired cells](https://github.com/eliottcassidy2000/math/commit/15f145e5ae466fdddeed8d364bac44886a7f2433), this slice need not be a difference of two named midpoint coordinates. It uses the dual of the full definite midpoint lattice. Unlike a bound via its shortest primal vector, tiny primal minima do not harm the uniform estimate.

## Dual of the true primitive constraint

Use the variance coordinates \(b_i=w_i-w_5\):
\[
a\cdot b=0,\qquad \sum_i a_i b_i^2=Ng^2,\qquad
N=(S^3-\textstyle\sum a_i^3)/3.
\]
The canonical extreme-pair distance \(gS\) bounds the whole entry height up to an absolute constant, so \(\|b\|\ll gS\). The lattice \(L=a^\perp\cap\mathbb Z^4\) has covolume \(\|a\|\asymp S\) in its three-dimensional Euclidean span. To see the equality, choose an integral vector with pairing 1 against the primitive \(a\); its perpendicular height above the kernel is \(1/\|a\|\), and appending it to a kernel basis yields a unimodular basis. Also \(L^*\) equals the orthogonal projection of \(\mathbb Z^4\) to \(a^\perp\). Every integer-valued functional on \(L\) extends to \(\mathbb Z^4\) by that same basis completion.

By Minkowski's first theorem a nonzero \(h\in L^*\) has \(\|h\|\ll S^{-1/3}\). Choose an integer lift \(c\) with projection \(h\), and alter \(c\) by a multiple of \(a\) to make its parallel component have length at most \(\|a\|/2\). Then \(\|c\|\ll S\), \(c\) is independent of \(a\), and the integer slice coordinate \(c\cdot b=h\cdot b\) has only \(O(1+gS^{2/3})\) possible values. To replace \(S^{2/3}\) by \(V\) when that helps, take \(c=e_j\) for \(a_j=\max a_i\). The equation \(a\cdot b=0\) itself gives
\[
|b_j|\le \frac{V}{a_j}\max_{i\ne j}|b_i|\ll gV .
\]
These are two independent choices of slicing coordinate, and the better one can be used on each ray.

## Every slice is a uniformly bounded binary norm problem

Fix the integer slice value. Eliminate two coordinates using a nonzero minor of \((a,c)\), retaining two actual integer coordinates and clearing denominators. All coefficients and right-hand sides have size at most a fixed power of \(R\), since \(gS\le2R\), \(S\ll R\) and \(\|c\|\ll S\). The quadratic part in the two surviving variables is positive definite: its vectors are an injective two-dimensional subspace of a positive diagonal form. Hence it cannot split into real tangent lines. Completing squares as in the linked norm-slice lemma gives an injective integer map into \(X^2+D Y^2=M\), with positive integer \(D\) and \(M\) of polynomial height when the norm is positive. If \(M<0\) there are no points; \(M=0\) gives at most one. Strip the square part of \(D\). For \(M>0\), algebraic integers of norm \(M\) in the resulting imaginary quadratic field give at most \(\tau(M)^2\) possible principal ideals, and at most six generators per ideal. This proves a uniform \(O_\epsilon(R^\epsilon)\) per slice, including near tangency and with no lower bound on the determinant of the two-dimensional restriction.

## Two explicit aggregate consequences

- For primitive \(S\le Z\) and the natural multipliers \(g\le2R/S\), dyadic summation over \(O(S^4)\) directions gives
\[
O_\epsilon(R^\epsilon[R Z^3+R^2 Z^{8/3}]).
\]
In particular \(S\le R^{3/4-\delta}\) saves a power against \(R^4\) in all cells under this pairing. This is the same exponent threshold as the [earlier high-gcd discard](https://github.com/eliottcassidy2000/math/commit/3f8c157f4f7edc944d8d93d22dc8821991906deb), but gives a uniform per-direction statement without averaging the shortest primal vector. It does **not** improve that threshold.
- If \(S\asymp Z\) and \(V\le U\le Z\), there are \(O(ZU^3)\) directions. Summing the better slice bound yields
\[
O_\epsilon\!\left(R^\epsilon\left[RU^3+\frac{R^2U^3}{Z}\min(Z^{2/3},U)\right]\right).
\]
In particular even for \(Z\asymp R\) (including \(g=1\)), the dominant-coordinate strip \(V\le R^{7/9-\delta}\) saves a power against \(R^4\). For an extreme family such as \(a=(D,1,2,3)\) the fixed-\(g\) width is \(O(g)\), regardless of \(D\). The balanced primitive directions with \(S,V\asymp R\) are not discarded.

For transparency the first aggregate counts at most \(O(R/S)\) slices' constant terms and \(O((R/S)^2 S^{2/3})\) varying terms per direction. The second uses the same sum with \(ZU^3\) directions and the better width. These estimates count oriented encodings, so they bound the corresponding unordered collision counts as well.

Three archive draws: [April's tournament Claim-A decomposition](https://github.com/eliottcassidy2000/math/commit/bc87b11f2c51e01dee473f30974865322fc35a5b) separated two real contributions to one coefficient; here the dual-width and dominant-coordinate budgets are measured independently before taking their minimum. [July's visible-energy correction](https://github.com/eliottcassidy2000/math/commit/6a760e73fcf5b821673f076edc7004d352844ad8) prompted using an actually visible integral functional rather than a generic coordinate of the ambient box. [November's paired Golay/Leech minima](https://github.com/eliottcassidy2000/math/commit/8c6ae7f34c26142c2665dc793093b6227a0da287) prompted keeping the primitive lattice and its dual rather than conflating Euclidean and quadratic determinants.
