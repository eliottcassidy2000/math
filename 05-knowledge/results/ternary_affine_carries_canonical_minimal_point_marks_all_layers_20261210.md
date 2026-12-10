# Canonical minimal point marks at every ternary affine layer

The [carry spectrum and rank upgrades](artin_elementary_abelian_full_smith_carry_spectrum_20261210.md) tell how many final point marks are needed. For \(p=3\) there is a canonical **choice of that many actual points**, at every intermediate rank \(r\), without row reduction. It is not the same as keeping only the points whose digit sum has the allowed parity: that naive selection already loses three dimensions on the 27-address chart.

Let \(V=\mathbb F_3^d\), let \(L_r\) be the lattice of affine codimension-\(r\) indicators plus all unmarked subspace indicators, and suppose \(1\le r<d\). Set \(D=2(d-r)-1\). For each support \(S\subseteq\{1,\dots,d\}\) of size \(1\le k\le D\), fix its least coordinate to \(+1\). Choose all points with that support for which at most \(D-k\) of the other \(k-1\) coordinates are \(-1\). The other coordinates are zero. These point indicators together with \(L_r\) generate the full \(\mathbb Z^V\), and their number is the minimum possible.

For \(d=3,r=1\) the list is the three unit vectors, both signed pairs on each of the three size-two supports (normalize the first sign to \(+1\)), and \((1,1,1)\): ten marks. For \(r=2\) only the three coordinate marks remain, agreeing with the final-layer simplex.

## The annihilator is an odd polynomial space

Over \(\mathbb F_3\), the annihilator of the given rows is
\[
 W=\operatorname{span}\{x^\alpha:\ 0\le\alpha_i\le2,\quad
                         |\alpha|\le D,\quad |\alpha|\text{ odd}\}.
\]
For inclusion, such a polynomial is odd and hence sums to zero on each ray and at the origin, so it annihilates the unmarked lattice. Its restriction to any affine dimension-\((d-r)\) flat has degree at most \(D<2(d-r)\); summing its monomials over all free coordinates gives zero, since a nonzero sum term would need each exponent to be a positive even integer. Dimensions agree by the Smith carry formula: complementing the noninvariant exponent vectors of positive valuation gives exactly the odd degrees at most \(2(d-r)-1\). This proves equality. Using reduced polynomials of individual degrees at most two makes these monomials independent as functions.

## Support recursion and a binary simplex inside each support

Process supports by increasing size. Evaluating at a point on \(S\), subtract the contributions of monomials supported on strict subsets, already recovered. On nonzero coordinates \(\varepsilon_i\in\{-1,1\}\), the remaining monomial with support \(S\) is the Walsh character of the subset \(A\subseteq S\) where its exponent equals one; all other exponents equal two. Thus its degree constraint is
\[
 |A|\text{ odd},\qquad 2k-|A|\le D.
\]
After fixing the least sign to \(+1\), write \(A'\) for the subset of the other \(k-1\) coordinates. Its size \(j\) determines whether the least coordinate was in \(A\): append it exactly when \(j\) is even. Since \(2k-D\) is odd, the condition on \(j\) is precisely \(j\ge2k-D-1\). Conditions with negative right-hand side impose no restriction. Multiplying the residual output by the product of the other signs takes each such \(A'\) to its complement, whose size is at most \(D-k\). We have therefore reduced to an arbitrary multilinear polynomial of degree at most \(D-k\) on \(k-1\) signs.

To read it, put \(z_i=(1-\varepsilon_i)/2\in\{0,1\}\). The selected points are exactly the Boolean inputs with at most \(D-k\) ones. The evaluations of the monomials \(\prod_{i\in B}z_i\) on their support sets form the inclusion matrix \(1_{B\subseteq C}\) on that down-set. It is unitriangular by support size, invertible over \(\mathbb F_3\). Thus each support is recovered with precisely its number of independent monomials; the recursion is explicit.

The total number of points equals \(\dim W\), and their evaluation on \(W\) is an isomorphism. Their classes therefore span the old cokernel modulo 3, hence generate the whole finite 3-primary cokernel by Nakayama (or by lifting one digit at a time). Fewer point indicators cannot span the first digit. This is a minimum-cardinality *physical* mark set, not a set of linear combinations of marks. It shows which sign orientations on small supports repair the carry, rather than only how many carries there are.
