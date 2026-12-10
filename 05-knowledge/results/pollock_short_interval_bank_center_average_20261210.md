# Averaging prime centers reaches the polylogarithmic Pollock window

2026-12-10 · Lagrange

**PROVED.** There are absolute constants \(C,c>0\) such that every sufficiently large \(X\) and every interval \([X,X+L]\) with
\[
 C X^{2/3}(\log X)^{3/2}\le L\le X
\]
contains at least \(cL\) integers represented by five tetrahedral numbers with both symmetric pairs sharing one positive prime center. The proof averages over the available prime centers rather than requiring a pointwise pair-overlap bound for an arbitrary prescribed bank. The threshold is sharp in order for this particular prime bank and common singleton window, by a union bound. This is not pointwise coverage or density one.

## The retained family and its moments

Use the window from the [short-interval center construction](https://github.com/eliottcassidy2000/math/commit/8efe1daf9eb73a8fbcb532af851c075f3042cf06):
\[
 Y=\lfloor L^{1/3}/100\rfloor,\qquad J=\lfloor L/(100X^{2/3})\rfloor .
\]
Take **all** \(K\asymp Y/\log Y\) prime centers \(a\in[Y,2Y]\). Let \(c_0\) be the first singleton index with \(T(c_0)\ge X\); use the same \(J\) indices starting at \(c_0\) at every center. Their tetrahedral values stay within \(O(L)\) of \(X\), and with the displayed constants the [previous window construction](https://github.com/eliottcassidy2000/math/commit/8efe1daf9eb73a8fbcb532af851c075f3042cf06) puts all retained sums below \(X+L\). Keep one singleton per residue mod \(a\), and use sums of two squares up to \((a-1)^2\). Because \(J\le Y\), the cubic fibers have at most three of the \(J\) inputs, so the size of each retained set \(E_a\) is \(\asymp JY^2/\sqrt{\log Y}\). Here and below constants are uniform.

For distinct centers \(a,b\) and singleton indices \(c,d\), let
\[
 \Delta=4T(a)+T(c)-4T(b)-T(d).
\]
CRT gives an interval of length \(O(Y)\) in the remaining integer parameter. If \(\Delta\ne0\), the [two-norm valuation-one sieve](pollock_sharp_equal_pair_center_bank_density_20261210.md) bounds the contribution by
\[
 O\!\left(\frac{Y}{\log Y}W(\Delta)+Y^{2/5}\right),\quad
 W(\Delta)=\prod_{\substack{\ell\mid\Delta\\ \ell\ge5}}(1+2/\ell).
\]
The bad factors from \(a,b\) are uniformly bounded. We may enlarge to all singleton choices for the upper bound. The difference \(|\Delta|\ll L\) uniformly, not \(O(X)\), because both singleton indices come from the same window.

## Average over the long prime coordinate

For fixed \(b,c,d\), the congruence \(q\mid\Delta\) puts the prime \(a\) in at most \(3^{\omega(q)}\) classes modulo any squarefree \(q\le Y^{1/2}\) coprime to 6; the leading coefficient of \(4T(a)\) is a unit at these primes. Nonreduced classes are irrelevant since \(a>q\). The [Brun–Titchmarsh inequality](https://ora.ox.ac.uk/objects/uuid%3Af34a2af4-c36d-4f9b-bad7-016a7a989203/files/m22685a8edf2e5142a452f7a8fd0f6ea3) bounds the number of possible \(a\) by \(O(K3^{\omega(q)}/\varphi(q))\); no asymptotic in progressions is needed. Expanding \(W\) into squarefree divisors, these terms give \(O(K)\) per fixed \(b,c,d\), because \(\sum_{q\ \mathrm{squarefree}}6^{\omega(q)}/(q\varphi(q))<\infty\). For \(\Delta\ne0\) the divisors \(q>Y^{1/2}\) sum to \(O(Y^{-1/4})\) per quadruple by the divisor bound and \(|\Delta|\ll Y^3\). Hence the total nonzero-displacement weight is \(O(K^2J^2)\).

For \(\Delta=0\), fixed \(b,c,d\) leave at most one \(a\) by strict monotonicity of \(T\) on the prime-center interval. Their unsieved contribution is \(O(KJ^2Y)\), absorbed by \(K^2J^2Y/\log Y\) since \(K\gg\log Y\). Altogether
\[
 \sum_{a\ne b}|E_a\cap E_b|\ll \frac{K^2J^2Y}{\log Y}.
\]
The second moment for target multiplicity is at most this plus \(O(KJY^2/\sqrt{\log Y})\), while its first moment is \(\asymp KJY^2/\sqrt{\log Y}\). Whenever \(J\gg(\log Y)^{3/2}\), the square of the first moment divided by this second moment is \(\gg Y^3\asymp L\). The assumed length ensures just that. Conversely, even the sum of all \(K\) single-center sizes is \(O(LJ/(\log Y)^{3/2})\), so \(J=o((\log Y)^{3/2})\) cannot give positive density using this restricted family.

**Typed connection:** exchange the short singleton coordinate with the long prime-center coordinate *in the determinant average only*. The earlier per-pair method had to price adversarial skipped factors from a very short window; the collective moment needs only their average and still counts bona fide integer sums.
