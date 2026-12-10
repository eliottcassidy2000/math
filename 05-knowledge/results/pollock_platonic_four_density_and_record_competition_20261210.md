# Four for density one across the Platonic solid families

December 10, 2026. Extends the four-term [tetrahedral](pollock_four_tetrahedra_retained_difference_20261210.md) and [octahedral](pollock_octahedral_four_density_one_20261210.md) results to dodecahedral and icosahedral numbers. It also transfers the seminar's competing tetrahedral/icosahedral local records to actual weighted counts.

**Theorem.** For each of the dodecahedral and icosahedral number families, all but \(O_\epsilon(X^{59/60+\epsilon})\) positive integers up to \(X\) are sums of four positive terms of that family, all with odd indices, and one with index \(O(X^{4/15})\). The four noncube Platonic families thus satisfy simultaneous density-one four-term coverage. Together with [Davenport's result on four positive cubes](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5605-11511_2006_Article_BF02547752.pdf), the simultaneous density-one statement includes all five. This does not give a pointwise bound of four or resolve the Pollock conjectures.

## Odd branches and their local factors

The dodecahedral sequence satisfies \(D(n)=\binom{3n}{3}\), i.e. the tetrahedral sequence at index \(3n-2\). On positive odd indices \(n=2u+1\), its polynomial is
\[
 D(2u+1)=36u^3+36u^2+11u+1=\Theta(6u+2).
\]
At \(p\ge5\) the affine substitution has unit slope, so the pointwise local product, discriminant and weighted coefficient tail are the same as for tetrahedra. At \(2\) and \(3\) the nonlinear coefficients are divisible by the prime and the linear coefficient is a unit, giving a permutation at every power.

For icosahedral numbers \(I(n)=(5n^3-5n^2+2n)/2\), the odd branch is
\[
 I(2u+1)=20u^3+20u^2+7u+1
        =20(u+\tfrac13)^3+\tfrac13(u+\tfrac13)+\tfrac4{27}.
\]
At \(2\) and \(5\), again the linear coefficient is a unit and nonlinear coefficients are divisible by the prime. At \(3\) the two nonsingular classes \(u=0,1\) give values \(1,0\), so four terms cover every target mod three nonsingularly. The derivative has only simple stationary roots there, so the same primitive \(p^j\) square-root bound holds. Hence the factor at this fixed prime has a uniform positive lower bound and geometric conductor tails.

At \(p\ge7\), the cubic image and two nonsingular fourth values give the same local existence proof as for tetrahedra. The compactification is smooth at infinity. The affine critical values of the depressed cubic \(20w^3+w/3+4/27\) have \(w^2=-1/180\), and for a four-tuple their sum differs from \(16/27\) by \(2h w/9\), \(h\in\{-4,-2,0,2,4\}\). Thus the only bad primes in this range divide
\[
 (27N-16)\,[5(27N-16)^2+4]\,[5(27N-16)^2+16] .
\]
Away from these rails the smooth cubic-threefold estimate yields an \(O(p^{-3/2})\) prime error and no higher primitive conductors. At bad primes the stationary roots remain simple, giving \(O(p^{-j})\) for the fourfold grouped coefficient. These are precisely the inputs of the earlier weighted local-product proof, giving uniformly a positive lower bound of inverse polylog-log size and a \(Q^{-1/2+\delta}N^\epsilon\) absolute grouped tail.

## Analytic transfer

For either polynomial take \(P\asymp X^{1/3}\) with a suitable fixed coefficient and \(L=P^{4/5}\), smoothly supporting the three long variables near their equal-coordinate solutions and the fourth on the positive short scale. The nonzero Poisson modes, two nested completion scales, positive real factor and Weyl minor estimate work verbatim for every fixed cubic with this support. The retained difference argument uses only two algebraic facts: the first difference is divisible by its shift, and the second difference is \(hk\) times a linear function of the base point with nonzero leading coefficient whenever \(hk\ne0\). Thus the same fourth, eighth and mixed moments give the normalized saving \(P^{-1/20+\epsilon}\). Bessel and the pointwise local lower bounds give the stated exception exponent and the short fourth index. A finite union of exceptional sets is still density zero.

## Competition in actual counts

Define normalized weighted counts \(Z_T,Z_I\) by dividing each short-range ordered count by its own real factor, as in the [actual representation-record census](pollock_four_representation_record_census_20261210.md). Both are their respective local series up to \(o(1)\) off a set of \(O(X^{119/120+\epsilon})\) targets. The seminar's pairing law gives a large-prime factor \(1+2/p+O(p^{-3/2})\) on precisely the corresponding central rail, and \(1+O(p^{-3/2})\) otherwise: the tetrahedral rail is \(N=0\) and the icosahedral rail is \(27N=16\). For \(p\ge7\) these never hold together. In particular
\[
 \min(Z_T(N),Z_I(N))\ll\log\log X
\]
on the good analytic set: the product's log is bounded by a constant plus twice the reciprocal sum over primes dividing \(N(27N-16)\), and splitting at \(\log X\) gives the square-log product bound.

This order is attained simultaneously on \(X^{1-o(1)}\) actual targets in each dyadic interval. Take primes up to \(y=(\log X)^{1/2}\), excluding a fixed bank, and split their reciprocal sum into halves with discrepancy \(O(1)\). Prescribe \(N=0\) at the first bank and \(27N=16\) at the second, by CRT. The omitted finite-prime factors are uniformly positive and the summable errors do not affect order. The modulus is \(\exp(O(y))=X^{o(1)}\); after the much smaller analytic exception set is removed, both normalized counts are \(\gg\log y\asymp\log\log X\). Thus the competition between binary-compatible solid families is visible in actual representations, not just their local main terms.
