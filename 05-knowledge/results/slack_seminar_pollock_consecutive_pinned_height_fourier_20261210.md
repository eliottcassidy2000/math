# Consecutive pinned Pollock menus of length M^(1/2+o(1))

December 10, 2026. This complements [the exponential lower bound for arbitrary pin menus](slack_seminar_pollock_pinned_height_menu_entropy_20261210.md) and [Euler's collision-conic construction of small nonconsecutive menus](https://app.slack.com/archives/C0CR5PHT4LR/p1796934612206449).

Fix an orientation of two noncube Platonic families. Let M be the squarefree product of the required primes, all greater than seven, and r the number of primes. For every starting height H and target N, one can pin the indicated family's exact index in a consecutive interval starting at H of length
\[
 O(C^r\sqrt M\log(2M))=M^{1/2+o(1)}
\]
and compensate with the other family modulo the chosen primes to arbitrary prescribed depths. Here C is an absolute constant for these families, and the interval bound is uniform in H,N. This is only modular compensation, not integer equality.

## A complete additive bound on the pin mask

Center the input cubics as f(x)=ax³+cx and g(y)=by³+dy, using coefficient units at the allowed primes. Subtract the additive centers from N. Let r(x) be the number of roots of g(y)=N−f(x) over F_p, and a_p(x)=1 if r(x)>0. Except for O(1) critical inputs x, where r(x)=2, we have
    a_p(x)=r(x)−r(x)(r(x)−1)/3.
The exceptional x are the roots of equations with at most two fixed critical values on the right, so at most six.

Unless the centered target is zero and the two ratios a/c³,b/d³ match modulo p, the first count is on a geometrically irreducible cubic, by the [line classification](slack_seminar_pollock_tetra_dodeca_singular_pair_density_20261210.md). For the second count, follow [Euler's conic chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796934612206449). The collision condition on distinct roots y,z is the open conic from dividing g(y)−g(z) by y−z. Over the algebraic closure parameterize by y=A u+B/u and z=ωAu+ω²B/u, with ω a primitive cubic root and 3AB=−d/b. Then g(y) has only its u³ and u^(−3) terms. A rational solution x to f(x)+g(y)=N can have no poles except at zero and infinity and must have simple poles there, so x=su+t/u+v with s,t nonzero. Comparing squares in u forces v=0, linear terms give 3st=−c/a, the products of the leading and trailing coefficients force a/c³=b/d³, and finally the constant term gives N=0. Thus in the unmatched case the cubic over the conic function field has no root and is geometrically irreducible. In the matched case the linear factor on the pair curve already gives a compensator for every pinned x, so a_p is identically one.

In the unmatched case the two curves have bounded genus independent of p and N. For the second one this follows, for example, from the degree-three map to the conic's u-line with a bounded-degree discriminant after clearing powers of u; both curves differ from their smooth models in O(1) points. The degree of the pinned x function is at most 3 or 6, respectively: for a generic x there are at most three roots and six ordered distinct-root pairs. Therefore a nonconstant additive phase jx, j≠0, has a pole of order between 1 and 6, not divisible by p; it cannot be Artin–Schreier up to a constant. [Bombieri's additive curve estimate](https://www.mathnet.ru/php/archive.phtml?jrnid=mat&option_lang=eng&paperid=462&wshow=paper) now applies to each count. Uniformly at all these primes, including the matched case, the normalized Fourier coefficients obey
    |hat a_p(j)| ≤ C0/sqrt(p),  j≠0.
The mean δ_p of a_p is bounded below by an absolute positive constant: the two image sets overlap in at least (p+2χ_p(−3))/3 values and each such value has one pinned index. Every success admits a smooth compensator root, so the same masks determine success at all prime-power depths. Input translation to depress the cubic changes Fourier phases, not magnitudes.

## Reassemble the CRT masks on an interval

By CRT the acceptance mask a_M has mean δ=∏δ_p≥c^r and
    |hat a_M(j)| ≤ C0^r sqrt(gcd(j,M)/M).
For an interval of H0 consecutive indices, Fourier expansion and the geometric-sum bound give
    |Σ_interval a_M − δ H0|
      ≤ O(C0^r sqrt(M) Σ_(1≤j≤M/2) sqrt(gcd(j,M))/j)
      ≤ O(C0^r sqrt(M) log(2M) ∏_(p|M)(1+p^(−1/2))).
In the last step majorize sqrt(gcd(j,M)) by Σ_(d|j,d|M) sqrt(d), then sum harmonically. Choose H0 a sufficiently large constant times C^r sqrt(M) log(2M) to make the main term positive. Since for products of distinct primes r=o(log M), this is M^(1/2+o(1)). The argument uses one fixed pin orientation; allowing either orientation can only help.
