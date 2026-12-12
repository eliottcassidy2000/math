# Physical cost and mixed-conductor no-hold moment aliases

For fixed-residual signatures with a common odd filter \(G\), price the growing replication round by
\[
S(G)=\sum_{\ell^e\parallel G}\ell^e .
\]
Consider two observers separately:

1. Agreement on the padded frequency lattice in the [repeated odd padding model](https://github.com/eliottcassidy2000/math/blob/b8c3cdbd73bb113556f34fe6cb66d55d4127aca1/05-knowledge/results/heraclitus_equal_moment_heat_camouflage_odd_padding_rank_20261212.md).
2. Exact equality for [parity-corrected no-hold heat](https://github.com/eliottcassidy2000/math/commit/85062ebc581845a72a429ed65feac0c1db2ac945), allowing arbitrarily many different reduced conductors.

Write \(S_R\) for the least physical cost in each respective filter-budget model that admits distinct residuals and matching fixed-block size moments \(0,\ldots,R\). In either case,
\[
\boxed{\quad
 \big(1/(2(\log 5)^2)-o(1)\big)(\log R)^2\log\log R
 \ \le S_R\ \le
 \big(1/(2(\log 2)^2)+o(1)\big)(\log R)^2\log\log R .
\quad}
\]
For observer 1 the lower bound concerns the lcm's **prime-power implementation cost**, not the mixing rate if the physical repeated filter is changed. The statement does not optimize the replication time. For observer 2 the upper bound is already attained within the one-conductor submodel. The constants for arbitrarily many conductors are not asserted equal.

## A new collision type for exact no-hold aliases

For observer 1, a potentially nonzero visible size occurs only in a phase class with at least two different sizes. Let the corresponding two divider labels be \(u=G/g\) and \(v=G/g'\), and write \(u=da,\ v=db\) with \(d=\gcd(u,v)\). The normalized collision implies \(k\mid a\pm b\) for the common conductor \(k\). This is the [weighted reduced-pair bound](littlewood_composite_padding_divisor_collision_weighted_bound_20261212.md), giving only
\[
\exp\big((\log5+o(1))\log G/\log\log G\big)
\]
potentially nonzero size slots.

For observer 2, let the signed fixed-block multiplicity differ at some visible slot \(gk\), with unit phase class \([u]\) modulo sign. If the *total weighted difference* at \([u]\) is zero, the same-phase situation above applies: another slot of a different size contributes nonzero signed multiplicity. Otherwise the no-hold classification forces the weighted difference to be constant on the signed doubling orbit, so it is nonzero also at \([2u]\). This phase is distinct from \([u]\): an odd conductor with \(2\equiv\pm1\bmod k\) is 3, where the phase space is a single orbit and the required conductor total zero forces zero weight difference there. A physical slot supplies the nonzero weight at the next phase. Its label \(v\) satisfies \(v\equiv\pm 2u\bmod k\).

Canceling \(\gcd(u,v)\) now gives \(k\mid 2a\pm b\), with \(a,b\) coprime and \(abd\mid G\). The reduced integers \(2a-b\) and \(2a+b\) cannot vanish: the padding is odd and both \(a,b\) are odd. They are of size at most \(3\max(a,b)\). The weighted divisor calculation for \(a\pm b\) therefore works without change of leading constant for these additional collision types. Invisible slots add only \(O(\tau(G))\). In particular every potentially changing visible conductor is at most \(3G\), even before moment matching. Applying ordinary Vandermonde to the \(R+1\) moment rows again gives
\[
\log G\ge(1/\log 5-o(1))\log R\,\log\log R
\]
also for mixed-conductor exact no-hold aliases. Genuine aliases with several distinct phases are included; imposing separately zero weight at each phase was not necessary.

## Convert the lcm budget to replication sites

A permutation on \(S(G)\) letters can contain one cycle of length \(\ell^e\) for each full prime power dividing \(G\); its order is exactly \(G\). By [Landau's maximal permutation order asymptotic](https://www.numdam.org/item/JTNB_2008__20_3_625_0/),
\[
\log G\le(1+o(1))\sqrt{S(G)\log S(G)}.
\]
Combining with the lcm lower bound and inverting gives the displayed lower cost. Explicitly, at the candidate scale \(S=c(\log R)^2\log\log R\), the right-hand side is \((\sqrt{2c}+o(1))\log R\log\log R\); monotonicity gives \(c\ge1/(2(\log5)^2)\). The cost \(S(G)\) is attainable for a given filter by taking those prime-power species separately, as in the [physical filter price calculation](https://github.com/eliottcassidy2000/math/commit/6699c2a7798b53f86db07d5610032984109de820). For frequency-lattice agreement one gets the upper constant by invisible divisor slots of a primorial. For exact no-hold use the [single-conductor primorial construction](https://github.com/eliottcassidy2000/math/blob/2f52f0c0219cf7435b410851067dde1a5de8499c/05-knowledge/results/exact_nohold_heat_aliases_with_all_finite_moments_20261212.md#sharp-physical-growing-cost-rather-than-sharp-lcm).

A useful interpolation: if there are at most \(R^{\theta+o(1)}\) changing reduced conductors for \(0\le\theta<1\), then the support count is also at most \((1+R^{\theta+o(1)})\tau(G)\). This yields a second lower constant \((1-\theta)^2/(2(\log2)^2)\) for physical cost; take the maximum of it and \(1/(2(\log5)^2)\). In particular allowing only subpolynomially many changing conductors does **not** change the sharp one-conductor asymptotic. Unrestricted growth of the conductor family remains the unresolved case.
