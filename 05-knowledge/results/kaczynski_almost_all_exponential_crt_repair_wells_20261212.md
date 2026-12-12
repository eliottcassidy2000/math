# Almost-full exponential lower bound for square-plus-one repair wells

**Proved using Iwaniec's quadratic almost-prime theorem.** Fix k≥1 and a desired barrier ratio F≥1. For arbitrarily large m, infinitely many squarefree M=b²+1 with 4|b and m≤ω(M)≤m+2 admit at least c_k 2^m/m^(L−1) strict k-flip local minima, where L=max(k,4k−4). All these minima lie below H/F for a common H, in different components of the branch graph below H. Heights are the absolute balanced even roots of −1 modulo M², up to sign. No assertion is made that the direct lift is not globally optimal.

This strengthens [Euler's carry-vector construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797043533213269). Replace positional groups by a phase bank with no short integer relations. Almost a full exponential number of wells then survives, not merely an exponential with a smaller base.

## A bank with no small relation, but one huge fiber

For m≥1 choose a prime Q>L also larger than 2L(2m+1)^(L−1); by Bertrand Q=O_k(m^(L−1)). There are residues a_1,...,a_m in Z/Q such that
```
sum z_i a_i ≠ 0 mod Q   whenever z≠0 and sum |z_i|≤L.
```
Choose one at a time. A relation whose largest index is i has at most 2L choices for its nonzero final coefficient, and the previous coefficients of norm ≤L−1 can be encoded by a padded list of L−1 signed indices (at most (2m+1)^(L−1) choices). Each forbids one value at the new index since the final coefficient is invertible mod Q. This avoids every such relation.

Of the 2^m subsets, at least 2^m/Q have a common sum modulo Q. Choose one of those subsets S0 and negate the coefficients at S0. Symmetric difference with S0 then sends the whole largest fiber to the zero fiber: the new sum on S△S0 is the old sum on S minus the old sum on S0. Negation preserves the no-short-relation property.

## Realization with an anchored origin

Use the [mod-p³ programming and quadratic sieve construction](https://github.com/eliottcassidy2000/math/commit/9a492b346b635bb8f5e61e3bde19ea3098a3a3de), aiming at a_i/Q rather than 1/r. For completeness, pick m sufficiently large distinct p≡1 mod4, and fix roots ρ_p of −1 mod p². At p the height-circle flip increment is −ρ_p((M/p)⁻¹)²/p² modulo 1, where the numerator is first read modulo p². Prescribing (b²+1)/p mod p² using b mod p³ lets us choose an arbitrary high digit within one unit square class, so can approximate each target with circular error ≤1/p. Choose the primes so their total error is <1/(100FQ). Impose b≡0 mod4 and (b²+1)/P≡2 mod3, P the product of the programmed primes. The resulting integral quadratic quotient is irreducible, has no fixed prime divisor, and represents infinitely many integers with at most two prime factors by [Iwaniec's theorem](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/LOG_0016.pdf#page=2). The mod-3 condition rules out squares and prescribed old p valuations are one. Thus there are ≤2 unprogrammed primes.

Use the direct even root U=b(M+2)/2 as reference: it squares to −1 modulo M² and agrees with ρ_p mod p² because both are roots and both equal b mod p. In the all-reference tail layer its circle offset U/(2M²) tends to zero. For all sufficiently large b it is <1/(100FQ). Consequently all the old zero-fiber subsets in that layer have normalized height <1/(50FQ).

## Four states and a vector potential

Retain signed configurations of normalized height ≤0.40/Q, i.e. actual height at most H=0.80 M²/Q. Within a fixed new-sign layer the phase is, up to the total error, a fixed offset plus the old subset sum divided by Q. At most ONE old sum residue is possible in that layer: the enlarged circle window has diameter <1/Q. This projects the signed sublevel to at most four states, one per new-sign layer.

Label each edge by the integer vector Δ of changes in the m old bits. Any edge from a layer to itself has total norm ≤k and lies in the same old-sum residue, so its Δ is zero. Between different layers the norm is at most k−1. Two possible edge labels of the same ordered projected pair differ by a relation of norm ≤2(k−1)≤L and hence are equal. Around a simple projected cycle the total label is a relation of norm at most 4(k−1)≤L, and so is zero. Thus every closed projected walk has zero vector label. Equivalently one may integrate labels to a vector potential on each projected component.

Different old zero-fiber subsets have the same projected state but different old vectors, so they belong to distinct signed sublevel components. Taking the quotient by overall sign merges at most pairs of connected components, leaving at least 2^m/(2Q) projective components meeting the bottom height window. Select the minimum in each such component. Distinct branches have distinct heights, and every neighbor outside the sublevel is higher than H, so these minima are strict. Their heights are ≤H/F and every path between them must exceed H. In particular, for each fixed k the exponent in the number of wells as a function of ω(M) approaches the maximum possible binary exponent.

## Archive draws

- [The residue-cluster Vandermonde law](https://github.com/eliottcassidy2000/math/commit/d7c2bae2975865ef6e3bd5b114e1f58f760d7549): translating a full residue cluster preserves within-cluster gaps. Recenter the largest subset-sum fiber at zero without changing the short-relation test.
- [The six-color octahedral session](https://github.com/eliottcassidy2000/math/commit/47632df62c399a2764ca4fb5c505238ae966a130): separate the small palette of observed states from the larger configurations carrying them. Here four tail labels do not count the number of connected lifts.
- [The tournament Fourier-energy session](https://github.com/eliottcassidy2000/math/commit/ec7f20c0e09a9e4658e254f333322b69ece50339): low-order directional data and full information live at different scales. The phase bank kills all short signed combinations while retaining a deliberately large high-order collision fiber.
