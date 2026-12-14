# Nearly full five ramps occur at the shifted-prime count in every dyadic cap interval

The [unequal-peak five-ramp construction](https://github.com/eliottcassidy2000/math/blob/4ea93a09a3989927b77c40228a6e35b727faeae2/research/gilbreath_five_ramps_unconditional_full_coefficient_shifted_primes_20261214.md) reaches the coefficient \(5/2\) in the limsup. Its prime parameter is \(P=2b-3\), with \(P+6\) five times a primitive sum of two squares in a fixed admissible progression. A global lower count does not imply the same count in every dyadic interval. Here is a localization of the half-dimensional proof that gives it directly.

**Result.** For every fixed \(\epsilon,\lambda>0\), each sufficiently large \([X,(1+\lambda)X]\) contains \(\gg_{\epsilon,\lambda}X/(\log X)^{3/2}\) caps in the displayed prime-parameter family that permit at least \((5/2-\epsilon)B\) cold comparisons. This is a count of admissible caps, not occurrences on consecutive primes.

## Keep the two-inert-prime error global but make it smaller

Fix the ramp congruences \(P\equiv\ell\bmod m\), so \((m,10)=(\ell,m)=(\ell+6,m)=1\). Use \(n=(P+6)/5\) and impose \(n\equiv1\bmod Q\), where Q is the fixed power of 2 in the Gaussian case of [Fuchs–Hsu–Rickards–Schindler–Stange](https://www.math.ucdavis.edu/~efuchs/PrimitiveShiftedPrimes.pdf), §2. Their table-admissible choice is d=1, residue 1. The prime progression modulo \(5Qm\) has invertible residue since \(5\cdot1-6=-1\); it combines by CRT with \(\ell\). Any further finite coprimality in their setup can be fixed once; in this application the primes dividing both the shift and the Gaussian discriminant are already covered by parity or the condition on m. Use their \(\mathcal M\) for this single admissible pair d,L and fix their auxiliary small cutoff Z, independent of the interval.

Take \(N\to\infty\) and fix \(0<\theta<1\). In their lower sieve on \(\mathcal M\), restrict the parameter primes to \(((1-\theta)N,N]\) *before* applying any weights. Keep the same level \(y=\sqrt N/(\text{fixed modulus}\cdot(\log N)^U)\) and threshold \(y^{1/s}\) with fixed \(1<s<4/3\). The level estimate in §3.4 is linear in the distribution main term: replace \(\pi(N;q,a)\) by \(\pi(N;q,a)-\pi((1-\theta)N;q,a)\) and replace \(\operatorname{Li}(N)\) by its corresponding difference. The sum of remainder absolute values is at most the sum of the two endpoint bounds; Bombieri–Vinogradov applies at both endpoints since \((1-\theta)N\) is a fixed positive fraction of N and U may be chosen large. All local factors are identical. Consequently the half-sieve inequality displayed in §3.5 gives the localized lower main term at least
\[
c_1\,\theta\sqrt{s-1}\,\frac{N}{(\log N)^{3/2}}(1+o(1))
\]
for \(s>1\) close to 1, with \(c_1>0\) depending on the fixed progression. The square-root factor follows from the integral over \([1,s]\) in that inequality, not from differencing lower estimates for two cumulative sieve counts.

An odd \(n\equiv1\bmod4\) has an even number of inert prime factors counted with multiplicity. After the sieve, either it has none or it has exactly two: four factors at least \(y^{1/s}\) exceed the size bound on n for the chosen s. For the latter possibility, simply apply their **unrestricted** upper bound, Lemma 3.4, all the way up to N, even though the lower count is localized. Its factor \(\sqrt{s-1}\log(2s-1)\) is \(O((s-1)^{3/2})\); every remaining coefficient is bounded as \(s\downarrow1\) with the progression fixed. The entire bad count on the long range is thus at most
\[
c_2(s-1)^{3/2}\frac{N}{(\log N)^{3/2}}(1+o(1)).
\]
Pick \(s-1>0\) sufficiently small in terms of \(\theta,c_1,c_2\). Even this larger error then fits inside half the localized lower main term. This is the step that prevents a long gap in the parameter caps.

No global squarefree pruning is needed in this Gaussian specialization. An odd n with only split prime factors is *already* primitively represented: for each rational prime q dividing n, put its entire exponent on one of the two conjugate Gaussian prime factors. Then the product \(x+iy\) cannot have both x,y divisible by q, because that would require both conjugate factors. Thus every retained parameter satisfies the exact primitive norm condition, including split prime powers.

## Transfer back to cap intervals

For a given \(\epsilon\), choose the fixed peak-ratio and terminal-ascent parameters of the unequal-peak proof first, and retain its fixed progression. For an interval \([X,(1+\lambda)X]\), choose a nonempty closed proportional subinterval of parameter primes whose translation by 3 lies inside it. The bound just proved applies to that subinterval and \(B=P+3\) is injective. No eligibility claim changes at the exceptional wheel P: the unused-root argument in the five-ramp construction still applies pointwise in P. The method uses fixed positive proportional length; it does not justify the same lower bound over intervals whose relative length shrinks with X, where the constants at the half-sieve threshold would need quantitative control.
