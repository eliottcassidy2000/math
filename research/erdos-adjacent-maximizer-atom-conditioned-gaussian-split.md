# The exact adjacent-block maximizing atom and its internal fluctuations

Use the [adjacent conversion maximum](https://github.com/eliottcassidy2000/math/blob/427e76110d2347e7722740b63d425aac198cd7d3/research/erdos-powerful-conversion-adjacent-block-extremal-deficit.md) and the [one-block exact atom](https://github.com/eliottcassidy2000/math/blob/c93563b2b5e064503b2d442899701609b2063c6c/research/erdos-growing-width-exact-maximizer-probability.md). For fixed m≥2 let R_i be the #367/#935 conversion on the ith of m consecutive disjoint length-k windows from one start. Put C_(k,m)=max ∏R_i. Under the uniform CRT start,
```
Pr(∏R_i = C_(k,m)) = exp(−(I_m+o(1)) k/log k),
I_m = m ∑_(j≥m) log(1+1/j)/j.
```
In particular I₂=2(I₁−log 2). Also, conditional on the exact maximum for m=2,
```
(log R₁−log R₂)/sqrt(k log k) ⇒ Normal(0, 3−2 log 2).
```
Thus within the event that the total is precisely maximal, the split fluctuates and retains both block names. It need not have either individual block at its own maximum. Both results transfer to starts in any interval of length H under k→∞ and k≤(1/2−ε)log H.

## Exact atom

CRT independence implies that the global maximum is attained precisely when each local sum of exponents is maximal. For p>k^(2/3), put a=floor(k/p), t={k/p}. As established in the adjacent maximum, the maximal possible exponent requires the maximal number of p-hits in the entire length-mk window. If a≥2 the exponent equals hits minus square hits; if a=1 only the blocks receiving the extra hit can contribute, with each extra hit worth two before square hits. In either case the maximum is attained on the maximizing p-class if no square occurs. The frequency of this p-class condition is r_p={mk/p} if p does not divide mk, and 1 otherwise. Each maximizing p-phase has at most ceil(mk/p) bad refinements modulo p². Therefore its probability is squeezed between
```
r_p (1−ceil(mk/p)/p) and r_p.
```
The squeeze is intentional: an inactive one-hit block can tolerate its own square. The total logarithmic error of all these factors is O_m(k^(1/3)+log k). Below k^(2/3) any local maximizing atom has probability ≥p^(−2); their aggregate logarithmic error is O(k^(2/3)).

The same uniform-integrability estimate as in the cited one-window proof applies with mk replacing k in the fractional part and with p restricted to p<k: on a dyadic interval P≤p<2P with P≥k^(2/3)/2, the condition 0<{mk/p}<v occupies O_m(k/P) intervals of length O_m(vP²/k). Brun–Titchmarsh for v≥k^(−1/12), and the integer count for smaller v, make the log tail uniformly negligible. Applying PNT to the bounded truncated function gives the integral ∫₀¹ −log{m/x}dx. Substitute u=m/x and integrate on each unit interval to obtain I_m. For fixed m increasing after the limit, I_m→1 by the convergent-series estimate log(1+1/j)/j=1/j²+O(j^(−3)).

## Conditional two-block CLT

Conditioning on the product maximum preserves independence of distinct prime addresses, because the event is a product of local maximum events. Swapping the two blocks via n↦−n−(2k−1) preserves every p² local measure and fixes the maximum event, so every local difference is centered even at small primes.

For p>k^(2/3), away from primes dividing 2k, when 0<t<1/2 the maximizing phase assigns the one extra hit to only one of the blocks. Any maximum must lose no square in a block that contributes; a square in an inactive one-hit block is harmless. The signed difference in local exponents is therefore ±w_a with w_a=1+1_{a=1}. By reflection the signs are fair. When t>1/2 both blocks receive the extra hit and the difference is zero. The local summand has weight log p. At primes dividing 2k the total variance contribution is O(log² k). At primes ≤k^(2/3), the ranges of the local exponents over all start residues have bounded lengths (each count changes by at most one), so their total variance is O(k^(2/3) log² k).

Consequently PNT gives the normalized limiting variance
```
Σ_(a≥1) (1+1_{a=1})² [1/a−1/(a+1/2)] = 3−2 log 2.
```
To evaluate it, the unweighted sum is 2−2log 2 by even/odd harmonic decomposition; the special a=1 weight adds three times 1/3. Truncate at finite a and bound the small-p remainder by O(k log k/a) using Chebyshev. A single summand is O(log k), which is negligible compared with sqrt(k log k); Lindeberg's theorem proves the claim. This is a *conditional* Gaussian law, not a replacement for the unconditional covariance law.

Finally the modulus W_k=∏_(p<k)p² satisfies log W_k=(2+o(1))k. The error O(W_k/H) of uniform residues in any interval of length H is exponentially smaller than the maximizing atom in the stated range. The same comparison transfers all conditional bounded tests.

Archive cues: [adjacent-window boundary coupling](https://github.com/eliottcassidy2000/math/blob/894a328b384e0edf53f2f0dcea543dfead382193/research/erdos-powerful-conversion-adjacent-windows-negative-gaussian-covariance.md) motivates retaining the signed block difference; [the all-hot integer-break record](https://github.com/eliottcassidy2000/math/blob/ac7d4da2d9c224bfd8b8edbff1c0ba46c9debf99/research/gauss-gilbreath-all-hot-one-parity-exact-integer-break.md) distinguishes a maximizing value from the shape of its fiber; [the higher-full remainder law](https://github.com/eliottcassidy2000/math/blob/d73455f21c7fbb35f7e405a24b9b65f16d80e7bf/research/erdos-higher-full-remainder-second-layer-tail.md) motivates checking that conditioning preserves the prime-bank product. Neither this atom nor the Gaussian split excludes the pointwise powerful-part outliers in the two Erdős problems.
