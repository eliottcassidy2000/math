# The shared penultimate likelihood band also cancels

Read the [marked CRT middle band](https://github.com/eliottcassidy2000/math/commit/2d78024aba4c94b08f505350407ba9791acee98e), [centered terminal extension](https://github.com/eliottcassidy2000/abstract-structures/commit/7b4404d67b6099094e75baffbefabf8b7a9cad96), and [above-linear non-Artin bound](https://github.com/eliottcassidy2000/abstract-structures/commit/1949da246652c348da60bcbb03657f888da7e42f). The missing estimate is for the shared penultimate mark between square-root and linear scales. It is a character sum, not an independence assumption.

**Result.** For uniformly sampled fully wheel-admissible two-tail shapes, the sum of non-Artin log relative likelihoods from (log k)^4 through k tends to zero in L², unconditionally using the stated unconditional shape lower bound. Under the Hooley hypothesis of the above-linear note, the entire sum above (log k)^4 tends to zero in probability. The latter assembles the below-linear L² result with the existing conditional L¹ estimate above k. The low wheel under full conditioning is not addressed.

## Penultimate mark as a shifted multiplicative subgroup

For p≤k, the old prefix occupies S_p=−<2> modulo p. At a non-Artin prime, there are m_p≥(p+1)/2 missing residues. Write μ_p(U) for the mean of log R_p(U,V) over uniform V mod p. This is a two-valued function of U, depending only on whether the first mark hits S_p. Its two values differ by O(1/p) because all factors lie within O(1/p) of one. Subtract its uniform U mean, which is O(1/p²). The centered function is a coefficient O(1/p) times
```
1[8u−4 belongs to S_p] − |S_p|/p .
```
Its complete additive Fourier sums at nonzero frequencies are O(p^(−1/2)), and the zero-frequency sum is zero. Indeed express the subgroup indicator on units as the average of the multiplicative characters trivial on <2>. Each nonprincipal complete additive Gauss sum has modulus sqrt(p) (square it, change variables to the quotient of the two nonzero arguments, and use additive orthogonality); the principal one has modulus 1 at a nonzero frequency. The affine shift and unit rescaling affect only the phase or the frequency.

For distinct p,q the unnormalized Fourier transform of the centered product modulo pq is the product of the corresponding transforms by CRT. Thus every coefficient is O(1/sqrt(pq)), with its mean zero. Complete a consecutive u interval by additive Fourier expansion: the sum of the absolute geometric-series weights is O(pq log(2pq)), and division by pq gives an incomplete product sum O(log(2pq)/sqrt(pq)). Uniformly averaging with the actual slice weights k+u(u+1) costs O(1/k) times the same bound by partial summation.

Consequently the mean square of the centered penultimate sum over W<p≤T is
```
O(1/W + (log k)/k · (sum_{p≤T} p^(-1/2))²)
 = O(1/W + T log k/k).
```
The diagonal uses |μ_p−mean|≪1/p. This bound uses all shapes before filtering, then restricts to admissible shapes by dividing by their proportion ≫1/(log k)^2. At W=(log k)^4 and T=k/(log k)^8 it tends to zero. The omitted constant means themselves sum to O(1/W).

## Assemble the bands

At that same T, the terminal CRT proof works without a fixed power-saving separation: on the slices u≥k/(log k)^2 its cross term is O(T²(log k)^4/k²), and its earlier treatment of the small-u slices is unchanged. For T<p≤k the uniform bound |log R_p|≪1/p is enough; by the elementary prime upper bound the entire reciprocal-prime mass there is O(log log k/log k). This is a pointwise bound, so no cost is incurred on conditioning. Add the two responses and this short end band. Above k apply the separate conditional result from the above-linear note if Hooley is assumed.

Nothing here substitutes an infinite wheel for the actual cutoff, proves the fixed-low-wheel law after full Artin conditioning, or proves that any of these patterns occur on consecutive primes.
