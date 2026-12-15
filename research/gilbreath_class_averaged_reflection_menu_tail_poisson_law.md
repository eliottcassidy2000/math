# Sharp tail law for the class-averaged reflection menu

[Shannon's class-average theorem](https://github.com/eliottcassidy2000/math/blob/19640435dd3ad9fbb93591a21873b0df80a33d9c/research/gilbreath_class_averaged_reflection_menu_error_at_most_one_20261215.md) removes the wheel-size error from the mean. The large-prime portion has a full finite law once we condition on the actual small-wheel menu, not merely on its average.

Fix an interval of initial half-gaps [1,B]. Condition arbitrarily on the core residues at some small wheel primes, and let S⊂[1,B] be the surviving named gaps at those primes, n=|S|. Add any finite set P of wheel primes ℓ>2B, taking the core independently uniform among nonzero classes at each new ℓ. Put q_ℓ=2/(ℓ−1), ρ=∏_(ℓ∈P)(1−q_ℓ), and Y=the number of surviving gaps. Any fixed new prime eliminates at most one member of S, because the residues ±2g for g∈S are all distinct mod ℓ. Each particular member is eliminated with probability q_ℓ, independently across primes. This is an occupation process, not an independent thinning on individual gaps. It works for any menu with the same injectivity mod sign at the added primes.

## Exact distribution and an explicit Poisson error

For k distinct named gaps the joint survival probability is ∏_(ℓ∈P)(1−kq_ℓ). Hence
```
E (Y)_k = (n)_k Π(1−kq_ℓ)
E z^Y   = Σ_(0≤k≤n) [(n)_k Π(1−kq_ℓ)/k!] (z−1)^k .
```
In particular E Y=λ=nρ, and Var Y≤λ(1−ρ) by the negative pair covariance: 1−2q≤(1−q)^2 at every prime. The law remains the same for every actual conditioned menu of that size.

For n≥2 there is a uniform total-variation estimate
```
d_TV(Y, Pois(λ)) ≤ λ² e^(2λ) [1/n+4 Σ_(ℓ∈P) q_ℓ²].
```
To prove it, compare the power series at z=1. For k≤n, the no-collision ratio (n)_k/n^k is at least 1−binom(k,2)/n. Also 1−kq≤(1−q)^k, and their difference is at most binom(k,2)q² by the first two inclusion–exclusion bounds for k independent probability-q events. Since q≤1/n, the denominator (1−q)^k is at least 1/4. The product of all these ratios therefore loses at most binom(k,2)[1/n+4Σq²]. For k>n the factorial coefficient is zero and binom(k,2)/n≥1. Now expand (z−1)^k in the monomial basis: its coefficient ℓ¹ norm is 2^k. Summing the coefficient differences and dividing by two gives exactly the displayed bound. Also Σq²=O(1/B) uniformly over the tail wheel, by summing over all integers above 2B. Thus whenever n→∞ and λ remains bounded one gets a uniform conditional Poisson approximation; if λ→λ₀ the void probability tends to e^(−λ₀).

If the small box itself is random, this gives a *mixture* of Poisson laws conditional on the head menu size. It does not justify replacing that size by its mean. For example if λ is not concentrated, E e^(−λ) can differ from e^(−Eλ) by a constant. This is the same fixed-menu distinction that matters for rank probes: independent local residue coordinates are available under uniform CRT classes, not conditional on an actual predecessor prime. Nothing here gives a wall bound, a genuine prime predecessor distribution, or consecutive prime configurations.

Point of departure: [guarded zero-meeting menu](https://github.com/eliottcassidy2000/math/blob/dd9a440244f21f9ca843a024428b19d28c7ddd65/research/weil_gilbreath_actual_guarded_zero_meetings_primorial_menu_sieve_20261215.md). The short-interval average comes from a divisor mixture; the new conditioning uses the injective sign-pair address regime to control higher moments, which does not hold for smaller primes.

## Companion: exact local collision spikes for any translated pattern

For fixed shifts h_i, slide all g_i=g+h_i together. At an odd wheel prime ℓ, first merge duplicate shifts mod ℓ and let k_ℓ be the number left. Then the local factor after averaging the common unit core is exactly
```
w_ℓ(g) = 1−2k_ℓ/(ℓ−1)
       + (2/(ℓ−1)) [ #{i:g=−h_i} + #{i<j: 2g=−h_i−h_j} ].
```
Indeed set a_i=g+h_i in F_ℓ. The a_i are distinct. A zero entry removes both of its signed forbidden residues. Two nonzero entries identified up to sign can only be a_i=−a_j; they remove exactly two duplicates. At each g those pairs are a matching even when several distinct pairs have the same midpoint, so no inclusion–exclusion correction on triples is needed. For k_ℓ=2 this recovers the three-spike formula from the Slack discussion. For ℓ≤2k_ℓ, subtract the minimum spike count from all spike counts and add it to the constant. Then every coefficient is nonnegative, even in cases where the original constant is negative.

Expanding the local constants and spikes multiplies CRT residue indicators. On a length-B interval each nonconstant CRT class count differs from its mean by less than one. Thus the error is bounded by the product of the sums of local coefficients, minus the product of their constants (whose term is exact). For ℓ>2k_ℓ the local coefficient sum is precisely 1+k_ℓ(k_ℓ−1)/(ℓ−1), including multiplicities at coincident midpoints. This prices the number of actual collisions rather than multiplying by the size of the wheel. It is a separate joint slide bound, not needed for the sharp fixed-head tail law.

Finite check of the tail formula: with head menu {1,2,4}⊂[1,4] and added primes 11,13,17, the 1,920 unit classes have survivor histogram [48,624,1008,240] for 0,1,2,3 survivors; all four factorial moments agree exactly.
