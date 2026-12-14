# A growing even moment for the sharp center-two square-sum star

Write z_r=log log r. The least height H(r) for an induced subdivided r-star with center 2 obeys, for an absolute c>0 and all sufficiently large r,
```
16r²/9 − O(r) ≤ H(r) ≤ 16r²/9 + O(r² exp(−c z_r log log z_r)).
```
Thus the relative upper error is smaller than every fixed negative power of log r. This strengthens [Euler's all-fixed-moments result](https://github.com/eliottcassidy2000/math/blob/25d7d100bd0946504132b8bc05f2168a2bf16be5/research/square_sum_center_two_fourth_moment_rate_20261214.md) by taking the moment order proportional to log log r, with all constants tracked. It uses the same [sharp geometric labeling and mod-16 joins](https://github.com/eliottcassidy2000/math/blob/ea90b44964f5357d20b2ae6ea984e641c7689211/research/square_sum_center_two_subdivided_star_sharp_16_over_9_erdos_20261214.md), so no claim about general graphs is implied.

## Parameters and notation

For large M put z=floor(log log M), let k be the largest even integer ≤z/100, and set
```
L = exp(z log z),   Q = exp(log M/(1000 k z)),   Z = 2LQ.
```
Pre-sieve with W=16 times the product of the odd primes ≤z, as in the sharp construction. In each admissible target class t mod W take the corresponding reduced prime gap class mod W in [Q,2Q]. Call its size n. Uniformly, n is asymptotic to Q/(φ(W) log Q), by [Siegel–Walfisz in Green, Proposition 4.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf); indeed W=(log M)^O(1)=(log Q)^O(1). Keep t in [M/L,M]. Each passing gap avoids all odd primes in (z,Z] and has the assigned mod-16 leaf residue; Q>L, so the original no-stray-contact proof applies. The full independent CRT mean for a passing indicator I_q is E=∏_{z<ℓ≤Z}(1−1/ℓ)≫1/log Z.

For an ordered tuple of k distinct q_i, define B_i at prime ℓ as the indicator of its forbidden class and C_ℓ(S) as the local mean of ∏_{i∈S}(1/ℓ−B_i)/(1−1/ℓ). Nonempty singleton coefficients vanish. As in the fixed-order proof, the global normalized centered tuple moment expands as the sum of ∏_ℓ C_ℓ(S_ℓ) over choices whose union covers all k indices. In particular the total mark size is at least k.

## Uniform small-product sum

Expand each C_ℓ(S) in subsets A⊆S, with s=|S|. A term with A empty has magnitude at most 2^s ℓ^(-s). For A nonempty its magnitude is at most 2^s ℓ^(-s+|A|−1), and it vanishes unless the q_i indexed by A are all congruent mod ℓ. For a selection of primes of product d≤Q^(1/4), expose q_1,…,q_k in order. At an active prime every nonfirst member of A is constrained to equal the first. For each q_i the combined modulus is W times a divisor of d, which is ≤Q^(1/3) eventually. If a constrained class is not reduced then no menu prime satisfies it. Otherwise [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) and the uniform estimate for n cost at most C n/φ(d_i) possibilities at the i-th exposure, where C is absolute. Bounding distinct tuples by unrestricted tuples only in this upper estimate, the overall normalizing cost is therefore C^k, not C raised to the number of residue coincidences. The required coincidences cost ∏_ℓ (ℓ−1)^(-max(0,|A_ℓ|−1)). Combined with the coefficient and summing A yields the average majorant C^k∏_ℓ 8^{s_ℓ}/ℓ^{s_ℓ}.

Use a size weight u=√(log z). Drop the constraint on d after replacing each term by its majorant; any term still counted as covering k indices has weight u to at least the k, so its unweighted sum is bounded by
```
C^k u^(-k) ∏_{ℓ>z} [1 + Σ_{s=2}^k binom(k,s)(8u/ℓ)^s].
```
Put x=8ku/ℓ. For x≤1 the binomial tail is bounded by exp(x)−1−x=O(x²). For x≥1 the logarithm of the local factor is at most x≤x². Thus at all ℓ the logarithm is O((ku/ℓ)^2), independently of k or u. The prime-square reciprocal tail is O(1/(z log z)), so the product contributes exp(O(k²/z))=exp(O(k)). Multiplying by u^(-k) gives exp(−(k/2) log log z+O(k)).

## Uniform large-product tail

For a fixed tuple with distinct entries let Δ be the nonzero product of all their differences (absolute value ≤Q^(k(k−1)/2)). At primes not dividing Δ, coincidences with |A|≥2 vanish, so Σ_{|S|≥2}|C_ℓ(S)|≪k²/ℓ² (here k≤z/100 and ℓ>z). At primes dividing Δ the elementary bound from the subset expansion is Σ|C_ℓ(S)|≤5^k/ℓ. Multiply each term of prime product d by d^(1/4) and divide by Q^(1/16) to bound the sum for d>Q^(1/4). The logarithm of the resulting Euler product is at most
```
O(k²) + 5^k Σ_{ℓ|Δ} ℓ^(−3/4)
   ≪ k² + 5^k(1+k²)(log Q)^(1/4) = o(log Q).
```
Indeed use all integers up to log Q for the small-prime part of the sum and at most O(k² log Q) prime factors for the remaining part. The last equality follows from k≤z/100 and log log Q=z−O(log z), so 5^k≤(log Q)^(1/4) eventually. The tail is Q^(−1/16+o(1)). Repeated gaps contribute at most k²/(nE^k) by the crude bound of 1 per unnormalized centered product. Both these errors are negligible. Thus the normalized even CRT moment is at most exp(−c z log log z).

## Transfer to the physical interval

For any product of at most k named indicators the number of forbidden classes at one prime is at most k. The sum of the CRT rejection probabilities is at most 2kz eventually, by the prime reciprocal sum. Take consecutive Bonferroni orders around T=100kz. The model error is bounded by (2e/100)^(T+O(1)); every squarefree modulus used is at most Z^(T+1)≤M^(1/4) eventually. For their residue-count remainders use k^ω(d)≤τ_k(d) and
```
Σ_{d≤D} τ_k(d) ≤ D(1+log D)^(k−1),
```
which follows by choosing the first k−1 factors and bounding the count of the last by D divided by their product. Thus, after dividing by the interval size comparable to M/W, the total count error is M^(−3/4+o(1)). Expanding the centered moment and normalizing multiplies these absolute errors by at most 2^k E^(−k), whose logarithm is O(kz). Both model and count errors are negligible compared to exp(−c z log log z); for the model error the exponent from (2e/100)^(100kz) exceeds the normalization loss by a fixed large margin, since E≫1/log Z. All estimates are uniform in the pre-sieved class.

On failure, the passing gap count is zero, so its normalized even deviation is 1. The fraction of failures is therefore O(exp(−c z log log z)) in the physical window. The bottom interval costs only M/L. The original port test keeps three quarters of root indices, and every surviving leaf is O(MQ+Q²)=o(M²); hence there are (3/4)M−O(M exp(−c z log log z)) induced arms. Taking M=4r/3+O(r exp(−c z_r log log z_r)) and dropping excess arms proves the upper bound. The exact port matching supplies the lower bound.
