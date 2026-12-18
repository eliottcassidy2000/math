# The integer two-radix triangle does not need a near-uniform histogram

The [averaged fixed-histogram power-range theorem](https://github.com/eliottcassidy2000/math/blob/a7bbf47742296f2d4b162e3df19dc5c9159fc578/research/hardy-littlewood-fixed-digit-histogram-near-linear-log-crt-range.md) gave the full weighted integer triangle for near-uniform histograms. The near-uniform assumption can be removed: it is enough to have a fixed positive proportion of 0 digits and of 1 digits. The key is to keep the *reduced denominator* of a slow Fourier mode. A bad full product is sparse as a product; a bad factor is sparse as a prime, and its other radix can be summed out deterministically.

Fix base b, δ>0 and a fixed wheel W coprime to b(b−1), with twin-survival fraction δ_W. Uniformly permute a specified k-digit histogram with at least δk copies each of 0 and 1 and append any fixed suffix of length O(k). For sufficiently small constant γ>0 use ordered distinct prime radices u,v>exp(sqrt(k)), uv≤exp(γk), excluding the prime divisors of Wb(b−1). Then
```
Σ_(u,v) (log u)(log v) Pr[the W wheel passes, u|N+1, v|N+3]
  = δ_W (γ²/2) k² + O(k^(3/2)).
```
The constants can depend on b,δ,W and the bound on suffix length. Neither prime indicator on N or N+2 is present.

## Anti-concentration uses a short block, not the mass of the whole histogram

For any modulus d coprime to b with 1≪d≤exp(γk), take ℓ=ceil(log_b d) variable positions at the bottom of the permuted block. Expose the remaining positions. Unconditionally the number of 0 or 1 labels in this short block is hypergeometric with mean at least δℓ; the probability of having fewer than δℓ/2 of either is O(exp(−cδℓ)), by the sampling-without-replacement Chernoff bound. On the other outcomes the conditional short-block histogram has at least exp(c'δℓ) distinct arrangements (already permuting only its 0/1 positions suffices). The length-b^ℓ interval contains at most b+1 representatives of a named residue; the attached fixed suffix multiplies the block value by a unit mod d. Therefore the probability of any named d-residue is O(d^(−κ)) for some κ>0 depending only on the base and δ. This bound, unlike conditioning the whole cube by a multinomial probability, costs only an exponent of d and is uniform over every abundant histogram.

## Denominator-level deletion

Use the same adjacent-swap contraction and sparse carry code as in the [averaged theorem](https://github.com/eliottcassidy2000/math/blob/a7bbf47742296f2d4b162e3df19dc5c9159fc578/research/hardy-littlewood-fixed-digit-histogram-near-linear-log-crt-range.md). Write the expanding base as B=b². For d∈[D,2D) call a denominator exceptional if any nonzero reduced frequency of denominator d has at most τ log D active swaps in its first L=ceil(2 log_B(2D))+2 iterates. The carry-code count across all rationals in the shell bounds the number of such denominators by O(D^η) for **any** desired η>0 if τ>0 is small enough: a word is injective by Farey separation, and the sum of counts with s≤τ log D is bounded by exp(O(τ log(1/τ) log D)). Denominators bounded in terms of W can be omitted from this definition and handled by the ordinary fixed-modulus bound.

Every relevant Fourier mode mod Wuv has reduced denominator d dividing Wuv. Apart from d|W, its denominator is d₀u, d₀v, or d₀uv with d₀|W. For a nonexceptional denominator, the full string of Θ(k) available swap positions has Ω(τ k) active swaps: every length-L block begins at a reduced frequency of the same denominator. Use γ small enough that L uses at most a fixed fraction of the total string, and that summing over at most Wuv frequencies still leaves an exponentially small relative error. Thus a product is good whenever none of its three denominator types is exceptional.

Choose η<κ/2. On a dyadic shell U≤u<2U, the exceptional denominators of the form d₀u produce O(U^η) primes (all d₀ form a fixed list). To delete such a bad first radix, first sum the other logarithmic mark weight pointwise:
```
Σ_(v prime, v|N+3) log v ≤ log(N+3)=O(k).
```
Now apply the one-root anti-concentration at u, ignoring the wheel. This gives total cost O(k² U^(η−κ)) in that shell, no matter how many other radices could pair with u. Reverse the roles for bad second radices. For genuinely bad product denominators d₀uv in [D,2D), there are O(D^η) ordered pairs by unique factorization (up to the fixed d₀ list); the two named marks specify a single residue modulo uv. Anti-concentration there gives O(k² D^(η−κ)). All sums are stretched-exponentially small because even the individual radices exceed exp(sqrt(k)). These are bounds on the *actual integer histogram mass* removed, not just its expected CRT main term.

The model main term removed is also negligible, either by the same estimates with 1/u or 1/(uv), or by summing the CRT factors. On the good bank the relative CRT theorem gives δ_W/(uv) uniformly, with exponential relative error. Summing log p/p=log x+O(1) twice gives the triangular area (γk−2sqrt(k))²/2 + O(k). This proves the formula above.

The denominator split is essential here. Counting all full moduli that contain a bad smaller factor and then multiplying by the whole-histogram conditioning cost does not give the stated uniformity. This still does not supply cancellation in the prime-weighted pool or the Hardy–Littlewood deficit bound.
