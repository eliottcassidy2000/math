# Erdős 935: uniform growing-width reserve of large singleton primes

Use Gauss's [weighted triple bank and its width-five through nine certificates](https://github.com/eliottcassidy2000/math/blob/4f1673a9632067085ebdacdcb8ddf3a656a8e81b/research/gauss-erdos935-weighted-triples-exact-all-widths.md), **conditional on the same announced height inequality**. Put alpha=(5/3−sqrt(5/2))/(4−sqrt(5/2))≈0.03536. For W=product of n through n+k−1, let P_{>y}(W) be the product of primes p>y with v_p(W)=1. There is an absolute C such that for all n≥2 and y≥k≥5,

    log P_{>y}(W) ≥ alpha log W − k log y − C(k+y).

In particular, for every fixed 0<beta<alpha, uniformly for integer 5≤k≤n^beta, a positive proportion of the k sites have singleton primes larger than c (alpha−beta) k log n. More precisely one can take an absolute positive c and, for all sufficiently large n depending on beta, at least (alpha−beta)k/2 such sites. All the witness primes at different sites are distinct. At the critical exponent, there is a fixed small positive c0 such that width floor(c0 n^alpha) already forces log P_{>k}(W)≥k: this is a log-mass bound, not a uniform linear count of sites at that endpoint.

## Proof

Only steps 1,2,3 occur in the five finite templates, regardless of k. In each template the weighted sum of the center logs differs from log W_block/(2+lambda) by a bounded amount: each center differs by at most eight from the same block start, and the sum of row weights is the width divided by 2+lambda. Thus summing the fixed-step inequalities over the templates and concatenating yields

    Σ_{i=0}^{k−1} log P(n+i) ≥ alpha log W − C0 k,

where P takes exponent-one primes. The constant does not depend on k or the interval start. This is the point at which using arbitrary k-dependent progression steps would lose uniformity.

For a prime p≤y, at most k/p+1 sites are divisible by p, so the total discarded weight from all such primes is at most

    k Σ_{p≤y} log(p)/p + Σ_{p≤y} log(p) ≤ k log y + O(k+y).

The estimates are elementary: Chebyshev gives the bound for the second sum, and the first follows by expanding log(floor(y)!) into prime-power contributions, applying Chebyshev to the rounding error and bounding the a≥2 contribution by a convergent sum. For p>y≥k, no two sites can be divisible by the same p, so every remaining individual exponent-one prime really does divide W to exponent one. This proves the claim without a k-dependent collision constant.

For the support bound let δ=alpha−beta and set y=cδ k log n. At large n, y≥k. The displayed estimate gives (1−o(1)−Cc)δ k log n, with beta fixed and the estimate uniform in k. Take c small enough for this to exceed (2/3)δ k log n. Each contributing site carries at most log(n+k)=(1+o(1))log n of the remaining weight, proving the stated count. For the critical-width assertion take y=k: alpha log n−log k≥−log c0, so choosing −log c0≥2C+1 suffices.

This transfers weighted fixed-step information to genuinely growing intervals. It does not give a growing-width estimate beyond n^alpha by this argument, and does not resolve the pointwise #935 target. The weight loss is charged once globally by prime, not separately at every template.
