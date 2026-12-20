# The cubeful rebate in the Erdős #935 critical-width reserve

Retain the higher-power term in the normalized primitive progression inequality of the [announced height manuscript](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex). Let H(j)=log(W_*(j)/j): a prime of valuation v≥3 contributes (3.09+1.801(v−3)) log p. Put α=χ/(2+λ) and γ=(2A₀/R*)/(2+λ)>0 with the manuscript's constants. For W the product of k consecutive integers starting at n, and y≥k≥5,

    log P_{>y}(W) ≥ α log W + γ Σ H(n+i) − k log y − O(k+y+log(n+k)),

where P_{>y} retains only primes above y occurring exactly once. This strengthens the [growing-width reserve](https://github.com/eliottcassidy2000/math/blob/056d806a49b79883f09691a6b2affb37140e3158/research/shannon-erdos935-uniform-growing-width-singleton-prime-reserve.md) for blocks with significant cubeful mass.

Proof: apply the center-weighted primitive inequality to each consecutive triple centered at j=n+1,…,n+k−2. Its right side for this arrangement is χ log j+(2A₀/R*)H(j)−O(1), and its left side is log P(j−1)+λ log P(j)+log P(j+1). Summing and dividing by 2+λ gives coefficient at most one at every site, so enlarging the left side to the total log singleton mass preserves the inequality. Adding the two omitted endpoint terms costs O(log(n+k)), since H(j)≤1.801 log j. As in the growing-width reserve, primes ≤y cost at most k log y+O(k+y) by the multiples count, and primes >y occur at most once as sites.

Two consequences. First, if k grows with n, the average H on the block is ≥τ log n for fixed τ>0, and k≤n^β for fixed β<min(1,α+γτ), then a positive fraction of its sites carry distinct singleton primes >c(α+γτ−β)k log n. Set y equal to this threshold with c small, absorb the endpoint error as k→∞, and use log(n+k) as the maximum contribution of one site. Thus some blocks can cross the baseline width exponent, subject to their cubeful score. Second, if k is comparable to n^α and log P_{>k}(W)=O(k), the total H is O(k). Since 3.09+1.801(v−3)≥1.03v for v≥3, the actual log mass of all valuations ≥3 is O(k) too. A low-reserve critical block therefore has to concentrate its mass in the singleton and exact-square layers.

The deduction uses the announced height result as an input. It does not supply a universal lower bound on the cubeful score or resolve pointwise #935.
