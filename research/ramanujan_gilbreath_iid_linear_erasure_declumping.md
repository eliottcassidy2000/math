# Linear IID erasures: the correct anchor is a no-return window marker

This closes the [linear-budget counterexample](https://github.com/eliottcassidy2000/math/commit/a21f155aa591eb0339e7db6e2d6a80cfefa1bc5c) in the IID setting. Let the input be IID Bernoulli(p). A length-k window is deficient at count ≤e_k with e_k/k→α∈(0,p); let U_i denote deficiency at start i. Along L=L(k) consecutive starts assume L P(U_i)→μ∈(0,∞). The relevant cluster consists of local returns to deficiency, not just consecutive deficient windows. This is an IID scan-statistics calculation in the style of [Fang and Siegmund](https://arxiv.org/abs/1403.4692), not a statement about prime gaps.

Put u=p(1−α), d=(1−p)α, h=1−u−d, and r=d/u. Start a lazy walk W at 0 with increments +1,−1,0 of probabilities u,d,h. The exact marked limit is:
* Clusters arrive as Poisson with mean μθ, where θ=u(1−r)^2=(p−α)^2/[p(1−α)].
* The unanchored count has compound-Poisson marks G=Σ_(j≥0) 1{W_j≤0}. Marks are independent across clusters.
* The old predecessor-1 anchor count has marks H=1+Σ_(j≥1) 1{O_j=1 and W_j≤0}, where W increments are I_j−O_j with independent I_j~Bernoulli(p) and O_j~Bernoulli(α).

In particular survival tends to exp(−μθ), not exp(−μp). At p=1/2, α=1/4, θ=1/6: a clump has mean six deficient windows and mean three old anchors. These are not geometrically distributed sizes in general. For G, P(G=1)=u−d and P(G=2)=(h+d)(u−d). To have exactly two visits one can hold at 0 initially, or first escape above 0 and return once; a first jump to −1 necessarily entails another visit at 0 before final escape. These two probabilities are not those of a geometric law when d>0.

## Local limit and an exponential joint bound

Conditional on U_i, the slack e_k−N of the window count converges to the geometric law with probabilities (1−r)r^s, s≥0. The successive downward binomial mass ratios converge to r and are uniformly bounded below one. Conditional on any fixed slack, the first and last finitely many sites inside the window converge jointly to independent Bernoulli(α) bits by sampling without replacement. The exterior bits are unconditioned IID Bernoulli(p). Thus the local forward and backward count changes converge to independent copies of the walk, independent also of the slack.

Uniformly for 1≤j≤k,
```
P(U_(i+j) | U_i) ≤ C β^j     for some β<1.
```
Indeed condition on window count N. The number M of marked departing sites in j draws has E(exp(tM)|N)≤(1+(N/k)(exp(t)−1))^j for t>0, by expanding the product and using the sampling-without-replacement joint one probabilities. The entering count is independent Binomial(j,p). Multiply their moment factors and the bounded exponential moment of slack under U_i. For t small enough the product per site is <1 uniformly, since α<p. The same bound holds backward. For j≥k the two unsupplemented windows are independent.

## Declump and retain the full cluster mark

Take b_k=ceil(log k) and declare a root at U_i only if none of U_(i−1),…,U_(i−b_k) occurs. Conditional on U_i, restricting the no-return check to a fixed number of backward steps has error bounded by a geometric tail via the preceding estimate. In the local limit all previous windows can be nondeficient only with zero slack, first backward increment +1, and no return to zero from 1. The corresponding probabilities are 1−r, u, and 1−r. This proves the root rate θ. The backward test does not otherwise condition the limiting forward walk: the two walks are independent given slack, and roots force slack zero. The first backward increment also forces the preceding exterior bit to 1, so the root itself contributes one old anchor. At later local times t≥1 the predecessor is exactly the departing O_t bit, giving H.

Root supports have range k+O(b_k). Roots at distance at most b_k are incompatible. For distances b_k<j≤k, the expected overlapping root-pair sum is O(L P(U_i) β^b_k)=o(1), using the same U-bound; for k<j≤k+O(b_k) use independence of the underlying U windows and the bound O(L b_k P(U_i)^2). The product-of-marginals sum is O(L k P(U_i)^2)=o(1) by the binomial large-deviation bound. A dependency-graph [Poisson approximation](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf) now gives the root law. For marks, first keep only a fixed finite forward truncation and independently thin roots according to each possible mark pair. This changes supports by a bounded amount and the same bounds prove the joint marked Poisson limit. The geometric conditional tail controls the error of dropping later marks through b_k, first as k→∞ then as the fixed truncation grows.

Finally, every deficient start belongs to the first root before it along the chain of successive deficient starts with gaps ≤b_k. With probability tending to one no chain has diameter >b_k: otherwise it contains a pair at distance between b_k+1 and 2b_k, whose expected count is O(L P(U_i) β^b_k). Boundary exceptions cost O(b_k P(U_i)). Thus the marked roots count every deficiency and every predecessor-1 anchor correctly in the limit.

For the mean of G, the expected visits to zero are 1/(u−d); reaching −j from zero has probability r^j. Summing gives 1/θ. For H, the expected visits at state 1 are also 1/(u−d) since the upward-drift walk hits 1 almost surely. The mark mean is therefore 1+α/θ+d/(u−d)=p/θ. Both means agree with the unconditioned finite-window intensities. As α tends down to zero, θ tends to p and the walk has no downward jumps, recovering the geometric clean-limit marks.
