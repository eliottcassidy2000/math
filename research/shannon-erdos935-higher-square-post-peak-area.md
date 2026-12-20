# The post-peak area in the r-square layer

This combines [the one-square post-peak area law](https://github.com/eliottcassidy2000/abstract-structures/blob/5542baeb09112347202e2323c255475ffd1fd70d/abstract-concepts/erdos935-rare-square-post-peak-area-uniform.md) with [the higher square layers](https://github.com/eliottcassidy2000/math/blob/0d741fa753079e3bc7d26aca61ec6fe4a6b09a48/research/littlewood-erdos935-square-loss-rare-event-hierarchy.md). For uniform starts n in [X,2X), use B(n,k) for the large-square log mass. Let k_* be the first true maximizing width of B(n,k)/k over K≤k≤X and set

    T_K = K B(n,k_*)/(2 k_* log K),
    A_K = (K/(2 log K)) Σ_{k_*≤k≤X} B(n,k)/k².

Fix r≥1 and r−1<z≤r. Assume K→∞ and K≤X^(1/(2r+2)−δ) for fixed δ>0. Conditional on T_K≥z,

    (T_K, A_K/T_K) ⇒ (r/W, (U₁+⋯+Uᵣ)/r),

where the U_j are independent Uniform[0,1], independent of W. The law of W is the atom of weight one at 1 plus measure r dw/w on (1,r/z), normalized by 1+r log(r/z). In the two-square layer the area-to-peak ratio has triangular density 4x for 0<x<1/2 and 4(1−x) for 1/2<x<1, not a uniform density. The result includes z=r, where W is constant.

The initially overlapping marks expire at independent exponential times E_j after the peak on the log-width clock, and U_j=1−exp(−E_j). Thus the first expiry D=min E_j has distribution Exp(r). Given D=d, the limiting area-to-peak ratio is

    (1−exp(−d)) + (exp(−d)/r) Σ_{j=1}^{r−1} U′_j,

with fresh independent uniform variables. The ratio and first expiry need not be independent, even though both are independent of the peak.

## Control both the maximum and the full area on the r-event scale

Use the polylogarithmic prime cutoff A=(log K)^(r+2) and replace retained prime-power weights by square weights as in the higher-layer argument. The expected error in the normalized maximum is O(1/(K log K)+(1+log A)/(A log K)). For the full nonnegative normalized area, summed from K before any argmax is selected, the same bound holds: expected omitted B(n,k) is O(1/k+k/max(k,AK)) by counting the actual prime-power multiples. Multiply by K/(2 log K), sum against k^−2, and split at AK. Markov and the order (log K)^−r of the conditioning event make both errors negligible conditionally. For r>1 a raw fixed-cutoff first-moment estimate would not suffice.

The named-offset tuple count then leaves exactly r retained marks, having one common first width w. Threshold disagreements with the trimmed event are negligible conditionally by squeezing between z±ε, with ε smaller than z−(r−1) and tending to zero. The higher-layer coefficient is continuous at z=r as well (zero continuous width mass above w/K=1 there; the exactly-r squares at K already exceed r in the finite model). Under the limiting tuple law w/K→W, and prime-to-w ratios V_j have independent Pareto(1) tails. Before w, or after any of these marks expires, no more than r−1 of the retained marks contribute; normalized height is at most r−1+o(1). While all are present, the trimmed normalized height decreases inversely in width. The gap z−(r−1)>0, and the strict decrease for any fixed multiplicative displacement to the right of w, force the first **true** maximizing width to satisfy k_*/w→1 in conditional probability. This uses the maximal omission bound rather than selecting the approximate maximizer by definition.

Changing the lower bound of the trimmed area from k_* to w costs o(1): both are at scale K, their difference is o_P(K), and each summand after normalization is O(1/K) locally for the r retained square weights. The integral comparison Σ_{w≤k<p}1/k²=1/w−1/p+O(w^−2) then gives the normalized area tending to (1/W)Σ(1−1/V_j), with peak r/W. In the rare tuple law the V_j are independent of W, and 1−1/V_j are uniform. Finally log V_j are independent exponential times; conditional on the first minimum its remaining independent lifetimes are fresh exponentials by memorylessness. These are actual-start asymptotics under rare conditioning, not a pointwise #935 estimate.
