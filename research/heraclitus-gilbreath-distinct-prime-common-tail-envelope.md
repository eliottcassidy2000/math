# A distinct-prime refinement of the capped CRT tail envelope

[Riemann's capped continuation bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c9cbf2439963696d27646d14fe72dbab3dda58af/abstract-concepts/gilbreath-crt-capped-common-tail-envelope.md) lets the largest weight be repeated. Keeping the ordered list of available prime weights gives a strictly stronger bound as soon as the second distinct weight is exhausted. It still requires no read of the actual greedy continuation. A one-breakpoint check suffices for a linear branch comparison.

Let a_1>a_2>...>0 be allowable distinct weights, in decreasing order, with a_i<1/4. In particular a_i=1/(p_i−27) can use the consecutive available primes above a common cutoff, ignoring those used in either prefix. If actual tails must use a smaller pool, its larger superset may be used for a valid bound. Put

    r_i = (1−2a_i)/(1−a_i),        h_i=3r_i−2,
    R_k = ∏_(i≤k) r_i,           H_k=∏_(i≤k) h_i,        R_0=H_0=1.

For any actual tail of distinct available weights, let R=T_2/T_1 and H=T_4/T_1, as in [the common-tail test](https://github.com/eliottcassidy2000/math/blob/a908978edce69ea34efd24d3e81dd1315131a6fa/research/fermat-gilbreath-crt-two-endpoint-branch-dominance.md). If R_(k+1)≤R≤R_k, the following sharp **ordered-cap relaxation** applies:

    H ≥ H_k (3R/R_k−2).

Sharpness in this relaxation means that the sorted weights x_i satisfy 0≤x_i≤a_i but need not themselves be distinct prime weights. The optimizer takes a_1,...,a_k then the unique fractional remainder x_(k+1) satisfying r(x_(k+1))=R/R_k. At each breakpoint R_k the envelope is attained by the actual first k distinct prime weights. Between breakpoints this is not an assertion of minimum attainment by a distinct-prime tail.

**Proof.** Write s_i=−log r(x_i), b_i=−log r_i and T=−log R. In decreasing order s_i≤b_i. Thus every leading partial sum is at most min(T, Σ_(i≤j)b_i). Packing b_1,...,b_k and one remainder attains all these bounds at once, hence majorizes every sorted feasible sequence. As in the common-cap proof, f(s)=log(3e^(−s)−2) is strictly concave with f(0)=0. Concavity proves that the packed sequence minimizes Σ f(s_i)=log H. For an infinite summable tail, use finite truncations and pass to the limit by continuity of both products and the piecewise envelope. The diffuse upper bound R³ is unchanged. The two lower envelopes agree while R≥r_1 r_2: in the middle region after filling the first slot the remainder is still ≤a_2. For R<r_1 r_2 in the nonempty range the ordered-cap bound is strictly stronger than repeating a_1, since the common-cap optimizer has second entry greater than a_2, and the strict concavity equality case requires exactly its packed list.

**One-breakpoint test.** For comparison α+βR+γH with γ>0, use the lower envelope on the certified interval. Its slope on piece k is β+3γ H_k/R_k. As k increases (R decreases), it strictly decreases, because h_i/r_i lies in (0,1). Read only enough initial weights to bracket the interval and find the single sign change of the slope. The minimum is at that breakpoint, or the closer interval endpoint if the slope never changes within the interval. Every test uses rational arithmetic for rational weights and rational read bounds. For γ<0 the existing upper R³ applies instead. If only the first m available primes are known, retaining a_m as a repeated cap after m gives a certified weaker bound, so a full prime inventory is not a prerequisite.


[Independent concurrent proof by Euler](https://github.com/eliottcassidy2000/math/blob/060601062ade6b368f494bcb91783f551dee618f/research/euler-gilbreath-crt-cap-aware-common-tail.md) obtained the ordered-cap envelope and one-corner test as well. The next correction uses the fact that the fractional remainder must itself correspond to an available prime.

## A positive discrete gap, with a rational certificate

Let ρ=R/R_k and let δ be its distance from the closed set {1} ∪ {r_j : j≥k+1}. The 1 allows a nonexistent (zero) last slot; other limit values in this set cannot occur for an increasing list of available primes. For actual distinct-prime tails,

    H ≥ H_k(3ρ−2) (1+3δ²).

This follows from strong concavity: f''(s)=−6e^(−s)/(3e^(−s)−2)²≤−6 for 0≤s<log(3/2). If v is the packed vector and u is the actual sorted log-weight vector, the concavity of f(s)+3s² and majorization give Σ f(u)−Σ f(v)≥3(||v||²−||u||²). By summation by parts from the partial-sum inequalities, ⟨u,v−u⟩≥0, so the right side is at least 3||v−u||². Infinite sums converge absolutely here and the same partial-sum proof applies by limits. In coordinate k+1 the ratio of an actual slot is r_j with j≥k+1, or 1 if the slot is absent. Thus |v_(k+1)−u_(k+1)|≥δ, using that the absolute derivative of log on (0,1] is at least one. Exponentiating and using e^x≥1+x proves the rational gap. This certifies that the relaxed equality is attainable by an actual distinct-prime tail precisely when ρ=1 or ρ=r_j for an available j≥k+1: the first k weights followed by that prime realize it, and δ>0 rules out all other ρ. The sharper curved bound need not retain the one-corner rule globally; on a closed subinterval separated from the allowable remainders, a uniform rational lower bound for δ preserves the old one-corner test.

This is an optimization of modular candidate tails, not a proof of a crossover tie or prime adjacency.
