# Two rare tournament shores: growing marked interface law

This extends the [fixed rare two-tail theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/63cf9a226501094697d3bd76f66c3fd339f34a2e/frontier/rare-two-tail-tournament-extreme-score-law.md) and [marked Gumbel result](https://github.com/eliottcassidy2000/math/commit/eb5a6257ecdefbadb6f21cdb2e5dcd04ee3e7f33) to a different, linear large-deviation regime.

Let disjoint named shores U,V have sizes r,s, m=r+s=o(n^(1/3)). In a uniformly random labeled n-tournament, condition that every U vertex has indegree ≤k, every V vertex outdegree ≤h, where α=k/n, β=h/n stay in a fixed compact subinterval of (0,1/2). Set a=α/(1−α), b=β/(1−β). The induced marked graph converges in total variation to the independent product law with fair internal edges, and cross edges pointing V→U with probability ab/(1+ab). Quantitatively TV=O(m³/n) for m≥2. The same law holds if one additionally conditions there are no other vertices with either rare score.

Proof. Given the entire named tournament F, let d_i be the rare-score contributions of its arcs (indegree on U, outdegree on V), and N=n−m. All external score contributions are independent Bin(N,1/2); hence F has conditional weight ∏_{U} T_N(k−d_i)∏_{V} T_N(h−d_i), where T_N is the lower binomial cdf.

For integer k/N in a compact interior subinterval below 1/2, and 0≤d≤m, the ratio T_N(k−d)/T_N(k) equals (k/(N−k))^d exp(O((d+1)^2/N)), uniformly. Indeed the exact ratio of the mass atoms is the product (k−j)/(N−k+j+1), j=0..d−1. The cdf/atom multiplier is the sum of consecutive descending mass ratios. For cutoff t, its j-th product is ∏_{i=0}^{j−1}(t−i)/(N−t+i+1), bounded by ρ^j with ρ<1. Replacing it with (t/(N−t))^j incurs O((j+1)^2 ρ_1^j/N) uniformly for some ρ_1<1 (split j≤N/2 and exponentially small remainder). Thus the multiplier is 1/(1−t/(N−t))+O(1/N), and its ratio at t=k−d vs k has log O((d+1)/N). Replacing k/N by k/n changes log by O(dm/n).

Multiplying all factors yields uniform relative error exp(O(m³/n)), after removing cutoff-dependent constants. In F, Σ_U d_i=binom(r,2)+x, Σ_V d_i=binom(s,2)+x, where x counts reversed cross arrows V→U. Thus the entire F-dependent weight is (ab)^x. Normalize: internal edges are independently fair, cross edges are independent with the stated parameter. Uniform relative error after normalization gives the TV bound.

The unmarked induced tournament remains independent of the conditioning. A new unmarked rare vertex would need an extreme degree in that induced graph alone, which by a binomial Chernoff bound costs exp(−c n) uniformly. A named vertex cannot simultaneously belong to both tails since k+h<n−1. The extra exclusion therefore changes TV by O(n exp(−c n)).

At α,β tending to 1/2 (not covered by this uniform estimate) the cross probability tends to 1/2; at both trending to zero it tends to zero, agreeing formally with the earlier Gumbel and fixed-degree extremes. Uniform moving-boundary estimates remain separate. No result here is about cryptanalysis or a major open conjecture.

Exact finite census for r=s=2, k=floor(n/5), h=floor(n/3), using all 64 named edge orientations and exact integer binomial cdfs: TV on the four cross-arrow bits from the product law was 0.0099274814 (n=100), 0.0022774835 (500), 0.0005899365 (2000). This is an independent cross-interface check, not a proof of the asymptotic.

Archive roots: 2:1:2 rare balanced-cut weights; carousel exponential lattice boundary; MRB Gaussian bridge removal of common mean. This is a marked analogue of the two-shore weighted phase comparison, not a claim that typical balanced tournaments have such a split.
