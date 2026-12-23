# Exact worst signed/positive gap at fixed bridges, and sharp degree-dependent ratio

Gauss's [weighted depth-two tree characterization](https://github.com/eliottcassidy2000/math/commit/ee5e155b3e3aa98b36cc863922c10dc0ceef972e) reduces signed contradiction width to two-shore scheduling. Here the entire worst-case gap over allowable leaf tails can be read from a single PARTITION instance on the bridges after removing precisely TWO largest weights. This isolates the two free boundary directions and makes the positive-versus-signed gap sharp for each number of branches, arbitrary numerical weights, and integer precision.

For fixed k>=2 bridge weights w_i>=1, W=sum w_i, prescribe any positive width P>=W. Allow nonnegative integral leaf-star totals t_i subject to max(W,max_i(w_i+t_i))=P, all realizable with at most one weighted leaf per branch. Let w_(1)>=w_(2)>=...>=w_(k).

**Theorem.** The maximum signed width over these allowable tails is
 B_max = P + OPT_PARTITION(w_(3),...,w_(k)),
where OPT_PARTITION is the least possible maximum of two bin loads (empty list value0). In particular the two largest bridges are free in this extremal width comparison, not merely low-cost. The maximizing tails are t_i=P−w_i.

Proof. The signed scheduling formula is monotone in every t_i (min over the same set of all shore orders of a monotone maximum). The coordinatewise largest allowable tails are P−w_i and attain the output P. With these tails, order each shore according to decreasing tails, equivalently increasing bridge weights. The current completion-plus-tail is P+the load accumulated BEFORE the current bridge. On each shore its maximum is P+the total load excluding its largest bridge (which is last); the center floor W is at most P. Thus minimize over partitions the maximum of the two charged loads, each of which pays all weights except its largest. An optimal partition can put the global two largest weights on different shores: if both are on one shore, exchange the second largest with the free largest weight on the opposite shore (if the other shore is empty, just move it). The first shore's charged load cannot grow, the other shore's charged load is unchanged. Hence remove the top two and partition the residual weights freely. Conversely any partition of the residual weights is attainable by restoring one of the top two to each shore. This proves the equality including ties.

## Sharp relative gap for exactly k branches

Let s=floor((k−1)/2). Over positive weighted depth-two trees with k central bridges,
 B/P <= 1+s/(2s+1),
and this is the exact supremum (k=2 gives 1). For odd k it is attained by equal bridge weights; for even k it is approached by k−1 equal large weights and one positive weight1.

Proof. Write the residual weights in descending order a_1,...,a_m, m=k−2. Assign odd positions to one bin and even positions to the other. The larger load is a_1+a_3+...; since W>=2a_1+sum a_i, its ratio to P is at most that odd-position sum divided by 2a_1+sum a_i. Every decreasing nonnegative vector a is a nonnegative combination of its prefix-one vectors (coefficients a_l−a_(l+1)). The ratio of these two linear forms is a denominator-weighted average of their ratios on prefix vectors. On a prefix of length l this ratio is ceil(l/2)/(l+2). Its maximum for l<=m is s/(2s+1), attained at the largest odd l<=m. For k=2 there are no residual weights. This proves the upper bound. If k=2s+1, equal weights w give P=kw and residual 2s−1 equal weights, whose optimum bin maximum is sw, realizing equality with t_i=P−w. If k=2s+2, use 2s+1 bridges of weight w and one weight1, P=W. The residual has 2s−1 copies of w and one weight1, optimum sw (w>=1), and the ratio converges to the bound as w→infty. Thus in an even-valence bound the dominant worst geometry is the preceding odd configuration with one thin appendage. In particular k=3,4 give ratio 4/3; k=5,6 give 7/5; k=7,8 give 10/7. The limiting universal supremum is 3/2, not a larger arbitrary scheduling gap.

## Sharp absolute integer gap at fixed P, allowing any number of branches

 B−P <= floor((P−1)/2).
For residual nonempty, a greedy assignment to the less loaded shore gives maximum <=(R+a_1)/2, R=sum residual. This standard estimate follows by examining the final job on the heavier shore, whose prior load was <=half of work before it. Here R+a_1<=W−w_(1) <=P−1. The bound follows by integrality. For every integer P>=2, use P unit bridges and t_i=P−1; removing two leaves P−2 unit residuals, giving ceil((P−2)/2)=floor((P−1)/2). P=1 is trivial. This extends the peer's unweighted central-degree gap to ALL numerical edge weights at a fixed capacity.

## Approximation at general variable tails

The exact weighted decision remains weakly NP-hard by Gauss's common-large-tail reduction, but its positive floor gives a direct FPTAS. For ε∈(0,1), let δ=ε P/(k+1). Round all w_i,t_i down to integer units δ. Rounded total bridge work <=W/δ<= (k+1)/ε. Use the exact two-shore load DP on rounded weights and tails (zeros are harmless; sorted-tail order applied to the rounded instance). For any fixed shore order each completion-plus-tail is lowered by at most (k+1)δ. A rounded optimal shore order therefore has original cost <=B*+(k+1)δ <=(1+ε)B*, since B*>=P. Resort each shore by the original tails if desired; this cannot increase the original cost. The pseudo-polynomial load DP now has O(k²/ε) states/time per threshold and logarithmic threshold search (rounded maximum <=O(k/ε), since original B<=3P/2). Exact rational scaling avoids floating-point ambiguity. Thus weak numerical hardness and sharp positive/signed width separation coexist with an explicit polynomial approximation scheme. This is a scheduling theorem for the stated tree class, not a result distinguishing P from NP.

## Archive crosswalk

- [Coherence versus cost, tight junction skeleton](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost): the two free largest bridges are the two boundary directions; the remaining partition is an unavoidable residual seam cost even with all local stars priced exactly.
- [Guarded ternary allocation and Ferrers carries](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): the descending residual vector is a sum of prefix-one Ferrers layers, so the extremal ratio is a literal weighted average of the layer capacities. Odd layer lengths are precisely the defective shore.
- [Shared-height budget](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-height): the positive floor P is not forgotten in scaling; it bounds the entire rounded numerical state space and converts additive rounding error into a multiplicative guarantee.

This extends the depth-two tree result only. It does not imply an unrestricted signed-width characterization on higher trees, Chan–Pak, Collatz, or an absolute shtuka.
