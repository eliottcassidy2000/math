# Equal logarithmic bins are asymptotically minimax among all interval output quantizers

In the nested suffix model, Q lies in [a,b] with 0<a<b and U given Q is uniform on [0,Q]. An interval output quantizer distinguishes the initial interval [0,a) and k contiguous positive-width intervals partitioning [a,b]. Score it by the supremum over priors of the same-prior information loss I(Q;U)−I(Q;bin(U)). Write L=log(b/a)>0 fixed. **The infimum of this score over all such interval partitions is**
     
    L/(e k) + O_L(k^(-3/2)).

Equal logarithmic bins achieve the leading constant with upper error O_L(k^(-2)). No arbitrary measurable or randomized quantizer is covered. An asymptotically optimal sequence of partitions also has only a **bounded number** of bins longer than (1+η)L/k on the log scale for every fixed η>0. The bound on their number can depend on η and the sequence.

This optimizes the output partition itself, as opposed to [the sharp asymptotic for a given equal partition](https://github.com/eliottcassidy2000/math/blob/ae260fbf9416924aeff9c3146d3e3681f6b751ad/research/gilbreath-output-log-bins-sharp-global-information-loss.md), the [exact one-bin output law](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md), and the [deterministic input logger, with full output retained](https://github.com/eliottcassidy2000/math/blob/2914ce6e469f8cb014d717fa83a61c5303e5ea77/research/gilbreath-deadline-arbitrary-labels-closed-set-capacity.md).

## A subcollection attack

Pick any n of the bins, in order, with log widths between d and D. Put one deadline at the fraction t_i of each chosen bin maximizing its uniform-reconstruction KL, so −log t_i=1+(exp(d_i)−1)t_i where d_i is its log width. Put triangular masses 2(n−i+1)/(n(n+1)) on those deadlines. The uniform-reconstruction cost of every chosen deadline is W((exp(d_i)−1)/e), where W is the positive real inverse to z exp(z); therefore their weighted cost is at least W((exp(d)−1)/e).

Subtract the output-marginal divergence from uniformity, as in the [exact reconstruction identity and triangular-tail estimate](https://github.com/eliottcassidy2000/math/blob/01134c23a7abfb4d270618a5babae5c305be22e1/research/weil-gilbreath-deadline-many-output-bins-sharp-linear-loss.md). Unchosen bins have constant output density and cost zero in this subtraction. In a chosen bin the density step is w_i/Q_i; with h=n−i, its mean density is at least (h+1)(h+2t_i)/(b n(n+1)). Bounding divergence by chi-square bounds this bin's weighted penalty by C_L R_i/n², where R_i is the ordinary width. Since R_i≤b(exp(D)−1)≤C_L D, the entire subtraction is at most C_L D/n. Thus **any n such bins force loss at least**
     
    W((exp(d)−1)/e) − C_L D/n.

## Universal leading lower bound

The equal-grid reconstruction bound gives upper score W((exp(L/k)−1)/e)=L/(ek)+O_L(k^(-2)). It suffices to consider partitions whose score is at most, say, 2L/(ek) for k large. By restricting the prior to any one bin, the exact single-bin law bounds its score below by c_L times that bin's log width: the loss divided by the width is continuous and positive on (0,L], with positive limit exp(1−e). Consequently every bin in a potentially better partition has log width at most C′_L/k.

Set d=(1−k^(-1/2))L/k. There must be at least c′_L sqrt(k) bins of width ≥d. In fact, if n meet that threshold, summing all widths gives L≤k d+n C′_L/k. Apply the subcollection attack with D=C′_L/k. The main term is L/(ek)−O_L(k^(-3/2)), and the subtraction is O_L(k^(-3/2)). This proves the claimed minimax asymptotics.

For the rigidity statement, suppose on a subsequence the number of bins of width at least (1+η)L/k tends to infinity. Use all of these in the same attack. The maximum width is still O_L(1/k), so the subtraction is o(1/k), but the main term is (1+η)L/(ek)+O_L(k^(-2)). This contradicts asymptotic optimality. No assertion that every coordinate tends to the equal grid follows.

The scope is a supplied common continuum suffix law. For a finite deadline bank the same lower argument requires availability of the stated within-bin witnesses. This interval-quantizer theorem does not estimate actual prime-gap heights.
