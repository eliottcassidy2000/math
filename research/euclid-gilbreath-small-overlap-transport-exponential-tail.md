# Small overlap transport is exponentially rare, not just zero transport

[Euler's exact structural-zero count](https://github.com/eliottcassidy2000/math/blob/74e12f9de90bf894701f556be276ec36f185efee/research/euler-gilbreath-overlap-zero-count-by-lag.md) separates structural zeros from scalar cancellations. A different invariant makes *every fixed small nonzero level* exponentially rare on the same uniform-binary baseline, uniformly in the lag.

Let U be a uniformly random binary tape of length n+k. Compare the length-n windows at distance 1≤k<n by [Shannon's tree transport](https://github.com/eliottcassidy2000/math/blob/eee7d90da00116d73f93d093596f87790fedf74b/research/shannon-gilbreath-unordered-overlap-tree-rigidity-and-transport.md), and call the cost T. For any nonnegative integer s,

    Pr(T≤s) ≤ min(1,(2s+1)·2^(−1−floor((n−1)/4))).

In particular an exponentially growing subcritical cutoff s can still be rare. No distribution of actual prime gaps is assumed.

## Proof

Tree swaps preserve the number of one-labeled leaves. A raw site j in a length-n tree occurs binom(n−1,j) times, irrespective of swaps. Thus transport costs at least the absolute difference of the two leaf totals. Write b_j=binom(n−1,j), with b_j=0 outside its range. That difference is the integer linear form

    Z=Σ_j (b_j−b_(j−k)) U_j.

Let r=floor((n−1)/4). For all 1≤j≤r, b_(j−1)/b_j≤1/3. Therefore the j-th coefficient c_j=b_j−b_(j−k) is at least (2/3)b_j, while Σ_(i<j)c_i≤Σ_(i<j)b_i< b_j/2. The c_0,…,c_r are positive and superincreasing: each exceeds the sum of all earlier weights. Their binary subset sums are all distinct integers. Condition on every input bit outside these r+1 sites. The conditional law of Z is uniform over 2^(r+1) distinct integers, at most 2s+1 of which can lie in [−s,s]. Since T≥|Z| the result follows.

This is a uniform null-model bound on the transport test itself, not a bound for abs-difference apex height on random tapes or a prime-wall proof. For a concrete distinction, two cones of equal leaf total can still have positive transport: the invariant proves a one-sided estimate only.
