# An exact carry criterion for fair iid cap-two cooling

Take the [iid endpoint-run control](https://github.com/eliottcassidy2000/abstract-structures/blob/e89dccc8cd4bf71ee2dbe34d9f412c6646e1ca92/abstract-concepts/gilbreath-ceiling-cooling-geometric-endpoint-runs.md) with endpoint probability 0<q<1 and conditional label parameter 0<p<1, p≠1/2. Let t→∞ along any sequence of depths and n q^(t+1)→s∈(0,∞). Write w(m) for binary popcount. Then the no-ceiling probability tends to the *fair-endpoint* limit

    exp(−(1−q)s/(2−q))

**if and only if** w(t+e)→∞ for every fixed nonnegative integer e.

Thus it is not enough to have increasingly many ones in t itself: t=2^k−1 has a large popcount, but adding one erases almost all of it and the [biased one-deficit law](https://github.com/eliottcassidy2000/math/blob/543bafe04b349aaeb44d88dce065bd6281776310/research/littlewood-gilbreath-biased-cooling-dyadic-deficits.md) persists. Conversely depths with an alternating binary expansion whose length grows satisfy the criterion, since adding any fixed integer affects only a bounded suffix. This is a statistical control on iid endpoint runs, not on the primes.

## The finite packet test

Fix an output packet of length J. For a nonzero XOR test polynomial A of degree <J, factor A=(1+X)^e B(X), B(1)=1. Choose a fixed dyadic block size D>J and write t+e=Dh+r with 0≤r<D. The low polynomial (1+X)^r B has form L+X^D R with both degrees <D. We have L≠R: its vanishing order at 1 is r<D, whereas L=R would make it divisible by 1+X^D=(1+X)^D. The remaining factor is (1+X^D)^h.

At a coefficient position where L and R differ, the entire digit column is a copy of (1+Y)^h or Y(1+Y)^h. Its weight is 2^w(h). On the other hand there are only 2^w(h) shifted copies of the low polynomial before cancellation. Thus

    2^w(h) ≤ wt((1+X)^t A) ≤ 2D·2^w(h).

Since w(h) differs from w(t+e) by at most log₂D, this bounds the signed moment (1−2p)^wt in both directions. Its weight is even for t≥1, so every moment is nonnegative regardless of which endpoint is favored.

If all fixed additions have diverging popcount, all nonconstant moments of every bounded packet vanish and it tends to independent fair bits. Conversely if a fixed e has bounded w(t+e) along a subsequence, use A=(1+X)^e on packet size J=e+1. Its moment is exactly (1−2p)^(2^w(t+e)), bounded away from zero. The Fourier formula for the probability of all zeros has no cancellation, so the safe probability on this packet is bounded strictly above 2^−J. Other packets are at least as safe as in the fair model.

## Transfer to ceiling extinction

For an endpoint run conditional on length at least t+1, the valid packet length has geometric probabilities (1−q)q^(J−1). The entry parities for each run are independent. Its averaged safe probability S(t) therefore tends to (1−q)/(2−q) under the criterion, by dominated convergence; in the converse subsequence it exceeds that fair quantity by a fixed positive amount. The rare-run renewal argument is uniform in S(t): an iid run fails with probability q^t (1−S(t)); the number of runs is asymptotic to n q(1−q). Sandwich the number by fixed deterministic counts (losing probability o(1)); the two endpoint runs affect the result by o(1). This gives exp(−(1−q)n q^(t+1)(1−S(t)))+o(1), proving both directions. Only the geometric averaging uses independence across runs; the packet criterion itself is a statement about exact Pascal overlaps.
