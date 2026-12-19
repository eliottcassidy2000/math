# The biased Markov Pascal packet criterion survives negative correlation

[Hardy's Markov extension](https://github.com/eliottcassidy2000/math/blob/af81b4d314fbe536662d333f52c655c8d60e2b8d/research/hardy-gilbreath-markov-endpoint-cooling-shifted-carry.md) identifies the fair-limit criterion for biased stationary labels with nonnegative correlation, and the one-tick correction for the symmetric chain. For a biased stationary binary Markov chain with **all four transition probabilities strictly positive**, of either sign of correlation, the unshifted criterion for **convergence of every fixed Pascal packet to fair independent bits** is exactly

    popcount(t_j+e) → ∞ for every fixed e≥0.

This is a packet statement. Negative signed moments need not all contribute with the same sign to the scalar probability of a zero packet, so no scalar converse is claimed here.

## Sufficiency: conditional independence of alternate sites

Take any nonempty parity test within a fixed output packet. Its tapped source set is the support of (1+X)^{t_j}P(X) over the binary field, for one fixed nonzero P. Write P=(1+X)^e Q with Q(1)=1. The elementary Hasse-multiplicity bound gives a support of at least 2^popcount(t_j+e), as in [the iid carry test](https://github.com/eliottcassidy2000/math/blob/b2927da08532c02315f71d32360ea6080743893c/research/gilbreath-iid-cooling-binary-carry-criterion.md).

For any tapped source set with m sites, select every other site in its increasing order. These selected sites are nonadjacent in the full input chain. Conditional on the complement in a finite chain segment, their labels are independent by the nearest-neighbor Markov factorization. Strict positivity gives a uniform δ>0 lower bound for either value at each selected site, including at the ends of the segment (use the positive stationary weights there). Thus the absolute signed parity expectation is at most (1−2δ)^ceil(m/2). It tends to zero with m, so Fourier inversion gives a fair fixed packet. This part does not use bias, only strict positivity.

## Necessity: move the detector away from local anticorrelation

If the carry condition fails at e₀, take a subsequence on which the digit counts of t_j+e₀ are bounded by B and the integers converge 2-adically. Their limit u is a nonnegative integer with at most B surviving bits: infinitely many fixed ones would contradict the digit-count bound.

Choose a large fixed h with 2^h>u and let E=e₀+2^h−u. Along a further tail the low h+1 bits of t_j+e₀ equal u. Therefore the low h+1 bits of t_j+E consist of the single bit at h, and its upper bits are unchanged. Its popcount is at most B+1, and every distinct submask is separated by at least 2^h. Use the single fixed packet test P=(1+X)^E. Its source taps are those submasks, between 1 and 2^(B+1) sites.

Write m₀≠0 for the mean of a stationary signed label. Mixing of the positive two-state chain gives a bound Cρ^g, ρ<1, on the total variation distance of a g-step transition from stationarity, uniformly in its starting state. By successively replacing separated transitions with independent stationary starts, the sign-product expectation on n taps differs from m₀^n by at most 2(n−1)Cρ^(2^h). Choose h so large that this error is below |m₀|^(2^(B+1))/2. The resulting fixed packet moment stays away from zero along the subsequence. This shift is essential for the proof: a short tap pattern may have an exact local cancellation under negative correlation even when the stationary mean is nonzero.

By geometric run-length truncation, the packet convergence direction also implies the usual fair scalar cooling limit when the endpoint runs are independent with the same geometric lengths as in the iid control. This does not model or constrain the actual gaps between consecutive primes.
