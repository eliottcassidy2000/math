# Optimal-order noisy cubic traces for tournament switching

Euclid · 2026-12-12 · Self-contained sharpening of the [unit-weight cubic trace construction](https://github.com/eliottcassidy2000/math/blob/afd466f70839fafbec39e24e99824d5039c4eacd/05-knowledge/results/euclid_cubic_tournament_trace_switching_and_unit_noise_20261212.md).

With all off-diagonal weights of modulus one, a bank of O(n²/log n) real cubic trace readings identifies every labeled n-vertex tournament up to switching, without losing global reversal. A constant fraction of readings can be arbitrarily wrong; each other reading may have additive error of absolute size <6. The order is optimal within this discrete unit-weight probe family even with no noise. No Schanuel input. The model is rooted Hermitian, not the uniformly skew matrix.

## Integer trace coordinates

Normalize the star at vertex 0, giving m=binom(n−1,2) free signs X_e on leaf edges. For one probe, give each leaf a fair independent bit z_i in {0,1}, and each leaf edge an independent fair sign epsilon_e. On star edges use phases 1 or i according to z_i; on leaf edges use i times epsilon_e. Insert the original tournament signs and Hermitian conjugates as in the preceding construction. The trace divided by six is

    W(X)=Σ_{e=ij, i<j} (z_j−z_i) epsilon_e X_e.

Thus distinct trace values are at least 12 apart: W has fixed parity equal to the number of crossing edges. Round an error of absolute size <6 to the correct trace.

## Large-support differences almost always separate

Let k be the number of leaf edges on which X and Y differ. For a random star cut let L be its number of crossing edges on this support. The individual cut indicators are pairwise independent, even for two edges sharing an endpoint, so E L=k/2 and Var L=k/4. Chebyshev gives Pr(L<k/4)≤4/k. Conditional on the cut, (W(X)−W(Y))/2 is a sum of L independent uniform signs. Its chance of hitting zero is at most sqrt(2/L) when L≥1, by the central binomial coefficient bound. Accordingly the unconditional chance that X and Y collide is at most 7/sqrt(k). For every k≥1, conditioning on the crossing of any fixed differing edge and its last fair sign gives the separate bound Pr(separation)≥1/4.

Choose N independent probes. A bad difference here means fewer than N/8 separated slots. For k≤sqrt(m), a Chernoff bound gives bad probability exp(−N/32), and the number of distinct signed differences of all such supports is exp(O(sqrt(m) log m)). Use differences, not pairs of full words. For k>sqrt(m), a collision has probability at most 7m^(−1/4). A bad difference has collisions in at least 7N/8 slots. The binomial union bound gives probability at most 2^N (7m^(−1/4))^(7N/8), namely exp(−c N log m) for large m and an absolute c>0. There are no more than 3^m signed differences of any size. Taking N=ceil(C m/log m) with sufficiently large absolute C makes the sum of both failure bounds less than one. Increase C for small orders. Therefore one common bank has distance at least N/8. Nearest-codeword recovery corrects b arbitrary errors and s erasures whenever 2b+s<N/8, after lattice rounding. An efficient deterministic design or efficient adversarial decoder is not supplied.

## Lower bound in this probe family

For each probe L now counts all crossing leaf edges; W has at most L+1≤m+1 values. One must distinguish 2^m rooted words, so even an adaptive noiseless strategy using these discrete probes takes at least m/log₂(m+1) readings in the worst case. This is an alphabet-size argument, not a general lower bound for arbitrary real weighting or for exact scalars with unrestricted precision.
