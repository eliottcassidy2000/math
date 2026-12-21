# A finite score bracket for every cap, without first finding a strict gain

Use [Hadamard's blank-column score compression](https://github.com/eliottcassidy2000/math/blob/e8f37efa192d0ec33e9a044ae84746864af7a220/research/hadamard-gilbreath-all-cap-finite-period-attainment.md). In its binary-background spike model, the cyclic mean E_K is optimized over dyadic tapes that use at most K Lucas masks. Let m be the memory, D=(m+1) times the range of the local log-probability potential, and r0=ceil(log2(max(1,m))). The earlier strict-gain cutoff requires a witness above E_(K−1). An additive bracket does not.

For any integer b≥0, discard from any candidate every mask of popcount >b. Each changes at most fraction 2^(-b−1) of its bits, so the total log-score loss is at most KD2^(-b−1). Now apply the exact blank-column compression. It cannot increase the remaining popcounts, and whenever a single low block is selected rather than the deleted-column tape, duplicate masks are canceled. The new tape is no worse than the shortened bank and has no more than r0+Kb columns (unless it started shorter). If F_(K,b) is the maximum over all tapes at period 2^(r0+Kb) with ≤K masks of popcount ≤b, then
[
F_{K,b}\le E_K\le F_{K,b}+KD\,2^{-b-1}.
]
Shorter tapes embed into this period by retaining the same mask indices. The K=0 and D=0 cases require no search.

In particular, for M rival sources, one board with b chosen using the largest D gives simultaneous additive log-rate brackets for all M sources. The same board brackets the support function of feasible distributions of length-(m+1) words uniformly: if the range of the potential is at most 1, then D≤m+1. Thus the closed convex hull of all allowed frequency vectors is within K(m+1)2^(-b−1) of the finite short-board convex hull in total variation. To see the latter, on the affine simplex use the dual unit ball of TV, which consists of potentials with range at most 1 modulo constants. The support-function bound is equivalent to containment in the finite convex hull plus the corresponding TV ball by finite-dimensional separation.

This does not give a terminating test for exact equality of two rate optima. It gives a terminating arbitrary-precision bracket, even when there is no gain to witness, and a source-independent approximation of the whole feasible frequency set. It stays within the same certified spike model, not a law of consecutive primes.
