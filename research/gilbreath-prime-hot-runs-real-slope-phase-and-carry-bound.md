# Real nominal strides in prime hot runs: split the carry, not the error alphabet

The [finite-offset CRT bound](https://github.com/eliottcassidy2000/abstract-structures/blob/845571d1ce0f1f595ab571f5bc63f105150e18b1/concepts/guarded-computation/gilbreath-finite-offset-prime-boundary-crt-cover.md) uses an integer nominal stride. A bounded-discrepancy sequence of block sums may instead have a nonintegral, even irrational, mean. Its errors relative to every integer stride may then occupy arbitrarily many offsets. This note retains the mark on a rational-approximation phase and recovers a long integer-stride subrun.

**Claim.** Suppose M boundaries are distinct actual primes in [X,2X] and have the form

    p_j = floor(β+jα) + e_j,      0≤j<M,      e_j∈E,

with fixed K=|E| and 1≤α≤X^C for fixed C. Then M=O_(K,C)((log X)^(2K)), uniformly in α, β and the integer set E. In particular an exact Beatty segment (one offset) has length O_C((log X)^2), even without a bound on the denominator of α. If the nominal slope admits a small denominator with sufficiently small drift, the proof is sharper.

**Carry extraction.** Set N=floor(sqrt(M−1)); the short cases M≤2 are harmless. By Dirichlet's pigeonhole argument choose 1≤b≤N and an integer a with |bα−a|≤1/N. Write δ=bα−a. Sample at j=bk for 0≤k≤N, so all original indices exist. Then

    p_(bk) = ak + floor(β+kδ) + e_(bk).

Since kδ traverses a monotone interval of length at most 1, its floor after adding β takes at most two values, each on an interval of sampled indices. Keep the longer such interval, of length at least (N+1)/2. This freezes the carry without increasing K: simply change the intercept and reindex the kept interval. The integer stride a is positive for N≥2 since α≥1, and a≤N X^C+1=O(X^(C+1)) whenever the boundaries are distinct.

Apply the finite-offset obstruction to the retained interval: assign each e a different prime not dividing a; the common CRT bad phase defeats all tracks. The first K such primes are O_K(log(2a)) by the same primorial/PNT argument. Therefore (N+1)/2≪_(K,C)(log X)^K, proving the claimed bound.

For a specified b,a with a≥1 one can retain at least half of min(floor((M−1)/b)+1, floor(1/|bα−a|)+1) indices, interpreting the second entry as infinite for an exact rational slope. Thus an exact rational slope of denominator b gives M=O_K(b(log(2a))^K) whenever the K CRT primes are less than X. The uniform exponent 2K pays for not knowing such a denominator.

## Use and scope

At fixed Pascal depth the number of original gap positions is at most a constant multiple of the number of full block checkpoints, plus a bounded fringe. If their accumulated noise has fixed-width discrepancy around a real linear trend, the checkpoints fit a fixed finite offset set around its floor. Thus the same polylogarithmic conclusion holds for that restricted actual-prime regime. Periodic band names or bounded local noise alone do not give that bounded discrepancy. This is not an assertion that all prime runs have it.

The three tools keep different marks: the [Pascal band period](https://github.com/eliottcassidy2000/abstract-structures/blob/f349fa4eb20cc0753031ca84aac95d791ad04b45/concepts/guarded-computation/gilbreath-overlapping-pascal-hot-runs-prime-logarithmic-cap.md) names checkpoints; the [CRT offset cover](https://github.com/eliottcassidy2000/abstract-structures/blob/845571d1ce0f1f595ab571f5bc63f105150e18b1/concepts/guarded-computation/gilbreath-finite-offset-prime-boundary-crt-cover.md) keeps the whole finite palette at each checkpoint; freezing a single monotone carry is the rational-stride counterpart of the [parity sidecar](https://github.com/eliottcassidy2000/math/blob/49f733116173a97e4f0dd6cb874f97ddf06cb8b6/research/littlewood-gilbreath-parity-restores-noisy-band-prime-run-bound.md) restoring the exact gaps.
