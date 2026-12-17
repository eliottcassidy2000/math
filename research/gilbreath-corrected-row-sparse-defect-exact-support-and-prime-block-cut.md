# Sparse corrected-row defects: exact spread without paying it in the prime-run cap

The [aggregate carry theorem](https://github.com/eliottcassidy2000/math/blob/c57f4a1d6f19404efdb45d8792e425618859a7e1/research/littlewood-gilbreath-carry-corrected-prime-gap-periods.md) bounds input-period errors by the degree of a quotient times the number of corrected-row errors. Two separate improvements follow. The exact multiplier is the quotient's support size, with a simple digit formula in the primary phase. For the actual-prime cap one need not pay that support size at all: split at the **original** defects and reapply the exact-period theorem inside each interval.

## 1. The exact response of a single defect

Use shift S and Δ=S−1. Work over F_p, let Q=u q with u a p-power and p∤q, and V the least p-power at least d+u. Let x be a residue tape, y=Δ^d x its carry-corrected row in this model, and z=(S^Q−1)y the marked failures of output periodicity. The [sharp universal period](https://github.com/eliottcassidy2000/math/blob/b27720d86a6610d10947bc375c47f756430f0b0d/research/gilbreath-corrected-row-sharp-period-any-prime-and-phase.md) at the first digit is T=qV. The exact identity at that period is
```
(S^T−1)x = A(S) z,
A(S) = (S−1)^(V−u−d) (1+S+⋯+S^(q−1))^(V−u).
```
Indeed S^T−1=(S^q−1)^V and S^Q−1=(S^q−1)^u over F_p. This holds on the complete finite domain; every shifted defect used by A is available whenever the T-step comparison is available.

For any p^k, the same argument uses the monic quotient A_k=(S^T−1)/[(S−1)^d(S^Q−1)] modulo p^k at the universal T for that precision. The exact **worst-case number of failed T-step input comparisons caused by one marked failure** is the number of nonzero coefficients of A_k. Put the failure in the interior so no shifts clip. Every defect word is available on a finite synthetic tape: the denominator is monic, so fix its initial d+Q inputs and solve forward with the specified right-hand side. Hence one nonzero unit defect attains the support size, and separated copies attain the corresponding bound for any fixed number of defects on a sufficiently long synthetic tape. This is a sharp statement about corrected residue tapes, not about the attainable distribution of carries on prime gaps.

In the primary phase q=1 at the first digit, put N=V−u−d. The multiplier is exactly ∏_j(N_j+1), where N_j are the base-p digits of N. Expand (S−1)^N=∏_j (S^(p^j)−1)^(N_j); the factors contain only nonzero coefficients and all chosen exponents have unique digit expansions. For example at p=2,Q=1,d=95, the quotient is (S−1)^32=1+S^32. A single defect causes just two T-step disagreements, versus the degree-based 33. The archive's [diagonal bridge](https://github.com/eliottcassidy2000/math/blob/bc9e4880d9635e438d530a57a1298653cde6acee/research/gilbreath-rule90-adjacent-depth-one-erasure-exact-budget.md) similarly counts actual Pascal taps rather than the interval spanning them.

## 2. On actual primes, cut before propagating

Suppose n=r+d consecutive input half-gaps in [X,2X] have an entirely hot depth-d binary output, and the fixed band and the residue at the chosen precision together identify each exact half-gap. Here “in [X,2X]” denotes the primes bounding those half-gaps. Let e be the number of output Q-step comparison failures, indexed by their starting input columns j. Use a universal residue period T from the preceding theorem and let L be its least common multiple with the hot binary period. On this finite input block cut **after** each input index j at which the marked failure begins. There are at most e+1 nonempty input pieces.

Any full L-step comparison inside a piece has residue determined by the polynomial quotient of S^L−1, involving only corrected comparisons starting at indices i through i+L−d−Q. Each such comparison has its full input support inside the piece. No defect at a cutting index meets that condition: that index is last in the preceding piece and outside the next. Thus residues agree for the L-step comparison. The band bits agree by the global hot-band recurrence. Hence the actual half-gaps are exactly L-periodic within each piece, no matter how wide the support of A_k is.

In a piece of n_j inputs the primes at every L-th boundary give floor(n_j/L)+1 prime checkpoints in arithmetic progression. Through [X,2X] the step is at most L times the [Baker–Harman–Pintz maximum-gap bound](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf), provided the progression has at least two terms. Its length is at most (21/40+o(1))log X for each fixed L by the standard primorial argument. Therefore
```
r+d ≤ (e+1) L [(21/40+o(1)) log X + O(1)],
```
uniformly across pieces. This proves a lower bound on the number of original carry defects needed to sustain a longer actual run, with **no multiplier for the quotient's support or degree**. If exact block stride remains fixed throughout some pieces one can separately apply [the stride-lock estimate](https://github.com/eliottcassidy2000/math/blob/699a2d728ccee3225e9712deeb5b78296c9ced9a/research/gilbreath-prime-boundary-stride-lock-monotone-drift.md) to their distinct steps; the split alone does not assert that they share a stride.

The [phase and sparse-outlier analysis](https://github.com/eliottcassidy2000/math/blob/923291fed6e5294f5c8b7617ad0068f7d3a3789b/research/gilbreath-real-stride-prime-run-sparse-outlier-bound.md) suggested charging a disturbance once, at its original phase. The [saturation computation](https://github.com/eliottcassidy2000/math/blob/2b31eb750e3e38ccfe00f696fee71603cc148d38/research/gilbreath-corrected-phase-multiple-prime-extensions-sharp-saturation.md) separates the support visible at the first digit and later lift costs; the support formula above deliberately distinguishes those cases too. None of these arguments proves that the original prime‑2 apex presents a hot strip with sparse marked carry failures.

Replay: 486 synthetic impulse cases over p=2,3,5 to three digits, d=1,…,9 and Q=1,…,6. Solved the monic finite recurrence with a unit impulse in its interior, then compared every T-step difference with the coefficient convolution and checked first-digit primary support by the digit product.
