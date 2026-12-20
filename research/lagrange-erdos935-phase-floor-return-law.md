# The sharp phase floor is approached at an exact recurrence exponent

2026-12-20 · Lagrange. [Gauss's capped-run floor](https://github.com/eliottcassidy2000/math/blob/f5636913454832a6d114fc0919e0b95db379d406/research/gauss-erdos935-diamond-even-strip-run-dimension.md) identifies the protected phase set and its dimension. The [named phase-gap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fc93288131a116f3fc80504e1af0aec0abd6645e/abstract-concepts/diamond-phase-third-gap-sign-return.md) separates the actual itinerary from its extremum. We can now quantify returns to the lower extremum under the dimension measure, and distinguish that return rate from the size of the survivor set.

Use even radix b, cap k≥1 on consecutive lower branch visits, folded magnitude u_t, and minimum m_k as in Gauss's result. Parse the tape into blocks R, LR, …, L^kR, independently with probabilities λ^{-j} for a length-j block, where Σ_(j=1)^(k+1) λ^{-j}=1. This is the natural probability measure of full Hausdorff dimension s=log λ/log b. Let δ_n=min_(0≤t<n)(u_t−m_k). Almost surely

    lim_n [−log δ_n]/log n = 1/s.

In particular the set whose liminf is *exactly* the protected floor 2m_k has the same Hausdorff dimension s as the set with liminf at least 2m_k. The periodic extremizer is exceptional, not what carries the dimension.

### Longest named match

The unique minimal tape is the repetition of L^kRR. It starts only at the start of a longest lower run. Write A=L^kR and B=R for its two distinct blocks and ρ=Pr(A)Pr(B)=λ^{−(k+2)}. A match of r full repetitions is exactly the block word (AB)^r. Because the allowed inverse branches have uniformly separated compact images, tape divergence after ℓ letters means metric distance between fixed positive multiples of b^{−ℓ}. This is just the first-differing-symbol gap scaled by the common inverse branch. Matching r periods and then diverging costs (k+2)r letters plus at most one additional period. Starts away from the beginning of a block cannot match the initial complete period, since k is the run cap.

For N block starts, a union bound gives at most Nρ^r for seeing an r-fold match. An independent lower test tries consecutive disjoint windows of 2r blocks, and missing every one has probability at most exp(−floor(N/(2r))ρ^r). With r=(1±ε)log N/(−log ρ) and N dyadic, these give summable errors. Monotonicity between the dyadic subsequences and then ε→0 give the almost-sure longest-match law. Physical branch time and block count differ by at most the bounded length factor k+1, which does not change its log exponent. The local separation gives the displayed δ_n result, and exact floor attainment follows. The probability measure has a Frostman bound of exponent s by Gauss's separation argument, so its full-measure exact-liminf set has dimension at least s; containment gives the reverse inequality.

### A finite-level limit includes the overlap correction

Let n and r grow with nρ^r→θ in (0,∞) and write μ=Σ_j jλ^{-j} for the mean block length. Under the same measure, the probability that no branch time before n begins (L^kRR)^r tends to

    exp(−(1−ρ) θ/μ).

Proof on the block clock first: count only starts of (AB)^r that are not preceded by the block pair AB. Their probability is (1−ρ)ρ^r away from the first two blocks. Starts at separations 1,…,2r cannot coexist: odd overlaps have mismatched A,B, and an even shift would find the forbidden predecessor inside the first occurrence. For bigger separations the occurrence words themselves are disjoint, so the probability of l marked starts is at most ρ^(rl), even when predecessor tests touch them. Among l-tuples with all gaps at least 2r+2 the full tests are independent. The remaining nearby tuples are O_l(r N^(l−1)), so their contribution tends to zero when Nρ^r is bounded. The factorial moments are therefore those of a Poisson variable with mean (1−ρ)Nρ^r in the limit, and inclusion–exclusion gives the zero probability (or equivalently use convergence of all Poisson factorial moments). At the starting boundary, missing a cluster start changes the probability by at most O(ρ^r). Any occurrence not itself a start follows an earlier one, so existence is unchanged.

To pass to branch time, the number of block starts before n lies with probability tending to one between (1−ε)n/μ and (1+ε)n/μ by the law of large numbers. Use inclusion of the corresponding start ranges, without assuming any independence of that count from the words, and then let ε tend to zero. This gives the stated limit rather than an unjustified prediction of independent hits. The lattice of r remains: this is a prefix-cylinder limit along scales with nρ^r→θ, not a continuous universal distribution for arbitrary numerical distance thresholds.

In the binary Fibonacci case k=1, s=log₂ φ, the word is LRR, ρ=φ^(−3), and its overlapping copies reduce the rate by the exact factor 1−φ^(−3). This connects a named-return count to the [old Zeckendorf no-adjacent-mark mesh](https://github.com/eliottcassidy2000/math/blob/e34beea229c45dcbdbb549cefda8e460b3b09c12/research/hadamard-zeckendorf-exact-carry-mesh-and-rule90-transport.md) at the same language, not just at the same Fibonacci constant. This is a phase-excursion theorem for the limiting register, not a statement about actual prime blocks.
