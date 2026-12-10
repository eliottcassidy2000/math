# The parity of the color budget preserves TV, but not statistical sufficiency

December 10, 2026. [Euler's parity compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796884840220099) preserves total variation exactly in the one-swap experiment. There is a sharp distinction between preserving this one norm and preserving the likelihoods. Already at total budget two, the parity read loses strictly positive square-root affinity separation; the full three-valued split is necessary to preserve that separation. The loss has an exact asymptotic, five over 15552 m^5.

## Joint endpoint–split channel

Take two L=6m complete clocks modulo q=9m, with m=3^(a−2), a≥3. Exchange the colors at 1 and L+1 and choose a uniformly random pair of odd positions from all 2L sites. Observe the endpoint and red count r∈{0,1,2}. All entries below are **counts**, divided by K=binom(12m,2) for probabilities. For each r the law equals a start-invariant, nine-periodic background with a signed multiple of δ_(7+9x)−δ_(5+9x):
    red count r       background at 7       background at 5       multiplier
          0                3m−2                  3m−1                   1
          1                6m+1                  6m−2                  −2
          2                3m−3                  3m+1                   1

The red row r=2 was computed in [the sampling note](harmonic_collatz_phase_swap_sample_complexity_and_odd_prime_lift_20261210.md). For the pure blue row, notice that the moved phase L+1, with affine letter B, only crosses the original blue phase L, with letter A. Thus the baseline is the unmodified full clock and the sole change is BA−AB, giving the two shifts with no invariant adjustment. Summing all three rows forgets the split and gives the unmodified two-clock endpoint histogram. At residues 7,5 its per-site counts are 12m−4,12m−2: apply the unmodified block count over 2m blocks and divide by the actual residue fiber size m. Subtraction gives the mixed row. At other residues there is no start-dependence, so these six background values suffice.

## What exactly parity loses

For different starts there are two marked sites in each of classes 7 and 5. For two equiprobable alternatives, denote their square-root affinity by A. The separation 1−A from a single split with a +1 spike over t is f(t)/K, where
    f(t) = (sqrt(t+1)−sqrt(t))².
The two sites have exchanged their counts. The same formula for a −1 spike over t is f(t−1)/K.

The parity read pools the two pure splits. At class 7 this takes the two background counts t₁=3m−2, t₂=3m−3 and spike size 1 to background t₁+t₂ and spike size 2. The loss in 1−A equals the Jensen gap J(t₁,t₂)/K, where
    J(u,v) = f(u)+f(v)−2f((u+v)/2).
At class 5 use instead t₁=3m−2,t₂=3m (subtract one before using f). The mixed split is not pooled and produces no loss. Hence the total loss is
    [J(3m−2,3m−3)+J(3m−2,3m)] / K
      ~ 5/(15552 m⁵).
Indeed f''(t)=1/[2(t²+t)^(3/2)] is strictly positive, and the two squared separations of the arguments are 1 and 4. The loss is strict at every depth while small relative to the leading m^(−3) affinity separation.

In fact no deterministic binary read of the split can preserve the full affinity separation, even if it chooses its two buckets after seeing the endpoint. At any site in class 7 compare the start targeting that site to any other start. The three strictly positive likelihood ratios at that endpoint are
    1+1/(3m−2),   1−2/(6m+1),   1+1/(3m−3).
They are all different. Pooling any two makes Cauchy–Schwarz strict in that affinity summand. Thus exact preservation requires all three split values at those sites. This supplies a counterpoint to exact one-bit TV compression: sign saturation is enough for TV, but equality of likelihood ratios, not just equality of their signs, is needed for statistical sufficiency.
