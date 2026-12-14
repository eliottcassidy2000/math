# Erdős #25: simultaneous protected floors on finitely many residue charts

[Nemenyi's scalar future-surplus stop](https://github.com/eliottcassidy2000/math/commit/7a689b2a0a9972c68125bd09586fdf6017f3e895) and [the union-preserving delay construction](https://github.com/eliottcassidy2000/math/commit/e0023e34380a5f3d378261c828105f36e82615b7) admit a joint version. The price is precise: one boundary coordinate is attained, not an arbitrarily prescribed full vector of coordinate minima.

Let U be a forbidden union with activation thresholds at least their moduli. Fix finitely many residue charts A_i, possibly overlapping. Write α_i for the Haar mass of the unactivated union intersected with A_i and λ_i for the lower logarithmic density of U∩A_i, always using the full denominator H(X). Choose floors c_i in [α_i,λ_i], with at least one c_i>α_i. Then some delay-only schedule preserves the exact original congruences and every original joint chart limit, keeps every new chart liminf at least c_i, and **attains c_i as the new liminf for at least one index with c_i>α_i**. At the chosen subsequential boundary contact all other prescribed floors still hold.

## Vector crossing

Write F_i(n) for the original harmonic count. Ignore the constraints with c_i=α_i for the stopping rule: finite activation of each row already guarantees those floors in the limit. At stage j choose temporary floors d_(i,j) strictly between α_i and c_i, increasing to c_i. Since d_(i,j)<λ_i, each future reserve

    C_i(y) = min_(n≥y) [F_i(n)−d_(i,j) H(n)]

is attained, increases weakly in y, and grows to infinity. Before this stage choose a large cutoff x_j so every reserve exceeds its previously accumulated loss, and so all previous alterations are active again. At a provisional freeze of every newer row, let L_i(n) be the running loss in chart i. It rises by at most 1/n at an integer n. The freeze eventually crosses a reserve because its remaining finite periodic union has density ≤α_i in each constrained chart, strictly below the corresponding temporary floor.

Stop at the first y_j where any L_i(y_j)>C_i(y_j), and release after that cutoff. No chart's reserve overshoot can exceed 1/y_j, by monotonicity of C_i and the bound on a single loss increment. Thus every constrained chart stays above its temporary floor up to a vanishing normalized error both before and after release. At an index i that crossed, take a later cutoff realizing its future minimum: that chart then lies at its temporary floor up to the same vanishing error. Do not begin the next freeze before this cutoff. Along infinitely many stages one index repeats, and boundedness gives a joint chart-limit vector on that face of the floor box.

As in the prior delay construction, in the gaps between freezes take x_j along a repeated dense sequence of original joint chart limit targets. Past missing points have total mass at most H(y_(j−1)), irrespective of the chart. The target cutoffs can be chosen far enough out that this loss divided by H(x_j) tends to zero. All original vectors are retained by closure. The argument also works for nonnegative bounded periodic observables in place of individual chart indicators by scaling the one-step loss bound.

This does not produce positive logarithmic excess or solve [the pinned Erdős problem](https://conjectures.io/problems/erdos25-erdos-25), which uses modulus thresholds without optional pauses. It separates coordinated floor protection from the stronger and unresolved problem of prescribing every chart minimum independently under overlapping constraints.
