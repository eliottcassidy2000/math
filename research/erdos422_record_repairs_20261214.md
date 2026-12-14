# Record episodes and genuinely new hole repairs in Hofstadter Q

This develops [Weil’s five-rise bound and variation argument](https://github.com/eliottcassidy2000/math/commit/a0e5a4f1981750badc32543b72e88777d25f7114), using the [stopped two-parent idea](https://github.com/eliottcassidy2000/math/blob/3281d698ddc60acb0492de4b5ecc08e2ae5597ae/research/gauss_erdos422_pointwise_jumps_stopped_drift_20261213.md) to charge only the visits that can change the range. Compare [Weil’s empirical calibration](https://github.com/eliottcassidy2000/math/commit/89b8780bff62e8740a832002a1be3a99f96d3a2c). The original recurrence has Q(1)=Q(2)=1 and Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)). The finite inequalities below hold whenever the prefix is legal. The permanence criteria assume a global positive trajectory, which is not known for the original recurrence.

## Finite record budget, with no total-variation term

Let M be the running maximum. Count 1 and 2 as record labels; thereafter a record is a strictly new maximum. Let U count records improving M by one and F count larger record jumps. Let J be the sum of their excesses above one. A repair is a **first** visit to a skipped label below the old maximum; let B count repairs and E count still-unvisited labels at or below M. There are exactly
`A=2+U+F` record labels, `M=A+J`, and `E=J−B`.

Mark reentries from below the previous maximum with old Q<M. Let C0 count returns to exactly M, and C1 count returns at exactly M+1. A return at M+2 or higher is included in F. Then
`U ≤ 5(F+C0+C1+1)+C1`, and
`7E+7B+5C0+6C1+7 ≥ M`.
To see the first inequality, split the times of contact Q=M into maximal consecutive episodes. On each episode, after its entry step, increments are nonnegative and equal the corresponding record increments. Split again at jumps at least two. Each resulting slow run has at most five unit increases by the two-address result. There are at most F+C0+C1+1 such runs: every episode is either the initial one, enters at M or M+1, or already enters at a counted jump in F; the remaining jumps in F subdivide an episode. A unit improvement on the entry step contributes the separate C1. Now use F≤J and the record identity. All intermediate recrossings below the maximum are uncharged unless they repair a previously skipped label.

## A stopped first-visit criterion, allowing a failing guard

Let τ(y) be the first index where the maximum exceeds y. A globally defined positive Q is unbounded: otherwise at late indices both parents tend to infinity, and its eventual minimum m≥1 would be at least 2m. Define A(X) as the number of record labels at most X. For 0<λ≤1, let L_λ(X) count labels v≤X whose **first** visit occurs at or after τ(X/λ). Then the number P(X) of permanently omitted labels up to X satisfies the exact accounting bound
`P(X) ≥ X − A(X) − B_(τ(X/λ)−1) − L_λ(X)`.
In fact partition all visited labels into record labels, repairs before the stop and late first visits. The pre-stop B counts repairs above X as well, which only makes the inequality conservative; restricting B to labels at most X gives equality.

Set α=limsup A_N/M_N, β=limsup B_N/M_N, and γ=limsup L_λ(X)/X. Since the maximum just before τ(X/λ) is at most X/λ, and A(X)=A_(τ(X)−1), this gives
`lower omission density ≥ 1 − α − β/λ − γ`.
This condition does not require small cumulative variation or even eventual validity of a drawdown guard. If a guard Q(n)≥λM_n does hold eventually, γ=0. More generally a late first visit v≤X must occur below λ times its running maximum, so **the density of distinct labels first seen below that frontier**, not the frequency or amplitude of drawdowns, is an upper bound for γ. If a positive linear gap in the stopped bound holds on arbitrarily large X, that already gives infinitely many omissions, even without a positive lower density.

## What the finite data do and do not measure

[Replay through three million](https://github.com/eliottcassidy2000/math/blob/09fff99f5946c10b8ff115664e5a9c2a3b7a82fc/04-computation/erdos422_record_repairs_20261214.js). At this endpoint the maximum is 1,538,994, with 1,428 record labels, 1,296,973 repairs and 240,593 unvisited labels. Only 71 contact returns land exactly at the old maximum and 36 advance it by one. In contrast, cumulative variation is 24,958,613,001. At X=1,000,000, the first record beyond X/(22/25) occurs at n=2,099,847. At that stop 136,521 labels ≤X are unvisited, and by n=3,000,000 only 39 of those have gotten their first visit. This stop is **not a certificate of permanence**: the guard can fail, and 136,482 labels are still undecided at the end of this finite check. Bounding the eventual late repair count, and global legality, are open. [Erdős #422](https://www.erdosproblems.com/422) is not solved.
