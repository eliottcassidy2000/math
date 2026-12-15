# The many-read parity endpoint oscillates with an irrational switch phase

The [many-time parity-delay support test](https://github.com/eliottcassidy2000/math/blob/c1f17ca809220c7779dd0dc39063f0c9d614e48f/research/ramanujan_berggren_parity_delay_many_time_support.md) gives limiting total span L=log(9/4). Keeping the integer switch index gives the sharp correction. Let n=N−1, let S_N be the supremal supported total log span, and define
```
ρ = log(7/4)/L,        A = 49/36,
κ = 1/4 − Aρ,         θ_n = fractional part of (ρn+κ).
```
Then
```
n(S_N−L)/L = A − min( θ_n/(1−ρ), (1−θ_n)/ρ ) + O(1/n).
```
The error is uniform in the switch phase. The scaled excess has no limit, and its empirical distribution tends to **uniform on [13/36,49/36]**. Its subsequential extrema are the interval endpoints; its average tends to 31/36.

## Keep both ends of the one-switch test

For span>L and n large, the spacing h is small by the earlier endpoint estimate. A single window or the overlapping chamber contributes at most L, and the separated right chamber tends to at most log(11/6)<L. So only the separated left chamber can win. Its physical windows are P=[t,t+1) then Q=[5−2t,7−3t), and y=exp(h). Bridging from P to Q requires t>t_h=(5−y)/(y+2). If m+1 reads lie in P (so m is its last delay index), the P span requires
```
m h < log((t+1)/t) ≤ B(h) := log(7/(5−y)).
```
The n−m reads in Q require
```
(n−m−1)h < log((7−3t)/(5−2t)),
```
so (n−m)h < D(h):=log((10y−1)/7), since the ratio on the right decreases with t and at t_h the Q start equals y times the P end. Conversely if both new inequalities are strict, place the m-th and (m+1)-st readings on the facing boundaries at t_h. Both outer endpoints then have slack; increasing t slightly and shifting the initial read slightly gives a strict bridge and keeps both endpoint inequalities. This proves necessity and sufficiency in the separated chamber, up to harmless equality at a supremum. The two delay capacities are genuinely integral, not just one bound on their sum.

## First-order term and uniformity

At h=0 the capacities are p₀=log(7/4), L−p₀, with derivatives 1/4 and 10/9. Write h=(L/n)(1+v/n), and m=ρn+k. For bounded v and relevant m the two inequalities become, with uniform errors O(1/n),
```
k+ρv ≤ 1/4,       −k+(1−ρ)v ≤ 10/9 .
```
The previous total span upper bound ensures v is bounded; these inequalities in turn restrict k to a bounded interval for any competitive v. Their right sides sum to A. At the real-valued optimum the capacities tie at k=κ and v=A. Restricting m to an integer means sampling this tent function at two adjacent integers around ρn+κ. On the left the normalized loss is θ_n/(1−ρ), and on the right it is (1−θ_n)/ρ. Moving v downward by O(1/n) gives strict exact inequalities for the chosen integer, because each left-hand side is increasing at a rate bounded away from zero in this scaling. The formula follows, including the left chamber's dominance since its lower coefficient A−1>0.

The ratio ρ is irrational: a rational relation between log(7/4) and log(9/4) would equate positive powers of 7 and 9 times powers of 2, impossible by the prime 7. Consequently θ_n is equidistributed. For 0≤u≤1, the sublevel set of min(θ/(1−ρ),(1−θ)/ρ) below u has length (1−ρ)u+ρu=u, proving the uniform law. Direct numerical endpoint checks at n=30,101,1000,10000 gave scaled values 1.37218,1.34517,0.49482,0.64323; the phase formula gave 1.31773,1.32911,0.49440,0.64320 respectively.

This [parity-overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/fbbdfbc1beaf4ad625e128f04b675e0190702925/abstract-concepts/berggren-rank-one-parity-wait-overlap.md) supplies the exact paired windows; [positive-span wheel clocks](https://github.com/eliottcassidy2000/math/blob/cf374b78e3b3c1346b29bd5fb32f8b884806f10c/research/ramanujan_gilbreath_wheel_positive_span_christoffel_cover.md) and the [balanced-delay jet test](https://github.com/eliottcassidy2000/math/blob/2ac73f23334afe6362b8bd93bcb22ad48f6fdd2a/research/fermat-delay-row-lattice-and-equal-cost-jet-test.md) are independent models where dropping the integer phase also loses a sharp correction. This endpoint is for the averaged correlation support, not the distribution of individual height cutoffs.
