# An entropy–Farey staircase between linear and quadratic power-four towers

The [Farey obstruction](https://github.com/eliottcassidy2000/math/blob/bde64a08311c059756369c8c41bea058a6ef014b/research/gilbreath-power-four-period-two-and-farey-tower-obstructions.md) gives lower exponent 3/5 at quadratic height Q=4^(k−1)=n^(2+o(1)), using forbidden constant runs in the carry word. At intermediate height those same runs give a quantitative staircase, once the overlap of run constraints is retained.

For integer r≥1 let λ_r be the positive root of Σ_(j=1)^r λ^(-j)=1 (λ_1=1). Put
    β_r = 1/(1−log_4 λ_r),
    d_r = (1−4^(−r))/(3(1+4^(−r))),
    a_r = 1/(3−4 d_r).
If liminf(log Q/log n)>β_r, then
    log g_min ≥ (a_r−o(1)) n.
For r=1,2,3,4 the height thresholds β_r are approximately 1, 1.531677, 1.784354, 1.898934, and the corresponding exponent lower bounds are 5/11, 17/31, 65/111, 257/431. For example height n^(1.6) already forces at least 17/31, above the period-two exponent 21/43. The earlier period-two obstruction supplies the stronger bound near height n, where this particular r=1 bound is weaker.

**Proof.** By the real recurrence bounds in the linked Farey argument, an arc of length <d_r cannot see both a positive and a negative constant-sign carry run of length r. Therefore each allowed carry word avoids at least one fixed constant word of length r. The number of binary words of length k−1 avoiding one of these signs' r-run is O_r(λ_r^k): end each block with the opposite sign and decompose into blocks of lengths 1 through r, with an optional suffix of length <r. The block count satisfies the r-step Fibonacci recurrence and its exponential bound follows immediately by induction from the root equation. This beats the disjoint-block estimate without treating the two signs symmetrically or as independent.

Discard powers at the end of the tower, if necessary, to get Q'=n^(β+o(1)) for some fixed β between β_r and min(2,liminf(log Q/log n)); β_r<2 for every finite r. In the circle chart each word gives an interval of length O(1/Q') after solving backwards from the last point (one can use the union of possible endpoint lifts in [−d_r,d_r]). Thus the p-grid phases for p≤n are in O_r(Q'^log_4 λ_r) such intervals. Farey spacing bounds the total number of rational phases in them by
    O_r(Q'^log_4 λ_r (1+n²/Q')) = n^(2−β(1−log_4 λ_r)+o(1)).
The exponent is strictly below 1 by the hypothesis. A nonzero phase with prime denominator identifies its prime, so the exceptional primes of these sizes have total log mass o(n). Now every prime p/n below any fixed t<a_r, except for that negligible exceptional set, must divide the center: the arc width there is at most 3/4−1/(4t)+O(1/p)<d_r. The prime number theorem and t approaching a_r give the lower bound. Neighboring multiples of four handle other lengths as in the previous construction.

The β_r increase to 2 and a_r increase to 3/5. This supplies conditional-on-height lower exponents for wheel admissibility only; it gives no matching global CRT upper bound or statement on actual prime runs.
