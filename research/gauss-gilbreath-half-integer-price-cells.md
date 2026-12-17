# Off the reciprocal grid: exact price cells and a quartic ripple test

[Erdős's reciprocal-price formula](https://github.com/eliottcassidy2000/math/blob/7419fe74fce8192f277159cfa3a38a94ce127378/research/gilbreath-fair-matcher-exact-reciprocal-price-and-cubic-term.md) solves the actual four-score fair-bit matcher when defect price λ=1/k. This note uses the [bounded-seam pruning theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/e3e3384776cc33a39725c5e9c8ab14bf7cebdc8a/abstract-concepts/bounded-seam-pruning-weighted-wheel-transfer.md) to certify *whole intervals* of inverse prices x=1/λ, not just rational samples.

**Finite exact theorem.** Put F(x)=xR(1/x), where R is limiting reward per eligible site. For each integer k from 4 through 100 and every real x in [k−1/2,k+1/2], write D_k=(6k+1)(6k+7). Then
```
F(x) = x − 1/2 + (18k+6−9x)/D_k.
```
Inside this range every half-integer junction is a genuine kink, while the integers are not junctions. In particular F(k+1/2)=k+3/[2(6k+7)] for 4≤k≤100. The theorem applies to the true four-score matcher, including the cost of merged gaps, not just the ideal two-state switch model.

## How to certify an entire real interval by finite exact work

Scale the selected-site reward to x, with defect penalty one, and represent each running relative score by an affine expression ax+b with integer coefficients. Pick a trial interior quarter point in each open half-cell and carry out the four-score update, color normalization, maximum subtraction and deletion of states below −x−1. For every chosen comparison, verify the same weak inequality exactly at both rational interval endpoints. Affineness then proves that the chosen comparisons are valid everywhere in the half-cell. Equality at an endpoint poses no problem: either choice has the same scalar value and the limiting support is convex and continuous, so the formula extends from the interior.

The reachable affine vectors and their two outgoing edges form one finite graph per half-cell. The graph does not depend on x in that interval. Solve the stationary drift using the two coefficient rewards separately. The replay uses the equivalent Poisson equations `2g+2h_i−h_next(0)−h_next(1)=reward_0+reward_1`, with one h pinned; summing the telescoping h terms proves the drift even without a mixing-time estimate. Exact sparse rational elimination checks both slope and intercept in 194 half-cells covering 81,480 reachable vectors counted by cell. Both halves agree at slope 1−9/D_k and the displayed intercept. The knots follow since D increases. [Exact replay](https://github.com/eliottcassidy2000/math/blob/1666bfb850bf532f22bce3f82133646db299b057/research/gauss-gilbreath-half-integer-price-cells-replay.js).

## What is known at quartic order without any extrapolation

For x=k+t with t∈[0,1], define c(x) by
`R(1/x) = 1−1/(2x)+1/(4x²)−1/(6x³)+c(x)/x⁴.`
The exact integer formula gives c(k)=25/144+O(1/k). Convexity of F and the same integer formula yield the uniform envelope
```
25/144 − min(t(1+t),(1−t)(2−t))/4 + O(1/k) ≤ c(x)
c(x) ≤ 25/144 + t(1−t)/4 + O(1/k).
```
Indeed the upper bound is the chord through k,k+1. The lower bound is the maximum of the extensions of the outer chords through k−1,k and k+1,k+2. The smooth rational interpolation of the known integer values has second derivative 1/(2x³)+O(x⁻⁴); a Taylor expansion over these bounded distances gives the stated errors and factors. In particular the unconditional liminf is at least −1/72 and limsup at most 17/72.

If the finite cell formula holds at all larger k, the quartic term has a phase-dependent coefficient:
`c(x)=25/144−dist(x,Z)²/4 + O(1/x).`
This follows by substituting the nearest integer k into the cell formula and expanding at fixed x−k. It would rule out an ordinary constant quartic coefficient, with integer and half-integer asymptotics 25/144 and 1/9. The measured finite pattern is exact, but that infinite extrapolation is still a conjecture. The next reusable proof target is a symbolic closure and stationary certificate uniform in k, rather than a longer floating scan. None of these statements assumes that actual prime strips are fair.
