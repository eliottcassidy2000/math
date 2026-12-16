# One actual wheel cutoff at each joined-collar critical transition

The certified [first shifts](https://github.com/eliottcassidy2000/math/blob/6a68621c8d9c841fcd6da8974a82230b1703ab79/research/gilbreath-joined-collar-critical-tilt-integer-shifts.md) and [second shifts](https://github.com/eliottcassidy2000/math/blob/051df62c2ab94524fd285ef45f809ecc10f942eb/research/gilbreath-critical-tilt-certified-second-order-shifts.md) locate the zeros asymptotically. To turn the signed expansions into an actual statement for discrete prime cutoffs, one needs a **one-prime increment** estimate. Subtracting separate asymptotics at consecutive cutoffs is not enough: their error is much larger than the very small prime increment.

Let θ, β, γ denote either critical tilt and its two shifts for **R** (not R−1). For every sufficiently large integer R, as tail primes are appended in order, there is exactly one switch from positive to nonpositive of the normalized C−D comparison in any fixed-width window around λ=(R−β)/θ, for example |R−θλ−β|≤1. The comparison is strictly decreasing in this window. A possible exact tie is only at the switching cutoff. If X_R is the first cutoff in the window with nonpositive comparison, its clock value obeys
`
       λ(X_R) = (R−β)/θ − γ/(R−β) + O(R^(-2)).
`
Here the lower comparison is C−D failure and the upper one is C−D success. Strict decrease is for the probability difference **normalized by the positive common Poisson corner mass**, not necessarily for the raw probabilities away from their sign transition.

## Price one new prime before taking an asymptotic

Keep k=R−1, d=1 below the mean (sum of single failures) and k=R, d=30 above it (full success orthant). Let N(λ)=Pr(Pois(λ)=k)^d. Let L_{λ,k} be coefficient extraction against exp(λΣ(z_i−1)), divided by N(λ). These are ordinary coefficients below and Laurent coefficients above, with the geometric tail factor in f_X as before. Write S=L_{λ,k}(f_X) for the normalized comparison before appending the new prime. At fixed R in the critical window, w=k/λ=θ+O(λ^(-1)), so S=O(λ^(-1)).

A newly appended prime q=1/(p−18) multiplies the joint generating function by **exactly** 1+qΣ(z_i−1). It increases λ by q. Therefore, for the new normalized comparison,
`
 S_new = [S + q L_{λ,k}(u f_X)] / [N(λ+q)/N(λ)],
 u=Σ(z_i−1).
`
The normalization ratio is exactly exp(−dq)(1+q/λ)^(dk)=1+d(w−1)q+O(q²). Its linear term cancels the constant part of u. Using the first coefficient operator on (z_i−w)f_X gives
`
 L_{λ,k}((z_i−w) f_X)
    = −(w/λ) ∂_i f_X(w,…,w) + O(λ^(-2)),
`
since the multiplier itself vanishes at the diagonal and its only nonzero product-rule terms in the second derivatives are the two i-th ones. All bounds are uniform in the fixed-width window. Thus
`
       S_new−S = −q θ F'(θ)/λ + o(q/λ),
`
with F'(θ)>0 by the certified first-shift derivative. Division errors are O(q²/λ); derivatives converge since the missing prime-factor sum is controlled by a squared reciprocal tail.

For the lower comparison, restoring the true union of failures does not spoil this increment. All intersections of at least two holes, with thresholds shifted by at most one, have probability O(N(λ)e^(−cλ)) for some c>0, by the same fixed-tilt Chernoff bound used to justify the first comparison. Appending one prime changes each such event by at most O(q N(λ)e^(−cλ)): condition explicitly on its zero or named-hit category. The normalization change incurs only the same order. This is an increment bound, not a comparison of two large asymptotic error terms.

## Discrete crossing and actual fine-window subsequences

The two edge signs of the window follow from the first shift. The clock λ increases without bound, and its steps are O(1/X), smaller than every inverse power of λ since λ=O(log X). Thus the window contains cutoffs on both sides and the strict increment gives a unique first nonpositive cutoff. At the two neighboring cutoffs the second-order comparison and its O(λ^(-3)) error give R−θλ−β−γ/λ=O(λ^(-2)). Invert to obtain the formula for λ(X_R).

More generally every fixed fine displacement η is attained asymptotically: for each large integer R choose the first cutoff at which the increasing function θλ+β+η/λ reaches R. Then λ(R−θλ−β)→η, because the clock mesh beats 1/λ. This makes the second-shift sign test nonvacuous on actual prime cutoff sequences without assuming anything about how the two distinct tilts align modulo one. The claim is about exact CRT comparisons on growing wheels, not prime runs.
