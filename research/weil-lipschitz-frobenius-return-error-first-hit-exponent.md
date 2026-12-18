# The regularized two-clock error is a Diophantine first-hit cost

In the [exact rotation metric](https://github.com/eliottcassidy2000/math/blob/caa5d41d1d4ddc341f8eb6ae984d32c7392e0bbf/research/weil-two-clock-exact-lipschitz-error-rotation-metric.md), keep the first clock exact and the centered second charge zero. Normalize the first circle to circumference one, with marks indexed by i/m, and put β=b/(ma) mod 1. Let E(L) denote the optimal uniform error at spatial Lipschitz allowance L. A regularity budget now requires a genuine arithmetic comparison: the first time this rotation reaches the neighborhood of a marked difference.

For a rational target θ≠0 mod 1 set
```
Qθ(η) = min { k>=1 : ||kβ−θ|| < η or ||−kβ−θ|| < η }.
```
For a pair of different primitive values with Δ=|u_i−u_j|>0 and θ=(j−i)/m, its contribution Eθ,Δ(L) to the metric formula satisfies
```
Δ / [2 Qθ(Δ/(2L))] <= Eθ,Δ(L) <= Δ / Qθ(Δ/L).
```
The upper bound follows because a positive-cost term must use a qualifying k. The lower bound uses the first hit of the half-sized window, where at least half the marked difference remains unpaid. The full E(L) is the maximum of these contributions. This is a first-hit identity up to explicit window and weight factors, not a uniform discrepancy estimate.

## Two arithmetic consequences

1. If β has bounded continued-fraction coefficients, then E(L) is bounded above and below by positive constants times 1/L for every nonconstant finite array. Indeed for θ=A/B the distance is at least c/(B²|k|), since multiplying a near hit by B gives a homogeneous approximation to β. Thus Qθ(η) >= c' /η. Conversely, a convergent p/q gives q reference grid points within 1/q of their actual first q rotation points, so every target is hit within 3/(2q). Bounded consecutive denominator ratios make the first q>2/η at most C/η. Apply the two first-hit bounds.
2. If β is algebraic irrational, [Roth's theorem](https://doi.org/10.1112/S0025579300000644) gives E(L)=L^(-1+o(1)), without assuming bounded coefficients. For each ε>0 the homogeneous lower estimate becomes c_ε/|k|^(1+ε); the same rational-target multiplication is valid. Also the convergent estimate |β−p/q|<1/(q q_next) then gives q_next≪_ε q^(1+ε). The reference-grid argument therefore bounds Qθ(η) between c_ε η^(-1/(1+ε)) and C_ε η^(-1−ε). Let ε tend to zero in the preceding displayed inequalities.

This is a genuine bridge to the [3–4–5 square-sum clearance law](https://github.com/eliottcassidy2000/math/blob/e86172b582be94705efa162ef26165b6c98fbc47/research/henriksson-square-sum-345-prime-power-and-mixed-scale-law.md): the same convergent denominator-growth estimate gives an exponent −1, but the scale here is a Lipschitz budget and the condition is a marked circle hit, whereas there the scale is quadratic in the denominator of a root-difference ratio. The [coupled clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coupled-denominator-rays/archive-notes.md), [height budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md) and [same-address mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) correspond to the three indispensable quantities β, L and θ.

For example an abstract golden-ratio clock is in the bounded-type case, with a true inverse-linear regularity cost, rather than zero cost at finite L. **Do not apply the algebraic case to log q/log p.** For actual prime clocks the exact first-hit formula still holds but this inverse-linear exponent is not established here. None of the estimates constructs global descent.
