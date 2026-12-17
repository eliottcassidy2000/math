# Artin snapped-mesh high-resolution cost: one twelfth of a squared tick

This refines [the sharp dead zone for the mass lattice](https://github.com/eliottcassidy2000/math/blob/746c1f8f76edbf02ac744415d0e0c4d5cb303e9c/research/artin-adaptive-bin-mass-lattice-sharp-retuning-threshold.md). Work only with the scalar envelope, in its square-root-mass coordinate on [0,S]. Put a=(log(dx/ds))', m=mean(a), h=S/R. Take R L ticks on the mass interval, so that the deviation from equal mass is h²q_i with q_i in δZ, δ=R/(SL). First let R and L go to infinity with δ tending to a fixed positive δ_0. Relative to the continuous optimum, the coefficient multiplying h³ increases by
```
P(δ_0) = min integral (q(s)-(m-a(s)))² ds,
q in δ_0 Z pointwise, integral q=0.
```
The constrained minimizer is a translated nearest-tick rule. If a is nonconstant real analytic on a neighborhood of [0,S], then as δ_0 goes to zero,
```
P(δ_0) = S δ_0²/12 + o(δ_0²).
```
In particular the lost variance rebate is not priced by the worst-case half-tick bound of δ_0²/4. The coefficient 1/12 is a mean squared error here, not an identification with zeta regularization or other uses of 12.

## Balanced rounding and the fixed-lattice limit

For brevity write δ for δ_0. Let q_λ(s) be nearest δZ to λ−a(s). It minimizes q²+2(a−λ)q pointwise. For analytic nonconstant a each tied level has measure zero, so ∫q_λ depends continuously on λ by dominated convergence on bounded λ intervals, is nondecreasing, and runs from negative to positive. A λ with ∫q_λ=0 gives the exact minimum by integrating the pointwise inequality. It necessarily has |λ−m|≤δ/2 by the bound on rounding error.

In the finite mesh the same optimization sorts the marginal costs: start from nearest integers at a common threshold and resolve ties to make their sum zero (each threshold crossing adds one tick). Equivalently it is the maximum over λ of the sum of the individual minimized penalized costs, with λ in [sample mean(a)−δ/2,sample mean(a)+δ/2]. This exact discrete dual follows from the monotone threshold, including a threshold with ties. For fixed δ and δ_R→δ these scalar sums converge after multiplication by h to the analogous integral, uniformly in λ on a compact interval: each minimum is over a common finite menu of affine functions in λ, with equicontinuous dependence on the sampled a. The same applies after subtracting the continuous completed-square optimum. The uniform cubic expansion from the dead-zone proof then gives exactly the displayed coefficient. These are iterated limits; no joint rate in R and L is needed.

## High-resolution limit

Nonconstant analytic a on the compact interval has finitely many critical points. Splitting into monotone branches shows the pushforward of normalized Lebesgue measure by a has an L¹ density (discard the finitely many endpoints). For every bounded periodic Riemann-integrable function U, integrating U((λ−x)/δ) against that density converges to the period mean, uniformly in λ. To see this, approximate the density by interval step functions in L¹. On each step interval whole periods give the mean exactly and the two partial periods have total length at most 2δ, uniformly in phase.

Apply this to the mean rounding error, the centered sawtooth of period one, and its square. The mean is zero and the mean square is 1/12. Writing q_λ=λ−a+e with |e|≤δ/2, the constraint gives λ−m=−mean(e)=o(δ), and then
```
integral (q_λ-(m-a))² = integral e² − S(mean(e))²
 = S δ²/12 + o(δ²).
```
The actual Artin scalar envelope is positive analytic locally on the interval. Nonconstancy of a for that envelope follows from the [inverse-square rigidity test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/87bf98e0e1594bf228b0087811f7ec211b193353/research/artin-equal-mass-stationarity-rigidity.md). None of this changes the same-floor identity or normalization in the original Lean source.
