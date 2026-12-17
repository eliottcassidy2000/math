# One central prime mark improves the eta-square decoding depth

The [gap-weighted eta-square decoder](https://github.com/eliottcassidy2000/math/blob/6fa96248ead3feef9f92cee372addacb9d86b482/research/littlewood-gilbreath-eta-gap-weighted-decoder.md) bounds the whole first-gap error using both endpoints and then pays for the full cone span. Here one **central** input value replaces the endpoint pair. A regularly spaced bank supplies that mark to many cones at once.

Let Q(x)=(x²−1)/24, let D denote taking adjacent absolute differences, and consider the one output cell supported on x₀<⋯<x_t, all odd, with each gap at most G. Mark x_j, and set S=2x_j>0. Then
```
|24 D^t Q(x) − S D^t x|
 ≤ 2^(t−1) G² E|2I+1−2j|
 ≤ 2^(t−1) G² sqrt(t−1+(t−2j)²),
 I ~ Bin(t−1,1/2).
```
If S strictly exceeds the bound, round 24 D^t Q(x)/S to the nearest **even integer**. This recovers D^t x exactly. For one cone choose j nearest t/2, getting the factor √t in place of t. Under a Cramér-scale cap G≤C(log X)² on blocks in [X,2X], the conditional depth is therefore
```
t ≤ log₂ X − (9/2) log₂ log X − K(C).
```
No distributional assumption on gaps within that bound is needed. This is not a result at the prime-2 wall, a proof of the Cramér-scale cap, or a bound on parity or odd-divisibility runs.

## Why the smaller scale suffices

For each gap gᵢ=x_(i+1)−xᵢ the first-row error is exactly gᵢ(xᵢ+x_(i+1)−2x_j). Both endpoints of this gap are on the same side of x_j, allowing equality at one endpoint. Consequently the absolute pair-sum displacement is at most G|2i+1−2j|. The Lipschitz recursion for D propagates these errors with coefficients binom(t−1,i). Cauchy–Schwarz under this binomial distribution gives the second inequality since the variance of 2I is t−1. Every positive-depth original cell is even, making the half-spacing of the rounding lattice equal to 1.

The first bound is sharp **as a bound on the sum of the independent Lipschitz charges** under the gap cap: an arithmetic progression of gap G gives equality in each first-row absolute envelope. It is not sharp in general for the actual final error. For example on such a progression both deep outputs are zero for t≥3 even though the cost in the bound can be positive. This hostile case distinguishes the decoder certificate from a necessary bound.

## A sparse strip of marks

For a row of many consecutive windows at depth t, mark every h=floor(√t) base input (include both ends of a finite strip if needed). The nearest mark to each cone midpoint has |t−2j|≤h, and stays inside its cone. Using that same mark for all nearby output positions gives a uniform factor at most √(2t−1), with just O(N/√t+1) marked base values for a strip of length N. For a band of depths t in [T,2T], one strip with spacing floor(√T) serves the full band. Compared to the [endpoint-only curvature certificate](https://github.com/eliottcassidy2000/math/blob/d3d9b340392cf9c7fdc7d5b268daee6952ccfed5/research/heraclitus_gilbreath_eta_binomial_curvature_and_even_decoder.md), the improvement trades *where* the anchors live for a smaller gap-cost factor: no endpoint values are required per cone, but an internal mark must be supplied.

The next test is whether the central anchor can itself be recovered from fewer named nonlinear observations. Neither an endpoint span nor an unlabeled gap histogram tells where that internal anchor lies.
