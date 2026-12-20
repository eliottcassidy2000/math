# Three mixed staircase reads beat three active reads in the same bulk window

Fix x in (0,1), let j/m→x with j on the inactive parity, and read the three named lengths j−1,j,j+1. Compare fair binomial time with log-odds λ/m. Write W=2x/(π sqrt(1−x²)). In the small-bias limit,
```
TV(mixed triple) = (W/m) [(1/2+4/π²)|λ| + o_m(1)|λ| + O_x(λ²)].
```
For any three active-parity reads confined to a window of o(m) around xm, even with feedback, the coefficient is only 3/4 in place of 1/2+4/π². The gain is over the *same bulk location*, not over long edge reads. The inactive bit is flat to first order in isolation; the entire gain is an odd three-point joint term.

## Exact first variation on a named triple

For occupation signs Y_i=2X_i−1 and M=2K−I, the Fourier coefficient on any named subset S is E prod_(i∈S) Y_i=det M_S. This follows by expanding the product and using the determinantal inclusion probabilities. Put the two active lengths first on the triple and write b=M_(1,3), c=M_(2,3) at fair. At fair both same-parity blocks vanish in M. From [the rank-one clock and cross Wronskian](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md), M'=wwᵀ with w=(a₁,a₂,0) at fair. The first derivatives of all pair coefficients vanish. The two active singleton derivatives are a₁²,a₂² and the full determinant derivative is −(a₁c−a₂b)². Consequently with h=(a₁c−a₂b)² the derivative of the probability density relative to the uniform sign cube is
```
a₁² y₁ + a₂² y₂ − h y₁y₂y₃.
```
Half its mean absolute value is (max(a₁²+a₂²,h)+max(|a₁²−a₂²|,h))/4. Also h≤a₁²+a₂², because b²+c²≤1 by contraction of M. The triple contribution can matter even when the inactive singleton score vanishes.

## The adjacent bulk triple and a fair comparison

Gauge the two active amplitudes to be positive. The Wronskian formula then gives opposite signs for b and c, since the denominator changes sign across j; their absolute values both tend to 2/π by the bulk sine estimate. The [Wallis profile](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) gives a₁²,a₂²→W. Hence h→16W/π², below 2W but nonzero, and the stated coefficient follows. The expansion is uniform: on a fixed compact bulk band for |t|≤Λ/m the [oscillator](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) gives w_i=O(1), w_i'=O(m). Then M''=O(m) entrywise and the finite minors have second derivatives O(m). Taylor at t=λ/m costs O_x(λ²/m).

On one sheet, all off-diagonal fair entries of M vanish, so the first variation for three fixed active names is just W(y₁+y₂+y₃)+o_m(1), and half its mean absolute value is 3W/4. This constant also bounds any active-only adaptive strategy inside the same window. Conditional on each transcript the next bit is fair at t=0; for any already read set of size ≤2, the derivative of the conditional probability of a one is w_i(0)²/2 for the next distinct name i. This follows by dividing the two finite probability expansions: every first-order Fourier coefficient of degree ≥2 vanishes. Each named fair transcript with three distinct reads therefore has score W(y₁+y₂+y₃)+o_m(1), uniformly over the decision tree. Stop or repeat rules cannot increase TV since they can be padded with unused reads and then projected back; independent randomization does not improve the uniform bound. The inactive-only first variation is zero.

This is a three-name obstruction to treating parity sheets as independent for read-budget purposes. It does not settle unrestricted mixed-parity feedback or the prime-gap wall.
