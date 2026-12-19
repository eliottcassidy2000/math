# Rule 90 strip distance: a singular marginal and exact collision count

For the [dyadic live-cell strip measure](https://github.com/eliottcassidy2000/math/blob/e8c6efd438d35064170ffae810ace0f0543245d7/research/rule90-dyadic-strip-joint-sierpinski-measure.md), the backward-time marginal has binary digit probability 1/3. Its other marginal, the normalized distance from the center, is not a Bernoulli digit process, because ternary digits 0,1,2 collide under base-two carries. **It is singular, with dyadic collision dimension** log₂(18/(5+√17)), about 0.980400. This gives a direct counterpart to the [Rule 150 report collision law](https://github.com/eliottcassidy2000/math/blob/7a1bb0b1bda26bc0a03c32eb9c1b28965faf9f25/research/littlewood-rule150-report-address-collision-spectrum.md), for a different observable.

## Carry matrices, including the half-triangle condition

Unconditionally let ξ=Σ A_i/2^i with i.i.d. A_i uniform on {0,1,2}. The strip distance law conditions on ξ<1. Carry runs from right to left. For a specified outgoing binary digit 0 or 1, the joint transition from incoming carry to outgoing carry is respectively
```
M_0 = [[1,1],[0,1]]/3,
M_1 = [[1,0],[1,1]]/3.
```
For example, incoming carry 0 and digit A_i=2 emit zero and carry one. The carry from a full random tail is fair by the digit reflection 0↔2; the exceptional exact midpoint has measure zero. It is independent of the present A_i. Conditioning on ξ<1 fixes the final carry to zero, not the initial carry entering the sampled word.

For two independent draws, classify the carry pair as equal or unequal. Require matching emitted bits at each step. Using the two matrices gives the substochastic transfer
```
K = [[3,2],[2,2]] / 9.
```
The initial pair is equally likely to be equal or unequal. Finally both carries must be zero: by symmetry, half of the equal-final pairs end at 00. Normalize by (1/2)² for the two half-triangle conditions. Therefore the exact probability of the two distances belonging to the same level-n dyadic interval is
```
[1,1] K^n [1,0]^T.
```
The first values are 1, 5/9, 23/81, and 105/729. The eigenvalues are (5±√17)/18, giving the claimed collision dimension. The time marginal's corresponding base is 5/9, so its collision dimension is log₂(9/5), not the same as this distance projection or its own information dimension.

## Why the distance law is singular

The unconditioned law modulo one is the image of the Bernoulli ternary digit process under a map intertwining its shift with doubling mod one. It is ergodic for doubling. Its first Fourier coefficient is nonzero: the characteristic function is the product of (1+z+z²)/3 at dyadic roots z=e^(2πi/2^j), none a primitive cube root, and the tail factors converge to one with summable errors. Hence the law differs from Lebesgue measure. Distinct invariant ergodic probability measures are mutually singular (use a continuous function having distinct integrals and its Birkhoff generic sets). The conditioned distance law is absolutely continuous with respect to this modulo-one marginal, with density bounded by two, so it too is singular.

This is literal geometric occupancy of the additive impulse, not an inference about the Rule 30 center.


## All integer collision orders, and the heaviest cylinder

For r independent draws, track h incoming carries equal to one. On shared output bit zero, the h carries equal to one must stay one, while every other draw can send either carry. On shared output bit one, the r−h carries equal to zero stay zero and the rest can choose either. Thus the (r+1)-state matching transfer has entries
```
K_r[h,j] = (binom(r−h,j−h) + binom(h,j)) / 3^r,
```
with out-of-range binomial entries zero. The exact order-r partition sum over depth-n cylinders is the row (binom(r,h)) multiplied by K_r^n and then read at terminal h=0. Independent fair input carries and normalization on the all-zero output carry cancel their factors 2^r. This gives D_r=−log₂ρ(K_r)/(r−1) for every integer r≥2, since all entries of K_r are positive.

For the heaviest single cylinder, drop the thirds from M_0,M_1 and start the row (1,1). A digit replaces one coordinate by the sum of both, keeping the other. The larger of the two final coordinates is at most F_(n+2), by induction on the sorted pair. Alternating which coordinate is replaced attains it, and can put the largest coordinate at final carry zero. Therefore the exact largest depth-n cylinder has mass F_(n+2)/3^n and D_infinity=log₂(3/φ). This is the same addition register as the [Fibonacci Rule 90 single-pulse count](https://github.com/eliottcassidy2000/math/blob/596c4fa124cec794cea91f455e032da1bf845c9f/research/rule90-sharp-stationary-pulse-capacity-and-rule30-sparsity.md), with conditional probability instead of a pulse-count capacity.
