# The transition layer of the uncertain-band BSD guard

The [Chebyshev guard law](https://github.com/eliottcassidy2000/math/blob/b3ca94c0b46c531c0362c153451d6a818f986de0/research/nemenyi-bsd-uncertain-frequency-band-chebyshev-guard-law.md) has an abrupt exponent change when the tolerated response crosses a fixed threshold. The [exact boundary](https://github.com/eliottcassidy2000/math/blob/29db63b8d2a2a56c397d8533150c6b1358ba2304/research/nemenyi-bsd-uncertain-band-chebyshev-boundary.md) still pays the lower exponent. The crossover on the tolerance scale epsilon² is continuous, with a quadratic ramp after an explicit plateau.

Use the same unit radius and area, angular Fourier convention, and frequencies epsilon sqrt(z), A≤z≤B. Demand H≤rho_epsilon² with rho_epsilon=tau_d−kappa epsilon² and fixed real kappa. Let z_0<…<z_d be the Chebyshev extrema after rescaling to [A,B], and P_* the optimal polynomial with P_*(0)=1 and P_*(z_i)=(-1)^i tau_d. Let L_j be the L²-normalized even Legendre mode of degree 2j on I=[−1/2,1/2], with positive leading coefficient, and set
```
mu_j = <L_j,t^(2j)> = 1/[binom(4j,2j) sqrt(4j+1)],
M = (2d)! |[z^d] P_*|,
F_0 = (M/mu_d) L_d,
B_0 = <F_0,t^(2d+2)>,
R(kappa) = (2d+2)! kappa / [tau_d product_i z_i].
```
Then the exact scaled cost is
```
lim epsilon^(4d) min h(0)
  = ||F_0||² + [(R(kappa)−B_0)_+]² / mu_(d+1)².
```
For [epsilon,2 epsilon] at the first threshold, tau_1=3/5 and this is
`576/5 + 44100 (10 kappa−6/35)_+²`.
So the leading constant is unchanged all the way to kappa=3/175, even though the tolerance is already below the fixed Chebyshev threshold. This prices a test; it makes no claim about zero locations.

## Proof

Use real even spectral factors g on I with integral 1 as in the boundary argument. Along any sequence with bounded scaled cost, take a weak limit F of epsilon^(2d)g. Through degree d the cosine transform has coefficients converging to the unique P_* by polynomial interpolation and Chebyshev uniqueness. Therefore F is orthogonal to 1,t²,…,t^(2d−2) and satisfies <F,t^(2d)>=M.

To extract the constraint one order later, expand the cosine transform through degree d+1. The remainder is O(epsilon⁴) uniformly on the band, since ||g||=O(epsilon^(−2d)). The lower polynomial of degree d differs from P_* by O(epsilon²) coefficientwise: its signed deviations at all d+1 extrema are bounded above by O(epsilon²), and their positive Lagrange-weighted sum is zero because the constant terms agree at z=0. Hence each deviation is bounded on both sides, and interpolation gives the coefficient bound. Passing to a subsequence, the order-epsilon² correction is a polynomial Q of degree at most d+1 with Q(0)=0, leading coefficient gamma=(-1)^(d+1)<F,t^(2d+2)>/(2d+2)!, and (-1)^i Q(z_i)≤−kappa.

The Lagrange coefficients w_i for evaluation at 0 have sign (-1)^i and sum |w_i|=1/tau_d. Interpolating Q at z_i and evaluating at 0 gives
```
0 = sum_i w_i Q(z_i) + gamma (-1)^(d+1) product_i z_i.
```
The inequalities therefore force <F,t^(2d+2)>≥R(kappa). Conversely a strict inequality lets all the Q(z_i) equal (-1)^i times the same strictly inward value: set that value by this displayed equation and interpolate the lower coefficients of Q. The positive margin at every extremum then gives the full uniform inequality for small epsilon, as in the boundary proof.

The norm minimizer under these moment constraints consists of F_0 plus a nonnegative multiple of L_(d+1). The lower moments leave no other direction affecting the next constraint, and the coefficient is (R(kappa)−B_0)_+/mu_(d+1). Weak lower semicontinuity gives the cost lower bound. For the reverse, add an arbitrarily small further positive amount of L_(d+1) to make the inequality strict. Keep its scaled coefficient and solve the triangular equations for the lower even modes of g so the Taylor coefficients through degree d agree with P_*+epsilon²(Q−gamma z^(d+1)). The scaled factor then tends to that chosen F and meets the exact band inequality. Let the further amount tend to zero. The two moments are the essential marks, just as a leading [finite trace lane](https://github.com/eliottcassidy2000/abstract-structures/blob/a60e1ef8c6c143cb39bc5ac3d378563bec0290ed/abstract-concepts/bsd-rank-method-triangle-correlation-and-twist-lanes.md) does not certify a global arithmetic rank.
