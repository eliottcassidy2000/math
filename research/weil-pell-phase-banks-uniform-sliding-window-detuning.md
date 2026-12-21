# Every growing short window detunes every atomless phase law

[Neményi's sharp Cantor-resonance result](https://github.com/eliottcassidy2000/math/blob/4c3a41cb655be2e81d4748568a8b4a4028b83812/research/nemenyi-pell-cantor-resonance-arbitrarily-short-detuning.md) finds a passing grid in an arbitrarily slowly growing window below 3^n. The short-window **upper bound** holds for every atomless phase law, at every budget, without Cantor self-similarity. More quantitatively, under [Lagrange's close-pair condition](https://github.com/eliottcassidy2000/math/blob/9e6494759a1b26187788473cae4ccef2da8eac03/research/lagrange-erdos367-pell-correlation-dimension-grid-gain.md),
```
Pr(||X−Y||≤u) ≤ B u^δ        (0<δ≤1),
```
the worst-phase error of the best evenly spaced grid in [M−W+1,M] is **O(M^−2 W^−δ/2)** for 1≤W≤M/2. The same bound holds for the root-mean-square of the worst-phase error over that window. Thus a logarithmic window works at *all* resonances, not just 3^n, and the bound has no additive W/M term.

## Shift the Fejér mask, not the phase law

Take a probability λ and let ν be the law of X−Y on the circle for independent λ samples. For any integer j≥1, the coefficient |λ̂(jk)|² equals the Fourier coefficient of the difference law pushed forward by j. Denote that positive law by ν_j. For a window I of W consecutive positive integers, choose a midpoint k₀∈I and use the Fejér kernel F of degree 2W:
```
Σ_(k∈I) |λ̂(jk)|²
 ≤ 2 Σ_(|k−k₀|≤2W) (1−|k−k₀|/(2W+1)) |λ̂(jk)|²
 = 2 ∫ exp(−2πi k₀ t) F(t) dν_j(t)
 ≤ 2 ∫ F(t) dν_j(t).
```
The middle expression is real and nonnegative by the weighted sum. The last step takes absolute values, so it removes **all** dependence on k₀. The unshifted Fejér kernel divided by W is uniformly bounded and tends to zero away from t=0. If λ is atomless, ν_j has no mass at zero: there are only finitely many preimage diagonals x−y at a multiple of 1/j and each is null. Dominated convergence gives a uniform-in-center o(1) for the mean squared coefficient at every fixed j.

The equally spaced k-grid leaves only frequencies ±jk. An O(|n|^−2) kernel envelope bounds the error E_k by C k^−2 Σ_j j^−2 |λ̂(jk)|. By the triangle inequality in ℓ² over grid sizes and summability of j^−2, the previous o(1) implies a root-mean-square o(M^−2) on every growing interval of W≤M/2 grid sizes. This recovers the [movable grid](https://github.com/eliottcassidy2000/math/blob/a569f41f9365f70495afa10305a85a59b3c76def/research/weil-pell-phase-bank-all-atomless-choose-grid-size.md) and makes its detuning radius arbitrary.

## Close-pair rate, including singular continuous laws

The close-pair hypothesis controls off-center difference arcs too. Partition the circle into equal intervals of length comparable to u. For any shift a, pairs with x−y within u of a lie in a bounded number of shifted alignments of bins. By Cauchy–Schwarz, the mass of each alignment is at most the sum of squares of the bin masses. That sum is at most Pr(||X−Y||≤C u) since two points in the same bin are close. Therefore ν([a−u,a+u])≤C_δ B u^δ uniformly in a. Pulling a short arc back by j uses j arcs of radius u/j, so ν_j([-u,u])≤C_δ B j^(1−δ) u^δ.

The estimate F(t)≤C W(1+W||t||)^−2 and dyadic annuli give W^−1∫F dν_j≤C_δ B j^(1−δ) W^−δ. Now sum the square roots with j^−2 weights. The series Σ_j j^(−2+(1−δ)/2) converges. This proves the claimed RMS and best-grid rate with factor √B. Unlike a bound obtained by restricting a sum over the whole prefix, no √(M/W) loss is incurred. For middle-thirds Cantor, δ=log₃2.

Strictly equal distinct arm weights are also compatible with this local averaging: in [the complementary-grid construction](https://github.com/eliottcassidy2000/math/blob/4e073a7fc214dff62fdc86eeebef7abdcf5b0c71/research/hardy-erdos367-atomless-exact-equal-weight-complementary-grids.md), choose the two sizes K,M−K inside a growing symmetric window around M/2. The sum of their two error bounds has the same window average order; translate one to avoid collisions. This does not make the *single* exact-M uniform grid pass.

Archive comparison: the [marked torus walk delay](https://github.com/eliottcassidy2000/math/blob/8fc66bfe31790545b4d1213cb11cb8937e44b1fa/research/riesel-grid-shear-exact-first-moment-bank-all-divisor-phases.md) warns that the choice of probe scale is part of the observable, just as exact Cantor powers are bad grid sizes. The [weighted Pell collision bound](https://github.com/eliottcassidy2000/math/blob/ef4ada70bb6818dc2c8f42f860f086da0d01ebbd/research/weil-erdos367-pell-phase-bank-all-deficit-ratios.md) uses the opposite side: true diagonal atoms keep their Fejér contribution rather than washing out when the window moves. This is a limiting marked-transfer result, not an estimate on the unrestricted Erdős #367 product or on the original finite-label coupling.
