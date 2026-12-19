# The extreme-cell address bridge is independent of both spacing records

Combine [the Brownian address bridge](https://github.com/eliottcassidy2000/math/blob/e921fe9a3dd5bbc1731a5b59dbad51fac7da0924/research/tagged-carry-extreme-cell-brownian-address-bridge.md) with [the exact extreme-cell spacing marks](https://github.com/eliottcassidy2000/math/blob/bd11d4a3456474b73a2f36d9a0c32a1a0df62b31/research/tagged-carry-extreme-cell-spacing-three-mark-law.md). In the same growing-order Poisson regime, the joint mark of a winning cell has four independent limits:
```
(Gaussian total log-loss,
 Brownian bridge of centered loss locations,
 Gumbel longest spacing,
 unit-exponential shortest spacing).
```
In particular the whole macroscopic address path can be retained without conditioning away or biasing either microscopic spacing record. Independent copies of this four-part mark decorate the limiting Poisson cells.

## A coupling for exponential spacings under extreme censoring

Condition first on M=m marked banks. The whole-address power bias and uniform-subset coupling of the spacing paper reduce the positions to sorted iid continuous uniforms. The m+1 spacings are independent unit exponentials E_i divided by their sum. Before the latter normalization, fix finite z and y>=0 and consider the event
```
A_m = {max E_i <= log(m)+z,  min E_i > y/m}.
```
Its probability tends to exp(−e^(−z)−y)>0. Given A_m the E_i are independent exponentials truncated to (y/m,log(m)+z]. Couple this conditional sample to the original iid sample by retaining each original draw in the interval and replacing every other draw by a fresh independent truncated draw. The resulting variables E_i' have the exact required conditional law.

There are only O_P(1) replacements: the individual replacement probability is O(1/m). More strongly, the expected sum of the absolute changes is O(log m). The upper-tail first moment is (log m+z+1)e^(−z)/m per draw, the lower-tail moment is O(m^(−2)), and the added truncated draws have uniformly bounded mean. It follows that
```
max_(k<=m+1) |sum_(i<=k)(E_i'−E_i)| / sqrt(m) -> 0 in probability.
```
This controls the entire partial-sum path, including its endpoint. After division by the total sum and subtraction of the diagonal, the spacing quantile process has the same Brownian bridge limit conditional on A_m as without conditioning. To see the normalization directly, if S_k is the exponential partial sum and N=m+1, then at k=floor(Nt) the centered, scaled cumulative spacing is asymptotically [(S_k−k)−t(S_N−N)]/sqrt(N); the same holds after replacements. The iid finite-variance partial-sum invariance principle and the coupling give the claim.

The empirical count bridge is the inverse of this quantile process up to a grid error O(1/m), and its scaled deviation converges to the negative bridge. Indeed the quantile process differs uniformly from the identity by O_P(m^(−1/2)); for a grid inverse the centering discrepancy is thus the quantile deviation evaluated at a point at distance O_P(m^(−1/2)). Tightness with a continuous limit makes the discrepancy from evaluation at the original t negligible. This argument applies under the censoring as well. Rounding continuous uniforms to bank indices creates no collisions with high probability because m²/r->0, and then changes the empirical distribution function by at most 1/m uniformly. It preserves the functional limit.

The coupling shows that for each such rectangle A_m the conditional bridge distribution tends to its *unconditional* limit. Together with the exponential extreme-value calculation this factors every joint rectangle in the limiting path-and-record distribution. Dividing spacings by their sum shifts the two record normalizations by o_P(1), so the same independence holds for the actual spacings. Since the conditional limits hold for every sequence m=mu+O(sqrt(mu)), integrating over the binomial fluctuations of M adds the independent Gaussian log-loss mark. Finally pass through the power-biased marked intensity and de-Poissonization exactly as in the two source proofs. The claim is a finite-bank Haar limit and makes no assertion about deterministic arithmetic addresses.
