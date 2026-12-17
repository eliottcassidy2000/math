# Typical prime-power savings on the individual Mondrian square ladder

[Euler's extremal drop](https://github.com/eliottcassidy2000/math/blob/0be0fcd3b8ca90651707d4153500c751122e66e4/research/mondrian-square-ladder-first-maximum-prime-power-drop.md) can be attained at a specific piece count. It is not a rare phenomenon in order of magnitude: fix an odd prime p>24 and pick n uniformly in the block p^j+1 through p^(j+1)−1. Let M_n be the least integer side for the normalized ladder shape, and M^*_n the least shared integer square grid for all stages through n. Then
```
v_p(M^*_n) = j,
v_p(M_n) = j/2 + O_p(√j) in mean absolute deviation,
v_p(M_n)/j → 1/2 in probability.
```
So a typical individual drawing saves about half the shared-grid p-exponent. This is a distribution for uniform piece counts in a prime-power block, not for random tilings or a density of primes.

## Proof from the signed digit process

Use the [individual valuation formula](https://github.com/eliottcassidy2000/math/blob/86b885fc951db3f3d24b1081f48cb1ec3781d1e9/research/mondrian-square-strip-ladder-minimum-normalized-side.md). Put m=n for n odd, m=n−1 for n even, and let B count odd floors floor(m/p^i) for 1≤i≤j. Then
```
v_p(M_n) = max(B, j+v_p(n)−B).
```
Except for the first endpoint m=p^j, each odd m in this block is paired with exactly two stages n=m,m+1. Thus uniform n differs from first choosing a uniform odd m in [p^j,p^(j+1)−1] and then choosing either n in its pair by total variation O_p(p^−j). This negligible endpoint does not change the leading moments.

Before conditioning on m odd, the top base-p digit is uniform in 1,…,p−1 (whose signs are balanced); the lower digits are independently uniform in 0,…,p−1. Define X_i=(−1)^floor(m/p^i). Reading digit i changes X_(i+1) by (−1)^d_i, so E X_i=0 and E[X_i X_h]=p^{−|i−h|}. Conditioning on m odd means X₀=−1. Since the top digit has unbiased parity, every product of three signs still has unconditional expectation zero, and the conditional formulas are
```
E[X_i | X₀=−1] = −p^(−i),
E[X_i X_h | X₀=−1] = p^(−|i−h|).
```
It follows that the odd-floor count B has exact mean j/2+(1/2)Σ_{i=1}^j p^−i and variance
```
( j + 2 Σ_{h=1}^{j−1} (j−h) p^−h − (Σ_{i=1}^j p^−i)^2 ) / 4 .
```
In particular E|B−j/2|=O_p(√j). Under uniform n in a full block, the divisibility tail for v_p(n) has E v_p(n)=O_p(1); count the multiples of each p^k in the interval, summing the resulting geometric tail and O(j/p^j) endpoint errors. The elementary bound
```
0 ≤ max(B,j+v_p(n)−B)−j/2 ≤ |B−j/2|+v_p(n)
```
proves the mean and probability estimates. The shared-grid exponent j is forced once p^j has occurred, by the [shared grid checkpoints](https://github.com/eliottcassidy2000/math/blob/5fc5992b00333a6faa16c781e986d5cda07c7119/research/mondrian-square-ladder-shared-grid-prime-power-checkpoints.md). The digit statistic explains why that peak is typically much larger than the cost of the current drawing.

This is compatible with the common leading asymptotic of the logarithmic grid sides: each statement fixes an odd prime and tracks its growing exponent; the leading global rate is dominated by the very large primes and the dyadic rail.
