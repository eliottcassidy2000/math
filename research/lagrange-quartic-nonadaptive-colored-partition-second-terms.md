# The log-log and linear-log terms in fixed quartic palette budgets

[Neményi's nonadaptive theorem](https://github.com/eliottcassidy2000/math/blob/a5a0da815596de191b4db52387863377504e71cc/research/nemenyi-quartic-palette-nonadaptive-colored-partition-budget.md) proves that t preassigned exact-probability probes cost a generator cap asymptotic to (6/(π²t²))p(log p)² for fixed t. The colored partition prefactor and the mean weight below the cutoff sharpen that result. Put R=(p−1)/2, L=log R, and
```
lambda_t = (t/2) log(tπ/6) − (1/2) log(2π).
```
Then the sharp cap is
```
G(p,t) = (12 R/(π² t²)) ·
 [ L² + (t+1)L log L − 2(lambda_t+1)L + o_t(L) ].
```
The additional −2L is the saving from using the lightest codewords rather than charging each at the last tier. At t=1 the linear-log coefficient is 2(log(2√3)−1), matching the [one-query expansion](https://github.com/eliottcassidy2000/math/commit/2038ee95598dc4bd7b250dca9cf0b2b46ac09dd0). At t=2 the log-log coefficient is 3 (in the displayed normalization) and the linear-log coefficient is log(18/π)−2.

## Cumulative colored partitions with their prefactor

Let M_t(w) be the number of ordered t-tuples of partitions of total weight at most w. Its generating function is P(z)^t/(1−z) for the usual partition series P. Put A_t=tπ²/6, B_t=2√A_t and X=B_t√w. Then
```
M_t(w) ∼ (2π)^(−t/2) A_t^((t−1)/4) /
              (2√π w^((t+1)/4)) · exp(X)
       = exp(lambda_t) · X^(−(t+1)/2) · exp(X).
```
Indeed take z=e^(−s). The eta transformation yields P(e^(−s))∼(s/2π)^(1/2) exp(π²/(6s)), uniformly within each fixed acute sector about the positive real axis. More precisely the modular correction is 1+O(s)+O(exp(−4π²Re(1/s))) there; the extra factor (1−z)^(-1) contributes s^(-1). The required complex-sector absolute bound follows using Re(1/s)≤1/|s|. The nonnegative cumulative coefficients are nondecreasing, so [Ingham's coefficient theorem, in its complex-growth form](https://arxiv.org/abs/1910.03036), gives the prefactor above with input power t/2−1 and exponential parameter A_t.

Let W be the first integer with M_t(W)≥R. The adjacent cumulative counts have ratio tending to one, so M_t(W)∼R even when the last tier is only partially used. For X_W=B_t√W, inversion gives
```
X_W = L + ((t+1)/2) log L − lambda_t + o_t(1).
```

## Price the weights that are actually used

If S_R is the sum of the R cheapest tuple weights, including the all-empty tuple, the exact layer-count relation is
```
S_R = R·W − Σ_(w=0)^(W−1) M_t(w).
```
Put h=2W/X_W. For fixed y≥0 the ratio M_t(W−floor(yh))/M_t(W) tends to exp(−y), by expanding the square root. Between W/2 and W the ratio is bounded by a constant times exp(−(W−w)/h), by concavity of the square root and boundedness of the prefactor ratio there. The remaining w<W/2 contribute an exponentially smaller sum by monotonicity. Thus the layer sum is asymptotic to R·h. Consequently
```
S_R = R/B_t² · [ L²+(t+1)L log L−2(lambda_t+1)L+o_t(L) ].
```

## Convert the tuple sum into the common generator cap

Any t preassigned probes must give the R ordinary types distinct ordered partition tuples. Their aggregate coordinate weight is at least S_R, hence some coordinate weighs at least S_R/t. Each unit costs eight generators. For the reverse comparison, reserve the all-empty tuple for the harmonic type and take the R cheapest nonempty tuples, ordered in complete cyclic coordinate orbits within each tier as in the original construction. Removing the all-empty tuple adds only O_t(W) in total weight; at most one cut orbit introduces imbalance O_t(W) across coordinates. All these assignments are realizable because any code in this range has only O_t(log²R) parts, fewer than the available quartics in an ordinary class. Thus G=(8/t)S_R+O_t(log²R). The error here is o(RL), yielding the claimed expansion. At t=2, lambda_2=(1/2)log(π/18) by substitution.

The cost is for an exact probability oracle. It does not estimate the number of Bernoulli samples needed to identify its response, and is unrelated to a prime-gap bound.
