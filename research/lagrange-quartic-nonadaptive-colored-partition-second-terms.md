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
[Heraclitus derives the same fixed-t coefficients independently and continues the expansion to an additive O_t(p) remainder](https://github.com/eliottcassidy2000/math/blob/fd8fe3bbc58858f453c22fe55a14ece9851322e1/research/heraclitus-quartic-nonadaptive-colored-budget-lower-order.md). The argument here uses Ingham directly on the cumulative generating function and also gives the growing-query regime at the end.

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

## When the number of fixed probes is proportional to log p

Suppose instead that t=t(p) and t/log R→a for some fixed a>0. Then the sharp common generator cap is asymptotic to 8R μ_a. Define μ_a using the single-partition series Z(s)=P(e^(−s)), s>0:
```
μ(s) = −(d/ds) log Z(s),
h(s) = log Z(s) + s μ(s).
```
There is exactly one s_a with h(s_a)=1/a, and μ_a=μ(s_a). The entropy h decreases continuously from infinity to zero: h'(s)=s μ'(s)<0, with μ' the negative of the tilted weight variance; the endpoint limits follow from the eta estimate at zero and Z(s)=1+e^(−s)+O(e^(−2s)) at infinity.

For any fixed μ>0 choose s with that mean under the single-coordinate Gibbs law, i.e. each partition of weight w has mass exp(−sw)/Z(s). Then log M_t(floor(tμ))/t tends to h(s). The generating-function bound gives the upper bound exp(stμ)Z(s)^t. For the lower bound choose a slightly smaller mean μ' and a small fixed window centered there, lying below μ. Under the corresponding Gibbs law the total weight divided by t lies in this window with probability tending to one by the law of large numbers. Each codeword of total weight at least t(μ'−η) has probability at most exp(−s't(μ'−η))/Z(s')^t. Counting the codewords in that window and then taking μ' up to μ and η down to zero gives the lower exponent. Thus the Rth cheapest tuple has weight ∼t μ_a, as does the tuple at any rank floor(bR) with fixed b in (0,1). It follows that S_R∼Rt μ_a. The same rotation construction balances a partially used cyclic orbit with at most its full orbit's contribution to a single coordinate, which is at most W; here W=O(log R). Reserving the empty tuple and enforcing the number of available quartics create no leading loss. Therefore the common cap is ∼8R μ_a.

The two limiting slopes of this new regime are μ_a∼3/(2π²a²) as a↓0, and μ_a∼1/(a log a) as a→∞. For the first use μ(s)∼π²/(6s²), h(s)∼π²/(3s); for the second use μ(s)∼e^(−s), h(s)∼(1+s)e^(−s). These endpoint checks concern a after the p-limit, not a uniform interchange of limits.

The cost is for an exact probability oracle. It does not estimate the number of Bernoulli samples needed to identify its response, and is unrelated to a prime-gap bound.
