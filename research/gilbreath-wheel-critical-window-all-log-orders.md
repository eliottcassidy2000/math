# The near-total wheel threshold is flat to every power of log log

Let Y=log log X and C be the [extremal constant](https://github.com/eliottcassidy2000/math/blob/374efe60e27116e6006dc44d7b359310f2e37ab9/research/gilbreath-wheel-extremal-constant-and-average-three-flip-density.md). Refine the [near-total feasibility window](https://github.com/eliottcassidy2000/math/blob/9f80e754ded6c63b4ecaf569dac90d565cfb2f8d/research/gilbreath-wheel-near-total-entropy-and-feasibility-window.md): for every fixed A>0,
```
m_max(X) = X²(1 − C/sqrt(Y) + O_A(Y^(−A))).
```
So no nonzero correction at a fixed inverse power of log log can decide the exact center. This is about the largest number of distinct failing endpoints on a finite wheel, not primality.

**Lower envelope at full budget.** Put y=log X. A selected inert prime p≥5 costs at least 2 log p in log D and can give benefit at most log(1+1/p) in −log U. The ratio log(1+1/p)/(2 log p) decreases with p. For any y, compare against the set of all inert primes 5≤p≤y. The benefit of selected primes above y minus the benefit of omitted primes below y is at most
```
[log(1+1/y)/(2 log y)] · (log X − 2 Σ_(5≤p≤y,inert) log p).
```
Indeed, price both the positive and negative terms by the common benefit-per-cost at y, and bound the total selected cost by log X. The fixed-progression prime number theorem gives the parenthesized expression O_J(y/(log y)^J) for every J. Likewise the inert product ∏_(5≤p≤y) p/(p+1), times 5/6, equals C/sqrt(log y) with relative error O_J((log y)^−J) for all J. For the latter error use partial summation from the quantitative fixed-progression PNT: weighted prime log counts replace the main term by the integral dt/(t log t), with remainder of arbitrarily small inverse-log order. The absolutely summable p^−2 corrections have a tail O(1/y). This is the stronger-error version of [Mertens in a fixed progression](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), not the generic coarser remainder. Since the local 3-factor is at least 5/6 and finite exponents only increase a factor, every wheel D of order X has R(D)≥C/sqrt(Y)−O_A(Y^−A); the distinctness correction O(1/D) is negligible. Wheels D<X/2 cannot maximize the failing population.

**Near-full-budget reservoir.** Fix B>A+2, let y'=(1−Y^−B)y, and build an odd core from all inert primes through y' at exponent two, lifting the ones ≤Y^(B+2) and the prime 3 to exponent ceil(Y). The log budget is y' plus an arbitrarily small inverse-log PNT error and a polynomial-in-Y cost from those raised exponents. Hence the core M satisfies log M≤y−y/(2Y^B) for large X. Its U(M) is at most C/sqrt(Y)+O_A(Y^−A): log y'=Y+O(Y^−B), the raised primes (and 3) have negligible local excess, and the remaining excess is bounded by the p^−3 tail above Y^(B+2). Choose an odd multiple of M within 2M of X, which is within o(XY^−A) of X because of the spare budget. Its failing fraction is at least 1−U(M), and its population differs from X² by o(X²Y^−A). Combine with the lower envelope to obtain the assertion.

The same reservoir supplies many multiples if a probability lower bound is needed. The exact sign of the remaining error at λ=C is not resolved: this removes every fixed log-log power as the deciding scale.
