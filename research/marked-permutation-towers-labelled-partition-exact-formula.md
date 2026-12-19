# One-level tower heights under labelled partitions: exact count and saddle location

The [integer-partition height law](https://github.com/eliottcassidy2000/math/blob/f9974612016d7c7a9aa825013f4cac8ff4e4c94b/research/marked-permutation-towers-random-integer-partitions.md) samples types without labels. Under uniform **set** partitions of n leaves, the exact two-stage count is instead
```
n! [z^n] exp(e^z−1−z) Σ_(a≥2) (z^(2a)/(a!)²) exp(−z^a/a!).
```
For a prescribed first merger arity a the corresponding summand alone counts the event. There are exactly a singleton blocks and one size-a block; no other blocks of either size are allowed. Letting the remaining multiplicities vary and applying the labeled exponential formula gives the expression. Height zero has EGF ∏_(j≥1)(1+z^j/j!); height one is the difference from all Bell partitions.

## Exact comparison before conditioning on n

Take a Boltzmann set partition at real parameter R>0. The block counts C_j are independent Poisson of means μ_j=R^j/j!, then conditioning their total weighted size on n gives the uniform labeled model. Choose R by R e^R=n so the conditioning is at the mean. The height-two event has unconditioned probability
```
Pr_Boltz(height 2)=Σ_(a≥2) Pr(Poisson(R)=a) · μ_a exp(−μ_a).
```
The main contribution does not come from a near the ordinary mean R. Keep the exact dependence on a: μ_a = e^R Pr(Poisson(R)=a). Consequently the unconditioned height-two probability is exactly
```
e^(−R) Σ_(a≥2) μ_a² exp(−μ_a).
```
The sum is bounded above and below by positive constants independent of R. For the lower bound, the decreasing sequence μ_a crosses one near a=eR−(1/2)log R+O(1), by Stirling. Neighboring ratios there tend to 1/e, hence some μ_a stays bounded away from both zero and infinity. For the upper bound, in the range a≤R/2 the sequence increases at least geometrically by a factor approaching two, and all a≥2 there have μ_a≥R²/2. This range is negligible. On R/2≤a≤2R, concavity of log μ_a in a and Stirling give μ_a≥exp(cR) throughout for any fixed sufficiently small c>0. For a≥2R the sequence decreases by a factor at most 1/2. Grouping it into dyadic ranges above and below one bounds Σ μ_a² exp(−μ_a) by an absolute constant. Thus the exact Boltzmann order is **e^−R=R/n**, with integer arities in an O(1) window around the decreasing crossing controlling the main weight. The profile may depend on the crossing’s fractional part; this argument makes no uniform conditioning claim.

This gives a concrete marked sampling distinction: integer partitions produce a first arity of order √n under height two, whereas the labeled Boltzmann experiment pays for a far upper-tail singleton count of order eR. Transferring the precise labeled coefficient to the fixed-n ensemble is a separate saddle-point or local limit problem.