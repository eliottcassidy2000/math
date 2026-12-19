# A pendant path can beat the minimum-cost orientation for phase resets

For edge-product marginal resets on a bicyclic graph, [the graph orientation bound](https://github.com/eliottcassidy2000/math/blob/d5144818b6ac43a4847e59e709321e4fc2b0ab8f/research/gauss-edge-product-phase-reset-bicyclic-core.md) is exact when the least nonleaf label is in the core. It need not be exact when that label is outside the core. A long-label pendant path can make the **lower** end of the bracket exact, even though no endpoint orientation can realize it.

Take a prime-labeled core C₀(z) whose exact correction is [R]=1+…+z^(R−1), at core vertex R. Attach a two-edge path R—p—Q with distinct new primes, p smaller than every core label, and pQ>deg C₀+(p−1)R. The root polynomial becomes

    C(z)=C₀(z) [p]_(z^R) [Q]_(z^p),

where [a]_(z^b)=1+z^b+…+z^((a−1)b). The exact shortest multiplier is [p], of degree p−1. Yet a constructive endpoint assignment must spend at least R_min−1 extra degrees, with R_min the smallest core label.

## Smoothing via cumulative coefficients

Let A=C₀ [p]_(z^R), a reciprocal polynomial. Its cumulative coefficients are nonnegative: as formal series,

    A/(1−z) = C₀[R] · [p]_(z^R)/(1−z^R),

and every factor on the right is coefficientwise nonnegative. Now [p][Q]_(z^p)=[pQ], so C[p]=A[pQ]. Since pQ>deg A, the first deg A+1 coefficients are exactly the cumulative coefficients of A. Between this initial segment and its reflected final segment the coefficients are constant A(1)>0. Reciprocity gives nonnegative trailing coefficients too. This proves attainment without an orientation at p.

At the low end C=1−z+O(z^p), since [p]_(z^R) and the core's first omitted terms start after p, and [Q]_(z^p) changes nothing below p. The simple reciprocal initial-coefficient obstruction gives the lower bound p−1 and forces the unique correction [p] at equality. Any endpoint assignment, on the other hand, has to assign all the core edges to core vertices. The core has one more edge than vertices, so some core label must pay the extra degree. The orientation bound is therefore genuinely larger.

For example take the [five-edge core](https://github.com/eliottcassidy2000/math/blob/4b9e6198166083b89e2324432f438230d6c52c07/research/littlewood-marked-tower-phase-reset-unbounded-positivity-surcharge.md) using primes 5,7,11,13, then attach 5—2—149. The root-count span is 578, the exact nonnegative span is **579**, and the least endpoint-assignment span is **582**. All seven marginal moduli still have gcd one. The positive profile comes from cumulative smoothing of the core polynomial, not from independently pairing all its factors.
