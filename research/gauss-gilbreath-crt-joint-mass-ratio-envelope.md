# The actual tail mass sharpens both CRT product walls

The [capped common-tail envelope](https://github.com/eliottcassidy2000/math/blob/c6865bf2aec0c711ea9b46b406d97497c6bc8c8f/research/hadamard-gilbreath-crt-sharp-capped-tail-envelope.md) fixes R and caps each weight. If the actual suffix mass m is also enclosed, there is a second useful inequality. Write η=h/(1−h) for a cap h<1/4 on every genuine weight, and define

    D(y)=−log(1−y)−y/(1+y),
    L(y)=3 log(1−y)−log(1−3y),
    κ=L(η)/D(η).

Then for R=T₂/T₁ and H=T₄/T₁, including optional diffuse mass,

    R^(3+κ) exp(κm) ≤ H ≤ R^5 exp(2m) ≤ R³.

The constants in front of the defect −log R−m are optimal uniformly in the allowed mass. This retains the actual mass instead of optimizing it away at fixed R. It does not assert the joint envelope is globally sharp at each fixed pair (m,R).

## Proof

For each genuine weight x let y=x/(1−x). Then the slot contributes y/(1+y) to m, log(1−y) to log R and log(1−3y) to log H. Diffuse mass d contributes d, −d and −3d, respectively. Hence

    −log R−m = Σ D(y),      3log R−log H = Σ L(y).

The derivative ratio for y>0 is

    L'(y)/D'(y) = 6(1+y)^2 / [(1−3y)(3+y)].

It increases strictly from 2, because (1+y)^2 increases and the positive denominator 3−8y−3y² decreases. Since D'(y)>0 and both functions vanish at zero, L(y)/D(y) is the weighted average of this derivative ratio over (0,y), so increases strictly from 2 to κ on (0,η]. Sum 2 D≤L≤κ D over slots and exponentiate. Both defects vanish for purely diffuse mass. A single weight tending to zero shows sharpness of 2; one weight equal to h shows sharpness of κ when that real slot is allowed.

## A two-endpoint pruning rule when the sign is negative

Suppose m≤u is certified. For F=a+bR+cH with c<0 the new lower bound is

    F ≥ a+bR+c exp(2u) R^5.

This polynomial is concave for R≥0, so two endpoints suffice exactly as for the older cubic. One can take the better bound at each endpoint: the maximum of these two concave lower bounds is not necessarily concave, so instead certify both on their applicable intervals, splitting once at R=e^(−u). In fact on R≤e^(−u) the fifth-power bound is the one that improves the cubic, and on R≥e^(−u) the cubic applies. This yields a two- or three-evaluation test, with outward interval arithmetic for exp. If the exact m is known, all feasible R≤e^(−m), and only the fifth-power wall is needed. The lower wall similarly intersects the existing positive-coefficient piecewise-linear test and is useful when m is bounded below.

At small tails the correction is governed by the gap between the logarithmic mass −log R and actual reciprocal mass m. A cap-only bound can lose this gap by allowing diffuse replacements; the joint read detects it directly. Scope: CRT common-tail pruning, not prime adjacency or a complete tie decision.
