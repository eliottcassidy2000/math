# Logarithmically thinned one-sided prime knots for Dirichlet GRH

This combines the [square-rank observation](https://github.com/eliottcassidy2000/translations/blob/cdc46bd4678d23c283ab5844d89899261f56ed96/dirichlet-grh/square-rank-prime-knots.md), the [identity-class lower test](https://github.com/eliottcassidy2000/translations/blob/c162be2aa74e46e56f45ec5fe9f9b38f076c9735/dirichlet-grh/one-sided-identity-prime-knot.md), and the [signed exact-conductor variant](https://github.com/eliottcassidy2000/abstract-structures/blob/6628f3036cd5d3dfed1e9e5daf3f6a3d32145265/dirichlet-grh/exact-conductor-positive-prime-knots.md). It obtains the log-thinned schedule while keeping one-sidedness and without assuming a prime-gap bound.

## Fixed-modulus statement

Let P_r be the r-th prime congruent to 1 mod q, for fixed q≥2, and let θ₁(X) be the sum of log p over that class to X. Set
```text
r_j = floor(j² (log(j+1))³).
```
Ignore finitely many repeated or zero ranks at the start. **Dirichlet GRH at modulus q, including the principal mode, is equivalent to**
```text
θ₁(P_(r_j)) ≥ P_(r_j)/φ(q) − O_q(√P_(r_j) log²(2P_(r_j)))
```
at just these sample ranks. The schedule uses O(√X/log² X) points up to height X, or O(√R/(log R)^(3/2)) points up to class rank R. Compared with square class ranks, it saves a factor (log R)^(3/2) while preserving the same square-root times log² one-sided allowance.

## General sampling and proof

Write W(X)=Σ_(p≤X) w(p) log p with real weights bounded in magnitude by a fixed constant. Enumerate just the primes of positive weight, assumed infinite. Fix 0<β<1 and a≥1. For the rank schedule
```text
r_j = floor(j^(1/(1−β)) (log(j+1))^((a+β−1)/(1−β))),
```
assume W(Y)≥bY−C Y^β log^a(2Y) at the sampled positive primes, for a fixed b≥0. Then the same shape of bound holds for all X with a changed constant when b>0. For b=0 assume also the sampled-height comparability stated below.

For b>0 take Y to be the next sampled positive prime after X, and let its rank be R. There are at most d positive arrivals in (X,Y], where d is the preceding sample-rank gap. The mean-value theorem on the schedule shows d=O(R^β log^(a+β−1)(2R)). Indeed if the unrounded rank function is f, then f′ is comparable, at large j, to f^β (log f)^(a+β−1). By the elementary Chebyshev upper bound R≤π(Y)≪Y/log(2Y), the possible positive gain is at most
```text
O(d log(2Y)) = O(Y^β log^a(2Y)).
```
Negative arrivals can only decrease W(Y)−W(X). Hence W(X)≥bY−K Y^β log^a(2Y). The right side is eventually increasing when b>0, so it is at least bX−K X^β log^a(2X). This avoids comparing sizes of gaps in prime value. The number of samples up to rank R is O(R^(1−β)/(log R)^(a+β−1)), hence up to height X is O(X^(1−β)/(log X)^a).

When b=0, the same proof applies provided the next sampled positive prime is O(X). For a fixed nonempty set of positive residue classes, this follows unconditionally from the ordinary fixed-modulus prime number theorem: the positive-prime counting function is ∼δX/log X and d=o(R), so consecutive sampled heights are asymptotically equal. Thus it also log-thins the exact-conductor signed score with no unproved gap assertion. Without positive density or another control on sampled heights, the zero-baseline signed application is not justified by monotonicity alone.

Take β=1/2, a=2, b=1/φ(q) to get the fixed-modulus statement. GRH gives the bound by the usual fixed-q explicit formula. Conversely interpolation puts the lower bound at all heights, and the [published Landau/Mellin argument for the identity class](https://github.com/eliottcassidy2000/translations/blob/c162be2aa74e46e56f45ec5fe9f9b38f076c9735/dirichlet-grh/one-sided-identity-prime-knot.md) gives GRH: character poles all have the same weight and any real pole off the critical line has the incompatible sign. This is not an inference about one general residue class.

For a constant-free eventual tournament test, use a=3. At ranks floor(j²(log(j+1))⁵), the [clipped signed read](https://github.com/eliottcassidy2000/translations/blob/c162be2aa74e46e56f45ec5fe9f9b38f076c9735/dirichlet-grh/one-sided-identity-prime-knot.md#one-marked-scalar-in-a-regular-unweighted-tournament) with cap ceil(√P log³(2P)) must eventually avoid its lower saturation, with no upper restriction. This formulation uses O(√X/log³ X) samples. The reduction does not compute the samples cheaply or prove the lower bounds on them.
