# One prefix observable per cut closes linearly exactly at common bias

Euler's [explicit height price](./tournament-fixed-gap-uniform-bias-explicit-context-price.md) was derived with identical rates on all bonds. The rates need not be identical, but in nontrivial density the **ratio** must be identical if one strictly increasing height observable per cut is to have a closed linear dynamics. This gives both a broader solvable class and an obstruction to transplanting the linearization at arbitrary bias.

Let r_j,ℓ_j>0 be the right and left rates of compressed bond j, with m sites and 2≤k≤m−2 particles. For each cut pick a strictly increasing real function f_j of the attainable prefix height H_j. Regard constants as part of the span. Then
```
span{1, f_1(H_1), …, f_(m−1)(H_(m−1))} is generator-invariant
   iff all r_j/ℓ_j are equal.
```
When their common ratio is q, the functions at all nonconstant cuts are necessarily affine rescalings of sign(q−1)q^H for q≠1, or of H for q=1, on their attainable heights. The statement concerns a **closed family**, not the weaker possibility of finding one additive eigenfunction by a special cancellation.

## A local four-state test and transport across cuts

The attainable heights at cut j are L_j=max(0,k−m+j) through U_j=min(j,k). Write d_j(h)=f_j(h)−f_j(h−1)>0 where defined. Any putative linear expression for L f_j involves only f_(j−1), f_j, f_(j+1) and a constant. Indeed its value on a configuration depends only on H_(j−1),H_j,H_(j+1). A legal hop across any non-neighbor cut s changes only f_s, and at least one such hop at each cut is possible, so that coefficient vanishes. The same isolated-hop argument ensures the coefficient of an altered cut cannot be hidden by a linear relation.

Fix H_j=h, and write a=η_j, b=η_(j+1). Then the drift is
```
ℓ_j (1−a)b d_j(h+1) − r_j a(1−b)d_j(h).
```
The terms are omitted when their hop is not feasible. If L_j<h<U_j then all four pairs (a,b) occur: put h−a particles in the preceding j−1 sites and k−h−b in the following m−j−1 sites. A linear combination of the neighboring observables is a sum of a function of a and a function of b at fixed h, so the mixed difference must vanish. Hence
```
d_j(h+1) = (r_j/ℓ_j) d_j(h).
```
This gives a geometric increment sequence throughout each cut, with ratio q_j=r_j/ℓ_j.

To see the ratios glue, vary b at fixed h and a. Both b values are available exactly across the consecutive range h=L_(j+1),...,U_(j+1)−1 (with a chosen feasibly). The coefficient of f_(j+1), call it B_j, satisfies
```
B_j d_(j+1)(h+1) =
  ℓ_j d_j(h+1)  when a=0,
  r_j d_j(h)    when a=1.
```
Choose a=0 unless h=j. In that exceptional case this is just the same geometric sequence extended one place by d_j(j+1)=q_j d_j(j). Thus the neighboring increments inherit q_j whenever the neighbor has two increments. Each interior cut 2,…,m−2 has at least two at the stated densities. In particular cut 1 forces the ratio at cut 2 (the two values are proportional to ℓ₁d₁(1) and r₁d₁(1)); progressing to the right forces all earlier ratios. Applying the same argument after reflecting the path derives the last boundary ratio as well (both ratios invert under reflection). The affine offsets are immaterial.

## Sufficiency and the exact clock rate

For common q≠1 set Z_j=q^H_j; for q=1 use H_j. The mixed occupancy term cancels and
```
L Z_j = r_j Z_(j−1) + ℓ_j Z_(j+1) − (r_j+ℓ_j) Z_j.
```
In the q=1 version the same equation holds with H. Endpoints are constants; subtract stationary means to use zero Dirichlet boundary data. Let λ be the positive ground eigenvalue of the negative tridiagonal matrix on the right. Its symmetric conjugate has off-diagonals sqrt(ℓ_j r_(j+1)) for the generator and diagonal −(r_j+ℓ_j). The positive adjoint eigenweights give the increasing eigenfunction Σ_j w_j sign(q−1)(Z_j−E Z_j), or the analogous linear sum at q=1. The [ordered coupling and strict increment principle](./tournament-directed-port-context-prices-spectral-contraction.md) then makes λ the exact spectral gap of the exclusion process, for every 0<k<m. In particular this rate stays independent of density under arbitrary bond-by-bond rescaling of the speeds with their bias fixed. The price of an upward hop is w_j |q−1| q^H (or w_j at q=1).

The classification excludes k=1 and k=m−1: each cut then has just two possible heights, so any strictly increasing observable there is affine in H and the underlying birth–death linear closure exists with arbitrary bond biases. It also does not say heterogeneous bias has no good price: the full configuration-dependent result still applies. What fails is exactly this closed one-height-per-cut representation.
