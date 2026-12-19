# A marked powerful part at the linear threshold

The [joint powerful-block total variation theorem](https://github.com/eliottcassidy2000/math/blob/879b5b3a0fff2e0bec191d5ccb666a83f07b8484/research/erdos-powerful-block-local-law-power-range.md) controls the two block statistics in a power range. Here we keep one actual named site, where the first obstruction to the stationary law is at *linear* scale. We obtain the transition function, not just the fact of an obstruction. This is distinct from controlling large-fraction events simultaneously at all sites.

Let B₂(m) be the powerful part. Write μ²(r) for squarefree indicator, and put
```
K(r) = (φ(r)/r) Σ_{b squarefree, (b,r)=1} b^(−3/2),
F(θ) = Σ_{r≥1} μ²(r) K(r)/√r · max(0, √2 − √max(1, θr)),
       0<θ≤2.
```
For real Y≥1, on the dyadic band (X,2X] the count with B₂(m)>Y is
```
√X F(Y/X) + O( X Y^(−2/3) log(2+X/Y) )       (1≤Y≤2X).
```
In particular at any fixed θ∈(0,2) the count is √X F(θ)+O_θ(X^(1/3)). For 1≤θ<2 only r=1 contributes, and F(θ)=K(1)(√2−√θ). For θ between successive 2/r, the finite roster of active squarefree cofactors stays fixed. At θ=2 the count vanishes. The same result holds for any one fixed index inside a consecutive block, up to O(1) changes from moving the interval endpoints.

## Exact cofactor slicing

Write m=rd with d=B₂(m). This is equivalent to r squarefree, d powerful and (r,d)=1. A powerful integer has a unique representation d=a²b³ with b squarefree, and (d,r)=1 iff (ab,r)=1. At U≥1, the number of such d≤U is K(r)√U+O(τ(r)U^(1/3)): sum the estimate φ(r)u/r+O(τ(r)) for integers a≤u coprime to r, over b≤U^(1/3), and extend the main sum using the elementary tail of b^(−3/2). For a given r the d interval is (max(Y,X/r),2X/r]. Summing the main terms gives F; summing τ(r)r^(−1/3) up to 2X/Y by the elementary divisor bound gives the stated error. The term at a band endpoint with equal limits is zero.

## Matching the p-adic law

The instantaneous weight A(r)=μ²(r)K(r) has mean L, where
```
L=∏_p [1−2/p²+1/p³ + (1−1/p)p^(−3/2)].
```
For fixed b in K(r), the bounded multiplicative function μ²(r)φ(r)/r times the condition (r,b)=1 has mean ∏_{p|b}(1−1/p) ∏_{p∤b}(1−2/p²+1/p³). To see this, truncate to finitely many prime factors in the definition and use CRT; omitted square divisibilities and omitted 1/p weights together have mean O(Σ_{p>R} p^(−2)) in the limit. Then sum over squarefree b by dominated convergence. Partial summation or a Riemann sum shows, as θ↓0,
```
√θ F(θ) → L ∫_0^2 [√2 − √max(1,t)]/√t dt = L.
```
The integrable singular at 0 is harmless since A is bounded. L agrees with the one-site specialization of the peer tail Euler product: remove the factor ζ(2−2s) from the moment series and evaluate the remaining local factors at s=1/2.

For completeness, one-site total variation from its stationary law is O(X^(−1/2) log(2X)). Use the peer's Möbius inversion on exponents 0,2,3,… for an arbitrary bounded test. Its coefficient at d is bounded by 2^ω(d). All actual terms have d≤2X. The summatory bound Σ_{d≤Z powerful}2^ω(d)≪√Z log(2Z) follows from d=a²b³, the elementary Σ_{a≤A}2^ω(a)≪A log(2A), and convergence of Σ_b 2^ω(b)b^(−3/2). Counting multiples for d≤2X costs O(1/X) each, and the model's tail beyond 2X costs O(X^(−1/2)log(2X)) by partial summation. The model puts asymptotic mass L/√(2X) above the actual support, so the exponent 1/2 is optimal up to a log.

Consequently for any Y→∞ with Y=o(X), the stationary tail L/√Y holds on the actual dyadic band. For example, if Y≤X^(9/10), divide the total variation bound by Y^(−1/2). Otherwise divide the error in the cofactor slicing by X/√Y and use √θ F(θ)→L. At Y=θX the stationary model instead predicts L/√θ in the scaled count, which cannot be the true curve near θ=2. This is a genuine, named-site boundary correction; it is not an all-start upper bound for Erdős #367 or #935.

The archive analogy is to the [signed chord first-hit phase count](https://github.com/eliottcassidy2000/math/blob/153649f52479951b6f14822ea4c3daea2b20a1ab/research/heraclitus-pell-chord-exact-phase-descent-denominator.md): an actual finite interval replaces a stationary summary by a sum of clipped phase pieces. Here the pieces arise from unique squarefree cofactors, not from the Collatz map.
