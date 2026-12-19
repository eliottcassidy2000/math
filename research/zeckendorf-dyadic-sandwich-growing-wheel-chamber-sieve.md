# The 2–4–8 sandwich: uniform carry-chamber counts on a growing sieve

[Hadamard's marked Ferrers board](https://github.com/eliottcassidy2000/math/blob/475455b3d2faee3f338c6465958ecf840a8f8b4a/research/hadamard-ferrers-dyadic-sandwich-carry-staircase.md) glues the three sandwich centers 2u,4u,8u to the Zeckendorf rotation on one seed and proves equidistribution on any **fixed** wheel. Both the wheel and the number of observed carry levels can grow. The new conclusion is a many-element unconditional sieve result, not six-prime infinitude.

For α=(√5−1)/2 put B(u)=floor(α(u+1)), E(u)=B(u)−αu. The K named carry observations at scales 2,4,…,2^K have a chamber partition of the interval (α−1,α) arising from the cuts E=(α−j)/2^i. There are exactly 2^(K+1)−1 chambers. Keep the six primality *screening* forms fixed, namely 2u±1,4u±1,8u±1; extra carry observations are not extra prime demands.

For fixed 0<δ<1/2 and K≤(1/2−δ)log₂X, let J be **any** of these chambers. Let ρ(p) count the forbidden seed classes of the fixed six forms, and V(z)=∏_(p≤z)(1−ρ(p)/p).

**Theorem.** At z=exp(√log X), uniformly in K and J, the number of integers X/2<u≤X whose phase is in J and whose six forms have no prime factor ≤z is
```
(1+o(1)) (X/2)·|J|·V(z).
```
For a sufficiently small fixed β=β(δ)>0 one may instead use z=X^β and give a uniform lower bound ≫_δ X|J|V(z). In particular every chamber then occurs on actual simultaneous almost-prime flanks, with each flank having a bounded number (depending on δ) of prime factors. No claim here identifies those flanks as primes.

## 1. Uniformly resolve even the shortest chamber

For any integer m≥1, ||mα||≥1/(3m): if j is the nearest integer, the nonzero integer j²+mj−m² factors as (j−mα)(j+(1+α)m), whose second factor has magnitude at most 3m. For two cuts at levels i<j, their separation is at least
```
 ||(2^(j−i)−1)α|| / 2^j ≫ 4^(−K).
```
The interval endpoints obey the same bound by treating them as level 0; on one level equal-denominator cuts are simply spaced by 2^(−i). Thus X|J|≫X^(2δ).

For a progression u=r mod d of L points in (X/2,X], the phase is a translate of the rotation of angle dα. Its convergent denominators give discrepancy O(d log(2L)) for any interval: the lower bound ||m dα||≥1/(3dm) bounds all continued-fraction partial quotients by O(d). In a convergent-denominator block the points are within a grid spacing of a translated uniform grid, costing O(1) at the interval endpoints. Expanding L greedily in convergent-denominator blocks uses O(d log(2L)) blocks. This proves uniformly in d,r,J that the count is (X/(2d))|J|+O(d log(2X)), including the effect of rounding the progression endpoints.

## 2. Run the sieve after retaining the mark

Among the six linear forms, no prime covers all seed classes. At 3,5,7 the allowed class is zero; at 2 all forms are odd; for larger primes at most six residues are forbidden. Apart from finitely many collisions of rational roots of these fixed forms, ρ(p)=6, hence V(z) is comparable to (log z)^(−6).

For squarefree d define ρ(d)=∏_(p|d)ρ(p). CRT and the previous progression estimate show that the number in chamber J for which d divides the product of the six forms is
```
(X/2)|J| · ρ(d)/d  + O(ρ(d)d log(2X)).
```
Sum the absolute remainders to D=X^(δ/2). Since ρ(d)≤6^ω(d) and this is bounded by the six-fold divisor function on squarefree d, the total is O(D² log^6(2X)). That is negligible versus X|J|V(z), uniformly over these chambers. Apply the [dimension-six fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with these remainder bounds. For z=exp(√log X), log D/log z tends to infinity, giving upper and lower main coefficients (1+o(1))V(z). For z=X^β take β small enough that the lower coefficient is at least V(z)/2. All six flanks have size O(X), so their surviving prime factors are bounded in number by a constant depending only on β.

This takes the same marked convention as the [dyadic balanced-sandwich result at exponent 21](./dyadic-sandwich-double-divisor-balance-and-guarded-ferrers.md), but its varying parameter is u, not that exponent. The [powered Ferrers threshold test](https://github.com/eliottcassidy2000/abstract-structures/blob/eab5138aa354e6123d9ed9b2f0f23684490f532d/research/shannon-powered-ferrers-threshold-and-phase-budget.md) says which cuts are detectable, and the [prime-wheel front](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md) distinguishes a wheel-surviving shape from an actual prime block. The theorem here quantifies that separation: even a polynomial sieve level leaves each specified fine carry chamber populated, but says nothing about the all-prime condition.
