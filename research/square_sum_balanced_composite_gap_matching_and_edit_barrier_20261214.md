# Composite gaps and two-sided moments give a stronger physical edit barrier

Let C be a fixed positive integer with 2C nonsquare. For every ε>0, the actual square-sum port-conflict graph through root M has a matching of size
```
≫_{C,ε} M / (log M)^(2 log 2 − 1 + ε).
```
For example the exponent can be taken to be 0.4. This gives a height correction ≫ r²/(log r)^0.4 beyond r². Under the hypotheses of the [marked local-to-global edit result](https://github.com/eliottcassidy2000/math/blob/f8f94116c34e1665b849a2723be05b3f2b21da4d/research/square_sum_local_conflict_near_periodic_edit_barrier_20261214.md), the same matching bound holds inside **each** locally admissible pair of root classes, even if both classes are the same.

## Keep all composite gap roots, not one representative per gap

Put D=2C and use the [physical factor chart](https://github.com/eliottcassidy2000/math/blob/a89cb05b1c786b3641312b2cddd1f4268fc35b9d/research/square_sum_fixed_center_near_linear_conflict_matching_20261214.md). For odd d∈(X/10,X/8], coprime to the fixed bad primes, use every root of a²≡D mod d. Each root has an odd lift in [X,2X]; keep one such lift and put b=(a²−D−d²)/(2d), z=b+d. Both endpoints are ≍X in disjoint bands. Each choice gives a distinct edge: its endpoints recover z and d, and then a mod d. The number of edges is ≫_C X, not just X/log X, by the mean of the quadratic root-count function.

For completeness the mean needed here holds even in a fixed reduced progression d≡a₀ mod F with χ(a₀)=1, where χ is the real primitive quadratic character of Q(√D) and F contains the conductor and all bad primes. Indeed, on integers coprime to F, the Dirichlet coefficients of the root count are 1*χ convolved with μ supported on the squares (these identities are restricted to integers coprime to F). Twist by any character ψ mod F. Splitting the convolution ψ*(ψχ) at √T gives a linear main term only for ψ principal or ψχ principal, with error O_F(√T log(2T)) after the square convolution. This follows from bounded partial sums of a nonprincipal fixed character, and the bounded harmonic tail when evaluating its L-value. Both principal cases have the same positive main term, a product of the unit density, a positive quadratic L-value with the bad primes removed, and the positive inverse-zeta factor at 2 with those same exclusions. Orthogonality therefore gives a positive linear main term in each indicated progression. This is the marked version of the ordinary root-count mean used in [Ford–Qian, Lemma 2.2](https://www.ford126.web.illinois.edu/wwwpapers/HFxyz.pdf); no diagonal divisor-interval estimate is needed.

For a specified locally admissible pair, the linked proof produces U=uℓ, with u fixed and ℓ in a fixed progression of split primes, and b fixed mod Q. Enlarge the progression modulus to include Q, the conductor, and all bad primes, taking a reduced class of χ=1. Replace prime ℓ by every coprime composite in that class, keeping **every** root of b²≡D mod ℓ. The local congruences in the factor chart only use ℓ modulo fixed integers and (ℓ,Q)=1. Thus every root combines with the b-class by CRT; a lift in [Lℓ,(L+Q)ℓ) exists, with L a fixed sufficiently large constant, exactly as in the linked argument. The two root bands are still separated, and the recovery of ℓ and b mod ℓ from the actual edge keeps the ≫X different edges distinct.

## Match via both endpoints

The degree at the a-endpoint is bounded by a constant times Δ(a²−D), the maximum divisor count in a multiplicative e-window: its divisors are U=z−b in a fixed-ratio band. Similarly at b the divisors z−a of b²−D lie in a fixed-ratio band because the two root ranges are separated. Each divisor uniquely specifies the other endpoint. [Nair–Tenenbaum, Corollary 4](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=7) consequently bounds the total t-th degree moment on both shores by O_{C,F,t}(M(log M)^(2^t−t−1+o(1))) for any fixed t>1. The number of edges is ≫M.

The endpoints of any maximal matching meet every edge. If the matching has q edges, Hölder on its 2q endpoints bounds the number of edges by (2q)^(1−1/t) times the t-th root of that degree moment. Thus
```
q ≫ M / (log M)^[(2^t−t−1)/(t−1)+o(1)].
```
Taking t>1 sufficiently close to one proves the result, since the exponent tends to 2 log 2−1. In particular t=1.01 has exponent <0.4. For a fixed periodic palette above optimal at centers 23 or 287, finding one locally admissible conflict pair of selected classes therefore forces Ω(M/log^0.4 M) physical deletions. This still does not give a positive-density matching or control unrestricted nonperiodic optimization.
